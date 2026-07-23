# Performance guidance

## Principle: always profile first [RECOMMENDED DEFAULT]

Never recommend optimizations without profiling. Understanding where time is spent prevents wasted effort.

```r
library(WARDEN)
# [model setup code here]

Rprof("warden_profile.out", interval = 0.005)
results <- run_sim(npats = 500, n_sim = 5, psa_bool = TRUE, seed = 42, ...)
Rprof(NULL)

prof <- summaryRprof("warden_profile.out")
print(prof$by.self[1:20, ])
```

Interpreting output:
- `self.time`: time spent IN this function (not callees) — primary diagnostic
- `total.time`: total time including sub-calls
- Functions at top of `$by.self` are the actual bottlenecks

Report to user: top 3-5 consumers, what each does in WARDEN context, which pattern addresses it.

---

## Category 1: Correctness and memory hygiene [VERIFIED CONTRACT]

These are safe to recommend without profiling because they affect correctness or prevent memory issues.

### Use `accum_backwards=TRUE` for constrained models
- **Why**: forward accumulation with `next_event()$time` is incorrect when queue events pre-empt.
- **Impact**: correctness fix, not a performance optimization.
- **Apply**: always for `constrained=TRUE` models.

### Set `ipd=0` for PSA production runs
- **Why**: `ipd=1` creates one row per event per patient per arm per simulation. For 1000 patients x 10 events x 2 arms x 500 sims = 10 million rows.
- **Impact**: reduces memory usage and avoids large object creation.
- **Apply**: always for PSA production; use `ipd=1` only during debugging.

### Minimize `input_out` for PSA
- **Why**: each exported variable adds a column to the IPD data frame.
- **Impact**: reduces memory proportional to number of exported variables.
- **Apply**: export only what is needed for post-processing.

### Never use inline `r*()` in reactions
- **Why**: disrupts random state; causes reproducibility failures in constrained mode.
- **Impact**: correctness fix; minor performance benefit from pre-allocation.
- **Apply**: always.

---

## Category 2: Static performance risks [PERFORMANCE HYPOTHESIS]

These patterns are expected to cause poor performance based on R language semantics, but speedup claims have not been benchmarked with reproducible artifacts.

### Replace cycles with `qtimecov()` + `adj_val()`
- **Problem indicator**: many `new_event()` calls in profiling; 30+ events per patient; model has yearly cycle events.
- **Why cycles are slow**: each cycle creates a C++ queue entry requiring full reaction evaluation. A 30-year horizon generates 30+ events per patient per arm.
- **Solution**: use `qtimecov()` for time-varying TTE at model start; `adj_val()` for time-varying utility/cost.
- **Expected impact**: substantial reduction in event count and runtime for cycle-heavy models.
- **Caveat**: undiscounted outcomes may differ slightly from cycle approach.

### Batch `modify_event()` calls
- **Problem indicator**: multiple `modify_event` calls in profiling `self.time`.
- **Why**: each call crosses R→C++ boundary with fixed overhead.
- **Solution**: `modify_event(c("death" = val1, "ae" = val2))` — single call.
- **Expected impact**: consistent but modest improvement in models with many modifications per event.

### Replace `case_when`/`if_else` with base R
- **Problem indicator**: dplyr in call stack; `case_when` in `self.time`.
- **Why**: dplyr functions have vectorized-operation overhead inappropriate for scalar per-event evaluation.
- **Solution**: use `ifelse()` or `if/else`.
- **Expected impact**: noticeable in models with complex state-dependent expressions evaluated frequently.

### Pre-allocate random numbers
- **Problem indicator**: distribution functions (`runif`, `rnorm`) in `self.time` inside reactions.
- **Solution**: pre-draw all values in inputs; use `qcond_*()` or `random_stream()`.
- **Expected impact**: correctness improvement plus modest speedup.

### Move constant computations out of reactions
- **Problem indicator**: same data manipulation appearing repeatedly in profiling.
- **Why**: anything in `add_reactevt` is evaluated once per event per patient per simulation.
- **Solution**: pre-compute in `common_all_inputs`.
- **Expected impact**: proportional to frequency of the computation and model size.

### Convert data.frame lookups to named vectors
- **Problem indicator**: `[.data.frame`, `==`, or dplyr verbs in `self.time`.
- **Why**: data.frame row subsetting is O(n) per call. Named vector is O(1) hash lookup.
- **Solution**: `setNames(df$value, df$key)` in `common_all_inputs`; `vec[[key]]` in reactions.
- **Expected impact**: significant for lookup-heavy models (multi-state with parameter tables).

### Named vector dispatch for state logic
- **Problem indicator**: 4+ `if/else` branches based on state flag.
- **Why**: sequential condition evaluation vs direct hash indexing.
- **Solution**: `c(state1=val1, state2=val2, ...)[[fl.state]]`
- **Expected impact**: modest; primary benefit is readability and extensibility.

### Use `vectorized_f=TRUE` in `adj_val()`
- **Problem indicator**: `adj_val` appearing in profiling with long time horizons.
- **Why**: without it, expression is evaluated in a per-step loop internally.
- **Solution**: pass `vectorized_f=TRUE` when expression handles vector `.time`.
- **Expected impact**: reduces adj_val evaluation time for models with long horizons.

---

## Category 3: Parallelization [PERFORMANCE HYPOTHESIS]

### `run_sim_parallel()` for PSA
- **When**: `n_sim >= 50` and each simulation takes > 2 seconds.
- **When NOT**: n_sim=1 (no benefit), n_sim < 20 with < 1s each (setup overhead exceeds gain), still debugging, high RAM constrained models.
- **Setup**:
  ```r
  library(future)
  plan(multisession, workers = parallel::detectCores() - 1)
  results <- run_sim_parallel(npats = 1000, n_sim = 500, psa_bool = TRUE, seed = 42, ...)
  plan(sequential)
  ```
- **Expected impact**: wall-clock reduction for large PSA. Not linear in core count due to RAM duplication.
- **Caveat**: machines with limited RAM may see less benefit or out-of-memory errors.

---

## Benchmarking protocol [RECOMMENDED DEFAULT]

When reporting performance improvements, follow this protocol:

```r
# Benchmark one change at a time
t0 <- proc.time()
results_orig <- run_sim(npats = 500, n_sim = 10, seed = 42, ...)
time_orig <- (proc.time() - t0)[3]

t1 <- proc.time()
results_opt <- run_sim(npats = 500, n_sim = 10, seed = 42, ...)
time_opt <- (proc.time() - t1)[3]

cat("Original:", round(time_orig, 2), "s\n")
cat("Optimized:", round(time_opt, 2), "s\n")
cat("Speedup:", round(time_orig / time_opt, 1), "x\n")
```

Requirements:
- Identical model size (npats, n_sim)
- Identical seed / common random numbers
- Identical output settings (ipd, input_out)
- Multiple repetitions (minimum 3) to establish variability
- Report median elapsed time
- Verify output consistency (ICER within Monte Carlo noise)
- Measure parallelization separately from algorithmic changes

---

## DRY patterns for multi-event models [RECOMMENDED DEFAULT]

When a model has many similar events (MI, stroke, HF, CKD all following the same reaction pattern), reduce repetition without sacrificing clarity.

### Named vector dispatch (primary tool)

Already documented above. Use `util_vec[[state]]`, `cost_vec[[state]]`, `rate_vec[[event_type]]` to collapse state-dependent logic into a single lookup.

### Helper functions for shared reaction logic

Define helpers in `common_all_inputs` and call them from reactions:

```r
common_all_inputs <- add_item(input = {
  # Helper for updating outcomes after any complication event
  update_after_complication <- function(n_events, event_type) {
    total_decrement <- n_events * disutil_vec[[event_type]]
    list(
      q = max(0, util.base - total_decrement),
      c = cost.base + n_events * cost_ongoing_vec[[event_type]]
    )
  }
})

# In reactions — each complication uses the same helper:
add_reactevt(name_evt = "mi", input = {
  n_mi <- n_mi + 1L
  outcome <- update_after_complication(n_mi, "mi")
  q_default <- outcome$q
  c_default <- outcome$c
  c_instant <- cost_acute_vec[["mi"]]
  # ... schedule next MI
})
```

**CRITICAL**: Helper functions MUST NOT contain random draws (`runif`, `rexp`, etc.) or calls to `random_stream()$draw_n()`. Random values must be drawn BEFORE calling the helper and passed as arguments if needed.

### When NOT to abstract

- If events differ in 2+ ways beyond parameter values, keep them explicit (readability > DRY)
- If the helper would need 5+ arguments to be general, the abstraction is too complex
- If only 2 events share the pattern, direct repetition is clearer

---

## Optimization priority [RECOMMENDED DEFAULT]

| Issue found | Expected impact | Effort | Priority |
|-------------|----------------|--------|----------|
| Yearly cycles (30+ events/patient) | High | Medium | Do first |
| run_sim → run_sim_parallel for PSA | Medium-High | Low | Do second |
| df subsetting → named vector | Medium-High | Low | Do third |
| if/else chains → named vector dispatch | Low-Medium | Very low | Easy win |
| Multiple modify_event → single call | Low | Very low | Easy win |
| case_when → ifelse | Low-Medium | Very low | Easy win |
| adj_val with vectorized_f=TRUE | Low-Medium | Very low | Easy win |
| ipd=1 → ipd=0 for PSA | Low + memory | Very low | Always for PSA |
| Move constants out of reactions | Medium | Medium | Model-dependent |
| accum_backwards=TRUE (constrained) | None (correctness) | Very low | Required |
