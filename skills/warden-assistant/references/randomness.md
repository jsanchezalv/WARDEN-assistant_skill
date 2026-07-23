# Randomness and reproducibility

## Strategies overview [VERIFIED CONTRACT]

WARDEN manages random state per patient-arm. Inline random draws in event reactions disrupt this management. Three strategies exist:

| Strategy | When to use | Mechanism |
|----------|-------------|-----------|
| Pre-drawn seeds + qcond_*() | Fixed number of TTEs per patient | Draw uniforms in inputs, use conditional quantile functions |
| random_stream() | Variable number of draws per patient | Pre-generate N uniforms, pop sequentially |
| Never inline r*() in reactions | Always | Correctness requirement, especially constrained models |

## Strategy 1: Pre-drawn seeds + conditional quantile [VERIFIED CONTRACT]

Pre-generate one uniform draw per patient per event type. Use qcond_*() or draw_tte(seed=...) for reproducible TTEs.

```r
common_all_inputs <- add_item(input = {
  seed_os_i  <- runif(npats)
  seed_pfs_i <- sample.int(1e6, npats, replace = FALSE)
})
common_pt_inputs <- add_item(input = {
  death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002, lower_bound = 60)
})
```

Use integer seeds with draw_tte():
```r
progression <- draw_tte(1, "weibull", coef1=shape, coef2=log(scale),
                        beta_tx=ifelse(arm=="int", HR, 1),
                        seed=seed_pfs_i[i])
```

## Strategy 2: random_stream() for variable-count draws [VERIFIED CONTRACT]

When the number of random values per patient is unknown at input time (recurring AEs, Poisson events, dynamic decisions).

```r
unique_pt_inputs <- add_item(rnd_ae = random_stream(200))
# In reactions:
next_ae_time <- curtime + qexp(rnd_ae$draw_n(), rate = lambda_ae)
```

### random_stream(stream_size=100, strict=FALSE) [VERIFIED CONTRACT]
Pre-generates stream_size uniform random numbers. Returns an environment object with:
- `$draw_n()` — draws and returns the next 1 value (removes from stream)
- `$draw_number(n)` — draws and returns the next n values
- `$random_n` — access the latest drawn value (useful for luck adjustment: `obj$random_n <- luck_adj(...)`)
- `$stream` — the current remaining stream (read-only inspection)
- `$stream_size` — the original size when created

### Exhaustion behavior [VERIFIED CONTRACT]
- `strict=FALSE` (default): when all draws are consumed, the stream auto-regenerates with a warning. Safe for development but hides under-sized streams.
- `strict=TRUE`: exhaustion throws an error immediately. Use in production models to catch under-sized streams.

Sizing guidance:
- Short models (< 10 events/patient): `random_stream(50)`
- Medium models (10-50 events): `random_stream(200)`
- Long chronic disease models: `random_stream(500)`
- Recommend `strict = TRUE` for final/submission runs.

### Per-event-type streams for independence [VERIFIED CONTRACT]

CRITICAL: A single shared random_stream() used across multiple event types BREAKS independence and common random numbers. When one event type consumes draws from the stream, it shifts the sequence for all other event types, making results depend on event ordering rather than just the patient's random seed.

**Wrong** — single shared stream for all event types:
```r
unique_pt_inputs <- add_item(rnd = random_stream(200))
# In add_tte:
mi     <- qexp(rnd$draw_n(), rate.mi)        # consumes draw 1
stroke <- qexp(rnd$draw_n(), rate.stroke)    # consumes draw 2
# In reactions: draws 3, 4, 5... — but which event gets which
# depends on execution order, breaking reproducibility
```

**Correct** — dedicated stream per event type that may be redrawn:
```r
unique_pt_inputs <- add_item(input = {
  rnd_mi     <- random_stream(50)   # MI recurrences only
  rnd_stroke <- random_stream(50)   # stroke recurrences only
  rnd_ae     <- random_stream(100)  # AEs only (more frequent)
})

# In add_tte:
mi     <- qexp(rnd_mi$draw_n(), rate.mi)
stroke <- qexp(rnd_stroke$draw_n(), rate.stroke)

# In reactions — each stream is independent:
add_reactevt(name_evt = "mi", input = {
  next_mi <- curtime + qexp(rnd_mi$draw_n(), rate.mi * (1 + 0.5 * n_mi))
  # ...
})
add_reactevt(name_evt = "stroke", input = {
  next_stroke <- curtime + qexp(rnd_stroke$draw_n(), rate.stroke)
  # ...
})
```

**When to use separate streams:**
- Multiple event types that recur independently (MI, stroke, AE)
- Events that may be redrawn mid-simulation after parameter changes
- Any model where common random numbers across arms matter

**When a single shared stream is OK:**
- Only ONE event type uses the stream (e.g., just recurring AEs)
- Events that always fire in a fixed, deterministic order

### Redrawing events after parameter change [VERIFIED CONTRACT]

Distinct from recurring events: when an intervening event (e.g., treatment discontinuation) changes hazard parameters, you may need to REDRAW multiple existing scheduled events. This is conceptually different from initial draws or recurrences — it's a mid-simulation parameter shift that requires fresh randomness for each affected event type.

**Why separate streams matter here:**
- Independence: t2dm redraw luck must not depend on how many MIs occurred (stream position drift)
- Common random numbers: stream position must not drift based on arm-specific history (e.g., one arm has more MI recurrences, shifting the stream differently)

**Wrong** — shared stream for both recurrences and redraws:
```r
rnd_shared <- random_stream(20)  # used for MI recurrence AND event redraws
# After treatment discontinuation:
new_ckd <- curtime + qexp(rnd_shared$draw_n(), rate.ckd.off_tx)  # draw N
new_hf  <- curtime + qexp(rnd_shared$draw_n(), rate.hf.off_tx)   # draw N+1
# Problem: position of draw N depends on how many MIs occurred earlier
```

**Correct** — separate streams per purpose:
```r
unique_pt_inputs <- add_item(input = {
  rnd_mi         <- random_stream(5)   # MI recurrences only
  rnd_stroke     <- random_stream(5)   # stroke recurrences only
  rnd_redraw_ckd <- random_stream(3)   # CKD redraw after parameter change
  rnd_redraw_hf  <- random_stream(3)   # HF redraw after parameter change
})

# After treatment discontinuation — each redraw is independent:
add_reactevt(name_evt = "discontinuation", input = {
  new_ckd <- curtime + qexp(rnd_redraw_ckd$draw_n(), rate.ckd.off_tx)
  new_hf  <- curtime + qexp(rnd_redraw_hf$draw_n(), rate.hf.off_tx)
  modify_event(c("ckd" = new_ckd, "hf" = new_hf))
})
```

**Stream sizing for redraws:** Redraw streams need fewer draws than recurrence streams — typically 1 draw per parameter-change event that can occur. Size = max number of times the event could trigger a redraw (e.g., 3 for a model with at most 3 treatment switches).

## Categorical outcomes from uniform draws [VERIFIED CONTRACT]

Many models require multinomial outcomes from a single random draw (response categories, severity grades, treatment selection from market shares). Use `draw_categorical()` (new in 2.0.6) or its alias `qcategorical()`.

### Pattern: Categorical outcome from pre-drawn uniform

```r
# In common_all_inputs — define category probabilities:
common_all_inputs <- add_item(input = {
  # Response categories: CR, PR, SD, PD
  probs_response <- c(0.15, 0.35, 0.30, 0.20)  # auto-normalized internally
  response_names <- c("CR", "PR", "SD", "PD")

  # Pre-draw uniform for each patient (for CRN across arms)
  seed_response_i <- runif(npats)
})

# In unique_pt_inputs or add_tte — determine category:
unique_pt_inputs <- add_item(input = {
  response_idx <- draw_categorical(seed_response_i[i], probs_response)
  fl.response  <- response_names[response_idx]
})
```

### How draw_categorical works internally

`draw_categorical(luck, probs)` normalizes `probs` to sum 1, computes the CDF, and returns `which.max(luck <= cdf)`. This partitions [0,1]:
- luck in [0.00, 0.15) → category 1 (CR)
- luck in [0.15, 0.50) → category 2 (PR)
- luck in [0.50, 0.80) → category 3 (SD)
- luck in [0.80, 1.00] → category 4 (PD)

Returns a 1-based integer index directly — no manual `+1L` needed.

### Pattern: Named vector dispatch after categorization

```r
# Utility and cost by response category:
util_by_response <- c("CR" = 0.90, "PR" = 0.78, "SD" = 0.65, "PD" = 0.45)
cost_by_response <- c("CR" = 2000, "PR" = 5000, "SD" = 8000, "PD" = 12000)

# In reactions:
q_default <- util_by_response[[fl.response]]
c_default <- cost_by_response[[fl.response]]
```

### Common random numbers for categorical draws

Use the SAME pre-drawn uniform (`seed_response_i[i]`) across arms. When probabilities differ by arm, the categorical assignment changes but the underlying luck is shared:

```r
# In add_tte or unique_pt_inputs:
probs_arm <- if (arm == "int") probs_response_int else probs_response_ref
response_idx <- draw_categorical(seed_response_i[i], probs_arm)
```

This ensures correlated patient-level variation across arms (a patient with "good luck" has good luck in both arms).

---

## Strategy 3: Never inline r*() in reactions [VERIFIED CONTRACT]

Calls to rexp(), rnorm(), runif(), rbeta(), etc. inside add_reactevt blocks:
- In unconstrained mode: can produce inconsistent results across PSA runs.
- In constrained mode: random state is NOT patient-specific. Results are non-reproducible. This is a SERIOUS reproducibility problem.

Always use Strategy 1 or 2 instead.

## Distribution helper functions [VERIFIED CONTRACT]

- rbeta_mse(n, mean, se) / qbeta_mse(p, mean, se) — Beta by mean and SE
- rgamma_mse(n, mean, se) / qgamma_mse(p, mean, se) — Gamma by mean and SE
- rpoisgamma(n, mean, se) — Poisson-Gamma compound
- rdirichlet(n, alpha) / cond_dirichlet(n, alpha, weights) — Dirichlet draws
- cond_mvn(n, mu, sigma, active) — Conditional multivariate normal

## Seed management [VERIFIED CONTRACT]

- Always set seed explicitly in run_sim(seed=...).
- run_sim() and run_sim_parallel() produce identical results for the same seed.
- Each simulation draws its own random state from the master seed.
- Common random numbers: WARDEN uses the same patient-level draws across arms by default (when events are declared for multiple arms in the same add_tte call with the same seed vectors).

### Seed size constraint [VERIFIED CONTRACT]

WARDEN internally computes patient-simulation seeds as `seed * (simulation * 1007 + i * 349)`. This product must fit in a 32-bit signed integer (max 2,147,483,647). Overflow produces silent corruption of the random stream.

**Safe seed limits:**
- For npats ≤ 1000, n_sim ≤ 100: use seed ≤ 4000
- For npats ≤ 500, n_sim ≤ 50: use seed ≤ 15000
- General formula: `seed ≤ floor(2^31 / (n_sim * 1007 + npats * 349))`
- **Safe default: seed = 123**

If seed is NULL in run_sim(), it defaults to 1 (safe).

## PSA random number conventions [VERIFIED CONTRACT]

- n_sim > 1 with psa_bool=TRUE: each simulation draws fresh parameter values from input_block() or manual ifelse(psa_bool, ...) patterns.
- Patient-level randomness (seeds for TTE draws) is regenerated each simulation.
- Simulation-level randomness (PSA draws) changes between simulations.
- The combination produces proper joint parameter + patient uncertainty.
