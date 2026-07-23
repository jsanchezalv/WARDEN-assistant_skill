# Validation catalog

## How to use

**Static pass**: read the model code. Apply all rules below. Note each finding with: rule ID, line reference, what is wrong, recommended fix.

**Runtime pass**: execute the model and check output:
```bash
Rscript model.R 2>&1
```
Check for: R warnings (not just errors), NaN in results, unexpected Inf, ICER outside clinical plausibility.

**Report format**: group findings by severity. For each finding, state whether it is static (code inspection only), reproduced (confirmed by execution), or inferred (plausible but not confirmed).

---

## Severity levels

| Level | Meaning | Action |
|-------|---------|--------|
| BLOCKING | Confirmed runtime failure or silently wrong results | Must fix before model is usable |
| HIGH | Confirmed material result bias | Fix before any analysis |
| MEDIUM | Plausible risk, not confirmed | Fix before submission |
| LOW | Methodological concern or style | Document or fix as time allows |
| INFO | Performance opportunity | Optional improvement |

---

## Category A — API misuse

### A1: Protected variable names used as inputs
- **Severity**: BLOCKING
- **Condition**: `add_item`, `add_tte`, or `add_reactevt` defines a variable named: `arm`, `curtime`, `prevtime`, `evt`, `i`, `simulation`, `sens`, `npats`, `ipd`, `cur_evtlist`, `list_env`, `uc_lists`, `arm_list`, `sens_name_used`, `categories_for_export`
- **Static detection**: grep for these names on the left side of `<-` or as named arguments in `add_item()`
- **Runtime test**: model may produce silently wrong results or crash
- **False positives**: none — these names are always reserved
- **Correction**: rename any clashing variables
- **Verified**: WARDEN 2.0.6

### A2: `modify_event` on non-existent event without create_if_missing
- **Severity**: BLOCKING (only when `create_if_missing=FALSE`)
- **Condition**: `modify_event(c("X" = ...), create_if_missing=FALSE)` where "X" was never declared in `add_tte(evts=...)` or created via `new_event()`
- **Static detection**: find modify_event calls with create_if_missing=FALSE; verify event was previously scheduled
- **Runtime test**: runtime error terminates simulation
- **False positives**: with default `create_if_missing=TRUE`, this is NOT an error — the event is created automatically
- **Correction**: use default `create_if_missing=TRUE`, or ensure event exists before modifying
- **Verified**: WARDEN 2.0.6

### A3: Terminal event missing `curtime <- Inf`
- **Severity**: BLOCKING
- **Condition**: the terminal event (usually "death") does not set `curtime <- Inf`
- **Static detection**: check terminal event reaction for `curtime <- Inf`
- **Runtime test**: simulation runs indefinitely
- **False positives**: none
- **Correction**: add `curtime <- Inf` as the last statement in terminal event
- **Verified**: WARDEN 2.0.6

### A4: Vector-length outcome variables
- **Severity**: BLOCKING (MEDIUM if WARDEN >= 2.0.6 — engine validates at startup)
- **Condition**: variables in `util_ongoing_list`, `cost_ongoing_list`, etc. have length > 1 at accumulation time
- **Static detection**: check if q_default or c_default could be assigned a named vector (e.g., `q_default <- util_vec` instead of `q_default <- util_vec[[state]]`)
- **Runtime test**: WARDEN 2.0.6 validates scalar outcomes at simulation start and errors. Older versions silently expand data, creating wrong results.
- **False positives**: none
- **Correction**: extract single value: `q_default <- util_vec[[state]]` or `unname(util_vec[state])`
- **Verified**: WARDEN 2.0.6

### A5: Conflicting `add_tte` for same event and arm
- **Severity**: HIGH
- **Condition**: two `add_tte()` calls both define the same event name for the same arm
- **Static detection**: find duplicate event names across add_tte calls for overlapping arm sets
- **Runtime test**: silent overwrite — second call wins
- **False positives**: intentional arm-specific overrides (but should use separate event names)
- **Correction**: consolidate into one call or use distinct event names
- **Verified**: WARDEN 2.0.6

### A6: `draw_tte` coef2 not on log scale
- **Severity**: HIGH
- **Condition**: `draw_tte(dist="weibull", coef2=scale_val)` where coef2 is the scale directly (not log(scale)). For lnorm: coef2 should be sdlog (on log scale).
- **Static detection**: check if coef2 is wrapped in log() for Weibull/llogis
- **Runtime test**: TTEs systematically wrong (too long or too short)
- **False positives**: if user already provides log-scale values
- **Correction**: `coef2=log(scale)` for Weibull; `coef1=meanlog, coef2=sdlog` for lnorm
- **Verified**: WARDEN 2.0.6

### A7: `n_sim > 1` with `psa_bool = FALSE`
- **Severity**: MEDIUM
- **Condition**: multiple simulations without PSA active
- **Static detection**: check run_sim() arguments
- **Runtime test**: results vary across simulations only due to patient sampling — not PSA
- **False positives**: intentional replication for confidence intervals on deterministic results
- **Correction**: set `psa_bool=TRUE` for PSA, or `n_sim=1` for deterministic
- **Verified**: WARDEN 2.0.6

### A8: `add_tte()` missing required `arm` argument
- **Severity**: BLOCKING
- **Condition**: `add_tte()` called without `arm` argument
- **Static detection**: check all `add_tte()` calls for presence of `arm =`
- **Runtime test**: runtime error — `arm` has no default
- **False positives**: none
- **Correction**: add `arm = c("arm1", "arm2")` matching `arm_list` in `run_sim()`
- **Verified**: WARDEN 2.0.6

### A9: `add_tte()` evts not a plain character vector
- **Severity**: BLOCKING
- **Condition**: `evts` passed as a named vector (e.g., `c("death" = tte_val)`) or non-character type instead of a plain character vector of event names
- **Static detection**: check that `evts` argument contains only quoted strings: `c("start", "progression", "death")`
- **Runtime test**: validation error or incorrect event setup
- **False positives**: none
- **Correction**: pass event names as plain character vector; assign times in the `input` block
- **Verified**: WARDEN 2.0.6

### A10: `input_block()` missing required `sens` argument
- **Severity**: BLOCKING
- **Condition**: `input_block()` called without `sens` argument (no default value)
- **Static detection**: check all `input_block()` calls for presence of `sens =`
- **Runtime test**: runtime error — argument "sens" is missing with no default
- **False positives**: none
- **Correction**: pass `sens = NULL` for PSA-only models, or `sens = l_inputs` for DSA/scenarios
- **Verified**: WARDEN 2.0.6

### A11: Seed overflow risk
- **Severity**: HIGH
- **Condition**: `run_sim(seed = X)` where X is large enough that `seed * (n_sim * 1007 + npats * 349)` exceeds 2^31 - 1
- **Static detection**: compute `seed * (n_sim * 1007 + npats * 349)` and check against 2,147,483,647
- **Runtime test**: silent random stream corruption (non-reproducible results, possible NaN)
- **False positives**: none
- **Correction**: use seed ≤ floor(2^31 / (n_sim * 1007 + npats * 349)); safe default = 123
- **Verified**: WARDEN 2.0.6

### A12: `add_reactevt()` positional argument trap
- **Severity**: INFO (WARDEN >= 2.0.6 catches this at runtime with a clear error)
- **Condition**: `add_reactevt("event_name", input = {...})` called WITHOUT piping (i.e., as the first call in a chain). Positional matching maps the string to `.data` (first arg), not `name_evt`.
- **Static detection**: find `add_reactevt("` that is NOT preceded by `|>` on the same or previous line
- **Runtime test**: WARDEN 2.0.6 errors immediately if `.data` is a character string, with guidance to use `name_evt =`
- **False positives**: piped calls (`prev |> add_reactevt("name", ...)`) are safe because pipe fills `.data`
- **Correction**: always use `add_reactevt(name_evt = "event_name", input = {...})`
- **Verified**: WARDEN 2.0.6

### A13: `accum_queue` used with `seize()` instead of `seize_all()`
- **Severity**: INFO (WARDEN >= 2.0.6 errors at runtime when `accum_queue` is passed to `seize()`)
- **Condition**: `seize(resource, accum_queue = FALSE)` — `accum_queue` is NOT a parameter of `seize()`, only of `seize_all()`
- **Static detection**: find `seize(` calls (not `seize_all(`) that include `accum_queue`
- **Runtime test**: WARDEN 2.0.6 errors immediately with guidance. Older versions silently ignore the parameter; phantom queue entries accumulate on retry.
- **False positives**: none
- **Correction**: use `seize_all(list(resource), accum_queue = FALSE)` for single-resource retry
- **Verified**: WARDEN 2.0.6

### A14: Cycle-list variable missing companion variables
- **Severity**: BLOCKING
- **Condition**: variable in `cost_cycle_list` or `util_cycle_list` without corresponding `{name}_cycle_l` (cycle length) and `{name}_cycle_starttime` (cycle start)
- **Static detection**: for each cycle variable, check that companions exist in accessible scope
- **Runtime test**: runtime error or wrong discounting
- **False positives**: none
- **Correction**: declare `my_cost_cycle_l <- 1` and `my_cost_cycle_starttime <- 0`
- **Verified**: WARDEN 2.0.6

---

## Category B — DES logic errors

### B1: Event timing depends on uncomputed events
- **Severity**: BLOCKING
- **Condition**: in `add_tte` input block, event B's time references event A, but A is computed after B in the expression
- **Static detection**: check computation order within input block
- **Runtime test**: A is Inf when B references it
- **False positives**: none
- **Correction**: compute A before B (order within the block matters)
- **Verified**: WARDEN 2.0.6

### B2: Terminal event may never fire
- **Severity**: BLOCKING
- **Condition**: no code path guarantees `curtime <- Inf`. E.g., conditional `if(condition){ curtime <- Inf }` where condition might never be TRUE
- **Static detection**: check all paths through terminal event; verify unconditional termination
- **Runtime test**: simulation hangs or runs to max_time
- **False positives**: models with explicit horizon events as backup
- **Correction**: make terminal event unconditionally terminal; add fallback horizon
- **Verified**: WARDEN 2.0.6

### B3: Circular event chains
- **Severity**: BLOCKING
- **Condition**: event A schedules B, event B schedules A, without termination guard
- **Static detection**: trace event scheduling graph; look for cycles without guards
- **Runtime test**: infinite loop
- **False positives**: intentional recurring events with proper guards (check curtime < death)
- **Correction**: add guard condition before scheduling
- **Verified**: WARDEN 2.0.6

### B4: Competing events not properly resolved
- **Severity**: HIGH
- **Condition**: two events both set `curtime <- Inf` (e.g., two "death" mechanisms) without either: (a) using min() in add_tte, or (b) deliberately declaring separate terminal events where only the first-to-fire matters
- **Static detection**: check for multiple terminal events or duplicate death causes
- **Runtime test**: whichever fires first wins; the second never fires (no phantom events — WARDEN discards events after termination)
- **False positives**: deliberate competing-causes pattern where multiple events each set `curtime <- Inf` with distinct cost/utility handling (see `events_and_time.md` "Multiple terminal events")
- **Correction**: **Pattern A** (preferred for simplicity): `death <- min(cause_A, cause_B)` in add_tte with a cause flag. **Pattern B** (when causes need different terminal reactions): declare separate events, each sets `curtime <- Inf`.
- **Verified**: WARDEN 2.0.6

### B5: Relying on `get_event()` to error for missing events
- **Severity**: MEDIUM
- **Condition**: code assumes `get_event("X")` will error when X is absent (it returns Inf instead)
- **Static detection**: check if get_event() result is used without checking has_event() first, AND the code logic depends on an error being thrown
- **Runtime test**: no error produced; Inf propagates silently
- **False positives**: code that correctly handles Inf return value
- **Correction**: use `has_event("X")` for existence check; treat Inf as "not scheduled"
- **Verified**: WARDEN 2.0.6

### B6: Random draws in event reactions
- **Severity**: HIGH (constrained), MEDIUM (unconstrained)
- **Condition**: calls to rexp(), rnorm(), runif(), rbeta(), etc. inside add_reactevt blocks without random_stream()
- **Static detection**: grep for r-distribution calls inside add_reactevt blocks
- **Runtime test**: non-reproducible results in constrained mode
- **False positives**: none in constrained mode; minor in unconstrained deterministic runs
- **Correction**: pre-draw in inputs using seeds + qcond_*(), or use random_stream()
- **Verified**: WARDEN 2.0.6

### B7: Cross-patient event modification
- **Severity**: BLOCKING
- **Condition**: inside a reaction, calling `modify_event()` with an explicit `ptr` or `patient_id` argument targeting a DIFFERENT patient's event queue
- **Static detection**: check if modify_event calls pass non-default `ptr` or `patient_id`
- **Runtime test**: undefined behavior or silent corruption of another patient's event schedule
- **False positives**: none — cross-patient modification is never valid in standard models
- **Correction**: remove the explicit ptr/patient_id argument; only modify the current patient's events

**NOTE on self-rescheduling**: calling `modify_event(c("X" = future_time))` inside event X's own reaction IS VALID. When an event fires, it has already been popped from the queue. `modify_event` re-inserts it at the new time. This is the preferred pattern for recurring events (see `events_and_time.md` and `recipes/chronic_recurrent.md`).

- **Verified**: WARDEN 2.0.6

---

## Category C — Health economics errors

### C1: Double-counted costs
- **Severity**: HIGH
- **Condition**: same cost in both c_default (ongoing) AND cost_instant_list; or in unique_pt_inputs AND modified at an event
- **Static detection**: trace each cost category through all accumulation paths
- **Correction**: choose one accumulation mechanism per cost category
- **Verified**: WARDEN 2.0.6

### C2: Wrong discount rates for target HTA body
- **Severity**: HIGH
- **Condition**: drc/drq not matching target body requirements (see hta_conventions.md)
- **Static detection**: check drc/drq values against stated HTA body
- **Correction**: set correct rates per body

### C3: Costs accumulated after terminal event
- **Severity**: HIGH
- **Condition**: c_default and q_default not set to 0 BEFORE curtime <- Inf
- **Static detection**: check order of assignments in terminal event
- **Correction**: `q_default <- 0; c_default <- 0; curtime <- Inf`
- **Verified**: WARDEN 2.0.6

### C4: Insufficient time horizon
- **Severity**: MEDIUM
- **Condition**: model capped at artificial horizon without lifetime option for chronic conditions
- **Static detection**: check if death event includes natural mortality
- **Correction**: include competing natural mortality for lifetime horizon

### C5: Drug costs not stopping at discontinuation
- **Severity**: HIGH
- **Condition**: drug cost continues in c_default after fl.on_tx <- 0L
- **Static detection**: trace c_default updates when treatment flag changes
- **Correction**: update c_default to remove drug component at discontinuation

### C6: Non-zero utility for dead patients
- **Severity**: LOW
- **Condition**: q_default not zeroed at death
- **Static detection**: check terminal event sets q_default <- 0
- **Correction**: set q_default <- 0 before curtime <- Inf

### C7: Missing competing natural mortality
- **Severity**: MEDIUM
- **Condition**: no general population mortality competing with disease-specific death
- **Static detection**: check for nat_death or life-table-based mortality
- **False positives**: when disease OS already incorporates all-cause mortality
- **Correction**: death <- min(disease_os, nat_death)

### C8: Perspective mismatch
- **Severity**: MEDIUM
- **Condition**: costs from wrong perspective included (e.g., indirect costs in NHS perspective)
- **Static detection**: review cost categories against stated perspective
- **Correction**: include only costs appropriate to the stated perspective

---

## Category D — PSA/DSA issues

### D1: PSA active but distributions not wired
- **Severity**: HIGH
- **Condition**: psa_bool=TRUE but common_all_inputs uses fixed values regardless
- **Static detection**: check if input_block() or ifelse(psa_bool, ...) patterns exist
- **Runtime test**: all PSA simulations return identical results
- **Correction**: use input_block() or wire distributions

### D2: Beta distribution wrong parameterization
- **Severity**: HIGH
- **Condition**: rbeta_mse() called with alpha/beta instead of mean/SE; or rbeta() with incorrectly computed shape parameters
- **Static detection**: verify rbeta_mse(n, mean, se) call pattern
- **Correction**: use rbeta_mse(1, mean, se) with mean and standard error

### D3: Log-normal on wrong scale
- **Severity**: HIGH
- **Condition**: rlnorm() or draw_tte(dist="lnorm") with natural-scale parameters instead of log-scale
- **Static detection**: check if parameters are wrapped in log()
- **Correction**: coef1=meanlog, coef2=sdlog (both on log scale)

### D4: HR drawn from normal on natural scale
- **Severity**: HIGH
- **Condition**: `rnorm(1, HR, se)` instead of `exp(rnorm(1, log(HR), se_log))`
- **Static detection**: check HR PSA draws
- **Correction**: `hr_psa <- exp(rnorm(1, log(HR_base), se_log_hr))`

### D5: Correlated parameters treated as independent
- **Severity**: MEDIUM
- **Condition**: parameters from same regression drawn independently in PSA
- **Static detection**: check if correlated parameters (e.g., Weibull shape+scale) use mvrnorm
- **Correction**: use MASS::mvrnorm() or cond_mvn() with covariance matrix

### D6: No seed in run_sim()
- **Severity**: MEDIUM
- **Condition**: seed argument not set
- **Static detection**: check run_sim() call
- **Correction**: run_sim(..., seed=42)

### D7: Implausible DSA ranges
- **Severity**: LOW
- **Condition**: DSA values violate parameter constraints (utility > 1, HR < 0, cost < 0)
- **Static detection**: check DSA columns against parameter constraints
- **Correction**: bound DSA ranges to valid parameter space

---

## Category E — Code quality

### E1: Multiple separate modify_event calls
- **Severity**: INFO
- **Condition**: two or more modify_event() calls in the same reaction block
- **Static detection**: count modify_event calls per reaction
- **Correction**: batch into single call with named vector

### E2: dplyr functions inside reactions
- **Severity**: INFO
- **Condition**: case_when(), dplyr::if_else(), filter(), mutate() inside add_reactevt
- **Static detection**: grep for dplyr:: or case_when inside reactions
- **Correction**: use base R ifelse() or if/else

### E3: Named vectors assigned to q_default/c_default
- **Severity**: MEDIUM (can cause A4)
- **Condition**: `q_default <- c(pfs=0.8)` instead of `q_default <- 0.8`
- **Static detection**: check if assignments to q_default/c_default produce named vectors
- **Correction**: use `q_default <- util_vec[[state]]` (unnames automatically with [[)

### E4: Magic numbers without named constants
- **Severity**: LOW
- **Condition**: bare numbers in reactions without explanation
- **Static detection**: look for numeric literals in add_reactevt that aren't 0, 1, or Inf
- **Correction**: define named constants in common_all_inputs

### E5: Dynamic events that could be pre-declared
- **Severity**: INFO
- **Condition**: new_event() for events that fire for every patient
- **Static detection**: check if new_event() is called unconditionally
- **Correction**: pre-declare in add_tte with Inf default; update via modify_event

### E6: Dynamic variable names in reactions
- **Severity**: LOW
- **Condition**: assign() or get() with dynamic names inside reactions
- **Static detection**: grep for assign( or get( inside add_reactevt
- **Correction**: use static explicit assignments

### E7: Data.frame operations inside reactions
- **Severity**: INFO
- **Condition**: tibble(), data.frame(), dplyr verbs, subset(), merge() inside add_reactevt
- **Static detection**: grep for these function names inside reactions
- **Correction**: pre-compute lookups as named vectors in common_all_inputs

### E8: Row subsetting for single-value lookup
- **Severity**: INFO
- **Condition**: `df[df$col == val, "result"]` pattern inside reactions
- **Static detection**: grep for `[` with == inside add_reactevt
- **Correction**: convert to named vector in common_all_inputs; use vec[[key]] in reactions

---

## Category F — Constrained model specific

### F1: Inline random draws in constrained mode
- **Severity**: HIGH
- **Condition**: r-distribution functions inside reactions when constrained=TRUE
- **Static detection**: same as B6 but specifically when constrained=TRUE
- **Correction**: pre-draw or use random_stream()
- **Verified**: WARDEN 2.0.6

### F2: Resource not in common_all_inputs
- **Severity**: BLOCKING
- **Condition**: resource_discrete() in unique_pt_inputs (each patient gets own resource)
- **Static detection**: check where resource_discrete() is called
- **Correction**: move to common_all_inputs
- **Verified**: WARDEN 2.0.6

### F3: release() without corresponding seize()
- **Severity**: BLOCKING
- **Condition**: patient reaches death without having acquired resource, and release() is called
- **Static detection**: trace all paths to terminal event; check if release is unconditional
- **Correction**: use release_all_if_using() or release_all() in terminal events
- **Verified**: WARDEN 2.0.6

### F4: Dead patients left in queues (multi-resource)
- **Severity**: HIGH
- **Condition**: terminal event uses release_all_if_using() for multi-resource model where patient may be queued on some but not using all
- **Static detection**: check terminal event cleanup function in multi-resource models
- **Runtime test**: dead patients get resume events; queue grows unexpectedly
- **Correction**: use release_all(list(r1, r2, ...), resume_event=c("e1", "e2")) which purges queue entries
- **Verified**: WARDEN 2.0.6

### F5: Forward adj_val in constrained models
- **Severity**: HIGH
- **Condition**: adj_val using next_event()$time when constrained=TRUE
- **Static detection**: check adj_val calls in constrained models
- **Correction**: use accum_backwards=TRUE and adj_val(prevtime, curtime, ...)
- **Verified**: WARDEN 2.0.6

### F6: seize_all retry without accum_queue=FALSE
- **Severity**: HIGH
- **Condition**: retry pattern calls seize_all() without accum_queue=FALSE
- **Static detection**: find seize_all calls in resume-event reactions
- **Runtime test**: queue_size() grows unexpectedly; phantom resume events
- **Correction**: use seize_all(resources, accum_queue=FALSE) on retries
- **Verified**: WARDEN 2.0.6

---

## Category G — HTA submission risks

### G1: No natural mortality
- **Severity**: MEDIUM
- **Condition**: no general population mortality competing with disease OS
- **False positives**: when disease OS incorporates all-cause mortality from trial data
- **HTA bodies**: NICE, CADTH, IQWiG expect this

### G2: Short time horizon for chronic condition
- **Severity**: MEDIUM
- **Condition**: horizon < lifetime for chronic conditions in patients < 60
- **False positives**: adjuvant settings where cure is possible

### G3: No structural sensitivity analysis
- **Severity**: LOW
- **Condition**: key structural assumptions not tested in scenarios
- **HTA bodies**: NICE expects sensitivity to extrapolation assumptions

### G4: Single distribution without justification
- **Severity**: LOW
- **Condition**: one survival distribution without AIC/BIC comparison
- **HTA bodies**: NICE TSD 14 guidance

### G5: Non-EQ-5D utilities for NICE
- **Severity**: MEDIUM (for NICE submissions only)
- **Condition**: utilities from non-EQ-5D instrument or non-UK value set

### G6: Extrapolation beyond data without sensitivity
- **Severity**: MEDIUM
- **Condition**: model horizon >> trial follow-up without testing extrapolation assumptions
