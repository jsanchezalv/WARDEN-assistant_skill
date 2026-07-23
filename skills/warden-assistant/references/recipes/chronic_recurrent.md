# Chronic and recurrent disease recipes

## Gotchas (check before running)
- `add_reactevt()`: ALWAYS use `name_evt =` (named). Positional matching maps the string to `.data`, not `name_evt`
- `input_block()`: pass `sens = NULL` explicitly if no DSA/scenarios
- `add_tte()`: `arm` is required, `evts` is a character vector (not named)
- `random_stream()`: allocate in `unique_pt_inputs`, not in reactions
- `modify_event()`: event name must exist in `init_event_list` evts or use `create_if_missing=TRUE` (default)
- seed must be small enough: ≤ floor(2^31 / (n_sim * 1007 + npats * 349)); safe default = 123

## Pattern: Chronic disease with acute events [EXAMPLE RECIPE]

For conditions where patients are stable most of the time but experience acute events (CV events, exacerbations, hospitalizations).

```
[Stable] ←→ [Acute Event] → return to stable or [Dead]
    ↓
  [Dead]
```

Key WARDEN choices:
- Background stable state with ongoing costs/utilities set at start
- Acute events drawn dynamically using random_stream() (unknown number per patient)
- One-off costs/disutilities via cost_instant_list / util_instant_list
- After AE: patient returns to stable (update back to stable values)

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  rate_ae <- 0.5       # AE rate per year
  cost.ae.acute <- 8000
  cost.stable <- 2000  # annual disease management
  util.stable <- 0.85
  disutil.ae <- -0.05  # one-off disutility per AE
  HR_ae <- 0.65        # treatment effect on AE rate
  seed_mort_i <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_mort_i[i], shape = 0.08, rate = 0.0002, lower_bound = 60)
})

unique_pt_inputs <- add_item(input = {
  rnd_stream <- random_stream(200)
  q_default  <- util.stable
  c_default  <- cost.stable
  c_instant  <- 0
  q_instant  <- 0
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("start", "ae", "death"),
  input = {
    start <- 0
    ae    <- qexp(rnd_stream$draw_n(), rate_ae * ifelse(arm == "int", HR_ae, 1))
    death <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "start", input = {}) |>
  add_reactevt(name_evt = "ae", input = {
    c_instant <- cost.ae.acute
    q_instant <- disutil.ae
    # Schedule next AE (recurring)
    next_ae <- curtime + qexp(rnd_stream$draw_n(), rate_ae * ifelse(arm == "int", HR_ae, 1))
    if (next_ae < get_event("death")) {
      modify_event(c("ae" = next_ae))
    }
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    curtime   <- Inf
  })

results <- run_sim(
  npats             = 1000,
  n_sim             = 1,
  psa_bool          = FALSE,
  arm_list          = c("int", "ref"),
  common_all_inputs = common_all_inputs,
  common_pt_inputs  = common_pt_inputs,
  unique_pt_inputs  = unique_pt_inputs,
  init_event_list   = init_event_list,
  evt_react_list    = evt_react_list,
  util_ongoing_list = "q_default",
  cost_ongoing_list = "c_default",
  util_instant_list = "q_instant",
  cost_instant_list = "c_instant",
  seed              = 42
)

summary_results_det(results[[1]][[1]])
```

## Pattern: Chronic progressive with complications [EXAMPLE RECIPE]

When patients accumulate multiple complications over time (diabetes, heart failure, obesity). Each event permanently worsens outcomes, and events can recur.

```
[Baseline] → MI → [Post-MI] → Stroke → [Post-MI+Stroke] → ... → [Dead]
```

Key WARDEN choices:
- Multiple complication events as competing risks at baseline
- Each event modifies utility/cost AND may draw the next occurrence
- qtimecov() for age/covariate-dependent baseline mortality
- Utility decrements accumulate additively: q_default <- max(0, base - sum(decrements))
- random_stream() for variable number of recurring events per patient

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  rate.mi     <- 0.02
  rate.stroke <- 0.015
  disutil.mi  <- 0.05    # permanent decrement per MI
  disutil.stroke <- 0.10
  cost.mi.acute     <- 15000
  cost.stroke.acute <- 20000
  cost.dm.base      <- 2000  # annual disease management
  cost.dm.post_mi   <- 500   # additional annual per MI
  cost.dm.post_stroke <- 1000
  HR.mi     <- 0.70
  HR.stroke <- 0.75
  bs_age    <- 55
  seed_mort_i <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  mort_rate_fn <- function(.time) { 0.001 * exp(0.08 * (.time + bs_age - 50)) }
  nat_death <- qtimecov(luck = seed_mort_i[i], a_fun = mort_rate_fn, dist = "exp", dt = 1)$tte
})

unique_pt_inputs <- add_item(input = {
  rnd_stream <- random_stream(50)
  n_mi       <- 0L
  n_stroke   <- 0L
  q_default  <- 0.85
  c_default  <- cost.dm.base
  c_instant  <- 0
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("start", "mi", "stroke", "death"),
  input = {
    start  <- 0
    mi     <- qexp(rnd_stream$draw_n(), rate.mi * ifelse(arm == "int", HR.mi, 1))
    stroke <- qexp(rnd_stream$draw_n(), rate.stroke * ifelse(arm == "int", HR.stroke, 1))
    death  <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "start", input = {}) |>
  add_reactevt(name_evt = "mi", input = {
    n_mi      <- n_mi + 1L
    q_default <- max(0, 0.85 - n_mi * disutil.mi - n_stroke * disutil.stroke)
    c_default <- cost.dm.base + n_mi * cost.dm.post_mi + n_stroke * cost.dm.post_stroke
    c_instant <- cost.mi.acute
    # Schedule next MI (recurring, rate increases with history)
    next_mi <- curtime + qexp(rnd_stream$draw_n(), rate.mi * (1 + 0.5 * n_mi))
    if (next_mi < get_event("death")) modify_event(c("mi" = next_mi))
  }) |>
  add_reactevt(name_evt = "stroke", input = {
    n_stroke  <- n_stroke + 1L
    q_default <- max(0, 0.85 - n_mi * disutil.mi - n_stroke * disutil.stroke)
    c_default <- cost.dm.base + n_mi * cost.dm.post_mi + n_stroke * cost.dm.post_stroke
    c_instant <- cost.stroke.acute
    next_stroke <- curtime + qexp(rnd_stream$draw_n(), rate.stroke * (1 + 0.3 * n_stroke))
    if (next_stroke < get_event("death")) modify_event(c("stroke" = next_stroke))
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    curtime   <- Inf
  })

results <- run_sim(
  npats             = 1000,
  n_sim             = 1,
  psa_bool          = FALSE,
  arm_list          = c("int", "ref"),
  common_all_inputs = common_all_inputs,
  common_pt_inputs  = common_pt_inputs,
  unique_pt_inputs  = unique_pt_inputs,
  init_event_list   = init_event_list,
  evt_react_list    = evt_react_list,
  util_ongoing_list = "q_default",
  cost_ongoing_list = "c_default",
  cost_instant_list = "c_instant",
  seed              = 42
)

summary_results_det(results[[1]][[1]])
```

## Pattern: Death acceleration after acute event [EXAMPLE RECIPE]

When an acute event (MI, stroke, exacerbation) increases mortality risk for the remainder of the patient's life. This is the most common pattern for chronic disease models where complication events worsen prognosis.

**PREFERRED APPROACH — `scale_remaining_time()` (new in 2.0.6):**
```r
# In event reaction (e.g., post-MI):
add_reactevt(name_evt = "mi", input = {
  # Accelerate death by applying HR to remaining survival time
  new_death <- scale_remaining_time("death", hr.death.post_mi)
  modify_event(c("death" = new_death))

  # Other MI effects...
  n_mi      <- n_mi + 1L
  q_default <- max(0, util.base - n_mi * disutil.mi)
  c_instant <- cost.mi.acute
})
```

**Why this works**: `scale_remaining_time("death", hr)` computes `curtime + (event_time - curtime) / hr`. If a patient had 10 years remaining and `hr.death.post_mi = 2.0`, they now have 5 years remaining. The pattern is:
- Simple and fast (no resampling, no luck manipulation)
- Stackable: multiple events each compress remaining time further
- Deterministic given the current death time (reproducible)
- Cannot produce immediate death (new_death is always > curtime when HR > 0)

**When to use the more complex qtimecov approach instead**:
- The hazard function itself changes shape (not just level) — e.g., switching from Weibull to Gompertz
- The mortality acceleration is age-dependent in a non-proportional way
- You need the exact conditional survival function, not an approximation

**WARNING**: Do NOT use qtimecov luck-chaining with the residual luck from a FULL initial run (where death fired naturally). That residual luck is ~0 and will cause immediate death after recalculation. See `events_and_time.md` for details.

**Full example with stacking HRs:**
```r
evt_react_list <-
  add_reactevt(name_evt = "start", input = {}) |>
  add_reactevt(name_evt = "mi", input = {
    n_mi      <- n_mi + 1L
    q_default <- max(0, util.base - n_mi * disutil.mi - n_stroke * disutil.stroke)
    c_default <- cost.dm.base + n_mi * cost.dm.post_mi + n_stroke * cost.dm.post_stroke
    c_instant <- cost.mi.acute
    # Accelerate death — each MI compresses remaining time
    new_death <- scale_remaining_time("death", hr.death.post_mi)
    modify_event(c("death" = new_death))
    # Schedule next MI (recurring)
    next_mi <- curtime + qexp(rnd_stream$draw_n(), rate.mi * (1 + 0.5 * n_mi))
    if (next_mi < new_death) modify_event(c("mi" = next_mi))
  }) |>
  add_reactevt(name_evt = "stroke", input = {
    n_stroke  <- n_stroke + 1L
    q_default <- max(0, util.base - n_mi * disutil.mi - n_stroke * disutil.stroke)
    c_default <- cost.dm.base + n_mi * cost.dm.post_mi + n_stroke * cost.dm.post_stroke
    c_instant <- cost.stroke.acute
    # Accelerate death — stroke also compresses remaining time
    new_death <- scale_remaining_time("death", hr.death.post_stroke)
    modify_event(c("death" = new_death))
    next_stroke <- curtime + qexp(rnd_stream$draw_n(), rate.stroke * (1 + 0.3 * n_stroke))
    if (next_stroke < new_death) modify_event(c("stroke" = next_stroke))
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    curtime   <- Inf
  })
```

## Pattern: Treatment waning [EXAMPLE RECIPE]

When treatment effect diminishes over time. NICE commonly requires this as a scenario analysis. The effect starts at full HR and returns toward 1.0 over a waning period.

```
Full effect ──────╲
                    ╲  Linear waning
                     ╲──────── No effect (HR=1)
|← waning_start →|← waning_duration →|
```

Key WARDEN choices:
- Treatment effect recalculated at each recurring event using elapsed time since treatment start
- Linear waning: effect reduces linearly to zero over waning_duration
- Exponential waning: effect decays with half-life
- After discontinuation: HR = 1 immediately (waning is moot once treatment stops)
- Works with both `draw_tte(beta_tx=...)` at initial draw and rate-based scheduling at recurrence

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  rate_exacerbation  <- 1.5     # per year, reference arm
  HR_base            <- 0.60    # full treatment effect
  waning_start       <- 2.0     # years before waning begins
  waning_duration    <- 3.0     # years over which effect fades to zero
  cost.exacerbation  <- 5000
  cost.maintenance   <- 3000    # annual
  util.stable        <- 0.80
  disutil.exac       <- -0.02   # total QALY loss per exacerbation (time-weighted)
  seed_mort_i <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_mort_i[i], shape = 0.08, rate = 0.0002,
                              lower_bound = 55)
})

unique_pt_inputs <- add_item(input = {
  rnd_stream <- random_stream(200)
  fl.on_tx   <- ifelse(arm == "int", 1L, 0L)
  tx_start   <- 0
  q_default  <- util.stable
  c_default  <- ifelse(arm == "int", cost.maintenance, cost.maintenance * 0.5)
  c_instant  <- 0
  q_instant  <- 0
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("start", "exacerbation", "death"),
  input = {
    start         <- 0
    exacerbation  <- qexp(rnd_stream$draw_n(),
                          rate_exacerbation * ifelse(arm == "int", HR_base, 1))
    death         <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "start", input = {}) |>
  add_reactevt(name_evt = "exacerbation", input = {
    c_instant <- cost.exacerbation
    q_instant <- disutil.exac

    # Calculate effective HR with waning (waning_hr handles all logic)
    if (fl.on_tx == 1L) {
      effective_hr <- waning_hr(HR_base, curtime - tx_start,
                                waning_start, waning_duration, "linear")
    } else {
      effective_hr <- 1
    }

    # Schedule next exacerbation with waned rate
    next_exac <- curtime + qexp(rnd_stream$draw_n(), rate_exacerbation * effective_hr)
    if (next_exac < get_event("death")) {
      modify_event(c("exacerbation" = next_exac))
    }
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    curtime   <- Inf
  })

results <- run_sim(
  npats             = 1000,
  n_sim             = 1,
  psa_bool          = FALSE,
  arm_list          = c("int", "ref"),
  common_all_inputs = common_all_inputs,
  common_pt_inputs  = common_pt_inputs,
  unique_pt_inputs  = unique_pt_inputs,
  init_event_list   = init_event_list,
  evt_react_list    = evt_react_list,
  util_ongoing_list = "q_default",
  cost_ongoing_list = "c_default",
  util_instant_list = "q_instant",
  cost_instant_list = "c_instant",
  seed              = 42
)

summary_results_det(results[[1]][[1]])

## ASSUMPTIONS
# - Linear waning: effect reduces linearly from full HR to 1.0 over waning_duration
# - Waning starts at waning_start years after treatment initiation
# - After full waning, treatment effect is zero (HR = 1.0)
# - Exacerbation rate is constant (no seasonal variation)
# - Waning applies only while on treatment (discontinuation → immediate HR=1)

## LIMITATIONS
# - No discontinuation event in this recipe (add separately if needed)
# - Waning calculated only at exacerbation events (not continuously)
# - Only one waning pattern shown (add exponential as scenario)
```

### Waning formulas reference

All patterns are handled by `waning_hr(base_hr, time_on_tx, start, duration, type)` (new in 2.0.6):

| Pattern | `waning_hr()` type | Manual equivalent | Use when |
|---------|-------------------|-------------------|----------|
| Linear | `"linear"` | `HR_base + (1 - HR_base) * min(1, elapsed / duration)` | Default for NICE submissions |
| Exponential | `"exponential"` | `HR_base * exp(frac * log(1 / HR_base))` | Smoother decay |
| Step (cliff) | `"instant"` | `ifelse(elapsed < cutoff, HR_base, 1)` | Abrupt loss at patent expiry |

For exponential waning with half-life: `waning_rate <- log(2) / half_life_years`

---

## Assumptions common to chronic disease models [METHODOLOGICAL CHOICE]

- Utility decrements are additive (may underestimate true impact of multiple comorbidities).
- Event rates may increase with history (recurrence risk multiplier).
- Background mortality is age-dependent, modeled via qtimecov() or life tables.
- Treatment effects typically modeled as HRs on event rates.
- Long time horizons (lifetime) are standard for chronic conditions.
