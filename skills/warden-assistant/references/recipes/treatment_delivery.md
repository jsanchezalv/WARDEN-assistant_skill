# Treatment delivery recipes

## Gotchas (check before running)
- `add_reactevt()`: ALWAYS use `name_evt =` (named). Positional matching maps the string to `.data`, not `name_evt`
- `input_block()`: pass `sens = NULL` explicitly if no DSA/scenarios
- `add_tte()`: `arm` is required, `evts` is a character vector (not named)
- Time units: all durations must be in base time unit (YEARS) — hours = H/(365.25*24), weeks = N/52
- `release_all()` in terminal event: required to purge queue entries for dead patients
- `constrained=TRUE` requires `accum_backwards=TRUE`
- seed must be small enough: ≤ floor(2^31 / (n_sim * 1007 + npats * 349)); safe default = 123

## Pattern: Treatment delivery comparison (IV vs SC) [EXAMPLE RECIPE]

When the decision problem is route of administration with differences in time, resource use, and patient experience.

```
[Admin Event] → seize chair → [Infusion] → release chair → ... repeat until death
```

Key WARDEN choices:
- Infusion chairs as resource_discrete() — only for IV arm
- SC arm has no resource constraint (self-administered or brief nurse time)
- Track admin sessions for total resource utilization
- Costs: drug acquisition + admin cost per session + chair time cost
- Frequency modeled as time between administrations (NOT as a fraction)
- REQUIRES constrained=TRUE and accum_backwards=TRUE for IV arm resource

### Time unit conversions

CRITICAL: All times must be in the model's base time unit (YEARS by default).
- Every 3 weeks between administrations: 3/52 years ≈ 0.0577 years
- Every 2 weeks: 2/52 years ≈ 0.0385 years
- 2-hour infusion duration: 2/(365.25 * 24) years ≈ 0.000228 years
- 30-minute injection: 0.5/(365.25 * 24) years ≈ 0.0000570 years

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  chairs <- resource_discrete(10)
  
  # Time between administrations (in YEARS)
  interval.iv <- 3 / 52    # every 3 weeks
  interval.sc <- 2 / 52    # every 2 weeks
  
  # Infusion duration (in YEARS)
  dur.iv <- 2 / (365.25 * 24)  # 2 hours
  
  # Costs per administration
  cost.drug.iv   <- 5000   # per admin
  cost.drug.sc   <- 5200   # per admin
  cost.admin.iv  <- 350    # per admin (nurse, consumables)
  cost.admin.sc  <- 50     # per admin
  
  # Annual costs (drug + admin combined)
  annual_cost.iv <- (cost.drug.iv + cost.admin.iv) * (52 / 3)  # ~17.3 admins/year
  annual_cost.sc <- (cost.drug.sc + cost.admin.sc) * (52 / 2)  # 26 admins/year
  
  util.base <- 0.82
  seed_os_i <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002, lower_bound = 60)
})

unique_pt_inputs <- add_item(input = {
  q_default <- util.base
  c_default <- ifelse(arm == "iv", annual_cost.iv, annual_cost.sc)
})

init_event_list <- add_tte(
  arm  = c("iv", "sc"),
  evts = c("start", "admin_iv", "admin_complete", "death"),
  input = {
    start         <- 0
    admin_iv      <- ifelse(arm == "iv", 0, Inf)  # only IV arm has chair events
    admin_complete <- Inf
    death         <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "start", input = {}) |>
  add_reactevt(name_evt = "admin_iv", input = {
    if (arm == "iv") {
      acquired <- seize(chairs)
      if (isTRUE(acquired)) {
        modify_event(c("admin_complete" = curtime + dur.iv))
      }
    }
  }) |>
  add_reactevt(name_evt = "admin_complete", input = {
    release(chairs, resume_event = "admin_iv")
    next_admin <- curtime + interval.iv
    if (next_admin < get_event("death")) {
      modify_event(c("admin_iv" = next_admin))
    }
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    if (arm == "iv") release_all(list(chairs), resume_event = "admin_iv")
    curtime <- Inf
  })

results <- run_sim(
  npats             = 500,
  n_sim             = 1,
  psa_bool          = FALSE,
  arm_list          = c("iv", "sc"),
  common_all_inputs = common_all_inputs,
  common_pt_inputs  = common_pt_inputs,
  unique_pt_inputs  = unique_pt_inputs,
  init_event_list   = init_event_list,
  evt_react_list    = evt_react_list,
  util_ongoing_list = "q_default",
  cost_ongoing_list = "c_default",
  constrained       = TRUE,
  accum_backwards   = TRUE,
  seed              = 42
)

summary_results_det(results[[1]][[1]])
```

## Key corrections from prior versions [VERIFIED CONTRACT]

Previous examples incorrectly used:
- `freq.iv <- 1/3` (interpreted as every 3 years, not every 3 weeks)
- `dur.iv <- 2/52` (interpreted as ~2 weeks, not 2 hours)

The correct conversions with base time unit = YEARS:
- Every N weeks → interval = N/52 years
- Duration of H hours → H/(365.25 * 24) years
- Annual frequency → 52/N administrations per year

## Design considerations [METHODOLOGICAL CHOICE]

- Use release_all() in terminal event (multi-resource potential with nurse + chair).
- Model drug costs as ongoing annual rate (simpler) OR per-administration instant (more granular).
- Chair time disutility can be modeled as ongoing during infusion or as per-event instant.
- SC arm typically has no resource constraint.
- Compare total cost per year including admin overhead and resource use.
