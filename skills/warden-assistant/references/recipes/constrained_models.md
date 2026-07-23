# Constrained resource model recipes

## Gotchas (check before running)
- `add_reactevt()`: ALWAYS use `name_evt =` (named). Positional matching maps the string to `.data`, not `name_evt`
- `input_block()`: pass `sens = NULL` explicitly if no DSA/scenarios
- `add_tte()`: `arm` is required, `evts` is a character vector (not named)
- `resource_discrete()` must be in `common_all_inputs` (shared within arm), NOT in `unique_pt_inputs`
- `constrained=TRUE` requires `accum_backwards=TRUE`
- `release_all()` at death: purges queue entries even if patient never acquired the resource
- `accum_queue` is a parameter of `seize_all()` ONLY — `seize()` errors if you pass it (2.0.6). For single-resource retry: `seize_all(list(resource), accum_queue = FALSE)`
- Never use inline `r*()` draws in reactions with `constrained=TRUE` — use `random_stream()` instead
- seed must be small enough: ≤ floor(2^31 / (n_sim * 1007 + npats * 349)); safe default = 123

## Pattern: Single-resource queue [EXAMPLE RECIPE]

When patients compete for limited capacity (beds, infusion chairs, organs). Queue forms when all units are occupied.

```
[Arrival] → seize(bed) → [Treated] → release(bed) → [Discharged]
              ↓ (fail)                                    ↓
           [Queued] ← resume_bed ←──────────────────────┘
              ↓
           [Death] → release_all() purges queue
```

Key WARDEN choices:
- `resource_discrete(n)` in `common_all_inputs` — shared within arm
- `constrained=TRUE` and `accum_backwards=TRUE` in `run_sim()`
- `seize()` on arrival; check `isTRUE(acquired)` for success
- `release(resource, resume_event="X")` at discharge to pass to next queued patient
- `release_all()` at death — purges queue entries even if patient never acquired
- `accum_queue=FALSE` on retry (resume event) to prevent phantom queue entries

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  beds <- resource_discrete(50, discipline = "FIFO")
  util.waiting    <- 0.60
  util.treated    <- 0.80
  util.discharged <- 0.75
  cost.waiting    <- 1000
  cost.treated    <- 5000
  cost.followup   <- 2000
  rate.los        <- 1 / 0.5   # mean 6 months length of stay
  seed_os_i  <- runif(npats)
  seed_tx_i  <- sample.int(1e6, npats, replace = FALSE)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002,
                              lower_bound = 65)
})

unique_pt_inputs <- add_item(input = {
  fl.has_bed <- 0L
  q_default  <- util.waiting
  c_default  <- cost.waiting
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("arrival", "resume_bed", "discharge", "death"),
  input = {
    arrival    <- 0
    resume_bed <- Inf
    discharge  <- Inf
    death      <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "arrival", input = {
    acquired <- seize(beds)
    if (isTRUE(acquired)) {
      fl.has_bed <- 1L
      q_default  <- util.treated
      c_default  <- cost.treated
      modify_event(c("discharge" = curtime + draw_tte(1, "exp", coef1 = rate.los,
                                                      seed = seed_tx_i[i])))
    }
  }) |>
  add_reactevt(name_evt = "resume_bed", input = {
    acquired <- seize_all(list(beds), accum_queue = FALSE)
    if (isTRUE(acquired)) {
      fl.has_bed <- 1L
      q_default  <- util.treated
      c_default  <- cost.treated
      modify_event(c("discharge" = curtime + draw_tte(1, "exp", coef1 = rate.los,
                                                      seed = seed_tx_i[i])))
    }
  }) |>
  add_reactevt(name_evt = "discharge", input = {
    fl.has_bed <- 0L
    q_default  <- util.discharged
    c_default  <- cost.followup
    release(beds, resume_event = "resume_bed")
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    release_all(list(beds), resume_event = "resume_bed")
    curtime <- Inf
  })

results <- run_sim(
  npats             = 500,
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
  constrained       = TRUE,
  accum_backwards   = TRUE,
  seed              = 42
)

summary_results_det(results[[1]][[1]])

## ASSUMPTIONS
# - FIFO queue discipline
# - Length of stay exponentially distributed
# - Queue waiting does not affect mortality
# - release_all() at death purges queue for patients who die while waiting

## LIMITATIONS
# - No priority-based queuing
# - No rejection (infinite queue)
# - No queue-dependent mortality
# - Deterministic only
```

---

## Pattern: Multi-resource simultaneous acquisition [EXAMPLE RECIPE]

When patients need multiple resources simultaneously (bed AND specialist, chair AND nurse). Uses `seize_all()` with all_or_none policy.

```
[Arrival] → seize_all(bed, specialist) → [Treated] → release_all() → [Discharged]
              ↓ (fail — queued on bottleneck)                             ↓
           [Queued] ← resume_resources ←─────────────────────────────────┘
              ↓
           [Death] → release_all() purges ALL queues
```

Key WARDEN choices:
- `seize_all(list(res1, res2))` — atomic: either get both or queue on bottlenecks
- `release_all(list(res1, res2), resume_event="X")` — at discharge AND death
- Death while queued: `release_all()` purges queue entries even if patient was only waiting
- `accum_queue=FALSE` on resume — critical to prevent phantom entries

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  beds        <- resource_discrete(30, discipline = "FIFO")
  specialists <- resource_discrete(5, discipline = "FIFO")
  util.waiting    <- 0.55
  util.treated    <- 0.80
  util.discharged <- 0.70
  cost.waiting    <- 1500
  cost.treated    <- 8000
  cost.followup   <- 2500
  rate.los        <- 1 / 0.25  # mean 3 months
  seed_os_i  <- runif(npats)
  seed_tx_i  <- sample.int(1e6, npats, replace = FALSE)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002,
                              lower_bound = 65)
})

unique_pt_inputs <- add_item(input = {
  fl.has_resources <- 0L
  q_default <- util.waiting
  c_default <- cost.waiting
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("arrival", "resume_resources", "discharge", "death"),
  input = {
    arrival          <- 0
    resume_resources <- Inf
    discharge        <- Inf
    death            <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "arrival", input = {
    acquired <- seize_all(list(beds, specialists))
    if (isTRUE(acquired)) {
      fl.has_resources <- 1L
      q_default <- util.treated
      c_default <- cost.treated
      modify_event(c("discharge" = curtime + draw_tte(1, "exp", coef1 = rate.los,
                                                      seed = seed_tx_i[i])))
    }
  }) |>
  add_reactevt(name_evt = "resume_resources", input = {
    acquired <- seize_all(list(beds, specialists), accum_queue = FALSE)
    if (isTRUE(acquired)) {
      fl.has_resources <- 1L
      q_default <- util.treated
      c_default <- cost.treated
      modify_event(c("discharge" = curtime + draw_tte(1, "exp", coef1 = rate.los,
                                                      seed = seed_tx_i[i])))
    }
  }) |>
  add_reactevt(name_evt = "discharge", input = {
    fl.has_resources <- 0L
    q_default <- util.discharged
    c_default <- cost.followup
    release_all(list(beds, specialists), resume_event = "resume_resources")
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    release_all(list(beds, specialists), resume_event = "resume_resources")
    curtime <- Inf
  })

results <- run_sim(
  npats             = 300,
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
  constrained       = TRUE,
  accum_backwards   = TRUE,
  seed              = 42
)

summary_results_det(results[[1]][[1]])

## ASSUMPTIONS
# - Patient needs BOTH bed AND specialist simultaneously (all_or_none)
# - FIFO discipline for both resources
# - Death can occur while queued — release_all() purges all queues
# - accum_queue=FALSE on retry prevents phantom queue entries
# - Length of stay exponentially distributed

## LIMITATIONS
# - No priority-based queuing
# - No queue-dependent mortality acceleration
# - Resources independent across arms (no shared pool)
# - Deterministic only
```

---

## Pattern: Priority-based queuing [EXAMPLE RECIPE]

When clinical urgency determines queue order (triage, acuity-based admission). Lower integer = higher priority. Within the same priority level, the discipline (FIFO/LIFO) breaks ties.

```
[Arrival] → seize_all(bed, priorities=c(priority)) → [Treated]
              ↓ (queued)                                  ↓
           [Queued, priority=acuity] ← resume_bed ←──────┘
              ↓ (deterioration)
           [Queued, priority updated via $modify_priority()]
```

Key WARDEN choices:
- `seize(resource, priority = val)` for initial single-resource priority seize (new in 2.0.6)
- `seize_all(list(resource), priorities = c(val), accum_queue = FALSE)` for retry patterns (where `accum_queue` is needed)
- Lower integer = higher priority: priority 1 served before priority 3
- `$modify_priority(patient_id, new_priority)` changes queue position dynamically
- Priority only affects queue ordering; patients already using a resource are not displaced

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  beds <- resource_discrete(20, discipline = "FIFO")
  util.waiting     <- 0.50
  util.treated     <- 0.75
  util.discharged  <- 0.70
  cost.waiting     <- 2000
  cost.treated     <- 10000
  cost.followup    <- 3000
  rate.los         <- 1 / 0.08   # mean ~1 month stay
  rate.deteriorate <- 2.0        # rate of acuity worsening while queued
  seed_os_i   <- runif(npats)
  seed_tx_i   <- sample.int(1e6, npats, replace = FALSE)
  seed_acuity <- sample(1L:3L, npats, replace = TRUE, prob = c(0.2, 0.5, 0.3))
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002,
                              lower_bound = 70)
})

unique_pt_inputs <- add_item(input = {
  rnd_stream  <- random_stream(20)
  fl.acuity   <- seed_acuity[i]     # 1=critical, 2=moderate, 3=low
  fl.has_bed  <- 0L
  q_default   <- util.waiting
  c_default   <- cost.waiting
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("arrival", "resume_bed", "deteriorate", "discharge", "death"),
  input = {
    arrival     <- 0
    resume_bed  <- Inf
    deteriorate <- Inf
    discharge   <- Inf
    death       <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "arrival", input = {
    # Priority = acuity level (1 = highest priority)
    acquired <- seize(beds, priority = fl.acuity)
    if (isTRUE(acquired)) {
      fl.has_bed <- 1L
      q_default  <- util.treated
      c_default  <- cost.treated
      modify_event(c("discharge" = curtime + draw_tte(1, "exp", coef1 = rate.los,
                                                      seed = seed_tx_i[i])))
    } else {
      # Queued — schedule possible deterioration while waiting
      next_deter <- curtime + qexp(rnd_stream$draw_n(), rate.deteriorate)
      if (next_deter < get_event("death")) {
        modify_event(c("deteriorate" = next_deter))
      }
    }
  }) |>
  add_reactevt(name_evt = "deteriorate", input = {
    # Patient worsens while queued — upgrade priority
    if (fl.has_bed == 0L && fl.acuity > 1L) {
      fl.acuity <- fl.acuity - 1L
      beds$modify_priority(i, fl.acuity)
    }
  }) |>
  add_reactevt(name_evt = "resume_bed", input = {
    acquired <- seize_all(list(beds), accum_queue = FALSE, priorities = c(fl.acuity))
    if (isTRUE(acquired)) {
      fl.has_bed <- 1L
      q_default  <- util.treated
      c_default  <- cost.treated
      modify_event(c("deteriorate" = Inf))  # stop deterioration
      modify_event(c("discharge" = curtime + draw_tte(1, "exp", coef1 = rate.los,
                                                      seed = seed_tx_i[i])))
    }
  }) |>
  add_reactevt(name_evt = "discharge", input = {
    fl.has_bed <- 0L
    q_default  <- util.discharged
    c_default  <- cost.followup
    release(beds, resume_event = "resume_bed")
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    release_all(list(beds), resume_event = "resume_bed")
    curtime <- Inf
  })

results <- run_sim(
  npats             = 300,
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
  constrained       = TRUE,
  accum_backwards   = TRUE,
  seed              = 42
)

summary_results_det(results[[1]][[1]])

## ASSUMPTIONS
# - Patient acuity (1=critical, 2=moderate, 3=low) assigned at arrival
# - Patients can deteriorate while queued, upgrading their priority
# - Priority change takes effect immediately in the queue ordering
# - FIFO within same priority level
# - No queue rejection (infinite queue capacity)

## LIMITATIONS
# - No readmission in this pattern
# - Deterioration rate does not affect mortality (queue-dependent mortality not modeled)
# - Single resource only
# - Deterministic only
```

### Priority API summary

| Operation | Function | Note |
|-----------|----------|------|
| Initial priority (single resource) | `seize(resource, priority = val)` | New in 2.0.6 |
| Initial priority (multi-resource) | `seize_all(list(res1, res2), priorities = c(v1, v2))` | Atomic multi-resource |
| Retry with priority | `seize_all(list(res), priorities = c(val), accum_queue = FALSE)` | Must use `seize_all` for `accum_queue` |
| Change priority in queue | `resource$modify_priority(patient_id, new_val)` | Immediate reordering |
| Check who is next | `resource$next_patient_in_line()` | Returns patient_id |
| Inspect queue | `resource$queue_info(n)` | First n entries with priorities |

---

## Design considerations [METHODOLOGICAL CHOICE]

- **When to constrain**: Only when resource scarcity changes outcomes. If capacity is always sufficient, unconstrained is simpler and faster.
- **Discipline**: FIFO for waiting lists and routine care. LIFO for emergency overflow. Use priorities for clinical urgency.
- **Queue limits**: Set `max_queue` when physical capacity exists (e.g., waiting room size). Handle NA (rejected) with alternative care pathway.
- **Backward accumulation**: REQUIRED for constrained models. Forward accumulation with `next_event()$time` is incorrect when queue events pre-empt.
- **Performance**: Constrained models are slower (shared event queue). Reduce npats if runtime is excessive, or use `run_sim_parallel()`.
