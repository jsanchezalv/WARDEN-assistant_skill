# Treatment sequencing recipes

## Gotchas (check before running)
- `add_reactevt()`: ALWAYS use `name_evt =` (named). Positional matching maps the string to `.data`, not `name_evt`
- `input_block()`: pass `sens = NULL` explicitly if no DSA/scenarios
- `add_tte()`: `arm` is required, `evts` is a character vector (not named)
- `draw_tte()`: coef2 for Weibull is `log(scale)`, not scale directly
- `modify_event()`: self-rescheduling from the same event's reaction IS valid (event has been popped from queue)
- `random_stream()`: allocate in `unique_pt_inputs`, not in reactions
- seed must be small enough: ≤ floor(2^31 / (n_sim * 1007 + npats * 349)); safe default = 123

## Pattern: Multi-line treatment sequencing [EXAMPLE RECIPE]

When patients progress through multiple treatment lines with conditional distributions at each transition.

```
[L1] → progression → [L2] → progression → [L3] → progression → [BSC] → [Dead]
```

Key WARDEN choices:
- Track current line with integer flag: fl.line
- Named vector dispatch for line-specific costs, utilities, parameters
- At progression: draw next-line TTE with new_event() dynamically
- BSC is terminal treatment state (only death remaining)
- Treatment effect may depend on prior line duration or response

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  max_lines <- 3L
  util_by_line <- c("1" = 0.82, "2" = 0.70, "3" = 0.55, "bsc" = 0.40)
  cost_by_line <- c("1" = 15000, "2" = 12000, "3" = 8000, "bsc" = 3000)
  pfs_shape_by_line <- c("1" = 1.2, "2" = 1.1, "3" = 0.9)
  pfs_scale_by_line <- c("1" = log(2.5), "2" = log(1.8), "3" = log(1.0))
  HR_L1 <- 0.72
  seed_prog_i <- sample.int(1e6, npats * max_lines, replace = FALSE)
  seed_os_i <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002, lower_bound = 65)
})

unique_pt_inputs <- add_item(input = {
  fl.line   <- 1L
  q_default <- util_by_line[["1"]]
  c_default <- cost_by_line[["1"]]
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("start", "progression", "death"),
  input = {
    start       <- 0
    progression <- draw_tte(1, "weibull",
                            coef1 = pfs_shape_by_line[["1"]],
                            coef2 = pfs_scale_by_line[["1"]],
                            beta_tx = ifelse(arm == "int", HR_L1, 1),
                            seed = seed_prog_i[max_lines * (i - 1) + 1])
    death       <- nat_death
  }
)

evt_react_list <-
  add_reactevt(name_evt = "start", input = {}) |>
  add_reactevt(name_evt = "progression", input = {
    fl.line <- fl.line + 1L
    if (fl.line <= max_lines) {
      line_key  <- as.character(fl.line)
      q_default <- util_by_line[[line_key]]
      c_default <- cost_by_line[[line_key]]
      next_prog <- curtime + draw_tte(1, "weibull",
                                      coef1 = pfs_shape_by_line[[line_key]],
                                      coef2 = pfs_scale_by_line[[line_key]],
                                      seed = seed_prog_i[max_lines * (i - 1) + fl.line])
      if (next_prog < get_event("death")) {
        modify_event(c("progression" = next_prog))
      }
    } else {
      q_default <- util_by_line[["bsc"]]
      c_default <- cost_by_line[["bsc"]]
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
  seed              = 42
)

summary_results_det(results[[1]][[1]])
```

## Design considerations [METHODOLOGICAL CHOICE]

- Line-specific PFS often shorter with each subsequent line.
- Treatment effect (HR) typically applies only to L1 for the intervention.
- BSC has no further progression — only death terminates.
- Consider whether line selection is deterministic or depends on response to prior line.
- Track line duration if it affects subsequent line efficacy.
- Use `modify_event()` for rescheduling the same event type at a new time.
- Pre-allocate seeds per line (`npats * max_lines`) rather than arithmetic on seed values.
