# Oncology recipes

## Gotchas (check before running)
- `add_reactevt()`: ALWAYS use `name_evt =` (named). Positional matching maps the string to `.data`, not `name_evt`
- `input_block()`: pass `sens = NULL` explicitly if no DSA/scenarios
- `add_tte()`: `arm` is required, `evts` is a character vector (not named)
- `draw_tte()`: coef2 for Weibull is `log(scale)`, not scale directly
- `modify_event()`: event name must exist in `init_event_list` evts or use `create_if_missing=TRUE` (default)
- seed must be small enough: ≤ floor(2^31 / (n_sim * 1007 + npats * 349)); safe default = 123

## Pattern: 3-state partitioned survival (PFS/PPS/Dead) [EXAMPLE RECIPE]

Standard late-oncology structure. Two survival curves define three mutually exclusive states.

```
[PFS] → [PPS] → [Dead]
         ↗
[PFS] ─────────→ [Dead]
```

Key WARDEN choices:
- Events: start, progression, death
- death = min(os_draw, nat_death) to compete against natural mortality
- On progression: modify_event if death needs updating (e.g., post-progression survival)
- OS must be >= PFS at patient level: death = max(death, progression + epsilon)
- Utility: util.pfs → util.pps at progression
- Costs: drug cost stops at progression (set fl.on_tx <- 0L)

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  util.pfs <- 0.82
  util.pps <- 0.55
  cost.drug <- 15000  # annual
  cost.bsc <- 3000    # annual BSC after progression
  HR_pfs <- 0.72
  pfs_shape <- 1.2
  pfs_scale <- 2.5    # NOTE: pass log(pfs_scale) to draw_tte coef2
  os_mu <- 2.0
  os_sigma <- 0.8
  seed_pfs_i <- sample.int(1e6, npats, replace = FALSE)
  seed_os_i <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002, lower_bound = 65)
})

unique_pt_inputs <- add_item(input = {
  fl.on_tx  <- 1L
  fl.prog   <- 0L
  q_default <- util.pfs
  c_default <- ifelse(arm == "int", cost.drug, cost.bsc)
})

init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("start", "progression", "death"),
  input = {
    start       <- 0
    progression <- draw_tte(1, "weibull", coef1 = pfs_shape, coef2 = log(pfs_scale),
                            beta_tx = ifelse(arm == "int", HR_pfs, 1),
                            seed = seed_pfs_i[i])
    os_draw     <- draw_tte(1, "lnorm", coef1 = os_mu, coef2 = os_sigma,
                            seed = as.integer(seed_os_i[i] * 1e6))
    death       <- min(max(os_draw, progression + 0.001), nat_death)
  }
)

evt_react_list <-
  add_reactevt(name_evt = "start", input = {}) |>
  add_reactevt(name_evt = "progression", input = {
    q_default <- util.pps
    c_default <- cost.bsc
    fl.prog   <- 1L
    fl.on_tx  <- 0L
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

## Pattern: Multi-line oncology (L1 → L2 → BSC) [EXAMPLE RECIPE]

When patients progress through treatment lines with conditional TTE at each transition.

```
[L1] → progression → [L2] → progression → [BSC] → [Dead]
```

Key WARDEN choices:
- Track current line with integer flag: fl.line
- Named vector dispatch for line-specific costs, utilities, parameters
- At progression: draw next-line TTE dynamically with new_event()
- BSC is terminal treatment state (only death remaining)

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

common_all_inputs <- add_item(input = {
  drc <- 0.035
  drq <- 0.035
  max_lines <- 2L
  util_by_line <- c("1" = 0.82, "2" = 0.70, "bsc" = 0.40)
  cost_by_line <- c("1" = 15000, "2" = 12000, "bsc" = 3000)
  pfs_shape_by_line <- c("1" = 1.2, "2" = 1.1)
  pfs_scale_by_line <- c("1" = log(2.5), "2" = log(1.8))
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

## Assumptions common to oncology models [METHODOLOGICAL CHOICE]

- PFS and OS are typically drawn independently with constraint OS >= PFS.
- Treatment effect usually modeled as constant HR (no waning). Test waning in scenarios.
- Natural mortality competes with disease-specific death.
- Utility at progression typically drops; drug costs stop at discontinuation.
- NICE TSD 14 requires testing multiple parametric distributions for extrapolation.

## Common limitations

- Single parametric distribution per endpoint (test alternatives in scenarios).
- No heterogeneous treatment effect (same HR for all patients).
- No AE-driven discontinuation in basic patterns.
- Oncology multi-line patterns assume sequential progression (no skipping).
