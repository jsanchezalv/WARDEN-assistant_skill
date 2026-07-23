# PSA, DSA, and scenario analysis recipes

## Gotchas (check before running)
- `add_reactevt()`: ALWAYS use `name_evt =` (named). Positional matching maps the string to `.data`, not `name_evt`
- `input_block()`: pass `sens = NULL` explicitly if no DSA/scenarios (required arg, no default)
- `input_block()`: grouped mode requires `distributions` and `covariances` arguments
- `pick_psa()`: signature is `pick_psa(f, ...)` — f is dist names vector, `...` are parameter vectors; NA values in later args are ignored for dists that don't use them
- seed must be small enough: ≤ floor(2^31 / (n_sim * 1007 + npats * 349)); safe default = 123
- `rlnorm` dist_param_1 and dist_param_2 must be on the LOG scale

## Pattern: PSA with input_block() [EXAMPLE RECIPE]

Standard probabilistic sensitivity analysis using `input_block()` to manage parameter distributions.

Key WARDEN choices:
- `input_block()` auto-selects base vs PSA value depending on `psa_bool`
- `pick_psa()` maps distribution names to draw functions
- `psa_indicators` controls which parameters vary (1=yes, 0=fixed)
- Use `summary_results_sim()` for PSA output (not `summary_results_det()`)
- Set `ipd=0` for PSA production runs (avoid 10M+ row data frames)

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

# ── PARAMETER TABLE ────────────────────────────────────────────────────────────
l_inputs <- list(
  parameter  = list("util.pfs", "util.pps", "cost.drug", "cost.bsc", "HR_pfs"),
  base_value = list(0.82, 0.55, 15000, 3000, 0.72),
  PSA_dist   = list("rbeta_mse", "rbeta_mse", "rgamma_mse", "rgamma_mse", "rlnorm"),
  a          = list(0.82, 0.55, 15000, 3000, log(0.72)),
  b          = list(0.04, 0.03, 3000, 600, 0.15),
  n          = list(1, 1, 1, 1, 1),
  psa_indicators = list(1, 1, 1, 1, 1)
)

# ── INPUTS ─────────────────────────────────────────────────────────────────────
common_all_inputs <- input_block(
  base           = l_inputs[["base_value"]],
  psa            = pick_psa(l_inputs[["PSA_dist"]], l_inputs[["n"]],
                            l_inputs[["a"]], l_inputs[["b"]]),
  sens           = NULL,
  names_out      = l_inputs[["parameter"]],
  psa_indicators = l_inputs[["psa_indicators"]]
) |> add_item(input = {
  drc <- 0.035
  drq <- 0.035
  pfs_shape <- 1.2
  pfs_scale <- 2.5
  os_mu     <- 2.0
  os_sigma  <- 0.8
  seed_pfs_i <- sample.int(1e6, npats, replace = FALSE)
  seed_os_i  <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002,
                              lower_bound = 65)
})

unique_pt_inputs <- add_item(input = {
  fl.prog   <- 0L
  q_default <- util.pfs
  c_default <- ifelse(arm == "int", cost.drug, cost.bsc)
})

# ── EVENTS ─────────────────────────────────────────────────────────────────────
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
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    curtime   <- Inf
  })

# ── RUN PSA ────────────────────────────────────────────────────────────────────
results <- run_sim(
  npats             = 1000,
  n_sim             = 100,
  psa_bool          = TRUE,
  arm_list          = c("int", "ref"),
  common_all_inputs = common_all_inputs,
  common_pt_inputs  = common_pt_inputs,
  unique_pt_inputs  = unique_pt_inputs,
  init_event_list   = init_event_list,
  evt_react_list    = evt_react_list,
  util_ongoing_list = "q_default",
  cost_ongoing_list = "c_default",
  ipd               = 0,
  seed              = 42
)

summary_results_sim(results[[1]])  # also works: summary_results_sim(results)

# ── SELF-CHECK ─────────────────────────────────────────────────────────────────
qalys_int <- sapply(results[[1]], \(x) x$total_qalys[["int"]])
stopifnot(
  "PSA must produce variation" = sd(qalys_int) > 0,
  "All simulations must complete" = length(results[[1]]) == 100
)

## ASSUMPTIONS
# - Parameters vary independently in PSA (no correlation groups)
# - Beta for utilities, Gamma for costs, LogNormal for HR
# - Treatment effect (HR) constant over time
# - 3.5% discount rate (NICE reference case)

## LIMITATIONS
# - No DSA or scenario analysis in this pattern
# - Correlations between parameters not modeled
# - Shape/scale parameters for survival not included in PSA
```

---

## Pattern: DSA and scenario analysis [EXAMPLE RECIPE]

Extends the PSA pattern with deterministic sensitivity analysis (one-at-a-time) and scenario analysis (all parameters simultaneously).

Key WARDEN choices:
- Add `DSA_low` and `DSA_high` columns to parameter table
- Pass `dsa_names = c("DSA_low", "DSA_high")` to `input_block()`
- `sensitivity_bool=TRUE` in `run_sim()` activates DSA
- `n_sensitivity` is auto-detected from `input_block()` metadata
- For scenarios: pass named columns via `sensitivity_names` in `run_sim()`
- Use `summary_results_sens()` for DSA/scenario output

```r
## Base time unit: YEARS

library(WARDEN)
options(scipen = 999)

# ── PARAMETER TABLE WITH DSA AND SCENARIOS ─────────────────────────────────────
l_inputs <- list(
  parameter  = list("util.pfs", "util.pps", "cost.drug", "cost.bsc", "HR_pfs"),
  base_value = list(0.82, 0.55, 15000, 3000, 0.72),
  PSA_dist   = list("rbeta_mse", "rbeta_mse", "rgamma_mse", "rgamma_mse", "rlnorm"),
  a          = list(0.82, 0.55, 15000, 3000, log(0.72)),
  b          = list(0.04, 0.03, 3000, 600, 0.15),
  n          = list(1, 1, 1, 1, 1),
  psa_indicators = list(1, 1, 1, 1, 1),
  DSA_low    = list(0.70, 0.40, 10000, 2000, 0.55),
  DSA_high   = list(0.90, 0.70, 20000, 4000, 0.90),
  scenario_optimistic  = list(0.85, 0.60, 12000, 2500, 0.65),
  scenario_pessimistic = list(0.75, 0.45, 18000, 3500, 0.85)
)

# ── INPUTS ─────────────────────────────────────────────────────────────────────
common_all_inputs <- input_block(
  base           = l_inputs[["base_value"]],
  psa            = pick_psa(l_inputs[["PSA_dist"]], l_inputs[["n"]],
                            l_inputs[["a"]], l_inputs[["b"]]),
  sens           = l_inputs,
  names_out      = l_inputs[["parameter"]],
  psa_indicators = l_inputs[["psa_indicators"]],
  dsa_names      = c("DSA_low", "DSA_high")
) |> add_item(input = {
  drc <- 0.035
  drq <- 0.035
  pfs_shape <- 1.2
  pfs_scale <- 2.5
  os_mu     <- 2.0
  os_sigma  <- 0.8
  seed_pfs_i <- sample.int(1e6, npats, replace = FALSE)
  seed_os_i  <- runif(npats)
})

common_pt_inputs <- add_item(input = {
  nat_death <- qcond_gompertz(seed_os_i[i], shape = 0.08, rate = 0.0002,
                              lower_bound = 65)
})

unique_pt_inputs <- add_item(input = {
  fl.prog   <- 0L
  q_default <- util.pfs
  c_default <- ifelse(arm == "int", cost.drug, cost.bsc)
})

# ── EVENTS (same as PSA pattern) ──────────────────────────────────────────────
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
  }) |>
  add_reactevt(name_evt = "death", input = {
    q_default <- 0
    c_default <- 0
    curtime   <- Inf
  })

# ── RUN DSA ────────────────────────────────────────────────────────────────────
results_dsa <- run_sim(
  npats             = 1000,
  n_sim             = 1,
  psa_bool          = FALSE,
  sensitivity_bool  = TRUE,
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

summary_results_sens(results_dsa)

# ── RUN SCENARIOS ──────────────────────────────────────────────────────────────
results_scen <- run_sim(
  npats             = 1000,
  n_sim             = 1,
  psa_bool          = FALSE,
  sensitivity_bool  = TRUE,
  sensitivity_names = c("scenario_optimistic", "scenario_pessimistic"),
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

summary_results_sens(results_scen)

## ASSUMPTIONS
# - DSA ranges represent plausible parameter bounds (95% CI or +/- 25%)
# - Parameters varied independently in DSA (one at a time)
# - Scenario analysis changes all parameters simultaneously
# - 3.5% discount rate (NICE reference case)

## LIMITATIONS
# - No grouped/covarying DSA in this pattern (see input_block grouped mode)
# - Shape/scale parameters not included in sensitivity
# - Structural assumptions not tested (would need separate model runs)
```

---

## Design considerations [METHODOLOGICAL CHOICE]

- **PSA first**: Always implement PSA before DSA. DSA is deterministic and complements PSA.
- **DSA ranges**: Prefer 95% CI from source data. Fall back to +/- 25% only if no CI available.
- **Scenarios**: Use for structural assumptions that can't be parameterized (distribution choice, waning, discount rate).
- **Grouped DSA**: Use `sens_indicators` + `indicator_sens_binary=FALSE` when parameters are clinically correlated.
- **n_sim guidance**: 1000+ for stable CEAC, 500 minimum for reporting, 100 for development/debugging.
