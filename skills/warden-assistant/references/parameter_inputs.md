# Parameter inputs and intake pipeline

## Standard parameter table schema [RECOMMENDED DEFAULT]

When the user provides parameters as Excel (.xlsx) or CSV, expect and normalize to this structure:

| Column | Required | Description |
|--------|----------|-------------|
| `parameter` | yes | Unique parameter name (R-safe identifier) |
| `description` | yes | Human-readable description |
| `scope` | yes | `simulation` (fixed per sim), `patient` (varies per pt), or `arm` (differs by arm) |
| `base_value` | yes | Deterministic base case value |
| `unit` | yes | Unit of measurement (years, proportion, GBP, etc.) |
| `source` | no | Citation or data source |
| `distribution` | no | PSA distribution name (`rbeta_mse`, `rgamma_mse`, `rlnorm`, `rnorm`, `mvrnorm`) |
| `dist_param_1` | no | First distribution parameter (see mapping below) |
| `dist_param_2` | no | Second distribution parameter |
| `psa_enabled` | no | 0/1 whether this parameter varies in PSA |
| `dsa_low` | no | DSA lower bound |
| `dsa_high` | no | DSA upper bound |
| `scenario` | no | Alternative scenario value(s) — may be multiple columns |
| `constraint` | no | Bounds or validation rule (e.g., `>0`, `0-1`, `>dsa_low`) |
| `correlation_group` | no | Integer group ID for covarying parameters in DSA |
| `clinical_review_required` | no | Flag for parameters needing clinical sign-off |

---

## Intake validation workflow [RECOMMENDED DEFAULT]

Before generating `input_block()` code, validate the parameter table:

### Step 1: Inspect structure
- Read the workbook/CSV: identify sheets, column names, row count.
- Map user columns to the standard schema (flexible naming: `base`, `base_value`, `deterministic` all map to `base_value`).

### Step 2: Normalize parameter names
- Convert to R-safe identifiers: replace spaces with `.`, remove special characters.
- Prefix with scope hint if ambiguous: `cost.drug`, `util.pfs`, `hr.pfs`.

### Step 3: Validate types and bounds
- `base_value`: must be numeric (or numeric vector for multi-element params).
- `distribution`: must be a recognized distribution name.
- `psa_enabled`: must be 0 or 1.
- `dsa_low` <= `base_value` <= `dsa_high` (warning if violated, not blocking).
- Respect `constraint` column: utilities in [0, 1], costs >= 0, HRs > 0, probabilities in [0, 1].

### Step 4: Validate distribution parameters
| Distribution | dist_param_1 | dist_param_2 | Constraint |
|-------------|-------------|-------------|------------|
| `rbeta_mse` | mean | SE | mean in (0,1), SE > 0 |
| `rgamma_mse` | mean | SE | mean > 0, SE > 0 |
| `rlnorm` | meanlog | sdlog | sdlog > 0 |
| `rnorm` | mean | sd | sd > 0 |
| `mvrnorm` | mean vector | covariance matrix | positive semi-definite |

### Step 5: Separate scope levels
- `simulation` scope → `common_all_inputs` via `input_block()`
- `patient` scope → `common_pt_inputs` via `input_block()`
- `arm` scope → `unique_pt_inputs` via `input_block()` or manual `add_item()`

### Step 6: Identify correlation groups
- Parameters with the same `correlation_group` value are covaried in DSA (grouped mode).
- Parameters without a group are varied independently.

### Step 7: Produce parameter validation report
Before code generation, present to the user:
- Total parameters: N
- By scope: simulation (X), patient (Y), arm (Z)
- PSA-enabled: N of M
- DSA parameters: N (in K groups)
- Constraint violations: list any
- Clinical review flags: list any
- Missing data: parameters with no distribution or DSA range

Only generate `input_block()` code after the user confirms the report.

---

## Mapping table columns to `input_block()` arguments [VERIFIED CONTRACT]

```r
common_all_inputs <- input_block(
  base           = l_inputs[["base_value"]],
  psa            = pick_psa(l_inputs[["distribution"]], l_inputs[["n"]],
                            l_inputs[["dist_param_1"]], l_inputs[["dist_param_2"]]),
  sens           = l_inputs,
  names_out      = l_inputs[["parameter"]],
  psa_indicators = l_inputs[["psa_enabled"]],
  dsa_names      = c("dsa_low", "dsa_high")
)
```

For grouped DSA (covarying parameters):
```r
common_all_inputs <- input_block(
  base                  = l_inputs[["base_value"]],
  psa                   = pick_psa(l_inputs[["distribution"]], l_inputs[["n"]],
                                   l_inputs[["dist_param_1"]], l_inputs[["dist_param_2"]]),
  sens                  = l_inputs,
  names_out             = l_inputs[["parameter"]],
  psa_indicators        = l_inputs[["psa_enabled"]],
  dsa_names             = c("dsa_low", "dsa_high"),
  sens_indicators       = l_inputs[["correlation_group"]],
  indicator_sens_binary = FALSE,
  distributions         = l_inputs[["distribution"]],
  covariances           = l_inputs[["dist_param_2"]]
)
```

---

## `input_block()` usage reference [VERIFIED CONTRACT]

### What it does

`input_block()` is a high-level wrapper that auto-selects the correct parameter value depending on run mode:
- **Deterministic**: base values only
- **PSA**: draw from distributions (when `psa_bool=TRUE`)
- **DSA**: vary one parameter/group at a time through low/high
- **Probabilistic DSA**: PSA + DSA simultaneously
- **Scenario**: apply all alternative values from a named column at once

It replaces manual `pick_val_v()` + `create_indicators()` + `sens_iterator()` with a single call that auto-detects `n_sensitivity`.

### Signature

```r
input_block(
  .data = NULL,
  base,
  psa,
  sens,
  names_out,
  psa_indicators = NULL,
  sens_indicators = NULL,
  indicator_sens_binary = FALSE,
  dsa_names = NULL,
  distributions = NULL,
  covariances = NULL
)
```

**IMPORTANT**: `sens` is **required** (no default). Pass `sens = NULL` explicitly for PSA-only models (no DSA/scenarios). The `.data` argument enables pipe chaining (`|>`).

### Basic usage: PSA only

```r
common_all_inputs <- input_block(
  base           = l_inputs[["base_value"]],
  psa            = pick_psa(l_inputs[["distribution"]], l_inputs[["n"]],
                            l_inputs[["dist_param_1"]], l_inputs[["dist_param_2"]]),
  sens           = NULL,
  names_out      = l_inputs[["parameter"]],
  psa_indicators = l_inputs[["psa_enabled"]]
) |> add_item(drc = 0.035, drq = 0.035)
```

### DSA: one-at-a-time sensitivity

```r
common_all_inputs <- input_block(
  base           = l_inputs[["base_value"]],
  psa            = pick_psa(l_inputs[["distribution"]], l_inputs[["n"]],
                            l_inputs[["dist_param_1"]], l_inputs[["dist_param_2"]]),
  sens           = l_inputs,
  names_out      = l_inputs[["parameter"]],
  psa_indicators = l_inputs[["psa_enabled"]],
  dsa_names      = c("dsa_low", "dsa_high")
)

results_dsa <- run_sim(
  ...,
  psa_bool         = FALSE,
  sensitivity_bool = TRUE
  # n_sensitivity auto-detected from input_block metadata
)
```

### Scenarios: all parameters change simultaneously

Column names NOT in `dsa_names` but passed via `sensitivity_names` in `run_sim()` → all parameters use their alternative value at once.

```r
results_scen <- run_sim(
  ...,
  psa_bool          = FALSE,
  sensitivity_bool  = TRUE,
  sensitivity_names = c("scenario_opt", "scenario_pess")
)
```

### Grouped DSA (covarying parameters)

Use `sens_indicators` with integer group IDs and `indicator_sens_binary = FALSE`:

```r
# sens_indicators = list(1, 1, 2, 2, 3)
# group 1: params 1-2 varied together
# group 2: params 3-4 varied together
# group 3: param 5 varied alone
input_block(
  ...,
  sens_indicators       = l_inputs[["correlation_group"]],
  indicator_sens_binary = FALSE,
  distributions         = l_inputs[["distribution"]],
  covariances           = l_inputs[["dist_param_2"]]
)
```

### Multiple blocks at different scope levels

Use `input_block()` at each level. The engine auto-computes DSA offsets across all blocks:

```r
i_sim <- input_block(base=..., psa=..., sens=..., names_out=..., dsa_names=...)
i_pat <- input_block(base=..., psa=..., sens=..., names_out=..., dsa_names=...)

results <- run_sim(
  common_all_inputs = i_sim,
  common_pt_inputs  = i_pat,
  sensitivity_bool  = TRUE
  # n_sensitivity = total across all blocks (auto-detected)
)
```

### Mixing with `add_item()`

`input_block()` and `add_item()` compose with `|>`. Variables from `input_block()` are available in subsequent `add_item()` blocks:

```r
common_all_inputs <- input_block(
  base = ..., psa = ..., sens = NULL, names_out = ...
) |> add_item(
  drc = 0.035,
  drq = 0.035,
  mort_vec = setNames(life_table$rate, life_table$age)
)
```

---

## `pick_psa()` distribution conventions [VERIFIED CONTRACT]

**Signature**: `pick_psa(f, ...)` where `f` is a vector of distribution function names and `...` are the parameter vectors (positional). NA values in parameter vectors are ignored, allowing mixed distributions with different numbers of arguments (e.g., `rnorm` needs 3 args, `rgengamma` needs 4 — pass NA for unused positions).

| Distribution | Function | dist_param_1 (a) | dist_param_2 (b) | Use for |
|-------------|----------|-------------------|-------------------|---------|
| Beta (by moments) | `rbeta_mse` | mean | SE | Utilities, probabilities (bounded 0-1) |
| Gamma (by moments) | `rgamma_mse` | mean | SE | Costs, rates (positive) |
| Log-normal | `rlnorm` | meanlog | sdlog | HRs (via `exp(rlnorm(...))`), skewed positives |
| Normal | `rnorm` | mean | sd | Unbounded parameters |
| Multivariate normal | `mvrnorm` | mean vector | covariance matrix | Correlated parameters |
| Dirichlet | `rdirichlet` | alpha vector | NULL | Multinomial probabilities |

### HR convention for PSA

Hazard ratios must be drawn on the log scale to prevent negative values:
```r
# In the parameter table:
# distribution = "rlnorm", dist_param_1 = log(HR), dist_param_2 = SE_log_HR
# The drawn value is already the HR (rlnorm returns positive values)
```

---

## Common mistakes [RECOMMENDED DEFAULT]

1. **Omitting `sens` in PSA-only models**: `sens` has no default — pass `sens = NULL` explicitly when not using DSA/scenarios. Omitting it causes a runtime error.
2. **Forgetting `dsa_names`**: without it, DSA columns are treated as scenarios (all params change at once).
3. **DSA values violating constraints**: utility > 1, negative HR, cost < 0.
4. **Grouped mode without `distributions` and `covariances`**: required arguments in grouped mode.
5. **Passing `sensitivity_names` for DSA with `input_block()`**: auto-detected — only pass for scenarios.
6. **Mismatched vector lengths**: all list entries in `l_inputs` must have the same length.
7. **`rlnorm` parameters on natural scale**: `dist_param_1` and `dist_param_2` must be on the LOG scale.

---

## `run_sim()` interaction with `input_block()` [VERIFIED CONTRACT]

| Argument | With `input_block()` | Without (manual) |
|----------|---------------------|------------------|
| `n_sensitivity` | Auto-detected | Must set manually |
| `sensitivity_names` (DSA) | Auto-detected from `dsa_names` | Must set manually |
| `sensitivity_names` (scenarios) | Must pass in `run_sim()` | Must pass in `run_sim()` |
| `sensitivity_inputs` | Not needed | Must build manually |
| `sensitivity_bool` | Set `TRUE` to activate | Set `TRUE` to activate |
| `psa_bool` | Set `TRUE` for PSA | Set `TRUE` for PSA |
