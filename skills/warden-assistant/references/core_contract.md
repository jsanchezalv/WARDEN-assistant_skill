# Core simulation contract

## Package overview [VERIFIED CONTRACT]
- WARDEN (v2.0.6) runs a nested loop: per sensitivity → per simulation → per patient → per arm → while curtime < Inf.
- All inputs use delayed execution — expressions stored as lists, evaluated at the right scope level.
- The C++ event queue processes events in time order; ties broken by declaration order in add_tte(..., evts=).
- Default discount rates: drc = 0.03 (costs), drq = 0.03 (QALYs) if not set in inputs.

## Context variables (available inside add_reactevt blocks) [VERIFIED CONTRACT]

| Variable | Type | Description |
|----------|------|-------------|
| curtime | numeric | Current event time, set to Inf to terminate |
| prevtime | numeric | Time of previous event |
| evt | character | Current event name |
| arm | character | Current arm |
| i | integer | Patient index |
| simulation | integer | Simulation index 1 to n_sim |
| sens | integer | Sensitivity index |
| cur_evtlist | XPtr | C++ queue pointer - do not manipulate |
| npats | integer | Total patients |
| psa_bool | logical | PSA active |
| sensitivity_bool | logical | DSA/scenario active |
| sens_name_used | character | Current sensitivity column name |

## run_sim() [VERIFIED CONTRACT]

Full signature:

```r
run_sim(
  arm_list = c("int", "noint"),
  sensitivity_inputs = NULL,
  common_all_inputs = NULL,
  common_pt_inputs = NULL,
  unique_pt_inputs = NULL,
  init_event_list = NULL,
  evt_react_list = evt_react_list,
  util_ongoing_list = NULL,
  util_instant_list = NULL,
  util_cycle_list = NULL,
  cost_ongoing_list = NULL,
  cost_instant_list = NULL,
  cost_cycle_list = NULL,
  other_ongoing_list = NULL,
  other_instant_list = NULL,
  npats = 500,
  n_sim = 1,
  psa_bool = NULL,
  sensitivity_bool = FALSE,
  sensitivity_names = NULL,
  n_sensitivity = 1,
  input_out = character(),
  ipd = 1,
  constrained = FALSE,
  timed_freq = NULL,
  debug = FALSE,
  accum_backwards = FALSE,
  continue_on_error = FALSE,
  seed = NULL
)
```

Key arguments explained:
- `psa_bool`: flag passed into model; does NOT auto-draw. Wire distributions in inputs.
- `n_sim > 1` with `psa_bool=TRUE` → PSA. Each sim draws fresh parameters.
- `sensitivity_names`: column names for DSA/scenarios.
- `n_sensitivity`: auto-detected with `input_block()`.
- `input_out`: character vector of item names to export in IPD.
- `ipd=1`: full IPD; `ipd=2`: aggregated; `ipd=0`: no IPD (fastest for PSA).
- `constrained=TRUE`: enables shared resource simulation.
- `accum_backwards=TRUE`: backward accumulation (required for constrained).
- `seed`: set explicitly for reproducibility. WARDEN internally computes `seed * (simulation * 1007 + i * 349)` which must fit in int32. Safe default: seed = 123. For npats ≤ 1000, n_sim ≤ 100: seed ≤ 4000.

Protected variable names (do not use as input names):
arm, arm_list, categories_for_export, cur_evtlist, curtime, evt, i, prevtime, sens, simulation, sens_name_used, list_env, uc_lists, npats, ipd

## run_sim_parallel() [VERIFIED CONTRACT]
- Identical signature to `run_sim()`.
- Runs simulations in parallel using future + doFuture.
- Requires `future::plan(multisession)` before calling.
- Do NOT use with `debug=TRUE`.

## Result output structure [VERIFIED CONTRACT]

`run_sim()` returns: `list[[sensitivity_index]][[simulation_index]]`

Each element contains (from `names(results[[1]][[1]])`):
- `$sensitivity_name` — which sensitivity this is (character)
- `$arm_list` — arm names (character vector)
- `$total_lys`, `$total_qalys`, `$total_costs` — named numeric vectors by arm
- `$total_lys_undisc`, `$total_qalys_undisc`, `$total_costs_undisc` — undiscounted
- `$c_default`, `$c_default_undisc` — per-category cost breakdown (named by arm)
- `$q_default`, `$q_default_undisc` — per-category QALY breakdown (named by arm)
- `$merged_df` — IPD data frame if `ipd=1` or `ipd=2`; list with simulation/sensitivity IDs otherwise

### merged_df structure [VERIFIED CONTRACT]

With `ipd=1` (full IPD): one row per EVENT per patient per arm. NOT one row per patient.

Columns include:
- `pat_id` — patient index (1 to npats)
- `arm` — arm name
- `evtname` — name of the event that fired
- `evttime` — time the event fired
- `prevtime` — time of the previous event for this patient
- All variables listed in `input_out` (their values at the time of the event)

To extract per-patient summaries (e.g., total survival), filter to the terminal event:
```r
ipd <- results[[1]][[1]]$merged_df
patient_os <- ipd[ipd$evtname == "death", c("pat_id", "arm", "evttime")]
```

With `ipd=2` (aggregated): summarized output per patient (one row per patient-arm).

With `ipd=0`: `merged_df` is a minimal list with simulation and sensitivity identifiers only (no patient-level data). Use for PSA production runs to avoid large data frames.

NOTE: Incremental results (`dcosts`, `dqalys`, `ICER`, `ICUR`, `INMB`) are NOT in the raw output — they are computed by the summary functions (`summary_results_det`, `summary_results_sim`, `summary_results_sens`). Default WTP = 50,000 in those functions.

## Output summary functions [VERIFIED CONTRACT]
- `summary_results_det(out, arm=NULL, wtp=50000, sens=1, sim=1)` — deterministic summary. Input: any nesting level (auto-detected). `sens` and `sim` select which sensitivity/simulation when passed the full results object.
- `summary_results_sim(out, arm=NULL, wtp=50000, sens=1)` — aggregates PSA results. Input: any nesting level (auto-detected). `sens` selects which sensitivity analysis.
- `summary_results_sens(out, arm=NULL, wtp=50000)` — aggregates across sensitivity analyses. Input: full results list.
- `ceac_des(wtp, results, interventions=NULL, sensitivity_used=1)` — cost-effectiveness acceptability curve. NOTE: first arg is the WTP vector, not results.
- `evpi_des(wtp, results, interventions=NULL, sensitivity_used=1)` — Expected Value of Perfect Information. NOTE: first arg is the WTP vector, not results.

All summary functions auto-detect the nesting level of the input. You can pass `results`, `results[[1]]`, or `results[[1]][[1]]` — the function will unwrap as needed.

### print.warden_results(x, ...) [VERIFIED CONTRACT]
Printing the results object shows: number of sensitivity analyses, number of simulations, arm names, and hints for which summary function to call.

## Input layer functions [VERIFIED CONTRACT]

### add_item(.data=NULL, ..., input)
Stores a delayed-execution expression. Can be chained with `|>`. Items defined earlier available to later ones. Used for all four input levels.
- .data: optional existing block for pipe chaining
- ...: named args become assignments (`name <- expr`); unnamed args are spliced raw
- input: optional expression block (alternative to `...` — e.g., `add_item(input = { x <- 5 })`)

Note: Items reset after each patient. Modifications inside event reactions persist only for that patient-arm.

### pick_val_v()
Lower-level input selector. Usually not needed when using `input_block()`.

### pick_psa(f, ...)
Calls each distribution function with given arguments. Returns list of one draw per parameter.
- f: string or vector of distribution function names (e.g., `"rnorm"`, `"rbeta_mse"`)
- ...: parameters passed to each function (e.g., n, mean/a, sd/b). NA values are ignored, allowing mixed distributions with different numbers of parameters.

## Actual function signatures [VERIFIED CONTRACT]

These are the verbatim R function signatures. Use to validate generated code.

```r
# From args(WARDEN::run_sim):
function(arm_list = c("int", "noint"), sensitivity_inputs = NULL,
         common_all_inputs = NULL, common_pt_inputs = NULL,
         unique_pt_inputs = NULL, init_event_list = NULL,
         evt_react_list = evt_react_list, util_ongoing_list = NULL,
         util_instant_list = NULL, util_cycle_list = NULL,
         cost_ongoing_list = NULL, cost_instant_list = NULL,
         cost_cycle_list = NULL, other_ongoing_list = NULL,
         other_instant_list = NULL, npats = 500, n_sim = 1,
         psa_bool = NULL, sensitivity_bool = FALSE,
         sensitivity_names = NULL, n_sensitivity = 1,
         input_out = character(), ipd = 1, constrained = FALSE,
         timed_freq = NULL, debug = FALSE, accum_backwards = FALSE,
         continue_on_error = FALSE, seed = NULL)

# From args(WARDEN::add_tte):
function(.data = NULL, arm, evts, other_inp = NULL, input)
#         ^pipe        ^REQUIRED ^REQUIRED(char vec) ^optional ^REQUIRED(expr)

# From args(WARDEN::add_reactevt):
function(.data = NULL, name_evt, input)
#         ^pipe        ^REQUIRED ^REQUIRED(expr)
# CRITICAL: Always pass name_evt as a NAMED argument.
# Positional: add_reactevt("evt", input={}) maps "evt" to .data, NOT name_evt → FAILS.
# Correct:   add_reactevt(name_evt = "evt", input = {...})
# Piped calls work positionally (pipe fills .data), but use name_evt = for safety.
# NEW in 2.0.6: errors immediately if .data is a character string (catches positional trap).

# From args(WARDEN::add_item):
function(.data = NULL, ..., input)
#         ^pipe        ^named/unnamed args ^optional(expr)

# From args(WARDEN::input_block):
function(.data = NULL, base, psa, sens, names_out, psa_indicators = NULL,
         sens_indicators = NULL, indicator_sens_binary = FALSE,
         dsa_names = NULL, distributions = NULL, covariances = NULL)
#         ^pipe     ^REQ  ^REQ ^REQ  ^REQ      ^optional...

# From args(WARDEN::modify_event):
function(events, create_if_missing = TRUE, ptr, patient_id)
#        ^REQUIRED(named vec)              ^default:cur_evtlist ^default:i

# From args(WARDEN::modify_item):
# DEPRECATED in 2.0.6 — throws lifecycle::deprecate_stop()
# Use direct assignment instead: fl.prog <- 1L

# From args(WARDEN::modify_item_seq):
# DEPRECATED in 2.0.6 — throws lifecycle::deprecate_stop()
# Use direct assignment instead

# From args(WARDEN::seize):
function(resource, amount = 1L, priority = 1L, ...)
#        ^REQUIRED   ^default 1   ^NEW in 2.0.6 (lower = higher priority)
# Errors if passed seize_all-specific args (accum_queue, force_unblock, policy)

# From args(WARDEN::random_stream):
function(stream_size = 100, strict = FALSE)
#                            ^NEW in 2.0.6: TRUE throws on exhaustion

# From args(WARDEN::waning_hr):
function(base_hr, time_on_tx, start, duration, type = "linear")
#        ^HR<1 = benefit  ^time since tx start  ^waning onset  ^waning period
# type: "linear", "exponential", "instant"
# Returns: effective HR at time_on_tx

# From args(WARDEN::draw_categorical):
function(luck, probs)
#        ^uniform(0,1)  ^numeric vector (auto-normalized to sum 1)
# Returns: 1-based integer index

# From args(WARDEN::qcategorical):
function(p, probs)
# Alias for draw_categorical(luck = p, probs = probs)

# From args(WARDEN::scale_remaining_time):
function(event_name, hr)
# Reads curtime, cur_evtlist, i from parent frame
# Returns: curtime + (event_time - curtime) / hr

# From args(WARDEN::validate_model):
function(arm_list, init_event_list, evt_react_list,
         util_ongoing_list, util_instant_list, util_cycle_list,
         cost_ongoing_list, cost_instant_list, cost_cycle_list,
         other_ongoing_list, other_instant_list,
         npats, n_sim, psa_bool, seed)
# Returns: invisibly TRUE. Prints [PASS]/[WARN] or stops on error.
```

## Model utility functions [VERIFIED CONTRACT]
- `extract_from_reactions(evt_react_list)` — returns data frame of assignments and event modifications.
- `replicate_profiles(profiles, replications, probabilities=NULL, replacement=TRUE, seed_used=NULL)` — replicate patient profiles for heterogeneous populations. `profiles` is a data frame of patient characteristics; `replications` is the number of patients to generate; `probabilities` weights each profile row; `replacement=TRUE` allows sampling with replacement; `seed_used` for reproducibility.

## HTA utility functions (new in 2.0.6) [VERIFIED CONTRACT]

### waning_hr(base_hr, time_on_tx, start, duration, type="linear")
Compute effective hazard ratio accounting for treatment waning.
- Returns `base_hr` when `time_on_tx <= start` (full effect)
- Returns `1.0` when `time_on_tx >= start + duration` or `type == "instant"` (no effect)
- Between: interpolates based on `type` ("linear", "exponential", "instant")
- Use inside event reactions: `effective_hr <- waning_hr(HR_base, curtime - tx_start, waning_start, waning_duration, "linear")`

### draw_categorical(luck, probs) / qcategorical(p, probs)
Draw a 1-based integer category index from a vector of probabilities.
- `luck` / `p`: uniform(0,1) draw
- `probs`: numeric vector of probabilities (auto-normalized to sum 1; all must be >= 0)
- Returns: integer 1 to `length(probs)`
- Use instead of manual `findInterval(luck, cumsum(probs)) + 1L`

### scale_remaining_time(event_name, hr)
Scale the remaining time to a scheduled event by a hazard ratio. Call inside event reactions.
- Reads `curtime`, `cur_evtlist`, `i` from the calling environment (parent frame)
- Computes: `curtime + (event_time - curtime) / hr`
- Returns: new absolute event time
- Use instead of manual `old <- get_event("death"); new <- curtime + (old - curtime) / hr`

### validate_model(...)
Static pre-flight validation. Call before `run_sim()` to catch configuration errors early.
- Checks: arm_list validity, event/reaction coverage, seed overflow, dimension sanity, PSA warning
- Prints `[PASS]`/`[WARN]` per check; stops on blocking errors
- Returns `TRUE` invisibly if all checks pass
