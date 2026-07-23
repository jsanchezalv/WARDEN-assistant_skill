# Supported WARDEN versions

## Current verified release

| Field | Value |
|-------|-------|
| Package | WARDEN |
| Version | 2.0.6 |
| Verification date | 2026-07-23 |
| Verification source | Official package documentation + source code |
| R compatibility | >= 4.1.0 |
| Repository | https://github.com/jsanchezalv/WARDEN |

## High-risk semantic contracts

Each entry records whether a behavior has been confirmed against the official WARDEN 2.0.6 documentation/source, or still requires an executable engine test.

### Resource cleanup at terminal events [VERIFIED CONTRACT]

- `release_all(resources, resume_event, amounts=NULL)` purges queue entries for resources the patient is NOT using. This is the correct death-event cleanup for multi-resource models.
- `release_all_if_using(resources, resume_event, amounts=NULL)` does nothing if the patient is not using ALL listed resources. It does NOT purge queue entries. Use for non-terminal transitions only.
- Single-resource terminal: either function works (a queued dead patient with `curtime=Inf` is harmless since the engine skips events for terminated patients).
- Multi-resource terminal: use `release_all()` to prevent dead patients from remaining in queues.

### `modify_event()` default behavior [VERIFIED CONTRACT]

- `create_if_missing=TRUE` is the default. Modifying a non-existent event creates it rather than erroring.
- With `create_if_missing=FALSE`, modifying a non-existent event is a runtime error.

### `get_event()` on missing events [VERIFIED CONTRACT]

- Returns `Inf` when the event is not in the queue.
- Does not error. Code relying on `get_event()` returning Inf for absent events is valid.

### `qtimecov()` return value with `start_time` [VERIFIED CONTRACT]

- The official documentation confirms that `$tte` is an absolute event time when `start_time` is provided. There is no need to add `curtime` to the result.
- The .Rd states: "When an intervening event occurs (e.g., at `time_change`), you call `qtimecov` with `max_time = time_change`, then call again with `luck = a$luck, start_time = a$tte` to continue from that point with a new parameter function."
- Correct pattern:
  ```r
  result <- qtimecov(luck=luck_remaining, a_fun=rate_fn, dist="exp",
                     start_time=curtime, max_time=100)
  new_death_time <- result$tte  # absolute, NOT curtime + result$tte
  ```

### Forward and backward accumulation order [VERIFIED CONTRACT]

- In backward accumulation (`accum_backwards=TRUE`), the engine processes the reaction FIRST, then accumulates the interval `(prevtime, curtime)` using the values set during the reaction.
- This means values of `q_default` and `c_default` set in the current reaction apply to the interval that just elapsed.
- **Implication**: setting `q_default <- 0` at death accumulates zero for the final interval (correct behavior).
- **Verification**: the `adj_val` .Rd note states: "In resource-constrained models [...] use `accum_backwards = TRUE` in `run_sim()` and compute `adj_val(prevtime, curtime, ...)` at each event reaction. This ensures both time boundaries are known."
- The `run_sim()` .Rd confirms: "the current value is applied until the previous update" for backward mode.

### `random_stream()` exhaustion [VERIFIED CONTRACT]

- Default behavior (`strict=FALSE`): when all pre-generated draws are consumed, the stream auto-regenerates with a warning.
- With `strict=TRUE`: exhaustion throws an error immediately.
- **Recommendation**: always allocate a stream larger than the expected maximum draws per patient. Use `strict=TRUE` in production models to catch under-sized streams early.

### Self-rescheduling after event fires [VERIFIED CONTRACT]

- Official documentation confirms: "If an event occurs, then a new one with the same name can be set" (from `modify_event.Rd`).
- When an event fires, it is popped from the queue. Calling `modify_event(c("X" = time))` inside X's own reaction re-inserts it at the new time. This IS valid.
- Both `modify_event()` and `new_event()` can set a future instance with the same name after firing.
- This enables recurring event patterns (AEs, periodic administrations).

### Instant-cost initialization and reset [VERIFIED CONTRACT]

- Variables in `cost_instant_list` or `util_instant_list` accumulate their value at the event time, then auto-reset to 0.
- The engine resets instant variables to 0 after each event's accumulation. You do NOT need to manually reset them.
- Only set instant variables in reactions where they apply; they will be 0 at all other events by default.

### Resource cloning across arms [VERIFIED CONTRACT]

- Resources defined in `common_all_inputs` are shared within an arm but independent across arms.
- Each arm gets its own copy of the resource — patients in arm "int" do not compete with patients in arm "ref" for the same pool.
- To model a shared resource across arms, define it at a level that persists across arms (not currently supported without workaround).

### Serial vs parallel seed reproducibility [VERIFIED CONTRACT]

- `run_sim()` and `run_sim_parallel()` should produce identical results given the same `seed`.
- Each simulation draws its own random state from the master seed.
- `run_sim_parallel()` requires `future::plan(multisession)` set before calling.

## Known compatibility caveats

- WARDEN 2.0.6 requires R >= 4.1.0 for the native pipe operator (`|>`) used in examples.
- The `future` package is required only for `run_sim_parallel()`.
- `flexsurv` is required only when using `draw_tte()` with parametric distributions beyond exponential.
- `lifecycle` is a dependency (used for deprecation warnings/errors).

## New in 2.0.6

### New utility functions
- `waning_hr(base_hr, time_on_tx, start, duration, type)` — compute effective HR with treatment waning
- `draw_categorical(luck, probs)` / `qcategorical(p, probs)` — categorical draw from uniform
- `scale_remaining_time(event_name, hr)` — scale remaining time to an event by a hazard ratio
- `validate_model(...)` — static pre-flight model validation

### API changes
- `seize(resource, amount=1L, priority=1L, ...)` — now accepts priority directly
- `random_stream(stream_size=100, strict=FALSE)` — new `strict` parameter
- `summary_results_det(out, arm=NULL, wtp=50000, sens=1, sim=1)` — new `sens`, `sim` args
- `summary_results_sim(out, arm=NULL, wtp=50000, sens=1)` — new `sens` arg; auto-detects nesting
- `add_reactevt(.data=NULL, name_evt, input)` — errors if `.data` is a character string
- `print.warden_results(x, ...)` — print method for result objects

### Deprecated (throw error)
- `modify_item()` — use direct assignment instead
- `modify_item_seq()` — use direct assignment instead

## Remaining unverified items

No items remain unverified. All contracts have been confirmed against 2.0.6 source code.

## Maintenance protocol

When a new WARDEN version is released:
1. Check the changelog for API changes.
2. Re-verify any `[UNVERIFIED]` contracts that may now have documentation.
3. Run the testthat verification suite against the new version.
4. Update the version and date in this file.
5. Do not silently assume backward compatibility.
