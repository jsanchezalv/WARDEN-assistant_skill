# Outcomes and discounting

## Outcome accumulation types [VERIFIED CONTRACT]

WARDEN supports three accumulation mechanisms for costs and utilities:

| Type | List argument | Behavior | Use for |
|------|--------------|----------|---------|
| Ongoing | util_ongoing_list / cost_ongoing_list | Accrued continuously between events, discounted | Annual drug costs, state utilities |
| Instant | util_instant_list / cost_instant_list | Accrued at point of event, one-off | AE costs, terminal care, event disutilities |
| Cycle | util_cycle_list / cost_cycle_list | Accrued per fixed cycle length | Periodic costs (annual monitoring) |

### Ongoing outcomes
- Set via q_default (utility) and c_default (cost) variables.
- Accumulate proportionally to time elapsed between events.
- Automatically discounted using drq (utility) and drc (cost).
- Update at each event to reflect the new state.

### Instant outcomes
- Set via variables declared in util_instant_list / cost_instant_list.
- Accumulate their value once at the event time, then auto-reset to 0.
- Discounted at the time of the event.

### Instant outcome units [VERIFIED CONTRACT]

Instant variables represent a TOTAL value accumulated at the event time — not a rate.
- `q_instant <- -0.05` means a one-off QALY loss of 0.05 (regardless of episode duration).
- For short-duration episodes, the modeler must time-weight: `q_instant <- -disutil_rate * duration_years`
  Example: 2-day migraine at disutility 0.45 → `q_instant <- -0.45 * (2/365.25)`
- For permanent one-off losses (amputation, stroke sequelae applied once), use the total decrement directly.

The engine does NOT apply any internal time-weighting to instant variables. The modeler is responsible for converting disutility rates into total QALY losses when the episode has a defined duration.

### Instant outcome reset behavior [VERIFIED CONTRACT]

The engine resets instant variables to 0 after accumulating them at each event. You do NOT need to manually reset them. Only set instant variables in reactions where they apply; they will be 0 at all other events by default.

If you initialize instant variables (e.g., `c_instant <- 0` in unique_pt_inputs), this establishes the variable in the accumulation list. The initial value is not accumulated — only values set at event reactions are.

### Cycle outcomes
- Require companion variables: {name}_cycle_l (cycle length) and {name}_cycle_starttime (start time).
- Optional: _max_cycles to cap the number of cycles.
- Less common in DES models — prefer ongoing accumulation where possible.

## adj_val() [VERIFIED CONTRACT]

### adj_val(curtime, nexttime, by, expression, discount=NULL, vectorized_f=FALSE)
Compute a time-weighted adjustment factor for ongoing values that change with time (e.g., age-dependent utility). Returns a scalar multiplier.

- curtime: start of interval
- nexttime: end of interval
- by: step size for evaluation (e.g., 1 for annual)
- expression: R expression using .time as the time variable
- discount: discount rate (NULL = none; pass drq for utilities, drc for costs)
- vectorized_f: if TRUE, evaluates expression once with .time as a vector (faster)

### Forward accumulation (default, unconstrained models) [VERIFIED CONTRACT]

With accum_backwards=FALSE (default): at each event, set q_default to the value that accrues GOING FORWARD until the next event.

```r
adj_factor <- adj_val(curtime, next_event()$time, by=1,
                      u_age[min(100, floor(.time + baseline_age))],
                      discount=drq)
q_default <- u_base * adj_factor
```

next_event()$time is valid here because in unconstrained models, no external event will interrupt.

### Backward accumulation (constrained models) [VERIFIED CONTRACT]

With accum_backwards=TRUE: at each event, set q_default/c_default to the value for the state the patient is ENTERING. This value persists until the next event fires, at which point the engine accumulates (prevtime, curtime) using whatever value was set at the PREVIOUS event.

In other words: the value you set NOW will be applied to the NEXT interval (from curtime to the next event time). Both boundaries of the accumulation interval are known with certainty when the next event fires. Required for constrained models where queue events can pre-empt.

```r
# At each event, set the value for the state being ENTERED:
adj_factor <- adj_val(prevtime, curtime, by=1,
                      u_age[min(100, floor(.time + baseline_age))],
                      discount=drq, vectorized_f=TRUE)
q_default <- u_base * adj_factor
```

Note: `adj_val(prevtime, curtime, ...)` computes the time-weighted factor for the interval that just elapsed, which is correct because the value set at the previous event was the one accrued over that interval.

### Accumulation order [VERIFIED CONTRACT]

In backward accumulation, the engine processes the reaction FIRST, then accumulates (prevtime, curtime) using the values set during the reaction.

The mental model: at each event you set the value for the state the patient is entering. The engine then looks at what value was set at the PREVIOUS event and applies it to the interval that just elapsed. In practice, because the reaction runs first, the value you set NOW is what gets accumulated for the interval (prevtime, curtime):
- Setting `q_default <- 0` at death: the engine accumulates 0 for the final interval (correct — dead patients accrue nothing).
- Setting `q_default <- util.pps` at progression: the engine accumulates `util.pps` for the interval from prevtime to curtime.

The value then persists and will be used for the NEXT interval when the next event fires.

Verified via `run_sim()` .Rd ("the current value is applied until the previous update") and `adj_val()` .Rd note ("compute `adj_val(prevtime, curtime, ...)` at each event reaction").

## Forward vs backward: when to use which [VERIFIED CONTRACT]

| Mode | run_sim() setting | adj_val pattern | When to use |
|------|------------------|-----------------|-------------|
| Forward (default) | accum_backwards=FALSE | adj_val(curtime, next_event()$time, ...) | Standard unconstrained models |
| Backward | accum_backwards=TRUE | adj_val(prevtime, curtime, ...) | Resource-constrained models, any model where events can be pre-empted |

Performance: no runtime cost difference. Choose based on correctness.

CRITICAL: Never use next_event()$time in constrained models. In resource-constrained simulations, another patient's resource release can fire before the predicted next event, making next_event()$time unreliable.

## vectorized_f optimization [VERIFIED CONTRACT]

When the expression inside adj_val() supports vector .time input, pass vectorized_f=TRUE:
```r
adj <- adj_val(prevtime, curtime, by=1,
               age_adj[pmin(100L, as.integer(.time + baseline_age))],
               discount=drq, vectorized_f=TRUE)
```

The expression receives a vector of time points and must return a vector of the same length. Avoids internal per-step looping.

## Discount rates [VERIFIED CONTRACT]

- Default: drc=0.03 (costs), drq=0.03 (QALYs) if not set.
- Override by setting drc and drq in common_all_inputs.
- See references/hta_conventions.md for body-specific rates.

## other_ongoing_list / other_instant_list [VERIFIED CONTRACT]

These accumulation lists track non-cost, non-utility outcomes using the same engine mechanics:
- `other_ongoing_list`: time-weighted accumulation between events (like cost_ongoing_list)
- `other_instant_list`: one-off accumulation at event times (like cost_instant_list)

Both are discounted using `drc` (cost discount rate) by default.

**Use cases**: bed-days, wait-times as accumulated quantities, resource utilization hours, count-based metrics where engine-managed time-weighting is needed.

**When to use `input_out` instead**: when you need raw values at each event (not accumulated/discounted). `input_out` exports the current value of a variable into the IPD data frame at each event. Use it for flags, counters, timestamps, or any value where accumulation would be meaningless.

| Need | Mechanism |
|------|-----------|
| Time-weighted accumulated outcome (discounted) | `other_ongoing_list` / `other_instant_list` |
| Raw value snapshot at each event (for post-processing) | `input_out` |
| Event count (increment a counter in reactions) | `input_out` with counter variable |

## Internal discounting functions [VERIFIED CONTRACT]
Available but not normally called directly:
- disc_cycle(value, time, dr) / disc_cycle_v()
- disc_instant(value, time, dr)
- disc_ongoing(value, from, to, dr)
