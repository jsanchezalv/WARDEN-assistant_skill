# Events and time-to-event

## Event setup [VERIFIED CONTRACT]

### add_tte(.data=NULL, arm, evts, other_inp=NULL, input)
Defines initial time-to-event for one or more arms.
- .data: optional existing event list for pipe chaining (`|>`)
- arm: **required** — character vector of arm names (must match `arm_list` in `run_sim()`)
- evts: **required** — character vector of event names. ORDER DETERMINES TIE-BREAKING PRIORITY.
- other_inp: character vector of intermediate objects to store (not events)
- input: **required** — expression evaluated per patient-arm. Events not assigned default to Inf.

```r
init_event_list <- add_tte(
  arm  = c("int","noint"),
  evts = c("start","progression","death"),
  input = {
    start       <- 0
    progression <- draw_tte(1, "weibull", coef1=shape, coef2=log(scale),
                            beta_tx = ifelse(arm=="int", HR, 1))
    death       <- draw_tte(1, "lnorm", coef1=os_mu, coef2=os_sigma)
  }
) |> add_tte(arm="int", evts=c("ae"), input={ ae <- Inf })
```

### add_reactevt(.data=NULL, name_evt, input)
Defines reaction when an event fires. Chained with `|>`.
- .data: optional existing reaction list for pipe chaining
- name_evt: **required** — name of the event whose reaction is being defined
- input: **required** — expression block defining what happens at the event

CRITICAL: Always use `name_evt =` as a NAMED argument. Positional matching maps a bare string to `.data` (first arg), NOT `name_evt`. This causes silent failure. Piped calls fill `.data` via the pipe so the string goes to `name_evt` positionally, but always using the named form prevents bugs:
```r
# WRONG (maps "arrival" to .data):
add_reactevt("arrival", input = {...})
# CORRECT:
add_reactevt(name_evt = "arrival", input = {...})
# ALSO CORRECT (pipe fills .data, "arrival" goes to name_evt positionally):
prev |> add_reactevt("arrival", input = {...})
```

```r
evt_react_list <-
  add_reactevt(name_evt = "start",       input = { q_default <- util.pfs }) |>
  add_reactevt(name_evt = "progression", input = {
    q_default <- util.pps
    modify_event(c("death" = curtime + new_os_draw))
  }) |>
  add_reactevt(name_evt = "death",       input = { curtime <- Inf })
```

## Event manipulation functions (inside add_reactevt) [VERIFIED CONTRACT]

### modify_event(events, create_if_missing=TRUE, ptr, patient_id)
Change time of events. Named vector: c("event_name" = new_time).
- events: named numeric vector (or list) — names are event types, values are new times
- create_if_missing=TRUE (DEFAULT): creates event if it doesn't exist.
- create_if_missing=FALSE: errors if event doesn't exist.
- ptr: event queue pointer (defaults to `cur_evtlist`)
- patient_id: patient ID (defaults to `i`)
- Batch all modifications into one call for performance.

### new_event(events, ptr, patient_id)
Add new events to the queue. Named numeric vector: c("event_name" = time).
- events: named numeric vector (or list) — names are event types, values are times
- ptr: event queue pointer (defaults to `cur_evtlist`)
- patient_id: patient ID (defaults to `i`)
- Only one event per event type at a time.

### remove_event(events, ptr, patient_id)
Remove one or more events from the queue entirely (not the same as setting to Inf).
- events: character vector of event names to remove
- ptr: event queue pointer (defaults to `cur_evtlist`)
- patient_id: patient ID (defaults to `i`)
- NOTE: this removes the event from the queue. `modify_event(c("name" = Inf))` keeps it in the queue at time Inf — use that if you want `has_event()` to still find it.

### get_event(event_name, ptr, patient_id)
Returns current scheduled time of a named event. Returns Inf if not in queue (does NOT error).
- ptr: event queue pointer (defaults to `cur_evtlist`)
- patient_id: patient ID (defaults to `i`)

### has_event(event_name, ptr, patient_id, exclude_inf=FALSE)
Returns TRUE/FALSE whether event exists in queue.
- exclude_inf: if TRUE, events at time Inf are not counted (returns FALSE for them)
- Default FALSE: events at Inf ARE counted as existing

### modify_item() / modify_item_seq() [DEPRECATED — removed in 2.0.6]

Both functions throw `lifecycle::deprecate_stop()` in WARDEN >= 2.0.6. Use direct assignment:
```r
fl.prog   <- 1L
c_default <- 5000
q_default <- util.pps
```

Direct assignment uses standard R sequential evaluation and is the only supported method for modifying item values inside event reactions.

### Self-rescheduling [VERIFIED CONTRACT]

When an event fires, it is POPPED from the queue before its reaction executes. This means:
- Calling `modify_event(c("X" = future_time))` inside event X's own reaction IS VALID — it re-inserts X at the new time.
- Calling `new_event(c("X" = future_time))` from the same reaction is ALSO valid (creates a new queue entry).
- Both patterns enable recurring events (repeated AEs, periodic administrations, treatment cycles).

Use `modify_event` for pre-declared events (those in `add_tte(evts=...)`). Use `new_event` only for event types not pre-declared.

**Recurring event pattern (preferred — modify_event from same event reaction):**
```r
# The event is pre-declared in add_tte with initial time.
# In its own reaction, schedule the NEXT occurrence:
add_reactevt(name_evt = "ae", input = {
  c_instant <- cost.ae
  # Schedule next AE — modify_event works here because "ae" has ALREADY FIRED
  # and is no longer in the queue (it's the current event being processed)
  next_ae <- curtime + qexp(rnd_stream$draw_n(), rate_ae)
  if (next_ae < get_event("death")) {
    modify_event(c("ae" = next_ae))
  }
})
```

**Alternative with new_event() (for events NOT pre-declared in add_tte):**
```r
add_reactevt(name_evt = "progression", input = {
  # Create a new event type that wasn't in the original evts vector
  new_event(c("treatment_review" = curtime + 0.5))
})
```

### next_event(n=1, ptr)
Returns list of next n events across ALL patients in shared queue (constrained engine).
- In unconstrained mode: equivalent to next_event_pt().
- WARNING: next_event()$time is unreliable in constrained models (queue events can pre-empt).

### next_event_pt(n=1, ptr, patient_id)
Returns list of next n events for current patient only.
- NOT safe as time boundary in constrained models.

### queue_empty() / queue_size()
Check queue state.

## Time-to-event drawing functions [VERIFIED CONTRACT]

### draw_tte(n_chosen, dist, coef1=NULL, coef2=NULL, coef3=NULL, ..., beta_tx=1, seed=NULL)
Draw TTE from parametric distribution with optional treatment effect.
- n_chosen: number of observations to draw
- dist: "exp", "weibull", "lnorm", "norm", "mvnorm", "llogis", "gamma", "gompertz", "weibullPH", "gengamma", "beta", "poisgamma"
- coef1, coef2, coef3: distribution parameters as in flexsurvreg coef() output. For "poisgamma": coef1=rate, coef2=theta.
- beta_tx: treatment effect applied to scale/rate parameter (e.g., HR for exponential). Default 1. Pass HR directly, not its log. Not used for "poisgamma" or "beta".
- seed: integer seed for reproducibility
- ...: additional distribution-specific arguments (e.g., `return_ind_rate` for poisgamma, `obs_time` for poisgamma)

CRITICAL: For Weibull, coef2 is log(scale), not scale directly. For lnorm, coef1=meanlog, coef2=sdlog.

### Conditional quantile functions [VERIFIED CONTRACT]
qcond_exp(p, rate, lower_bound=0), qcond_weibull(), qcond_lnorm(), qcond_gamma(), qcond_llogis(), qcond_norm(), qcond_gompertz(), qcond_weibullPH()

Draw TTE conditional on survival to lower_bound. Use with pre-drawn uniform luck values:
```r
common_pt_inputs <- add_item(luck = runif(1))
death <- qcond_exp(luck, rate = bg_mort_rate, lower_bound = 0)
```

### rcond_gompertz(n, shape, rate, lower_bound=0) / rcond_gompertz_lu(...)
Random draws from conditional Gompertz (background mortality by age).

### qtimecov(luck, a_fun, b_fun=NULL, dist="exp", dt=0.1, max_time=100, start_time=0) [VERIFIED CONTRACT]
Compute TTE with time-varying hazard parameters. Avoids cycles.
- luck: pre-drawn uniform(0,1)
- a_fun: function of .time returning first parameter (rate, shape, meanlog)
- b_fun: function of .time for second parameter (scale, sdlog). NULL for 1-param dists.
- dist: "exp", "gamma", "lnorm", "norm", "weibull", "llogis", "gompertz"
- dt: time step (smaller = more accurate, slower). Default 0.1.
- max_time: maximum allowed event time. Default 100.
- start_time: time to use as starting point of reference (e.g., curtime). Default 0.
- Returns list: `$tte` (time to event) and `$luck` (residual luck for chaining)

The purpose is to avoid cycle events whose only scope is updating time-dependent variables and re-evaluating a TTE. Call it at start and when an intervening event impacts a variable.

Simple usage:
```r
death <- qtimecov(luck=luck, a_fun=\(.time) base_rate * exp(0.1 * (.time + bs_age)),
                  dist="exp", dt=1)$tte
```

Luck-chaining for mid-simulation recalculation [VERIFIED CONTRACT]:

CRITICAL WARNING — LUCK-CHAINING CONSTRAINT:
Luck-chaining ONLY works when you interrupt the integration BEFORE the event fires
(i.e., `max_time < $tte`, so `$tte == max_time` — the event was censored, not observed).
If the event fires naturally (`$tte < max_time`), the residual `$luck` is effectively 0.
Reusing near-zero luck will cause the event to fire immediately after any recalculation,
producing clinically nonsensical results (e.g., patients dying instantly after an acute event).

**Safe pattern** — interrupt at curtime, then continue with new hazard:
```r
# In add_tte (initial draw):
death <- qtimecov(luck=luck_os, a_fun=rate_fn, dist="exp", dt=1)$tte

# In event reaction (e.g., post-MI, need to accelerate death):
# Step 1: re-run to current time to get residual luck (event hasn't fired yet, so this is safe)
result <- qtimecov(luck=luck_os, a_fun=rate_fn, dist="exp",
                   start_time=0, max_time=curtime)
# Step 2: continue with new hazard from curtime onward
remaining <- qtimecov(luck=result$luck, a_fun=new_rate_fn, dist="exp",
                      start_time=curtime, max_time=100)
new_death_time <- remaining$tte  # absolute time, do NOT add curtime
modify_event(c("death" = new_death_time))
```

**PREFERRED SIMPLER ALTERNATIVE** — `scale_remaining_time()` (new in 2.0.6, no luck-chaining needed):
```r
# In event reaction (e.g., post-MI, HR applied to remaining life):
new_death <- scale_remaining_time("death", hr.death.post_event)
modify_event(c("death" = new_death))
```
`scale_remaining_time(event_name, hr)` computes `curtime + (event_time - curtime) / hr` internally, reading `curtime`, `cur_evtlist`, and `i` from the calling environment. It is simpler, faster, and avoids all luck-chaining pitfalls. Use it when the hazard change is a simple multiplicative HR. Reserve qtimecov luck-chaining for cases where the hazard function itself changes shape (not just level).

### luck_adj(prevsurv, cursurv, luck, condq=TRUE) [VERIFIED CONTRACT]
Adjusts luck value when distribution parameters change mid-simulation.
- prevsurv: survival at change-point under previous parametrization
- cursurv: survival at change-point under new parametrization
- condq: TRUE for conditional quantile approach, FALSE for unconditional
- Returns: adjusted luck value (0-1)

Use for discrete parameter changes. qtimecov() handles continuous time-varying parameters (preferred for smooth changes).

### When to redraw pending events after parameter changes [METHODOLOGICAL CHOICE]

When a mid-simulation event changes parameters that affect OTHER scheduled events (e.g., treatment discontinuation changes the HR for a pending stroke), the question is whether to redraw or leave the old event time.

**Decision rules:**

| Distribution | After rate/HR change | After shape change |
|-------------|---------------------|-------------------|
| Exponential | Redraw OR leave (memoryless — both are valid). Redraw preferred for clarity. | N/A (1-parameter) |
| Weibull, lognormal, Gompertz | MUST adjust — remaining time depends on elapsed time | MUST redraw from scratch using qcond_* or qtimecov |

**Pattern 1 — Scale remaining time (simple HR change):**
```r
# Works for any distribution when the change is a multiplicative HR
new_event_time <- scale_remaining_time("stroke", new_hr)
modify_event(c("stroke" = new_event_time))
```

**Pattern 2 — Full redraw with dedicated stream (rate/shape change):**
```r
# For non-proportional changes or when starting fresh is cleaner
new_stroke <- curtime + qexp(rnd_redraw_stroke$draw_n(), new_rate)
modify_event(c("stroke" = new_stroke))
```

**Pattern 3 — qtimecov recalculation (time-varying hazard change):**
See the luck-chaining section above. Use when the hazard function itself changes form.

See `randomness.md` for stream sizing guidance when using dedicated redraw streams.

### Multiple terminal events (competing causes) [VERIFIED CONTRACT]

WARDEN processes events in time order. When multiple events each set `curtime <- Inf`, the one scheduled earliest fires first and terminates the patient. Subsequent events never fire — they are discarded when the engine sees `curtime == Inf`.

**Pattern A — Single death event with min() (preferred for simplicity):**
```r
# In add_tte:
cardiac_death <- draw_tte(1, "weibull", coef1 = shape_cv, coef2 = log(scale_cv),
                          seed = seed_cv_i[i])
non_cardiac_death <- qcond_gompertz(seed_mort_i[i], shape = 0.08, rate = 0.0002,
                                     lower_bound = bs_age)
death <- min(cardiac_death, non_cardiac_death)

# In add_tte other_inp (to track cause):
other_inp = c("death_cause")
# In the input block:
death_cause <- ifelse(cardiac_death < non_cardiac_death, "cardiac", "non_cardiac")
```

Track cause via a flag set in add_tte (via `other_inp`) or in `unique_pt_inputs`. Apply cause-specific terminal costs in the death reaction:
```r
add_reactevt(name_evt = "death", input = {
  c_instant <- ifelse(death_cause == "cardiac", cost.cardiac_death, cost.non_cardiac_death)
  q_default <- 0
  c_default <- 0
  curtime   <- Inf
})
```

**Pattern B — Separate terminal events (when causes need distinct reactions):**
```r
# In add_tte:
init_event_list <- add_tte(
  arm = c("int", "ref"),
  evts = c("start", "cardiac_death", "non_cardiac_death"),
  input = {
    start              <- 0
    cardiac_death      <- draw_tte(1, "weibull", coef1 = shape_cv, coef2 = log(scale_cv))
    non_cardiac_death  <- qcond_gompertz(seed_mort_i[i], shape = 0.08, rate = 0.0002,
                                          lower_bound = bs_age)
  }
)

# Each terminal event has its own reaction:
add_reactevt(name_evt = "cardiac_death", input = {
  c_instant <- cost.cardiac_death
  q_default <- 0
  c_default <- 0
  curtime   <- Inf
}) |>
add_reactevt(name_evt = "non_cardiac_death", input = {
  c_instant <- cost.non_cardiac_death
  q_default <- 0
  c_default <- 0
  curtime   <- Inf
})
```

Only the first-to-fire event executes; the other is never reached. Pattern B is cleaner when terminal cost/utility logic differs substantially between causes.

### Fixed time horizon without mortality [VERIFIED CONTRACT]

For short-term models without mortality (migraine, psoriasis, short adjuvant trials), use a fixed horizon event to terminate simulation.

```r
# In add_tte — fixed 5-year horizon for all patients:
init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("start", "attack", "horizon"),
  input = {
    start   <- 0
    attack  <- qexp(rnd_stream$draw_n(), rate_attack)
    horizon <- time_horizon   # e.g., 5.0 (years)
  }
)

# Horizon reaction — same structure as any terminal event:
add_reactevt(name_evt = "horizon", input = {
  q_default <- 0
  c_default <- 0
  curtime   <- Inf
})
```

Key points:
- The event name is arbitrary ("horizon", "end", "death" are all valid). WARDEN only checks `curtime <- Inf` for termination.
- Set `q_default <- 0; c_default <- 0` before `curtime <- Inf` even at a fixed horizon (prevents any accrual in the termination instant).
- Half-cycle correction is NOT applicable to DES — events fire at exact times, not in discrete cycles.
- If natural mortality should also be possible within the horizon, add a competing death event: `death <- min(nat_death, time_horizon)`.

### Arm-asymmetric events [VERIFIED CONTRACT]

When an event exists in one arm but not the other (e.g., device replacement only in the device arm, vaccine-specific events):

```r
# Set to Inf in the arm where it doesn't apply:
init_event_list <- add_tte(
  arm  = c("int", "ref"),
  evts = c("start", "device_replacement", "death"),
  input = {
    start              <- 0
    device_replacement <- ifelse(arm == "int", device_lifetime, Inf)
    death              <- nat_death
  }
)
```

Setting an event to `Inf` effectively disables it — death always fires first, so the event is never reached.

For one-time costs specific to one arm (e.g., gene therapy administration, device implantation), apply via `c_instant` at the "start" event:
```r
add_reactevt(name_evt = "start", input = {
  c_instant <- ifelse(arm == "int", cost.device_implant, 0)
})
```

Prefer arm-conditional logic within shared events over declaring arm-specific event names — this is simpler and maintains common random numbers across arms.

### Pediatric and non-standard mortality [METHODOLOGICAL CHOICE]

Gompertz (`rcond_gompertz`, `qcond_gompertz`) is well-suited for adult populations (age 50+) where mortality increases exponentially with age. For younger populations, consider:

```r
# Life-table lookup with qtimecov for non-Gompertz mortality shapes:
# Assumes mort_rates is a named vector: mort_rates[as.character(age)] = annual rate
common_pt_inputs <- add_item(input = {
  mort_fn <- function(.time) mort_rates[pmin(100L, as.integer(.time + bs_age))]
  nat_death <- qtimecov(luck = seed_mort_i[i], a_fun = mort_fn, dist = "exp", dt = 1)$tte
})
```

This handles the bathtub-shaped hazard curve of childhood mortality and the non-exponential patterns of young adult mortality.
