# Constrained resources

## Overview [VERIFIED CONTRACT]

Resource-constrained models simulate patients competing for limited capacity (ICU beds, infusion chairs, specialists, organs). Key requirements:
- constrained=TRUE in run_sim()
- accum_backwards=TRUE (next event is unpredictable due to queuing)
- resource_discrete() in common_all_inputs (shared within arm)
- Terminal events must use release_all() for multi-resource cleanup

## resource_discrete(n, discipline="FIFO", max_queue=Inf, allow_multiple_queue=TRUE) [VERIFIED CONTRACT]

Creates a discrete constrained resource with n units. Initialize in common_all_inputs.

Parameters:
- discipline: "FIFO" (first-in-first-out) or "LIFO" (last-in-first-out) within same priority level
- max_queue: maximum queue length; patients rejected (NA) when full
- allow_multiple_queue: if FALSE, patient already queued is rejected on second seize() attempt

Core methods:
- $n_free() — units currently available
- $n_using() — units currently seized
- $size() — total capacity
- $utilization() — proportion in use
- $queue_size() — patients currently waiting

Patient-level methods:
- $had_to_queue(patient_id) — 0L/1L: did patient ever wait?
- $queue_wait_time(patient_id) — final wait time (after acquisition)
- $queue_wait_time_current(patient_id, current_time) — growing wait time while in queue
- $time_in_use(patient_id, current_time) — time since acquisition
- $is_patient_in_queue(patient_id) — TRUE/FALSE
- $is_patient_using(patient_id) — TRUE/FALSE

Management methods:
- $modify_priority(patient_id, new_priority) — change queue priority
- $add_resource(n) — increase capacity
- $remove_resource(n, current_time) — decrease capacity (evicts last-acquired)
- $queue_info(n) — data frame of first n queued patients
- $next_patient_in_line() — patient_id of first in queue

## seize(resource, amount=1L, priority=1L, ...) [VERIFIED CONTRACT]
Attempt to seize amount units for current patient.
- priority (new in 2.0.6): lower integer = higher priority. Default 1.
- Returns: TRUE (acquired), FALSE (queued), NA (rejected — queue full or allow_multiple_queue violation).
- Errors if passed `seize_all()`-specific arguments (`accum_queue`, `force_unblock`, `policy`).

For single-resource priority queuing, use `seize(resource, priority = val)` directly. Use `seize_all(list(resource), priorities = c(val), accum_queue = FALSE)` only for retry patterns (where `accum_queue` is needed).

## release(resource, resume_event=NULL, amount=NULL) [VERIFIED CONTRACT]
Release resource held by current patient. amount=NULL releases 1 unit.
If resume_event is supplied and patients are queued, schedules that event for the next patient in line.

## release_if_using(resource, resume_event=NULL, amount=NULL) [VERIFIED CONTRACT]
Safe release: frees resource only if current patient is actually using it. Never errors on non-using patient. Never removes queue entries.

## seize_all(resources, policy="all_or_none", amounts=NULL, priorities=NULL, force_unblock=FALSE, accum_queue=TRUE) [VERIFIED CONTRACT]
Atomically acquire multiple resources.
Returns: TRUE (all acquired), FALSE (queued on bottlenecks), NA (rejected).
- policy: "all_or_none" (acquire all or queue for all bottlenecks) or "sequential"
- accum_queue: if FALSE, retries do NOT add new queue entries. USE FALSE FOR RETRY PATTERNS.

## release_all(resources, resume_event=NULL, amounts=NULL) [VERIFIED CONTRACT]

Release multiple resources. THIS IS THE CORRECT DEATH-EVENT CLEANUP FUNCTION for multi-resource models.

Behavior with amounts=NULL:
- Patient using ALL listed resources: releases all, purges queue entries, schedules resume events.
- Patient using SOME but not all: does NOT release the used ones (all-or-none). BUT purges queue entries for resources NOT in use. Handles dead patients queued on some but not others.
- Patient using NONE: does nothing to usage, but purges all queue entries.

## release_all_if_using(resources, resume_event=NULL, amounts=NULL) [VERIFIED CONTRACT]

Releases resources ONLY if patient is using ALL listed resources. If not using all (e.g., only queued), does NOTHING — no release, no queue purge.

USE FOR: non-terminal transitions where patient should keep queue position if not yet acquired.
DO NOT USE FOR: death events in multi-resource models — dead patients will remain in queues.

## When to use which release function [VERIFIED CONTRACT]

| Scenario | Function | Why |
|----------|----------|-----|
| Death event, single resource | release_all() | Purges queue entry cleanly; release_all_if_using() also safe but less consistent |
| Death event, multi-resource (always seized together) | release_all() with all resources in one call | Works because patient always has all or none |
| Death event, multi-resource (independently seized) | release_all() called SEPARATELY per resource | All-or-none behavior means a single call won't release used ones if patient doesn't have all |
| Non-terminal release, keeping queue position | release_all_if_using() | Does nothing if not acquired, preserving queue position |
| Explicit release after use | release() | Simple single-resource release |

### CRITICAL: Per-resource release_all() for independently seized resources

`release_all()` has all-or-none semantics: if the patient uses SOME but not ALL listed resources, it does NOT release the used ones. It only purges queue entries for resources not in use. This means a single `release_all(list(beds, icu_beds), ...)` call will FAIL to release a bed if the patient is not ALSO using an ICU bed.

For death events in models where resources are seized independently (patient may have a bed but not ICU, or vice versa), call `release_all()` separately per resource:

```r
# WRONG — won't release bed if patient isn't also using icu_beds:
add_reactevt(name_evt = "death", input = {
  release_all(list(beds, icu_beds), resume_event = "resume_bed")
  curtime <- Inf
})

# CORRECT — release each resource independently:
add_reactevt(name_evt = "death", input = {
  release_all(list(beds), resume_event = "resume_bed")
  release_all(list(icu_beds), resume_event = "resume_icu")
  curtime <- Inf
})
```

When resources are ALWAYS seized together via `seize_all(list(beds, icu_beds))`, a single `release_all(list(beds, icu_beds), ...)` is correct because the patient always holds all or none.

## Resource lifecycle [VERIFIED CONTRACT]

The constrained engine processes events from a SHARED QUEUE across all patients.

1. Arrival: patient calls seize(resource).
   - TRUE: capacity available, patient holds resource.
   - FALSE: no capacity, patient queued. No event scheduled — patient frozen until another releases.

2. Release by another patient: release(resource, resume_event="X") →
   - Frees 1 unit
   - Finds next in queue (per discipline)
   - Schedules event "X" for queued patient at current time

3. Resume event fires for queued patient: call seize_all(list(resource), accum_queue=FALSE)
   - accum_queue=FALSE prevents duplicate queue entries
   - TRUE: acquired. Set "using" state.
   - FALSE: another patient grabbed it first. Stay queued for next release.

4. Death (terminal): patient may be using, queued, or neither.
   - Use release_all() for all terminal events regardless of resource count.
   - MUST come before curtime <- Inf.

## Why accum_queue=FALSE on retry [VERIFIED CONTRACT]

Without it, each failed retry adds a NEW queue entry. After 3 failed retries: 4 queue positions. When patient finally acquires, phantom entries remain and trigger extra resume events for OTHER patients.

Detection: IPD shows same patient receiving resume events multiple times; queue_size() grows unexpectedly.

CRITICAL: `accum_queue` is a parameter of `seize_all()` ONLY — passing it to `seize()` now errors in 2.0.6 (previously silently ignored). For single-resource retry patterns, you MUST use `seize_all(list(resource), accum_queue = FALSE)`:
```r
# WRONG — seize() errors on accum_queue in 2.0.6:
acquired <- seize(beds, accum_queue = FALSE)

# CORRECT — wrap in seize_all() for single-resource retry:
acquired <- seize_all(list(beds), accum_queue = FALSE)
```

## Queue discipline [VERIFIED CONTRACT]

| Discipline | Behavior | When to use |
|-----------|----------|-------------|
| "FIFO" | First to queue served first | Default. Waiting lists, routine appointments |
| "LIFO" | Last to queue served first | Emergency overflow, stack-based |

Priority-based: use `seize(resource, priority = val)` for single-resource, or `seize_all(list(...), priorities = c(...))` for multi-resource. Lower integer = higher priority. Within same priority, discipline breaks ties.

## max_queue and rejection [VERIFIED CONTRACT]

When max_queue is finite and queue full:
- seize() returns NA (rejected)
- Patient NOT queued
- Handle: if (is.na(acquired)) { ... } (divert, alternative care, accelerated decline)

## shared_input(initial_value) [VERIFIED CONTRACT]
Creates a value shared across all patients within a simulation. Not cloned per patient.
- shared_incr(shared_obj, amount) / shared_decr(shared_obj, amount): atomically modify.
- Visible to all patients within same arm-simulation immediately after modification.

## Resource cloning across arms [VERIFIED CONTRACT]
Resources in common_all_inputs are shared within arm but independent across arms. Each arm gets its own resource pool. Patients in different arms do not compete for the same resource.
