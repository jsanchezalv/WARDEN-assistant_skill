# Model specification contract

## Purpose

Before writing model code, produce a structured specification from the user's narrative and parameter tables. This ensures alignment on model structure, prevents rework, and documents assumptions explicitly.

Only ask questions that can change model structure or invalidate the implementation. Record lower-impact unknowns as explicit assumptions.

---

## Specification template

### 1. Decision problem

- **Objective**: (e.g., "Estimate incremental cost-effectiveness of drug X vs standard of care")
- **Target population**: (e.g., "Adults with metastatic NSCLC, EGFR+, second-line")
- **Comparators**: list each arm name and key difference

### 2. Perspective and scope

- **HTA body** (if known): (NICE, CADTH, IQWiG, etc.)
- **Perspective**: (NHS+PSS, healthcare payer, societal)
- **Time horizon**: (lifetime, 5 years, etc.)
- **Discount rates**: costs = X%, QALYs = X%
- **Base time unit**: YEARS (default unless stated otherwise)

### 3. Clinical pathway

- **Health states/events**: list with brief description
- **State diagram**: ASCII or description of transitions
- **Reversible transitions**: which transitions can go both ways?
- **Terminal conditions**: what ends simulation (death, cure, loss to follow-up)
- **Competing mortality**: is natural/background mortality included?
- **Recurring events**: which events can happen multiple times?

### 4. Event architecture

- **Event ordering**: list events in tie-breaking priority order
- **Tie policy**: declaration order (WARDEN default)
- **Events per arm**: which events are arm-specific?
- **Dynamic events**: which events are scheduled mid-simulation via `new_event()`?
- **Competing risks**: which events compete (only first fires)?

### 5. Treatment

- **Treatment effect mechanism**: (HR, response probability, time delay, dose-response)
- **Treatment discontinuation**: when and how treatment stops
- **Treatment sequences**: (L1→L2→BSC if applicable)
- **Waning**: does treatment effect diminish over time?
- **Delivery**: resource requirements (infusion chairs, nurse time) if applicable

#### Clinical metric unit conversions

Clinical trial endpoints often need conversion to WARDEN-compatible rates/TTEs. Document all conversions in the `## ASSUMPTIONS` section.

| Source metric | Conversion | Formula |
|--------------|-----------|---------|
| Annual probability | → Annual rate | `rate = -log(1 - prob)` |
| Annual rate | → Annual probability | `prob = 1 - exp(-rate)` |
| Monthly event count | → Annual rate | `rate = count * 12` |
| Median TTE | → Exponential rate | `rate = log(2) / median` |
| Median TTE | → Weibull scale (given shape) | `scale = median / log(2)^(1/shape)` |
| Events per N patient-years | → Rate per year | `rate = events / patient_years` |

Always validate conversions by back-calculating to the original trial metric and comparing against published results (sanity check).

### 6. Resource constraints (if applicable)

- **Constrained resources**: list each resource, capacity, discipline
- **Queue behavior**: what happens when unavailable (queue, reject, alternative)
- **Multi-resource requirements**: does a patient need multiple resources simultaneously?
- **Accumulation direction**: backward (required for constrained models)

### 7. Outcomes

- **Cost categories**: drug, administration, monitoring, hospitalization, AE management, disease management, terminal care
- **Cost accumulation**: which are ongoing vs instant vs per-cycle
- **Utility source**: instrument (EQ-5D-3L/5L), value set (UK, US, etc.)
- **Utility mechanism**: state-based, event-based decrements, age-adjusted, or combination
- **Other outputs**: LYs, event counts, time in state, resource utilization

### 8. Parameter uncertainty

- **PSA scope**: which parameters vary in PSA?
- **PSA distributions**: mapped from parameter table
- **DSA parameters**: which are varied one-at-a-time?
- **DSA ranges**: source (95% CI, +/- 25%, expert opinion)
- **Scenario analyses**: structural alternatives to test
- **Correlation groups**: which parameters covary?
- **Common random numbers**: same patient draws across arms (WARDEN default)

### 9. Structural assumptions

List every assumption that is NOT directly from data:
- (e.g., "PFS and OS drawn independently")
- (e.g., "Treatment effect constant over time — no waning")
- (e.g., "FIFO queue discipline for infusion chairs")
- (e.g., "Utility decrements from AEs are additive")

Flag which assumptions could change the model structure if wrong.

### 10. Missing evidence

List parameters or structural elements where evidence is absent:
- (e.g., "No published utility for state X — assumed 0.05 decrement from nearest state")
- (e.g., "Post-progression survival distribution not available — using exponential assumption")

### 11. Planned outputs and analyses

- Deterministic base case: costs, LYs, QALYs, ICER per arm
- PSA: n_sim, CEAC, scatter plot, EVPI
- DSA: tornado diagram
- Scenarios: list of structural alternatives
- Subgroup analyses: if applicable

### 12. Validation invariants

Testable properties the model must satisfy:
- (e.g., "OS >= PFS for every patient")
- (e.g., "Total QALYs <= time horizon for every patient")
- (e.g., "No patient has negative costs")
- (e.g., "Queue size never exceeds max_queue")
- (e.g., "All patients reach terminal event")

---

## How to use this template

1. Fill in what is known from the user's narrative and parameter table.
2. Mark anything uncertain with `[ASSUMPTION: ...]` or `[QUESTION: ...]`.
3. Present the specification to the user.
4. Ask only `[QUESTION]` items — these are things that change model structure.
5. Convert `[ASSUMPTION]` items into documented assumptions.
6. Proceed to code generation only after the specification is confirmed.

## Classifying questions vs assumptions

| Impact if wrong | Action |
|----------------|--------|
| Changes number of events, states, or arms | ASK |
| Changes accumulation direction or resource architecture | ASK |
| Changes whether PSA/DSA is needed | ASK |
| Changes a parameter value by > 50% | ASK |
| Changes which cost category a parameter belongs to | ASSUME + document |
| Changes the exact shape of a distribution | ASSUME + document |
| Affects only a single parameter by < 20% | ASSUME + document |
| Style or naming only | ASSUME silently |
