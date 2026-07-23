# HTA conventions

## Discount rates by HTA body [METHODOLOGICAL CHOICE]

| HTA Body | Country | Costs | QALYs | Perspective | Notes |
|----------|---------|-------|-------|-------------|-------|
| NICE | England | 3.5% | 3.5% | NHS+PSS | Reference case |
| CADTH | Canada | 1.5% | 1.5% | Healthcare payer | |
| IQWiG | Germany | 3.0% | 3.0% | Statutory health insurance | Societal available |
| HAS | France | 2.5% | 2.5% | Collective | Varies by submission |
| SMC | Scotland | 3.5% | 3.5% | NHS Scotland | Follows NICE |
| PBAC | Australia | 5.0% | 5.0% | Healthcare system | |
| ZIN | Netherlands | 4.0% | 1.5% | Societal | Different rates |
| TLV | Sweden | 3.0% | 3.0% | Societal | |

Set in `common_all_inputs`:
```r
drc <- 0.035  # costs
drq <- 0.035  # QALYs
```

If not set, WARDEN defaults to 3.0% for both.

---

## Cost structure conventions [RECOMMENDED DEFAULT]

| Cost category | WARDEN type | Variable pattern | Accumulation |
|---------------|-------------|------------------|--------------|
| Annual drug cost | ongoing | `cost.drug.annual` | Model multiplies by time |
| Per-administration cost | instant | `cost.admin` | Once per event |
| Annual disease management | ongoing | `cost.dm.state` | Model multiplies by time |
| One-off AE cost | instant | `cost.ae` | Once per event |
| Per-cycle cost (annual visit) | cycle | `cost.visit` + `_cycle_l=1` | Per cycle |
| Terminal care cost | instant | At death event | Once |

Rules:
- Do NOT mix ongoing and instant for the same cost category.
- Double-counting check: if drug cost is in `unique_pt_inputs` as `c_default` AND added at an event, it is double-counted.
- Stop drug costs at discontinuation: when `fl.on_tx <- 0L`, update `c_default` to remove drug component.

---

## Utility conventions [RECOMMENDED DEFAULT]

- Source instrument: EQ-5D (3L or 5L) with country-specific value set for the target HTA body.
- `q_default` is the ongoing utility — set at `start`, update at each state transition.
- Disutility of AEs: use `util_instant_list` (e.g., `disutil.ae <- -0.05`).
- Dead state: `q_default <- 0` before `curtime <- Inf`.
- Age adjustment: either adjust at model start or use `adj_val()` for dynamic age-utility multipliers.

### Utility bounds [METHODOLOGICAL CHOICE]

- Most HTA bodies expect utilities bounded [0, 1] for the general population.
- Negative utilities (states "worse than dead") are methodologically valid in some contexts (e.g., severe pain, locked-in syndrome) but require explicit justification.
- Values exceeding 1.0 are generally considered invalid unless using a specific tariff that allows it.
- When using additive decrements, validate that the sum does not produce impossible values: `max(0, base_util - sum(decrements))`.

---

## PSA distribution conventions [RECOMMENDED DEFAULT]

| Parameter type | Distribution | Function | Rationale |
|---------------|-------------|----------|-----------|
| Utility (0-1) | Beta | `rbeta_mse(1, mean, se)` | Bounded, continuous |
| Cost (positive) | Gamma | `rgamma_mse(1, mean, se)` | Right-skewed, positive |
| Hazard ratio | Log-normal | `exp(rnorm(1, log(HR), se_log))` | Positive, log-symmetric |
| Probability (0-1) | Beta | `rbeta_mse(1, mean, se)` | Bounded |
| Rate (positive) | Gamma | `rgamma_mse(1, mean, se)` | Positive |
| Multinomial probs | Dirichlet | `rdirichlet(1, alpha)` | Sum to 1 |
| Correlated params | MVN | `MASS::mvrnorm(1, mu, Sigma)` | Preserves correlation |

### HR PSA convention

Hazard ratios must be drawn on the log scale:
```r
# log(HR) ~ N(log(HR_est), SE_log_HR)
hr_psa <- exp(rnorm(1, log(HR_base), se_log_hr))
```

Never draw HR from a normal distribution on the natural scale (can produce negatives).

---

## Time horizon expectations [METHODOLOGICAL CHOICE]

| Condition type | Expected horizon | Rationale |
|---------------|-----------------|-----------|
| Chronic (diabetes, HF, obesity) | Lifetime | Long-term mortality impact |
| Oncology (metastatic) | Lifetime | Extrapolation beyond trial |
| Oncology (adjuvant/early) | 5-10 years minimum | May cure; lifetime if relapse modeled |
| Acute (surgery, procedure) | 1-5 years | Short-term recovery |
| Rare disease with gene therapy | Lifetime | One-time treatment, long-term benefit |

Most HTA bodies expect lifetime horizon for conditions with long-term mortality impact.

---

## Competing mortality [RECOMMENDED DEFAULT]

All models should include general population mortality competing with disease-specific events unless:
- Disease OS already incorporates all-cause mortality from trial data.
- The condition exclusively affects life expectancy (no background mortality relevant).

Standard approach:
```r
death <- min(disease_os, nat_death)
```

Where `nat_death` is drawn from age-sex-specific life tables using `qcond_gompertz()` or `qtimecov()`.

---

## Structural sensitivity [METHODOLOGICAL CHOICE]

Key assumptions that most HTA bodies expect tested in scenarios:
- Choice of survival distribution (Weibull vs log-normal vs etc.) — NICE TSD 14
- Treatment waning assumption
- Extrapolation method beyond trial data
- Discount rate (0%, 1.5%, 3.5%, 6%)
- Perspective (if multiple available)
- Utility source or value set

---

## WTP thresholds [METHODOLOGICAL CHOICE]

| HTA Body | WTP per QALY | Notes |
|----------|-------------|-------|
| NICE | £20,000 - £30,000 | Lower end standard; higher for end-of-life |
| CADTH | $50,000 CAD | Informal; no official threshold |
| IQWiG | Efficiency frontier | No fixed WTP |
| WHO | 1-3x GDP per capita | Outdated guidance |

WARDEN defaults INMB calculation to WTP = £20,000. Override by setting `wtp` in `common_all_inputs`.
