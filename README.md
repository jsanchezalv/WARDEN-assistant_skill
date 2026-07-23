# WARDEN Assistant Skill

An AI coding assistant skill for building, validating, and optimizing health economic discrete event simulation (DES) cost-effectiveness analysis (CEA) models using the [WARDEN R package](https://github.com/jsanchezalv/WARDEN).

Verified against WARDEN v2.0.6. Requires R >= 4.1.0.

## Task modes

The skill operates in 9 adaptive modes depending on the request:

| Mode | Trigger | What it does |
|------|---------|--------------|
| Explain | "How does X work in WARDEN?" | Answers from verified API contracts |
| Specify | Narrative + parameter table | Produces structured model specification |
| Build | "Create a model for..." | Specify → generate → self-check |
| Extend | "Add X to this model" | Focused modification of existing code |
| Diagnose | "Why does my model..." | Reproduce → isolate root cause |
| Static review | "Review this code" | Apply validation catalog |
| Runtime validation | "Validate this model" | Static + executable checks |
| Optimize | "Make this faster" | Profile → change one bottleneck → benchmark |
| Interpret | "What do these results mean?" | Load output + HTA guidance |

## Installation

### Automatic (recommended)

Works with Claude Code, OpenAI Codex, Cursor, Windsurf, Cline, GitHub Copilot, and more:

```bash
npx skills@latest add jsanchezalv/warden-assistant
```

The installer auto-detects which agents you have and configures each one.

### Manual installation by agent

If you prefer manual setup, clone this repository and follow the instructions for your agent:

| Agent | Where to place the skill |
|-------|--------------------------|
| Claude Code | Copy or symlink `skills/warden-assistant/` into your project's `.claude/skills/` or global `~/.claude/skills/` |
| OpenAI Codex | Copy the content of `skills/warden-assistant/SKILL.md` into your project's `AGENTS.md` |
| Cursor | Copy the content into `.cursor/rules/warden-assistant.md` |
| Windsurf | Append the content to `.windsurfrules` |
| GitHub Copilot | Copy the content into `.github/copilot-instructions.md` |
| Other agents | Paste the content of `SKILL.md` into the agent's system prompt or instruction file |

For agents that use a single instruction file (Codex, Windsurf, Copilot), copy both `SKILL.md` and the relevant `references/` files your workflow needs.

## Multi-project reuse

To use this skill across multiple projects and receive updates automatically:

```bash
# 1. Clone once to a permanent location
git clone https://github.com/jsanchezalv/warden-assistant.git ~/skills/warden-assistant
```

Then symlink into each project:

```bash
# Linux / macOS
ln -s ~/skills/warden-assistant/skills/warden-assistant .claude/skills/warden-assistant

# Windows (PowerShell as admin)
New-Item -ItemType SymbolicLink -Path .claude\skills\warden-assistant -Target $HOME\skills\warden-assistant\skills\warden-assistant
```

### Updating

Pull once, all symlinked projects update immediately:

```bash
cd ~/skills/warden-assistant && git pull
```

## What's included

```
skills/warden-assistant/
├── SKILL.md                         # Adaptive router (task classification + reference selection)
├── references/
│   ├── supported_versions.md        # WARDEN 2.0.6 contract status
│   ├── core_contract.md             # run_sim() signature, context variables, output
│   ├── events_and_time.md           # add_tte, event manipulation, draw_tte, qtimecov
│   ├── randomness.md                # Seeds, random_stream(), pre-drawn strategies
│   ├── outcomes_and_discounting.md  # adj_val(), accumulation, outcome lists
│   ├── constrained_resources.md     # resource_discrete, seize/release lifecycle
│   ├── parameter_inputs.md          # input_block(), pick_psa(), intake pipeline
│   ├── model_specification.md       # 12-section specification template
│   ├── hta_conventions.md           # Discount rates, WTP, cost/utility conventions
│   ├── validation_catalog.md        # Structured validation rules with severity
│   ├── performance.md               # Profiling-first optimization guidance
│   └── recipes/
│       ├── oncology.md              # PFS/PPS/Dead and multi-line patterns
│       ├── chronic_recurrent.md     # Chronic disease with acute events
│       ├── treatment_sequence.md    # L1→L2→L3→BSC with named vector dispatch
│       ├── treatment_delivery.md    # IV vs SC with correct time conversions
│       ├── psa_dsa.md              # PSA via input_block(), DSA, scenarios
│       └── constrained_models.md   # Single and multi-resource queuing
```

## Verification labels

Every claim in the reference files carries a label:

- `[VERIFIED CONTRACT]` — confirmed against official WARDEN documentation
- `[RECOMMENDED DEFAULT]` — best practice, not engine-enforced
- `[METHODOLOGICAL CHOICE]` — depends on HTA context
- `[PERFORMANCE HYPOTHESIS]` — not benchmarked with reproducible artifacts
- `[EXAMPLE RECIPE]` — illustrative, not normative
- `[UNVERIFIED]` — needs engine-level testing to confirm

## Requirements

- R >= 4.1.0
- [WARDEN package](https://github.com/jsanchezalv/WARDEN) >= 2.0.6

## License

GPL-3.0
