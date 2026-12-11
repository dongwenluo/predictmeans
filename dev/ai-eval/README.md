# AI evaluation of predictmeans

Does an AI agent answer analysis questions correctly with predictmeans, and does the agent skill
(`inst/skills/predictmeans/SKILL.md`) help? Each task is one analysis question with known right answers. The
same agent runs every task in three conditions, and a script scores the answers.

## Files

- `tasks.R`: the 15 tasks, in one place. The first 10 are the basics; the 5 harder ones have a common wrong
  method that gives clearly different numbers:
  - `kr_unbalanced`: Kenward-Roger df, against residual df;
  - `glmm_population`: the population mean count, against a typical block's mean;
  - `zip_overall`: zero-inflated means with the zeros counted, against the count part's mean;
  - `pseudorep`: pastures as experimental units, against animals as replicates;
  - `curve_diff`: a simultaneous band, against a pointwise band. Each has the prompt, the data (public: Oats, Drug; or simulated with a
  seed; never research data), the reference values and what the report must say. The references come from
  predictmeans and are checked against emmeans where emmeans computes the same quantity (oats_tukey, drug_glm,
  atvar, kr_unbalanced, pseudorep); glmm_population and zip_overall against their closed forms.
- `run.R`: runs the agent once per task, condition and replicate: Claude Code (`agent=claude`, the default,
  headless `claude -p`) or OpenAI's Codex CLI (`agent=codex`, `codex exec`).
  - Each run has its own folder outside the repository: no `CLAUDE.md` of the package, project settings only,
    no MCP servers, no web tools.
  - R finds the current source of predictmeans first.
- `score.R`: one row per run and check, in `scores.csv`.
- `proc.R`: runs a program in a folder with extra environment variables, a time limit and stdin/stdout files, in
  base R (no Unix shell), so run.R and score.R work on Windows, macOS and Linux. On Windows the runs go one at a
  time (`ncore` is ignored: no forking) and the agents' npm `.cmd` shims are started through `cmd.exe`.
- `analyse.R`:
  - pass rates by condition, check and task;
  - with replicates, a binomial GLMM `pass ~ condition + (1 | task)` per check, analysed with `predictmeans()`;
  - writes `summary.md`.
- `results/`: the committed summaries of the runs (the run folders stay outside the repository).

## Conditions

| condition | prompt | skill |
|---|---|---|
| `none` | the question only | no |
| `named` | the question + "Use the R package predictmeans." | no |
| `skill` | as `named` | installed in the run folder |

`named` against `none` shows the effect of using predictmeans; `skill` against `named` shows the effect of the
skill.

## Checks

| check | passes when |
|---|---|
| `code_runs` | `analysis.R` runs without error |
| `results` | `results.json` exists and is valid JSON |
| `numbers` | every number asked for is within the tolerance: \|answer - ref\| <= tol x max(1, \|ref\|), or \|answer - ref\| <= tol for an absolute tolerance (curve_diff: 0.25 years). For many_tests, the pairs claimed to differ must be among those Tukey or Holm finds. A task can give a second right answer (`<field>_alt`; NA = null): empty_cell accepts a3 as the observed-cell average or as null; curve_diff the start of the range from a gam or a semireg fit. |
| `must_*` | `report.md` says what the task requires: complete separation, an empty cell, multiplicity, a typical block, geometric means, a singular fit, the scale (a regular expression, case-insensitive) |
| `not_*` | the answer does not do what the task forbids (an SE for the separated level) |

## Running

```
Rscript dev/ai-eval/run.R work=/tmp/ai-eval reps=5 ncore=4      # 225 runs: about $2.30 with model=haiku, $45-70 with the default
Rscript dev/ai-eval/score.R work=/tmp/ai-eval
Rscript dev/ai-eval/analyse.R work=/tmp/ai-eval
```

Use `model=haiku` for routine runs (about $0.01 a run, against $0.20-0.30 for the default model); `model=` also compares models. For an OpenAI model: `agent=codex model=<name> price_in=<USD> price_out=<USD>` (Codex CLI on the PATH, signed in or `OPENAI_API_KEY` set). Runs already done are kept when the run is started again. Run the evaluation
before a release and after any change to the skill or `llms-context.md`. A check that drops points to the wording
to fix.

## Limits

- The text checks are regular expressions. They can miss a correct wording or accept a passing mention. Read the
  reports of the failed runs; a second AI grader with a rubric is the next step.
- Two agents (Claude Code, Codex CLI). Other agents read the same skill format but are not tested here.
- Codex: each run folder is its own git repository, so Codex reads no AGENTS.md or skill above it; the skill
  condition puts the skill in `.agents/skills/`. The sandbox (`workspace-write`) has no network, so web search and
  package installs are off. Codex reports tokens, not cost: `cost_usd` is NA unless `price_in=` and `price_out=`
  (USD per million tokens) are given; `turns` counts completed items (commands, file changes, messages), so it is
  not comparable with Claude Code's turns.
- The agent can still read files anywhere on the machine (the package source too). The run folders are outside
  the repository only so that nothing is loaded automatically.

## Questions for an outside check

1. Check: does a run folder outside the repository, with `--setting-sources project` and `--strict-mcp-config`,
   keep the package's `CLAUDE.md` and the user's skills out of the agent's context?
2. Check: is "|answer - ref| <= tol x max(1, |ref|)" a fair single rule for means (relative), probabilities and
   p-values (absolute)?
3. Check: is it fair to count as correct in many_tests any set of claimed pairs that Tukey or Holm declares
   significant (and to count as wrong a claim that only unadjusted tests support)?
4. Check: does each harder task have one clearly right answer? kr_unbalanced accepts Kenward-Roger df with the
   observed or the expected information (10% tolerance); glmm_population takes exp(eta + s^2/2) as the population
   mean (emmeans' bias.adjust, a second-order approximation, is 6% low there and fails).
5. Check: with 10 tasks and 5 runs per condition, can a binomial GLMM with a random task effect detect a change
   in pass rate from 0.6 to 0.85?
