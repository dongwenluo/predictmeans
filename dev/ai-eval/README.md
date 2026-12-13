# AI evaluation of predictmeans

Does an AI agent answer analysis questions correctly with predictmeans, and does the agent skill
(`inst/skills/predictmeans/SKILL.md`) help? Each task is one analysis question with known right answers. The
same agent runs every task in three conditions, and a script scores the answers.

## Files

- `tasks.R`: all tasks, in one place (the groups below). The first 10 are the basics; the next 5 have a common wrong
  method that gives clearly different numbers, but their prompts name the right quantity:
  - `kr_unbalanced`: Kenward-Roger df, against residual df;
  - `glmm_population`: the population mean count, against a typical block's mean;
  - `zip_overall`: zero-inflated means with the zeros counted, against the count part's mean;
  - `pseudorep`: pastures as experimental units, against animals as replicates;
  - `curve_diff`: a simultaneous band, against a pointwise band.

  The last 5 (2026-12-11) describe the study as a client would and do not name the method: `ancova` (start
  weights differ between diets), `mainplot_se` (a split plot not called one), `repeated` (four weighings per
  animal), `unbalanced` (varieties confounded with sites), `overdispersed` (counts far more variable than Poisson).
  Each task has the prompt, the data (public: Oats, Drug; or simulated with a
  seed; never research data), the reference values, what the report must say and a
  `rubric` for the grader. The references come from
  predictmeans and are checked against emmeans where emmeans computes the same quantity (oats_tukey, drug_glm,
  atvar, kr_unbalanced, pseudorep); glmm_population and zip_overall against their closed forms.
- `grade.R`: a second AI (Claude Code, `model=haiku` by default, no tools, a JSON schema) grades each run against
  its task's rubric, seeing the task, the reference values, `analysis.R`, `report.md` and `results.json`; writes
  `<run>/grade.json`. About $0.001 a run.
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

Held out (2026-12-11): `crossover`, `bibd`, `germination` were written after the skill edit `f8a07aa` and
are not used to tune the skill; compare versions of the skill on them with `run.R skill=<folder>` (a copy of
another SKILL.md version). A task where every version passes cannot tell versions apart.

Fresh held-out set (2026-12-13): the skill revision `93dc893` (references/design.md) names the designs of every
task above, so those now test recall. Seven tasks whose designs the skill does not name test transfer:
`latin_square`, `strip_plot`, `exposure_rate` (traps out for different times), `baci`, `augmented_factorial`
(a control outside a 2 x 2 factorial), `dose_spacing` (unequally spaced doses), `site_variances` (very different
spread between sites). Each has a common naive analysis that the scorer fails. Not piloted yet:
`run.R tasks=latin_square,strip_plot,exposure_rate,baci,augmented_factorial,dose_spacing,site_variances`.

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
| `grade` | the grader's verdict against the rubric (only after `grade.R`) |

## Running

```
Rscript dev/ai-eval/run.R work=/tmp/ai-eval reps=5 ncore=4      # 300 runs: about $3 with model=haiku, $60-90 with the default
Rscript dev/ai-eval/grade.R work=/tmp/ai-eval                # optional: the rubric grader
Rscript dev/ai-eval/score.R work=/tmp/ai-eval
Rscript dev/ai-eval/analyse.R work=/tmp/ai-eval
```

Use `model=haiku` for routine runs (about $0.01 a run, against $0.20-0.30 for the default model); `model=` also compares models. For an OpenAI model: `agent=codex model=<name> price_in=<USD> price_out=<USD>` (Codex CLI on the PATH, signed in or `OPENAI_API_KEY` set). Runs already done are kept when the run is started again. Run the evaluation
before a release and after any change to the skill or `llms-context.md`. A check that drops points to the wording
to fix.

## Limits

- The text checks are regular expressions. They can miss a correct wording or accept a passing mention. Read the
  reports of the failed runs. The grader (`grade.R`) agreed with the script checks on 297 of 300 runs
  (2026-12-11, after two rubrics were corrected); it is itself an AI, so read its reasons for the failed runs too.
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
