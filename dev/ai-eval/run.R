## AI evaluation of predictmeans: run an AI agent headless on each task, with and without the predictmeans agent
## skill (inst/skills/predictmeans). Agents: Claude Code (`agent=claude`, the default) or OpenAI's Codex CLI
## (`agent=codex`). Conditions: "none" (the question only), "named" (the question + "Use the R package
## predictmeans."), "skill" (as "named", with the skill installed). Each run gets its own folder OUTSIDE the
## repository (so no CLAUDE.md or AGENTS.md of the package is read): data.csv, prompt.txt, and in condition "skill"
## the skill in .claude/skills/predictmeans/ (Claude Code) or .agents/skills/predictmeans/ (Codex). No web tools;
## R finds the current source of predictmeans first (installed once into <work>/lib).
##
## Rscript dev/ai-eval/run.R work=<dir> [agent=claude|codex] [reps=1] [tasks=a,b] [conditions=none,named,skill]
##   [model=<name>] [ncore=4] [skill=<folder of a SKILL.md version to compare; default inst/skills/predictmeans>]
##   [price_in=<USD per 1M input tokens>] [price_out=<USD per 1M output tokens>]
## Windows, macOS, Linux (dev/ai-eval/proc.R: no Unix shell; on Windows one run at a time, .cmd shims of npm
## installs work). Codex: needs `codex` on the PATH, signed in or OPENAI_API_KEY set; Claude Code reports its own cost, for Codex the
## cost is computed from the token counts when price_in and price_out are given (else NA).
## Then: Rscript dev/ai-eval/score.R work=<dir>; Rscript dev/ai-eval/analyse.R work=<dir>.

args <- commandArgs(TRUE)
arg <- function(k, default) { a <- sub(paste0("^", k, "="), "", grep(paste0("^", k, "="), args, value = TRUE))
  if (length(a)) a else default }
repo <- normalizePath(".")
stopifnot(file.exists(file.path(repo, "DESCRIPTION")), file.exists(file.path(repo, "dev/ai-eval/tasks.R")))
source(file.path(repo, "dev/ai-eval/tasks.R"))
source(file.path(repo, "dev/ai-eval/proc.R"))
work <- arg("work", "")
if (!nzchar(work)) stop("give work=<dir> (outside the repository): score.R and analyse.R read the runs there.")
agent <- arg("agent", "claude")
if (!agent %in% c("claude", "codex")) stop("agent must be 'claude' or 'codex'.")
exe <- ai_eval_exe(agent)
## a skill or instructions installed for the user would reach the 'none' and 'named' runs
user_files <- switch(agent,
  claude = "~/.claude/skills/predictmeans",
  codex = c("~/.agents/skills/predictmeans", file.path(Sys.getenv("CODEX_HOME", "~/.codex"), "skills", "predictmeans"),
            file.path(Sys.getenv("CODEX_HOME", "~/.codex"), "AGENTS.md")))
if (any(file.exists(user_files)))
  stop(paste(user_files[file.exists(user_files)], collapse = ", "),
       " exists: the 'none' and 'named' runs could read it. Move it away first.")
if (startsWith(normalizePath(work, mustWork = FALSE), repo)) stop("work must be outside the repository.")
reps <- as.integer(arg("reps", "1"))
tasks <- strsplit(arg("tasks", paste(names(ai_eval_tasks), collapse = ",")), ",")[[1]]
conds <- strsplit(arg("conditions", "none,named,skill"), ",")[[1]]
model <- arg("model", "")
skill_dir <- normalizePath(arg("skill", file.path(repo, "inst/skills/predictmeans")))   # (a version to compare)
stopifnot(file.exists(file.path(skill_dir, "SKILL.md")))
ncore <- as.integer(arg("ncore", "4"))
price <- c(input = as.numeric(arg("price_in", NA)), output = as.numeric(arg("price_out", NA)))   # USD per 1M tokens (codex)
stopifnot(all(tasks %in% names(ai_eval_tasks)), all(conds %in% c("none", "named", "skill")))
dir.create(work, recursive = TRUE, showWarnings = FALSE)

## the current source of predictmeans, installed once
lib <- file.path(work, "lib")
if (!dir.exists(file.path(lib, "predictmeans"))) {
  dir.create(lib, showWarnings = FALSE)
  st <- ai_eval_run(file.path(R.home("bin"), if (ai_eval_windows) "R.exe" else "R"),
                    c("CMD", "INSTALL", "--no-docs", "--no-multiarch", paste0("--library=", ai_eval_quote(lib)),
                      ai_eval_quote(repo)), env = "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE")
  if (st != 0) stop("R CMD INSTALL failed.")
}
writeLines(c(paste("commit:", system2("git", c("-C", ai_eval_quote(repo), "rev-parse", "--short", "HEAD"), stdout = TRUE)),
             paste("date:", format(Sys.time(), tz = "UTC")), paste("model:", if (nzchar(model)) model else "default"), paste("skill:", skill_dir),
             paste("agent:", ai_eval_version(exe))), file.path(work, "run-info.txt"))

## Codex prints JSON lines; score.R reads agent.json as Claude Code writes it (total_cost_usd, num_turns), so the
## events are summarised into that form: turns = completed items (commands, file changes, messages), cost from the
## summed token usage at the prices given.
codex_summary <- function(jsonl) {
  ev <- lapply(readLines(jsonl, warn = FALSE), function(l) tryCatch(jsonlite::fromJSON(l), error = function(e) NULL))
  ev <- Filter(Negate(is.null), ev)
  type <- vapply(ev, function(e) if (is.null(e$type)) "" else e$type, "")
  use <- lapply(ev[type == "turn.completed"], `[[`, "usage")
  tok <- function(k) sum(vapply(use, function(u) if (is.null(u[[k]])) 0 else as.numeric(u[[k]]), 0))
  input <- tok("input_tokens"); cached <- tok("cached_input_tokens"); output <- tok("output_tokens")
  list(agent = "codex", is_error = any(type %in% c("turn.failed", "error")), num_turns = sum(type == "item.completed"),
       input_tokens = input, cached_input_tokens = cached, output_tokens = output,
       total_cost_usd = if (anyNA(price)) NULL else (input * price[["input"]] + output * price[["output"]]) / 1e6)
}

## one run: folder, data, prompt, (skill), agent
run_one <- function(task, cond, rep) {
  dir <- file.path(work, "runs", sprintf("%s__%s__%02d", task, cond, rep))
  if (file.exists(file.path(dir, "agent.json"))) return(dir)          # (resume: done runs are kept)
  unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
  t <- ai_eval_tasks[[task]]
  utils::write.csv(t$data(), file.path(dir, "data.csv"), row.names = FALSE)
  prompt <- paste(t$prompt, if (cond != "none") "Use the R package predictmeans.", ai_eval_common)
  writeLines(prompt, file.path(dir, "prompt.txt"))
  env <- c(paste0("R_LIBS=", lib), "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE")
  if (agent == "claude") {
    if (cond == "skill") {
      sk <- file.path(dir, ".claude", "skills")
      dir.create(sk, recursive = TRUE)
      file.copy(skill_dir, sk, recursive = TRUE); file.rename(file.path(sk, basename(skill_dir)), file.path(sk, "predictmeans"))
    }
    ## the prompt is read from stdin (no quoting of a long text through a shell)
    a <- c("-p", "--output-format", "json", "--max-turns", "40", "--setting-sources", "project",
           "--strict-mcp-config", "--permission-mode", "acceptEdits",
           "--allowedTools", ai_eval_quote("Bash Read Write Edit Glob Grep Skill"),
           "--disallowedTools", ai_eval_quote("WebFetch WebSearch"),
           if (nzchar(model)) c("--model", ai_eval_quote(model)))
    ai_eval_run(exe, a, dir = dir, env = c(env, "CLAUDE_CODE_ADDITIONAL_DIRECTORIES_CLAUDE_MD=0"),
                stdin = "prompt.txt", stdout = "agent.json", stderr = "agent.err", timeout = 1800)
  } else {
    ## its own git repository: Codex reads project skills (.agents/skills) and AGENTS.md from the working
    ## directory up to the repository root, so nothing above the run folder is read
    system2("git", c("init", "-q", ai_eval_quote(dir)))
    if (cond == "skill") {
      sk <- file.path(dir, ".agents", "skills")
      dir.create(sk, recursive = TRUE)
      file.copy(skill_dir, sk, recursive = TRUE); file.rename(file.path(sk, basename(skill_dir)), file.path(sk, "predictmeans"))
    }
    ## workspace-write sandbox: writes in the run folder only, no network (so no web search or package installs);
    ## the prompt is read from stdin
    a <- c("exec", "--json", "--sandbox", "workspace-write", "--skip-git-repo-check", "--ignore-user-config",
           if (nzchar(model)) c("--model", ai_eval_quote(model)), "-")
    ai_eval_run(exe, a, dir = dir, env = env, stdin = "prompt.txt", stdout = "agent.jsonl", stderr = "agent.err",
                timeout = 1800)
    writeLines(jsonlite::toJSON(codex_summary(file.path(dir, "agent.jsonl")), auto_unbox = TRUE, null = "null"),
               file.path(dir, "agent.json"))
  }
  dir
}

grid <- expand.grid(rep = seq_len(reps), cond = conds, task = tasks, stringsAsFactors = FALSE)
done <- ai_eval_apply(nrow(grid), function(i) run_one(grid$task[i], grid$cond[i], grid$rep[i]), ncore)
cat(length(done), "runs in", file.path(work, "runs"), "\n")
