## AI evaluation of predictmeans: run an AI agent (Claude Code, headless) on each task, with and without the
## predictmeans agent skill (inst/skills/predictmeans). Conditions: "none" (the question only), "named" (the
## question + "Use the R package predictmeans."), "skill" (as "named", with the skill installed). Each run gets its own folder OUTSIDE the repository (so no
## CLAUDE.md of the package is read): data.csv, prompt.txt, and in condition "skill" the skill in
## .claude/skills/predictmeans/. The agent sees only project settings, no MCP servers and no web tools; R finds
## the current source of predictmeans first (installed once into <work>/lib).
##
## Rscript dev/ai-eval/run.R work=<dir> [reps=1] [tasks=a,b] [conditions=none,named,skill] [model=<alias>] [ncore=4]
## Then: Rscript dev/ai-eval/score.R work=<dir>; Rscript dev/ai-eval/analyse.R work=<dir>.

args <- commandArgs(TRUE)
arg <- function(k, default) { a <- sub(paste0("^", k, "="), "", grep(paste0("^", k, "="), args, value = TRUE))
  if (length(a)) a else default }
repo <- normalizePath(".")
stopifnot(file.exists(file.path(repo, "DESCRIPTION")), file.exists(file.path(repo, "dev/ai-eval/tasks.R")))
source(file.path(repo, "dev/ai-eval/tasks.R"))
work <- arg("work", "")
if (!nzchar(work)) stop("give work=<dir> (outside the repository): score.R and analyse.R read the runs there.")
if (dir.exists("~/.claude/skills/predictmeans"))
  stop("~/.claude/skills/predictmeans exists: the 'none' and 'named' runs could load it. Move it away first.")
if (startsWith(normalizePath(work, mustWork = FALSE), repo)) stop("work must be outside the repository.")
reps <- as.integer(arg("reps", "1"))
tasks <- strsplit(arg("tasks", paste(names(ai_eval_tasks), collapse = ",")), ",")[[1]]
conds <- strsplit(arg("conditions", "none,named,skill"), ",")[[1]]
model <- arg("model", "")
ncore <- as.integer(arg("ncore", "4"))
stopifnot(all(tasks %in% names(ai_eval_tasks)), all(conds %in% c("none", "named", "skill")))
dir.create(work, recursive = TRUE, showWarnings = FALSE)

## the current source of predictmeans, installed once
lib <- file.path(work, "lib")
if (!dir.exists(file.path(lib, "predictmeans"))) {
  dir.create(lib, showWarnings = FALSE)
  st <- system2("R", c("CMD", "INSTALL", "--no-docs", "--no-multiarch", paste0("--library=", lib), repo),
                stdout = FALSE, stderr = FALSE, env = "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE")
  if (st != 0) stop("R CMD INSTALL failed.")
}
writeLines(c(paste("commit:", system2("git", c("-C", repo, "rev-parse", "--short", "HEAD"), stdout = TRUE)),
             paste("date:", format(Sys.time(), tz = "UTC")), paste("model:", if (nzchar(model)) model else "default"),
             paste("agent:", system2("claude", "--version", stdout = TRUE))), file.path(work, "run-info.txt"))

## one run: folder, data, prompt, (skill), agent
run_one <- function(task, cond, rep) {
  dir <- file.path(work, "runs", sprintf("%s__%s__%02d", task, cond, rep))
  if (file.exists(file.path(dir, "agent.json"))) return(dir)          # (resume: done runs are kept)
  unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
  t <- ai_eval_tasks[[task]]
  utils::write.csv(t$data(), file.path(dir, "data.csv"), row.names = FALSE)
  prompt <- paste(t$prompt, if (cond != "none") "Use the R package predictmeans.", ai_eval_common)
  writeLines(prompt, file.path(dir, "prompt.txt"))
  if (cond == "skill") {
    sk <- file.path(dir, ".claude", "skills", "predictmeans")
    dir.create(sk, recursive = TRUE)
    file.copy(file.path(repo, "inst/skills/predictmeans/SKILL.md"), sk)
  }
  a <- c("-p", shQuote(prompt), "--output-format", "json", "--max-turns", "40", "--setting-sources", "project",
         "--strict-mcp-config", "--permission-mode", "acceptEdits",
         "--allowedTools", shQuote("Bash Read Write Edit Glob Grep Skill"),
         "--disallowedTools", shQuote("WebFetch WebSearch"), if (nzchar(model)) c("--model", model))
  env <- c(paste0("R_LIBS=", lib), "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE", "CLAUDE_CODE_ADDITIONAL_DIRECTORIES_CLAUDE_MD=0")
  cmd <- sprintf("cd %s && %s timeout 1800 claude %s > agent.json 2> agent.err", shQuote(dir),
                 paste(env, collapse = " "), paste(a, collapse = " "))
  system(cmd)
  dir
}

grid <- expand.grid(rep = seq_len(reps), cond = conds, task = tasks, stringsAsFactors = FALSE)
done <- parallel::mclapply(seq_len(nrow(grid)), function(i) run_one(grid$task[i], grid$cond[i], grid$rep[i]),
                           mc.cores = ncore, mc.preschedule = FALSE)
cat(length(done), "runs in", file.path(work, "runs"), "\n")
