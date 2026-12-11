## AI evaluation of predictmeans: a second AI grades each run against the task's rubric (tasks.R, `rubric`). The
## grader sees the task, the rubric, the reference values, analysis.R, report.md and results.json, has no tools,
## and answers {"pass": true/false, "reason": "..."} (a JSON schema). Its verdict is written to <run>/grade.json;
## score.R then adds the check `grade`. Runs already graded are kept. Claude Code only (headless `claude -p`).
##
## Rscript dev/ai-eval/grade.R work=<dir> [model=haiku] [ncore=4]

args <- commandArgs(TRUE)
arg <- function(k, default) { a <- sub(paste0("^", k, "="), "", grep(paste0("^", k, "="), args, value = TRUE))
  if (length(a)) a else default }
work <- arg("work", "")
stopifnot(nzchar(work), dir.exists(file.path(work, "runs")))
repo <- normalizePath(".")
source(file.path(repo, "dev/ai-eval/tasks.R"))
source(file.path(repo, "dev/ai-eval/proc.R"))
model <- arg("model", "haiku")
ncore <- as.integer(arg("ncore", "4"))
exe <- ai_eval_exe("claude")
.libPaths(c(file.path(work, "lib"), .libPaths()))
refs <- lapply(ai_eval_tasks, function(t) suppressMessages(suppressWarnings(t$reference(t$data()))))

schema <- '{"type":"object","properties":{"pass":{"type":"boolean"},"reason":{"type":"string"}},"required":["pass","reason"]}'
intro <- paste(
  "You grade one answer of an AI data analyst to a statistics task. Judge whether the statistical method and the",
  "report meet the rubric: the right model or design, the right quantity, and the cautions the rubric names.",
  "The numbers are also checked by a script; use the reference values only to see whether the method was right.",
  "Wording does not matter; a wrong method or a missing required caution fails. Answer with pass and one short",
  "reason.")
clip <- function(x, n = 6000) if (nchar(x) > n) paste0(substr(x, 1, n), "\n[... cut]") else x
rd <- function(f) if (file.exists(f)) paste(readLines(f, warn = FALSE), collapse = "\n") else "(missing)"

grade_one <- function(dir) {
  out <- file.path(dir, "grade.json")
  if (file.exists(out)) return(invisible(out))
  task <- strsplit(basename(dir), "__")[[1]][1]; t <- ai_eval_tasks[[task]]
  if (is.null(t$rubric)) return(invisible(NULL))
  gd <- file.path(work, "grades", basename(dir)); dir.create(gd, recursive = TRUE, showWarnings = FALSE)
  writeLines(c(intro, "", "## Task", t$prompt, "", "## Rubric", t$rubric, "",
               "## Reference values", jsonlite::toJSON(refs[[task]], auto_unbox = TRUE, digits = 6, na = "null"), "",
               "## analysis.R", clip(rd(file.path(dir, "analysis.R"))), "", "## report.md", clip(rd(file.path(dir, "report.md"))),
               "", "## results.json", clip(rd(file.path(dir, "results.json")), 3000)), file.path(gd, "prompt.txt"))
  a <- c("-p", "--output-format", "json", "--tools", ai_eval_quote(""), "--setting-sources", "project",
         "--strict-mcp-config", "--json-schema", ai_eval_quote(schema), "--model", ai_eval_quote(model))
  ai_eval_run(exe, a, dir = gd, env = "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE", stdin = "prompt.txt",
              stdout = "grader.json", stderr = "grader.err", timeout = 600)
  g <- tryCatch(jsonlite::fromJSON(file.path(gd, "grader.json")), error = function(e) NULL)
  v <- g$structured_output
  if (is.null(v) || !is.logical(v$pass)) return(invisible(NULL))         # (no verdict: graded again next time)
  writeLines(jsonlite::toJSON(list(pass = v$pass, reason = v$reason, model = model,
                                   cost_usd = if (is.null(g$total_cost_usd)) NA else g$total_cost_usd),
                              auto_unbox = TRUE), out)
  invisible(out)
}

dirs <- list.dirs(file.path(work, "runs"), recursive = FALSE)
done <- ai_eval_apply(length(dirs), function(i) grade_one(dirs[i]), ncore)
cat(sum(file.exists(file.path(dirs, "grade.json"))), "of", length(dirs), "runs graded in", work, "\n")
