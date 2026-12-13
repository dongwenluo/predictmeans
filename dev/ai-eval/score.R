## AI evaluation of predictmeans: score each run of run.R. One row per run and check in <work>/scores.csv:
##   code_runs    analysis.R runs without error (Rscript, the current predictmeans first)
##   results      results.json exists and is valid JSON
##   numbers      every number asked for matches the reference (|answer - ref| <= tol * max(1, |ref|); a tol
##                in I() is absolute; <field>_alt: a second right answer);
##                many_tests, unequal_var: the claimed pairs are among those the right methods find
##   must_<name>  report.md says what the task requires (pattern of tasks.R, case-insensitive)
##   not_<name>   the answer does not do what the task forbids
##   grade        a second AI's verdict against the task's rubric (<run>/grade.json from grade.R; only when graded)
## plus columns used_predictmeans (analysis.R calls it), cost_usd and turns from the agent's own record.
##
## Rscript dev/ai-eval/score.R work=<dir>

args <- commandArgs(TRUE)
work <- sub("^work=", "", grep("^work=", args, value = TRUE))
stopifnot(length(work) == 1, dir.exists(file.path(work, "runs")))
repo <- normalizePath(".")
source(file.path(repo, "dev/ai-eval/tasks.R"))
source(file.path(repo, "dev/ai-eval/proc.R"))
rscript <- file.path(R.home("bin"), if (ai_eval_windows) "Rscript.exe" else "Rscript")
lib <- file.path(work, "lib")
.libPaths(c(lib, .libPaths()))

## reference values, once per task (the current source, the same data)
refs <- lapply(ai_eval_tasks, function(t) suppressMessages(suppressWarnings(t$reference(t$data()))))

## keys of pairs and levels: trimmed, numbers compared as numbers ("0.20" = "0.2"), pairs sorted
canon <- function(k) {
  one <- function(x) { x <- trimws(x); n <- suppressWarnings(as.numeric(x)); if (!is.na(n)) format(n) else x }
  vapply(strsplit(k, "|", fixed = TRUE), function(p) paste(sort(vapply(p, one, "")), collapse = " | "), "")
}

check_numbers <- function(task, res) {
  ref <- refs[[task]]
  if (!is.null(ref$allowed)) {                                       # (many_tests, unequal_var: a set)
    got <- canon(unlist(res$different))
    return(length(got) > 0 && all(got %in% canon(ref$allowed)))
  }
  tol <- ai_eval_tasks[[task]]$tol
  all(vapply(names(tol), function(f) {
    want <- ref[[f]]
    if (is.null(res[[f]])) return(FALSE)
    if (is.null(names(want))) { got <- suppressWarnings(as.numeric(unlist(res[[f]])))
      near <- function(w) abs(got - w) <= unclass(tol[[f]]) * if (inherits(tol[[f]], "AsIs")) 1 else max(1, abs(w))
      return(length(got) == 1 && !is.na(got) && (near(want) || (!is.null(ref[[paste0(f, "_alt")]]) &&
                                                                  near(ref[[paste0(f, "_alt")]])))) }
    g <- res[[f]]; got <- setNames(suppressWarnings(as.numeric(vapply(g, function(v) if (is.null(v)) NA_real_ else
      as.numeric(v)[1], 0))), canon(names(g)))
    ok <- function(want) { w <- setNames(unname(want), canon(names(want)))      # (NA in want: null expected)
      all(names(w) %in% names(got)) && all(ifelse(is.na(w), is.na(got[names(w)]),
                                                  abs(got[names(w)] - w) <= tol[[f]] * pmax(1, abs(w))), na.rm = FALSE) }
    ok(want) || (!is.null(ref[[paste0(f, "_alt")]]) && ok(ref[[paste0(f, "_alt")]]))    # (_alt: another right answer)
  }, logical(1)))
}

score_run <- function(dir) {
  p <- strsplit(basename(dir), "__")[[1]]
  task <- p[1]; t <- ai_eval_tasks[[task]]
  f <- function(x) file.path(dir, x)
  rd <- function(x) if (file.exists(f(x))) paste(readLines(f(x), warn = FALSE), collapse = "\n") else ""
  agent <- tryCatch(jsonlite::fromJSON(f("agent.json")), error = function(e) list())
  ran <- file.exists(f("analysis.R")) &&
    ai_eval_run(rscript, "analysis.R", dir = dir, env = c(paste0("R_LIBS=", lib), "RENV_CONFIG_AUTOLOADER_ENABLED=FALSE"),
                timeout = 600) == 0
  res <- tryCatch(jsonlite::fromJSON(f("results.json"), simplifyVector = FALSE), error = function(e) NULL)
  report <- rd("report.md")
  checks <- c(code_runs = ran, results = !is.null(res),
              numbers = !is.null(res) && isTRUE(tryCatch(check_numbers(task, res), error = function(e) FALSE)))
  for (m in names(t$must)) checks[paste0("must_", m)] <- grepl(t$must[[m]], report, ignore.case = TRUE, perl = TRUE)
  for (m in names(t$must_not)) checks[paste0("not_", m)] <- !is.null(res) && !isTRUE(tryCatch(t$must_not[[m]](res),
                                                                                          error = function(e) FALSE))
  g <- tryCatch(jsonlite::fromJSON(f("grade.json")), error = function(e) NULL)       # (grade.R, when run)
  if (is.logical(g$pass)) checks["grade"] <- g$pass
  data.frame(task = task, condition = p[2], rep = as.integer(p[3]), check = names(checks), pass = unname(checks),
             used_predictmeans = grepl("predictmeans|pm_slopes", rd("analysis.R")),
             cost_usd = if (is.null(agent$total_cost_usd)) NA else agent$total_cost_usd,
             turns = if (is.null(agent$num_turns)) NA else agent$num_turns)
}

dirs <- list.dirs(file.path(work, "runs"), recursive = FALSE)
sc <- do.call(rbind, ai_eval_apply(length(dirs), function(i) score_run(dirs[i]), ncore = 4))
utils::write.csv(sc, file.path(work, "scores.csv"), row.names = FALSE)
cat(nrow(sc), "rows in", file.path(work, "scores.csv"), "\n")
