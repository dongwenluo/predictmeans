## AI evaluation: run one external program in a folder, with extra environment variables, a time limit and
## stdin/stdout/stderr files. Base R only, the same on Windows, macOS and Linux (no Unix shell: no `cd &&`,
## no `VAR=value cmd`, no `timeout`). Used by run.R (the agent) and score.R (Rscript analysis.R).

## Windows: npm installs the agents as .cmd shims, which only cmd.exe starts; arguments then go through cmd's
## quoting rules
ai_eval_windows <- .Platform$OS.type == "windows"
ai_eval_quote <- function(x) shQuote(x, type = if (ai_eval_windows) "cmd" else "sh")

ai_eval_exe <- function(name) {
  p <- Sys.which(name)
  if (!nzchar(p) && ai_eval_windows) p <- Sys.which(paste0(name, ".cmd"))
  if (!nzchar(p)) stop("'", name, "' is not on the PATH.")
  unname(p)
}

## status of the program: 0 for success; 124 when it ran out of time (as `timeout`)
ai_eval_run <- function(exe, args = character(), dir = ".", env = character(), stdin = "", stdout = FALSE,
                        stderr = FALSE, timeout = 0) {
  old_wd <- setwd(dir); on.exit(setwd(old_wd), add = TRUE)
  if (length(env)) {
    keys <- sub("=.*$", "", env)
    old <- Sys.getenv(keys, unset = NA, names = TRUE)
    on.exit({ for (k in keys) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, as.list(old[k])) },
            add = TRUE)
    do.call(Sys.setenv, as.list(stats::setNames(sub("^[^=]*=", "", env), keys)))
  }
  if (ai_eval_windows && grepl("\\.(cmd|bat)$", exe, ignore.case = TRUE)) {
    ## cmd /c drops the first and last quote of the line: wrap the whole command in one more pair
    args <- c("/s", "/c", paste0('"', paste(c(ai_eval_quote(exe), args), collapse = " "), '"'))
    exe <- Sys.getenv("COMSPEC", "cmd.exe")
  } else if (!ai_eval_windows) exe <- ai_eval_quote(exe)      # (Windows: system2() quotes the program itself)
  st <- suppressWarnings(system2(exe, args, stdin = stdin, stdout = stdout, stderr = stderr, timeout = timeout))
  if (is.null(st)) 0L else as.integer(st)
}

## one job per grid row: in parallel by forking on macOS and Linux, one at a time on Windows (no fork; each job
## sets the working directory and environment of this R process)
ai_eval_apply <- function(n, fun, ncore = 1) {
  if (ai_eval_windows || ncore <= 1) lapply(seq_len(n), fun)
  else parallel::mclapply(seq_len(n), fun, mc.cores = ncore, mc.preschedule = FALSE)
}

## the agent's version line (through ai_eval_run(), so .cmd shims work too)
ai_eval_version <- function(exe) {
  f <- tempfile(); on.exit(unlink(f))
  ai_eval_run(exe, "--version", stdout = f)
  v <- if (file.exists(f)) readLines(f, warn = FALSE) else character()
  if (length(v)) v[1] else NA_character_
}
