# Configuration shared by all the scripts of inst/paper (SPEC 8.6).
#
# Settings come from environment variables, so that the scripts run unchanged from RStudio,
# Rscript or a background job; command-line flags override them:
#
#   MDH_PAPER_OUT    --out=DIR    output folder (default "output", relative to the working dir)
#   MDH_PAPER_CORES  --cores=N    worker processes (default parallel::detectCores() - 1)
#   MDH_PAPER_QUICK  --quick      "1": quick mode, outputs under <out>/quick/ (--full: "0")
#   MDH_PAPER_SEED                base seed (default 20261206)
#
# Each script defines PAPER_DIR (its own folder) before sourcing this file.

suppressPackageStartupMessages(library(mdhtest))

paper_config <- function(args = commandArgs(trailingOnly = TRUE)) {
  flag <- function(name) {
    a <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(a)) sub(paste0("^--", name, "="), "", a[length(a)]) else NULL
  }
  env <- function(name, default) {
    v <- Sys.getenv(name, "")
    if (nzchar(v)) v else default
  }
  quick <- env("MDH_PAPER_QUICK", "0") == "1"
  if ("--quick" %in% args) quick <- TRUE
  if ("--full" %in% args) quick <- FALSE
  cores <- flag("cores")
  if (is.null(cores)) cores <- env("MDH_PAPER_CORES", NA)
  cores <- suppressWarnings(as.integer(cores))
  if (is.na(cores)) cores <- max(1L, parallel::detectCores() - 1L)
  out <- flag("out")
  if (is.null(out)) out <- env("MDH_PAPER_OUT", "output")
  out <- normalizePath(out, winslash = "/", mustWork = FALSE)
  if (quick) out <- file.path(out, "quick")
  seed <- as.numeric(env("MDH_PAPER_SEED", "20261206"))
  pkg <- normalizePath(system.file(package = "mdhtest"), winslash = "/")
  if (startsWith(tolower(out), tolower(paste0(pkg, "/"))))
    stop("The output folder must not be inside the installed package: set --out or MDH_PAPER_OUT.")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  list(out = out, cores = cores, quick = quick, seed = seed, paper_dir = PAPER_DIR,
       args = args,
       # numbers that quick mode scales down
       B = if (quick) 49L else 499L,
       reps = function(n) if (quick) 10L else as.integer(n))
}

cfg <- paper_config()
source(file.path(PAPER_DIR, "R", "dgps.R"))
source(file.path(PAPER_DIR, "R", "batteries.R"))
source(file.path(PAPER_DIR, "R", "runner.R"))
source(file.path(PAPER_DIR, "R", "studies.R"))
source(file.path(PAPER_DIR, "R", "tables.R"))

message(sprintf("mdhtest %s | %s mode | %d core(s) | output: %s",
                as.character(utils::packageVersion("mdhtest")),
                if (cfg$quick) "QUICK" else "full", cfg$cores, cfg$out))
