# LaTeX tables, CSV tables and figures of the paper (SPEC 8.8) from the rates_*.csv files of
# 01-05 and the output of 06, written to <out>/tables/. Tables whose study has not been run are
# skipped. Port of make_tables.py, make_extra_tex.py, make_seq_tex.py,
# make_illustration_tex.py and make_figures.py; the code is in R/tables.R.
#
#   Rscript 08_tables.R [--quick] [--out=DIR]

# Folder of this script (works with Rscript, source() and from the working directory).
PAPER_DIR <- local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE))))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (file.exists("00_setup.R")) return(normalizePath("."))
  stop("Run this script from its folder (inst/paper) or with Rscript.")
})
source(file.path(PAPER_DIR, "00_setup.R"))

written <- make_all_tables(cfg)
message(sprintf("%d tables and figures written to %s: %s", length(written),
                file.path(cfg$out, "tables"), paste(written, collapse = ", ")))
