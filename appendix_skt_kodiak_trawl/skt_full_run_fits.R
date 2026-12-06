# =============================================================================
# skt_full_run_fits.R -- command-line runner for the full-record (WY2002-2023) SKT fits
# -----------------------------------------------------------------------------
# Evaluates the data + model-definition chunks of skt_full_record_appendix.Rmd (by
# chunk label, so the notebook stays the single source of truth), then fits the
# requested models. Existing fits are skipped (their LOO sidecar exists). Outputs go
# to appendix_skt_kodiak_trawl/full_record/; the WY2017-2021 outputs are never touched.
#
# Usage, from the repository root:
#   Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R               # every fit in fit_defs
#   Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R 0,1,2,9,10    # a subset
#   Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R data          # build the dataset only
# On 8 cores, run two processes at once on disjoint subsets (each uses 4 chains).
# After fitting:
#   Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R post          # comparison, DHARMa, cache, figures
#   SKT_SKIP_DHARMA=TRUE Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R post   # figures only
# WY2018-2021 (TPS years) refit from database counts (outputs in appendix_skt_kodiak_trawl/wy2018_2021_db/):
#   SKT_RUN=wy2018_2021 Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R [nums|post]
#   Rscript appendix_skt_kodiak_trawl/skt_full_run_fits.R codend        # cod-end mesh sensitivity (top 2)
# =============================================================================

RMD <- "appendix_skt_kodiak_trawl/skt_full_record_appendix.Rmd"

rmd_chunks <- function(path) {
  lines  <- readLines(path, warn = FALSE)
  starts <- grep("^```\\{r", lines)
  ends   <- grep("^```\\s*$", lines)
  out <- list()
  for (s in starts) {
    e     <- ends[ends > s][1]
    label <- sub("^```\\{r[ ,]*([A-Za-z0-9_.-]+).*$", "\\1", lines[s])
    out[[label]] <- paste(lines[(s + 1):(e - 1)], collapse = "\n")
  }
  out
}

run_chunks <- function(labels, chunks = rmd_chunks(RMD), env = globalenv()) {
  for (l in labels) {
    if (is.null(chunks[[l]])) stop("no chunk labelled '", l, "' in ", RMD)
    message(">> chunk ", l)
    eval(parse(text = chunks[[l]]), envir = env)
  }
}

DATA_CHUNKS <- c("setup", "config", "export-accdb", "skt-tows", "build-checks", "model-data",
                 "correlation-screen", "priors", "fit-defs", "fit-runner")
POST_CHUNKS <- c("comparison", "fit-diagnostics", "dharma-fn",
                 if (!isTRUE(as.logical(Sys.getenv("SKT_SKIP_DHARMA")))) "dharma-run",
                 "cache-fns", "build-or-load-cache", "fig-helpers", "fig-comparison-fn",
                 "fig-comparison", "fig-forest-fn", "fig-forest", "fig-ce-fn", "fig-ce")

args <- commandArgs(trailingOnly = TRUE)
run_chunks(DATA_CHUNKS)

if (length(args) && args[1] == "data") {
  # dataset only
} else if (length(args) && args[1] == "post") {
  run_chunks(POST_CHUNKS)
} else if (length(args) && args[1] == "codend") {
  run_chunks(c("comparison", "codend-sensitivity"))
} else {
  nums <- if (length(args)) as.integer(strsplit(args[1], ",")[[1]]) else ALL_NUMS
  run_skt_fits(nums)
}
message("done")
