# =============================================================================
# skt_run_fits.R -- command-line runner for the SKT catch fits
# -----------------------------------------------------------------------------
# Evaluates the data + model-definition chunks of skt_catch_models.Rmd (by chunk
# label, so the notebook stays the single source of truth), then fits the
# requested models. Existing fits are skipped (their LOO sidecar exists).
#
# Usage, from the repository root:
#   Rscript appendix_skt_kodiak_trawl/skt_run_fits.R                 # every fit in fit_defs
#   Rscript appendix_skt_kodiak_trawl/skt_run_fits.R 0,1,2,9,10      # a subset
# On 8 cores, run two processes at once on disjoint subsets (each uses 4 chains).
# After fitting, it can also run the post-fit chunks:
#   Rscript appendix_skt_kodiak_trawl/skt_run_fits.R post             # comparison, DHARMa, cache, figures
# =============================================================================

RMD <- "appendix_skt_kodiak_trawl/skt_catch_models.Rmd"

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

DATA_CHUNKS <- c("setup", "config", "turbidity-download", "skt-tows", "turbidity-fill-fn",
                 "turbidity-validation", "turbidity-apply", "model-data", "correlation-screen",
                 "priors", "fit-defs", "fit-runner")
POST_CHUNKS <- c("comparison", "fit-diagnostics", "dharma-fn", if (!isTRUE(as.logical(Sys.getenv("SKT_SKIP_DHARMA")))) "dharma-run", "cache-fns",
                 "build-or-load-cache", "fig-helpers", "fig-comparison-fn", "fig-comparison",
                 "fig-forest-fn", "fig-forest", "fig-ce-fn", "fig-ce")

args <- commandArgs(trailingOnly = TRUE)
run_chunks(DATA_CHUNKS)

if (length(args) && args[1] == "post") {
  run_chunks(POST_CHUNKS)
} else {
  nums <- if (length(args)) as.integer(strsplit(args[1], ",")[[1]]) else ALL_NUMS
  run_skt_fits(nums)
}
message("done")
