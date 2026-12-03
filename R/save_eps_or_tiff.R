# =============================================================================
# save_eps_or_tiff.R
# -----------------------------------------------------------------------------
# Estuaries & Coasts artwork rule: EPS for vector graphics, TIFF for halftones.
#
#   save_eps_or_tiff(plot, stem, width, height, units = "in", dpi = 600)
#   save_eps_or_tiff(NULL, stem, ..., draw = function() { <base graphics> }, pointsize = 8)
#
# Writes <stem>.eps with R's postscript() device (Helvetica, standard PS font).
# The EPS is only kept when the figure survives the PostScript device intact.
# R's postscript() cannot do three things, and each makes the figure a "halftone"
# that falls back to a 600-dpi LZW <stem>.tiff (ragg) instead:
#   1. semi-transparency (alpha < 1): the device DROPS those layers, with a warning
#   2. raster layers (geom_raster, annotation_raster, map tiles): embedded as bitmaps
#   3. characters outside the WinAnsi (CP1252) set, e.g. Δ ≥ ⁻ (en-dash and curly quotes are OK):
#      substituted with "." or ASCII. Plotmath (expression(Delta), m^3) is fine (Symbol font).
# Cairo's cairo_ps() would handle (1) by rasterising, but cairo is not available
# on this Mac (it needs XQuartz), and a part-rasterised EPS is not true vector art.
#
# The function returns the path it wrote (invisibly) and messages which format
# and why. It never leaves a half-broken EPS behind.
# =============================================================================

save_eps_or_tiff <- function(plot, stem, width, height, units = c("in", "cm", "mm"),
                             dpi = 600, draw = NULL, pointsize = 12,
                             force_tiff = FALSE) {
  units <- match.arg(units)
  k <- c("in" = 1, cm = 1 / 2.54, mm = 1 / 25.4)[[units]]
  w_in <- width * k; h_in <- height * k
  stem <- sub("\\.(eps|tiff?|pdf|png)$", "", stem)
  eps  <- paste0(stem, ".eps"); tif <- paste0(stem, ".tiff")
  render <- function() if (is.null(draw)) print(plot) else draw()

  problems <- if (force_tiff) "force_tiff = TRUE" else character(0)
  if (!force_tiff) {
    withCallingHandlers({
      grDevices::postscript(eps, width = w_in, height = h_in, horizontal = FALSE,
                            onefile = FALSE, paper = "special", family = "Helvetica",
                            colormodel = "srgb", bg = "white", pointsize = pointsize,
                            encoding = "WinAnsi.enc")   # adds – — ‘ ’ “ ” • … to Latin-1
      tryCatch(render(), finally = grDevices::dev.off())
    }, warning = function(wn) {
      msg <- conditionMessage(wn)
      if (grepl("semi-transparency|conversion failure|substituted for|font", msg)) {
        problems <<- c(problems, msg)
        invokeRestart("muffleWarning")
      }
    })
    ps <- readLines(eps, warn = FALSE, encoding = "latin1")
    if (any(grepl("^\\s*(color)?image\\s*$", ps, useBytes = TRUE)))
      problems <- c(problems, "raster image layer")
  }

  if (length(problems)) {
    if (file.exists(eps)) unlink(eps)
    ragg::agg_tiff(tif, width = w_in, height = h_in, units = "in", res = dpi,
                   compression = "lzw", background = "white", pointsize = pointsize)
    tryCatch(render(), finally = grDevices::dev.off())
    why <- unique(sub("^(semi-transparency).*", "\\1", substr(problems, 1, 70)))
    message("wrote ", tif, " (TIFF halftone; not EPS-compatible: ",
            paste(head(why, 3), collapse = "; "), ")")
    return(invisible(tif))
  }
  message("wrote ", eps, " (EPS vector, ", round(w_in * 25.4), " x ", round(h_in * 25.4), " mm)")
  invisible(eps)
}
