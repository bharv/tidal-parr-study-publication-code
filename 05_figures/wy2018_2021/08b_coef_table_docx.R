# =============================================================================
# 08b_coef_table_docx.R
# -----------------------------------------------------------------------------
# Word version of the WY2018-2021 stacked-model coefficient table: one table per survey
# (Table X.a TPS, X.b EDSM, X.c SKT), TRANSPOSED so terms are rows and models are columns
# (left to right by stacking weight), with each cell's median over its [90% CrI] on a second
# line. Only the terms a survey uses are listed. Shared footnotes follow Table X.c.
#
# Reads the wide CSV written by 08_build_wy1821_coef_table.R (which sources this file at its
# end), so it can be rerun on its own in seconds:
#
#   Rscript 05_figures/wy2018_2021/08b_coef_table_docx.R
#
# Writes output_figs/table_stacked_model_coefficients_wy1821.docx via pandoc (HTML -> docx)
# with a reference document derived from pandoc's default: Helvetica, table text 8 pt,
# landscape US Letter (EDSM's 9 model columns need the 9-in text width), upright captions.
# No officer/flextable needed. Widths, orientation etc. are left to Word.
# =============================================================================

local({
  CSV  <- "output_figs/table_stacked_model_coefficients_wy1821.csv"
  DOCX <- "output_figs/table_stacked_model_coefficients_wy1821.docx"
  DASH <- "\u2014"
  CELL_PT <- 8                                   # table text size (pt)
  TERM_PCT  <- 16                                # term column, % of the 9-in landscape text width
  MODEL_PCT <- 9.3                               # each model column (~0.84 in: "[−1.70, −0.51]" at 8 pt)

  tab <- utils::read.csv(CSV, check.names = FALSE, encoding = "UTF-8",
                         colClasses = "character", fileEncoding = "UTF-8-BOM")

  esc   <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
                         gsub(">", "&gt;", x, fixed = TRUE) }
  minus <- function(x) gsub("(^|[ \\[(])-(?=[0-9])", "\\1\u2212", x, perl = TRUE)   # true minus sign
  cell  <- function(x) {                                       # "m [lo, hi]" -> m <br> [lo, hi]
    x <- minus(esc(x))
    x <- sub("^(\\S+) (\\[.*\\])$", "\\1<br>\\2", x)
    x <- sub("^(\\S+) (\u00b1) (.*)$", "\\1<br>\\2\u00a0\\3", x)   # ELPD: est <br> +/- SE
    gsub(", ", ",\u00a0", x, fixed = TRUE)                    # never break inside [lo, hi]
  }

  info <- list(
    TPS  = list(id = "X.a", name = "Tidal Parr Survey (TPS)", crit = "PSIS leave-one-out cross-validation"),
    EDSM = list(id = "X.b", name = "Enhanced Delta Smelt Monitoring program (EDSM)",
                crit = "5-fold cross-validation with folds grouped by station"),
    SKT  = list(id = "X.c", name = "Spring Kodiak Trawl survey (SKT)", crit = "PSIS leave-one-out cross-validation"))

  html <- c('<html><head><meta charset="utf-8"></head><body>')
  for (sv in names(info)) {
    s  <- tab[tab$Survey == sv, , drop = FALSE]
    rows <- setdiff(names(s), c("Survey", "Model", "ELPD criterion"))
    rows <- rows[vapply(rows, function(r) any(s[[r]] != DASH), logical(1))]   # terms this survey uses
    I <- info[[sv]]
    html <- c(html, sprintf(
      '<table><caption>Table %s. %s, water years 2018\u20132021: coefficients of the stacking-weighted negative-binomial catch models for juvenile Chinook Salmon &lt; 75 mm fork length. Columns are models (numbers as in the forest plot), ordered by stacking weight; cells give the posterior median and [90%% credible interval]; %s = term not in the model. ELPD from %s.</caption>',
      I$id, I$name, DASH, I$crit))
    html <- c(html, "<colgroup>", sprintf('<col style="width: %g%%">', TERM_PCT),
              rep(sprintf('<col style="width: %g%%">', MODEL_PCT), nrow(s)), "</colgroup>")
    html <- c(html, "<thead><tr><th>Term</th>",
              sprintf("<th>Model %s</th>", s$Model), "</tr></thead><tbody>")
    for (r in rows)
      html <- c(html, sprintf("<tr><td>%s</td>%s</tr>", esc(r),
                              paste(sprintf("<td>%s</td>", cell(s[[r]])), collapse = "")))
    html <- c(html, "</tbody></table>")
    if (sv != "SKT") html <- c(html, "<p></p>")
  }
  # shared footnotes, after Table X.c (same text as figure_captions.txt)
  notes <- c(
    "a. Coefficients are on the log scale (log link), per one standard deviation of the covariate (z-score), as in the forest plot. Categorical terms are contrasts with the reference level: TPS edge type vs. Cut Bank; EDSM and SKT water body vs. Distributary.",
    "b. The intercept is log catch per 10,000 m\u00b3 of water sampled (model offset log volume, m\u00b3) with continuous covariates at their survey means and categorical covariates at the reference level.",
    "c. Only models with stacking weight \u2265 0.01 are shown, the same cutoff as the forest plot. Those left out carry a combined weight of 0.0001 (TPS, 11 models), 0.0018 (EDSM, 13 models) and 0.0063 (SKT, 14 models).",
    "d. ELPD (expected log predictive density, \u00b1 SE) comes from the criterion used for that survey's stacking weights; it can be compared among models within a survey, not across surveys.",
    "e. NB shape is the negative-binomial shape parameter (variance = \u03bc + \u03bc\u00b2/shape; small values mean strong overdispersion). SD station intercept is the standard deviation of the station random intercept (EDSM and SKT; TPS models have none). SD water-year-day smooth is the standard deviation of the penalised spline on water-year day, s(water_year_day), in every model; the spline's linear basis coefficient is not shown.")
  html <- c(html, sprintf("<p>%s</p>", minus(esc(notes))), "</body></html>")

  # ---- reference docx: pandoc default, Helvetica, table cells CELL_PT pt, tight spacing ----
  pandoc <- rmarkdown::pandoc_exec()
  tmp <- tempfile("refdoc"); dir.create(tmp)
  ref <- file.path(tmp, "ref.docx")
  system2(pandoc, c("-o", shQuote(ref), "--print-default-data-file", "reference.docx"))
  ux <- file.path(tmp, "x"); utils::unzip(ref, exdir = ux)
  sp <- file.path(ux, "word", "styles.xml"); st <- readLines(sp, warn = FALSE, encoding = "UTF-8")
  st <- paste(st, collapse = "\n")
  st <- sub('<w:rFonts w:asciiTheme="minorHAnsi" w:eastAsiaTheme="minorEastAsia" w:hAnsiTheme="minorHAnsi" w:cstheme="minorBidi" />',
            '<w:rFonts w:ascii="Helvetica" w:hAnsi="Helvetica" w:eastAsia="Helvetica" w:cs="Helvetica" />', st, fixed = TRUE)
  st <- sub('<w:sz w:val="24" />\n        <w:szCs w:val="24" />',
            '<w:sz w:val="20" />\n        <w:szCs w:val="20" />', st, fixed = TRUE)          # body 10 pt
  compact_old <- '<w:basedOn w:val="BodyText" />\n    <w:qFormat />\n    <w:pPr>\n      <w:spacing w:before="36" w:after="36" />\n    </w:pPr>'
  stopifnot(grepl(compact_old, st, fixed = TRUE))
  st <- sub(compact_old, sprintf(paste0('<w:basedOn w:val="BodyText" />\n    <w:qFormat />\n    <w:pPr>\n',
            '      <w:spacing w:before="0" w:after="0" />\n    </w:pPr>\n    <w:rPr><w:sz w:val="%d" /><w:szCs w:val="%d" /></w:rPr>'),
            2L * CELL_PT, 2L * CELL_PT), st, fixed = TRUE)
  # table captions: upright 10 pt (pandoc's Caption style is italic)
  st <- sub('(?s)(<w:style w:type="paragraph" w:styleId="Caption">.*?)<w:rPr>\\s*<w:i />\\s*</w:rPr>',
            '\\1<w:rPr><w:sz w:val="20" /><w:szCs w:val="20" /></w:rPr>', st, perl = TRUE)
  stopifnot(!grepl('(?s)w:styleId="Caption">((?!</w:style>).)*<w:i />', st, perl = TRUE))
  writeLines(st, sp, useBytes = TRUE)
  # landscape US Letter, 1-in margins (pandoc takes the page setup from the reference doc)
  dp <- file.path(ux, "word", "document.xml"); dx <- paste(readLines(dp, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  stopifnot(grepl("<w:sectPr>", dx, fixed = TRUE))
  dx <- sub("<w:sectPr>(\\s*<w:footnotePr>)", paste0('<w:sectPr>\n      <w:pgSz w:w="15840" w:h="12240" w:orient="landscape" />',
            '\n      <w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0" />\\1'), dx)
  stopifnot(grepl('w:orient="landscape"', dx, fixed = TRUE))
  writeLines(dx, dp, useBytes = TRUE)
  ref2 <- file.path(tmp, "ref2.docx")
  old <- setwd(ux); on.exit(setwd(old), add = TRUE)
  utils::zip(ref2, files = list.files(".", recursive = TRUE, all.files = TRUE), flags = "-qX")
  setwd(old)

  hp <- file.path(tmp, "tables.html"); writeLines(html, hp, useBytes = TRUE)
  rc <- system2(pandoc, c(shQuote(hp), "-f", "html", "-t", "docx",
                          paste0("--reference-doc=", shQuote(ref2)), "-o", shQuote(normalizePath(dirname(DOCX))
                          |> file.path(basename(DOCX)))))
  if (rc != 0) stop("pandoc failed")

  # ---- absolute column widths -------------------------------------------------------
  # pandoc sizes the grid for its own assumed text width and Word/Quick Look honour the grid
  # under a fixed layout, so rewrite each table's grid, cell widths and table width in twips
  # for the 9-in (12,960 twip) landscape text width: term TERM_PCT %, models MODEL_PCT % each.
  TEXT_TW <- 12960L
  term_tw <- round(TEXT_TW * TERM_PCT / 100); mod_tw <- round(TEXT_TW * MODEL_PCT / 100)
  ox <- file.path(tmp, "out"); utils::unzip(DOCX, exdir = ox)
  dp <- file.path(ox, "word", "document.xml")
  dx <- paste(readLines(dp, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  parts <- strsplit(dx, "<w:tbl>", fixed = TRUE)[[1]]
  stopifnot(length(parts) == 4L)                                # 3 tables
  for (i in 2:4) {
    pt <- parts[i]
    nc <- lengths(regmatches(pt, gregexpr("<w:gridCol ", pt, fixed = TRUE)))
    widths <- c(term_tw, rep(mod_tw, nc - 1L))
    grid <- paste0("<w:tblGrid>", paste(sprintf('<w:gridCol w:w="%d" />', widths), collapse = ""), "</w:tblGrid>")
    pt <- sub("<w:tblGrid>.*?</w:tblGrid>", grid, pt, perl = TRUE)
    pt <- sub('<w:tblW w:type="pct" w:w="[0-9]+" />', sprintf('<w:tblW w:type="dxa" w:w="%d" />', sum(widths)), pt)
    # every row has nc cells with an empty <w:tcPr />: give the k-th cell of each row its width
    rows <- strsplit(pt, "<w:tr>", fixed = TRUE)[[1]]
    for (r in seq_along(rows)[-1]) {
      cells <- strsplit(rows[r], "<w:tcPr />", fixed = TRUE)[[1]]
      if (length(cells) - 1L != nc) next
      rows[r] <- paste0(cells[1], paste0(sprintf('<w:tcPr><w:tcW w:w="%d" w:type="dxa" /></w:tcPr>', widths),
                                         cells[-1], collapse = ""))
    }
    parts[i] <- paste(rows, collapse = "<w:tr>")
  }
  writeLines(paste(parts, collapse = "<w:tbl>"), dp, useBytes = TRUE)
  file.remove(DOCX)
  old <- setwd(ox); utils::zip(normalizePath(file.path(old, dirname(DOCX))) |> file.path(basename(DOCX)),
                                files = list.files(".", recursive = TRUE, all.files = TRUE), flags = "-qX")
  setwd(old)
  cat("wrote", DOCX, "\n")
})
