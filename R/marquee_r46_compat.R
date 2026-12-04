# marquee_r46_compat.R
# marquee 1.4.0 registers merge_element(<element_text>, <element_marquee>) as a method that
# assumes element_marquee is a list-based S3 object (`unclass(old)[idx]`). Under R >= 4.6 S7
# objects are not lists, so ANY ggplot with a legend and a marquee root text element fails
# ("Can't merge the `text` theme element"). This replaces that one method: properties left
# NULL in the child element_text are filled from the marquee parent, and the result stays an
# element_marquee (as marquee's own method intended). No-op when the bug is absent.
`%||%` <- function(a, b) if (is.null(a)) b else a
local({
  if (!requireNamespace("marquee", quietly = TRUE)) return(invisible())
  probe <- try(ggplot2::merge_element(ggplot2::element_text(hjust = 0),
                                      marquee::element_marquee(size = 8)), silent = TRUE)
  if (!inherits(probe, "try-error")) return(invisible())
  # S7 stores methods inside the generic's own environment, so registering on a local
  # copy of the generic changes ggplot2's generic.
  merge_generic <- ggplot2::merge_element
  marquee_class <- S7::S7_class(marquee::element_marquee(size = 8))   # the S7 class object
  S7::method(merge_generic, list(ggplot2::element_text, marquee_class)) <- function(new, old, ...) {
    p_new <- S7::props(new); p_old <- S7::props(old)
    shared <- intersect(names(p_new), names(p_old))
    merged <- lapply(setNames(shared, shared), function(nm) p_new[[nm]] %||% p_old[[nm]])
    S7::set_props(old, merged)
  }
  stopifnot(!inherits(try(ggplot2::merge_element(ggplot2::element_text(hjust = 0),
                                                 marquee::element_marquee(size = 8)),
                          silent = TRUE), "try-error"))
  message("marquee_r46_compat: patched merge_element(element_text, element_marquee)")
})
