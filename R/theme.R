#' A clean ggplot2 theme and palette for gIVBMA plots
#'
#' `theme_givbma()` is a low-clutter theme used by all plots in the package:
#' white background, no panel border, faint hairline gridlines along the value
#' axis only, no axis ticks, left-aligned titles and unboxed facet labels.
#' Add it to your own plots, or override it by adding another theme to a
#' gIVBMA plot.
#'
#' `givbma_colours()` returns the colour-blind-safe palette used for the
#' roles of a variable and for the outcome and treatment models.
#'
#' @param base_size Base font size in points.
#' @param base_family Base font family.
#' @param grid Which gridlines to draw: `"y"`, `"x"`, `"both"` or `"none"`.
#' @return A [ggplot2::theme()] object (`theme_givbma()`) or a named character
#'   vector of colours (`givbma_colours()`).
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point(colour = givbma_colours()[["instrument"]]) +
#'   theme_givbma(grid = "both")
#' givbma_colours()
#' @export
theme_givbma <- function(base_size = 11, base_family = "",
                         grid = c("y", "x", "both", "none")) {
  grid <- match.arg(grid)
  ink <- "#191919"
  ink2 <- "#666666"
  rule <- "#e6e6e6"
  grid_line <- ggplot2::element_line(colour = rule, linewidth = 0.3)
  blank <- ggplot2::element_blank()

  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = ink),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0,
                                         size = ggplot2::rel(1.1),
                                         margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(colour = ink2, hjust = 0,
                                            margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(colour = ink2, hjust = 0,
                                           size = ggplot2::rel(0.8)),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = blank,
      panel.border = blank,
      panel.grid.minor = blank,
      panel.grid.major.x = if (grid %in% c("x", "both")) grid_line else blank,
      panel.grid.major.y = if (grid %in% c("y", "both")) grid_line else blank,
      panel.spacing = ggplot2::unit(1.2, "lines"),
      axis.ticks = blank,
      axis.line = blank,
      axis.text = ggplot2::element_text(colour = ink2, size = ggplot2::rel(0.85)),
      axis.title = ggplot2::element_text(colour = ink2, size = ggplot2::rel(0.9)),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 6)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 6)),
      strip.background = blank,
      strip.text = ggplot2::element_text(colour = ink, face = "bold", hjust = 0,
                                         size = ggplot2::rel(0.95)),
      legend.position = "top",
      legend.justification = "left",
      legend.title = blank,
      legend.text = ggplot2::element_text(colour = ink, size = ggplot2::rel(0.85)),
      legend.key.size = ggplot2::unit(0.8, "lines"),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = ggplot2::unit(4, "pt")
    )
}

#' @rdname theme_givbma
#' @export
givbma_colours <- function() {
  c(
    instrument = "#257de0",
    both = "#f47230",
    `outcome only` = "#00b894",
    excluded = "#d9d9d9",
    outcome = "#f47230",
    treatment = "#257de0",
    posterior = "#257de0",
    prior = "#bdbdbd",
    ink = "#191919",
    ink2 = "#666666",
    reference = "#8c8c8c"
  )
}
