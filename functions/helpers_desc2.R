fmt_pt <- function(x, d) sprintf(paste0("%.", d, "f"), x)

fmt_mi <- function(x, d) sprintf(paste0("%.", d, "f [%.", d, "f\u2013%.", d, "f]"),
                                 median(x, na.rm = TRUE),
                                 quantile(x, .25, na.rm = TRUE),
                                 quantile(x, .75, na.rm = TRUE))

from_desc <- function(m, d) {
  i <- match(m, desc_tab01$measure)
  c(fmt_pt(desc_tab01$point[i], d),
    sprintf(paste0("%.", d, "f [%.", d, "f\u2013%.", d, "f]"),
            desc_tab01$median[i], desc_tab01$q1[i], desc_tab01$q3[i]))
}