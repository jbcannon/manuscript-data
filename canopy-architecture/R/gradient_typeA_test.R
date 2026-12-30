#' Order-restricted test for a hurricane-gradient trend across species
#'
#' Fits \code{trait ~ covariates + species} (species as an unordered factor,
#' its first level as the reference) and tests whether the species effects
#' are consistent with the hypothesized monotone hurricane-exposure gradient
#' -- allowing ties between adjacent species (e.g. \code{"ech=pal > den=car"})
#' -- via \code{restriktor}'s order-restricted inference framework (Silvapulle
#' & Sen 2005). This is a Type A test: H0 is that all species are tied
#' (equality restricted) against HA that at least one hypothesized inequality
#' is strictly true, i.e. it tests for gradient-consistent separation rather
#' than an undirected "any difference" omnibus effect.
#'
#' The response is internally rescaled to unit SD before fitting.
#' \code{restriktor}'s quadratic-program solver is numerically unstable when
#' the response and covariates are on very different scales (e.g. a response
#' on the order of 1e-4 next to a covariate on the order of 10); rescaling by
#' a positive constant does not change t-statistics, p-values, or which
#' species means are tied, only the coefficient magnitudes.
#'
#' @param data A data frame containing \code{trait}, \code{covariates}, and
#'   \code{species}.
#' @param trait Character. Name of the response column.
#' @param direction Numeric. Expected direction of change with increasing
#'   hurricane frequency: \code{-1} (decreasing) or \code{1} (increasing).
#' @param species_levels Character vector giving species factor levels in
#'   gradient order (lowest to highest hurricane exposure); the first level
#'   is the reference.
#' @param covariates Character vector of covariate column names. Default
#'   \code{c("dbh", "ba")}.
#'
#' @return A list with \code{p_value} (Type A p-value), \code{Ts} (test
#'   statistic), and \code{pattern} (a character string such as
#'   \code{"pinech=pinpal > pinden=pincar"} showing which species are tied
#'   together in the order-restricted fit, in gradient order).
#'
#' @export
gradient_typeA_test <- function(data, trait, direction, species_levels,
                                 covariates = c("dbh", "ba")) {
  df <- data[, c(trait, covariates, "species")]
  df <- df[stats::complete.cases(df), ]
  df$species <- factor(df$species, levels = species_levels)

  scale_factor <- 1 / stats::sd(df[[trait]], na.rm = TRUE)
  df[[trait]] <- df[[trait]] * scale_factor

  mod <- stats::lm(stats::reformulate(c(covariates, "species"), response = trait), data = df)

  sp_coef_names <- paste0("species", species_levels[-1])
  cons <- if (direction < 0) {
    sprintf("%s <= 0\n%s <= %s\n%s <= %s",
            sp_coef_names[1],
            sp_coef_names[2], sp_coef_names[1],
            sp_coef_names[3], sp_coef_names[2])
  } else {
    sprintf("%s >= 0\n%s >= %s\n%s >= %s",
            sp_coef_names[1],
            sp_coef_names[2], sp_coef_names[1],
            sp_coef_names[3], sp_coef_names[2])
  }

  ord <- restriktor::restriktor(mod, constraints = cons)
  ctA <- restriktor::conTest(ord, type = "A")

  sp_vals <- c(0, ctA$b.restr[sp_coef_names])
  names(sp_vals) <- species_levels
  grp <- cumsum(c(TRUE, abs(diff(sp_vals)) > 1e-6))
  blocks <- split(species_levels, grp)
  # Separator must reflect the fitted direction, not just be a fixed ">" --
  # for an increasing-direction trait the gradient-ordered blocks actually
  # increase left to right, so "<" is the correct symbol between them.
  sep <- if (direction < 0) " > " else " < "
  pattern <- paste(vapply(blocks, paste, character(1), collapse = "="), collapse = sep)

  list(p_value = unname(ctA$pvalue), Ts = unname(ctA$Ts), pattern = pattern)
}
