#' Read QSM best-fit parameters for the final analysis set
#'
#' Reads \code{qsm_best_fit_pars.csv} (one row per QSM fit, written by
#' 02_generate_qsm.R) and restricts it to the trees in the final analysis set
#' (\code{traits_clean.csv}, written by 05) so QSM fit statistics and figures
#' describe exactly the same trees as the rest of the paper. Trees dropped in
#' 05 (e.g. jdsp-pdens 308 and 399, which have no local basal area) have fits
#' but are not in \code{traits_clean}, so they are excluded here.
#'
#' @param pars_path    Path to qsm_best_fit_pars.csv.
#' @param traits_clean The traits_clean data frame (needs \code{ID}, \code{site}).
#'
#' @return A tibble with one row per tree in \code{traits_clean}; \code{distance}
#'   is the QSM fit error in metres and \code{distance_mm} the same in mm.
read_qsm_fit_pars <- function(pars_path, traits_clean) {
  pars <- readr::read_csv(pars_path, show_col_types = FALSE)

  # Each tree must have exactly one fit with a site label
  stopifnot(!anyNA(pars$site),
            !anyDuplicated(pars[, c("site", "ID")]))

  out <- pars |>
    dplyr::semi_join(traits_clean, by = c("ID", "site")) |>
    dplyr::mutate(distance_mm = distance * 1000)

  stopifnot(nrow(out) == nrow(traits_clean))
  out
}
