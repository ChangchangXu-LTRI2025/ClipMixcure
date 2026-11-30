#' Prepare an MI-cECD multiple-imputation object
#'
#' Combines `prepare_cecd_mi_data()` with construction of the `mice`
#' predictor matrix, passive-imputation methods for cECD auxiliary variables,
#' and execution of multiple imputation.
#'
#' @param data Original data frame.
#' @param covariates Character vector naming the biomarker covariates.
#' @param time Survival-time column name or numeric vector.
#' @param status Event-indicator column name or vector, coded 1 for an event
#'   and 0 for censoring.
#' @param cure_prob Subject-specific cure probabilities in `[0, 1]`, with one
#'   value per row of `data`. Event subjects are assigned `Cind = 0`; censored
#'   subjects receive a Bernoulli cure-status draw.
#' @param m Number of imputations.
#' @param maxit Maximum number of `mice` iterations.
#' @param seed Random seed passed to [mice::mice()].
#' @param cure_seed Random seed used by `prepare_cecd_mi_data()` for the latent
#'   cure-status draw. By default, it equals `seed`.
#' @param printFlag Logical; print `mice` iteration progress.
#'
#' @return A `mids` object. Assign the result to an object such as `imp_cecd`.
#' @export
mi_cecd <- function(data,
                    covariates,
                    time,
                    status,
                    cure_prob,
                    m = 20L,
                    maxit = 20L,
                    seed = 24415L,
                    cure_seed = seed,
                    printFlag = FALSE) {

  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("mi_cecd(): package 'mice' is required.", call. = FALSE)
  }

  if (!is.character(covariates) || length(covariates) < 1L ||
      anyNA(covariates) || anyDuplicated(covariates)) {
    stop("mi_cecd(): 'covariates' must be a non-empty vector of unique names.",
         call. = FALSE)
  }

  primdata <- prepare_cecd_mi_data(
    data = data,
    covariates = covariates,
    time = time,
    status = status,
    cure_prob = cure_prob,
    seed = cure_seed
  )

  cecd_vars <- paste0("Cind_logT_", covariates)
  fixed_vars <- c("Time", "CENS", "Cind", "Cind_CENS", "Cind_logT")
  required_vars <- c(covariates, fixed_vars, cecd_vars)
  missing_vars <- setdiff(required_vars, names(primdata))

  if (length(missing_vars) > 0L) {
    stop(
      "mi_cecd(): prepare_cecd_mi_data() did not create: ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }

  predM <- mice::make.predictorMatrix(primdata)
  diag(predM) <- 0L
  meth <- mice::make.method(primdata)

  # These variables are fully determined before biomarker imputation. Their
  # rows are disabled, while their columns may remain available as predictors.
  meth[fixed_vars] <- ""
  predM[fixed_vars, ] <- 0L

  quote_name <- function(x) paste0("`", gsub("`", "\\\\`", x), "`")
  quoted_covariates <- vapply(covariates, quote_name, character(1))

  # Recalculate cECD interactions passively after each biomarker imputation.
  meth[cecd_vars] <- paste0(
    "~ I(Cind * log(Time) * as.numeric(as.character(",
    quoted_covariates, ")))"
  )
  predM[cecd_vars, ] <- 0L

  # Cind_CENS is zero when an observed event implies Cind = 0. Retain it for
  # correspondence with the method definition, but do not use it as a predictor.
  predM[, "Cind_CENS"] <- 0L

  # Prevent each passive interaction from predicting its source biomarker.
  for (v in covariates) {
    predM[v, paste0("Cind_logT_", v)] <- 0L
  }

  mice::mice(
    data = primdata,
    m = m,
    maxit = maxit,
    method = meth,
    predictorMatrix = predM,
    seed = seed,
    printFlag = printFlag
  )
}
