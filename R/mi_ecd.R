#' Prepare an MI-ECD multiple-imputation object
#'
#' Combines `prepare_clip_mi_data()` with construction of the `mice`
#' predictor matrix, passive-imputation methods for the deterministic
#' auxiliary variables, and execution of multiple imputation.
#'
#' @param data Original data frame.
#' @param covariates Character vector naming the biomarker covariates.
#' @param time Survival-time column name or numeric vector.
#' @param status Event-indicator column name or vector, coded 1 for an event
#'   and 0 for censoring.
#' @param shape Positive Weibull-shape value used in the MI-ECD auxiliary
#'   transformations. The default is `1.84`.
#' @param m Number of imputations.
#' @param maxit Maximum number of `mice` iterations.
#' @param seed Random seed passed to [mice::mice()].
#' @param printFlag Logical; print `mice` iteration progress.
#'
#' @return A `mids` object. Assign the result to an object such as `imp_ecd`.
#' @export
mi_ecd <- function(data,
                   covariates,
                   time,
                   status,
                   shape = 1.84,
                   m = 20L,
                   maxit = 20L,
                   seed = 24415L,
                   printFlag = FALSE) {

  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("mi_ecd(): package 'mice' is required.", call. = FALSE)
  }

  if (!is.character(covariates) || length(covariates) < 1L ||
      anyNA(covariates) || anyDuplicated(covariates)) {
    stop("mi_ecd(): 'covariates' must be a non-empty vector of unique names.",
         call. = FALSE)
  }

  primdata <- prepare_clip_mi_data(
    data = data,
    covariates = covariates,
    time = time,
    status = status,
    shape = shape
  )

  hazard_vars <- paste0("H0T_exp", covariates)
  event_vars <- paste0("CENS_", covariates)
  required_vars <- c(covariates, "CENS", "Time", hazard_vars, event_vars)
  missing_vars <- setdiff(required_vars, names(primdata))

  if (length(missing_vars) > 0L) {
    stop(
      "mi_ecd(): prepare_clip_mi_data() did not create: ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }

  predM <- mice::make.predictorMatrix(primdata)
  diag(predM) <- 0L

  # Time and censoring are observed and are not imputed. They remain available
  # as predictors through their columns in the predictor matrix.
  predM[c("Time", "CENS"), ] <- 0L

  meth <- mice::make.method(primdata)
  meth[c("Time", "CENS")] <- ""

  quote_name <- function(x) paste0("`", gsub("`", "\\\\`", x), "`")
  quoted_covariates <- vapply(covariates, quote_name, character(1))
  shape_text <- format(shape, scientific = FALSE, trim = TRUE, digits = 15)

  # Recalculate deterministic auxiliary variables after each imputation rather
  # than imputing them independently.
  meth[hazard_vars] <- paste0(
    "~ I(Time^", shape_text,
    " * exp(as.numeric(as.character(", quoted_covariates, "))))"
  )
  meth[event_vars] <- paste0(
    "~ I(as.numeric(as.character(CENS)) * ",
    "as.numeric(as.character(", quoted_covariates, ")))"
  )
  predM[c(hazard_vars, event_vars), ] <- 0L

  # Prevent a deterministic transform from predicting the biomarker from which
  # it was constructed.
  for (v in covariates) {
    predM[v, c(paste0("H0T_exp", v), paste0("CENS_", v))] <- 0L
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
