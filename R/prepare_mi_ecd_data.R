###### Prepare MI data for ECD #########


#' Prepare data for multiple imputation in mixture cure models
#'
#' @param data Original data.frame.
#' @param covariates Character vector of covariate names.
#' @param time Survival time: column name or numeric vector.
#' @param status Event indicator: column name or vector (0/1).
#' @param shape Weibull shape parameter. Default is 1.84.
#'
#' @return A data.frame containing original covariates,
#'   survival information, and transformed variables.
#' @export

prepare_mi_ecd_data <- function(
    data,
    covariates,
    time,
    status,
    shape = 1.84
) {

  stopifnot(is.data.frame(data))

  # Check covariates
  missing_vars <- setdiff(covariates, names(data))

  if (length(missing_vars) > 0) {
    stop("Covariates not found: ",
         paste(missing_vars, collapse = ", "))
  }

  # Accept either column names or vectors
  resolve_var <- function(x) {
    if (is.character(x) &&
        length(x) == 1 &&
        x %in% names(data)) {
      return(data[[x]])
    }
    x
  }

  time <- resolve_var(time)
  status <- resolve_var(status)

  if (length(time) != nrow(data) ||
      length(status) != nrow(data)) {
    stop("Time and status must match the number of rows.")
  }

  # Convert numeric-coded factors safely
  to_numeric <- function(x, name) {
    if (is.factor(x)) x <- as.character(x)

    y <- suppressWarnings(as.numeric(x))

    if (any(is.na(y) & !is.na(x))) {
      stop(name, " must contain numeric-coded values.")
    }

    y
  }

  time <- to_numeric(time, "time")
  status <- to_numeric(status, "status")

  if (anyNA(time) || any(time < 0)) {
    stop("Survival times must be non-missing and nonnegative.")
  }

  if (anyNA(status) || any(!status %in% c(0, 1))) {
    stop("Status must contain only 0 and 1.")
  }

  if (length(shape) != 1 || !is.numeric(shape) ||
      !is.finite(shape) || shape <= 0) {
    stop("shape must be a positive numeric value.")
  }

  # 1. Original covariates as factors
  primdata <- data.frame(
    lapply(data[covariates], as.factor),
    check.names = FALSE
  )

  # 2. Survival information
  primdata$CENS <- factor(status, levels = c(0, 1))
  primdata$Time <- time

  # 3. Transformed cumulative hazard variables
  for (v in covariates) {

    x <- to_numeric(data[[v]], v)

    primdata[[paste0("H0T_exp", v)]] <-
      time^shape * exp(x)
  }

  # 4. Event-covariate interaction variables
  for (v in covariates) {

    x <- to_numeric(data[[v]], v)

    primdata[[paste0("CENS_", v)]] <-
      status * x
  }

  return(primdata)
}
