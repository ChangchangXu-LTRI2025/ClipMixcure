######### prepare data for mi-cecd imputation #########


#' Prepare data for cECD multiple imputation
#'
#' @param data Original data.frame.
#' @param covariates Character vector of covariate names.
#' @param time Survival time column name or numeric vector.
#' @param status Event indicator column name or vector (1=event).
#' @param cure_prob Estimated probability of cure for each subject,
#'   conditional on observed follow-up and covariates.
#' @param seed Random seed for cure indicator imputation.
#'
#' @return A data.frame with original and transformed variables.
#' @export

prepare_mi_cecd_data <- function(
    data,
    covariates,
    time,
    status,
    cure_prob,
    seed = 24415
) {

  stopifnot(is.data.frame(data))

  missing_vars <- setdiff(covariates, names(data))
  if (length(missing_vars) > 0) {
    stop("Covariates not found: ",
         paste(missing_vars, collapse = ", "))
  }

  # Resolve column names or supplied vectors
  resolve_var <- function(x) {
    if (is.character(x) && length(x) == 1 &&
        x %in% names(data)) {
      return(data[[x]])
    }
    x
  }

  time <- resolve_var(time)
  status <- resolve_var(status)

  # Convert numeric-coded factors to numeric values
  to_numeric <- function(x) {
    if (is.factor(x)) x <- as.character(x)
    as.numeric(x)
  }

  time <- to_numeric(time)
  status <- to_numeric(status)

  n <- nrow(data)

  if (length(time) != n || length(status) != n) {
    stop("Time and status must match the number of rows.")
  }

  if (anyNA(time) || any(time <= 0)) {
    stop("Time must be positive and non-missing.")
  }

  if (anyNA(status) || any(!status %in% c(0, 1))) {
    stop("Status must contain only 0 and 1.")
  }

  if (length(cure_prob) != n) {
    stop("cure_prob must have one value per subject.")
  }

  censored <- status == 0

  if (anyNA(cure_prob[censored]) ||
      any(cure_prob[censored] < 0 |
          cure_prob[censored] > 1)) {
    stop("Cure probabilities must be between 0 and 1.")
  }

  # 1. Impute latent cure indicator
  # Event subjects are known to be susceptible (Cind=0).
  # Censored subjects have unknown cure status.

  set.seed(seed)

  Cind <- integer(n)

  Cind00 <- rbinom(
    n = n,
    size = 1,
    prob = cure_prob
  )

  # Event subjects are susceptible;
  # censored subjects retain their imputed cure status
  Cind <- ifelse(status == 1, 0, Cind00)

  # 2. Original covariates as factors
  primdata <- data.frame(
    lapply(data[covariates], as.factor),
    check.names = FALSE
  )

  # 3. Survival variables and cure indicator
  primdata$CENS <- status
  primdata$Time <- time
  primdata$Cind <- Cind

  # 4. Cure indicator transformations
  primdata$Cind_CENS <- Cind * status
  primdata$Cind_logT <- Cind * log(time)

  # 5. Cure indicator × log(time) × covariates
  for (v in covariates) {

    x <- to_numeric(data[[v]])

    primdata[[paste0("Cind_logT_", v)]] <-
      Cind * log(time) * x
  }

  return(primdata)
}


# # Example usage
# primdata <- prepare_cecd_mi_data(
#   data = mydata,
#   covariates = covariates,
#   time = "simu.time",
#   status = "simu.status",
#   cure_prob = cure_prob,
#   seed = 24415
# )

