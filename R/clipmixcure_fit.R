#' Fit a mixture cure model with ClipMixcure
#'
#' @param spec An mc_spec object containing a data frame or mids object.
#' @param control Engine controls, including the shared survival formula,
#'   init, pl, iterlim, cure_only, and latency_only.
#' @return A mixture cure fit, or a mira object for multiply imputed data.
#' @examples
#' data(Simdata_6var_miss, package = "ClipMixcure")
#' simdata <- transform(Simdata_6var_miss, age10 = (AGE - 55) / 10)
#' simdata$AGE <- NULL
#'
#' # Use two imputations and two iterations to illustrate the workflow.
#' method <- mice::make.method(simdata)
#' method[c("Subtype_1", "Subtype_2", "Subtype_3")] <- "cart"
#' imp <- mice::mice(simdata, method = method, m = 2, maxit = 2,
#'                   seed = 24415, printFlag = FALSE)
#'
#' form <- survival::Surv(Time, CENS == 1) ~
#'   Subtype_1 + Subtype_2 + Subtype_3 +
#'   Clinical_factor_1 + Clinical_factor_2 + age10
#' spec <- list(data = imp, formula = form)
#' fits <- clipmixcure_fit(spec, control = list(pl = FALSE))
#' length(fits$analyses)
#' @export
clipmixcure_fit <- function(spec, control = list()) {
  method <- control$method
  if (!is.null(method) && !identical(method, "penal_mi")) {
    stop("clipmixcure_fit(): unknown control$method = ", method, call. = FALSE)
  }

  formula <- control$formula
  if (is.null(formula)) formula <- clipmixcure_formula(spec)
  if (!inherits(formula, "formula")) {
    stop("'control$formula' must be a right-censored survival formula.", call. = FALSE)
  }

  cure_only <- if ("cure_only" %in% names(control)) control$cure_only else spec$cure_only
  latency_only <- if ("latency_only" %in% names(control)) control$latency_only else spec$latency_only
  iterlim <- if (is.null(control$iterlim)) 200 else control$iterlim
  fit <- function(data) {
    mixcure.penal.mi(formula, data, init = control$init, pl = isTRUE(control$pl),
                     iterlim = iterlim, cure_only = cure_only, latency_only = latency_only)
  }

  data <- spec$data
  if (is.data.frame(data)) return(fit(data))
  if (!inherits(data, "mids")) {
    stop("'spec$data' must be a data.frame or a mids object.", call. = FALSE)
  }
  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("clipmixcure_fit(): package 'mice' is required for mids objects.", call. = FALSE)
  }

  analyses <- lapply(seq_len(data$m), function(i) fit(mice::complete(data, i)))
  result <- mice::mira(call = match.call(), call1 = data$call, nmis = data$nmis,
                       analyses = analyses)
  attr(result, "mids_data") <- data
  attr(result, "model_formula") <- formula
  result
}
