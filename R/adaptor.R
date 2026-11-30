clipmixcure_formula <- function(spec) {
  if (inherits(spec$formula, "formula")) return(spec$formula)

  incidence <- spec$incidence
  latency <- spec$latency
  rhs <- if (is.null(incidence)) latency else incidence
  if (!inherits(rhs, "formula") || length(rhs) != 2L ||
      (!is.null(latency) &&
       (!inherits(latency, "formula") || length(latency) != 2L ||
        !identical(rhs[[2L]], latency[[2L]])))) {
    stop("Supply a shared survival formula in 'control$formula' and set component-specific terms in 'cure_only' or 'latency_only'.",
         call. = FALSE)
  }

  time <- if (is.null(spec$time)) "time" else spec$time
  status <- if (is.null(spec$status)) "status" else spec$status
  response <- substitute(survival::Surv(TIME, STATUS),
                         list(TIME = as.name(time), STATUS = as.name(status)))
  stats::as.formula(call("~", response, rhs[[2L]]), env = environment(rhs))
}
