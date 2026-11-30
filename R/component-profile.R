clip_component_fit <- function(formula, data, init, pl, iterlim, cure_only,
                               latency_only, call) {
  model <- mixcuref::mixcure_profile_model(formula, data, init = init,
                                          cure_only = cure_only,
                                          latency_only = latency_only)
  fit <- mixcuref::mixcure_profile_fit(model, pl = pl, iterlim = iterlim)
  estimates <- fit$estimate

  covariance <- tryCatch(solve(fit$hessian), error = function(e) {
    hessian <- fit$hessian
    diag(hessian) <- diag(hessian) + 1e-6
    tryCatch(solve(hessian), error = function(e) {
      matrix(NA_real_, length(estimates), length(estimates))
    })
  })
  dimnames(covariance) <- rep(list(names(estimates)), 2L)
  variance <- diag(covariance)
  variance[variance < 0] <- NA_real_
  width <- stats::qnorm(0.975) * sqrt(variance)

  terms <- names(estimates)[c(model$cure, model$latency)]
  reduced <- lapply(terms, function(term) {
    mixcuref::mixcure_profile_fit(model, pl = pl, init = estimates,
                                  fixed = stats::setNames(0, term),
                                  iterlim = iterlim, hessian = FALSE)
  })
  loglik <- -vapply(reduced, function(fit) fit$minimum, numeric(1L))
  restricted <- t(vapply(reduced, function(fit) fit$estimate, estimates))
  rownames(restricted) <- names(loglik) <- terms
  lr <- clip_likelihood_ratio(-fit$minimum, loglik)

  result <- list(
    call = call,
    coefficients = estimates,
    ci.lower = estimates - width,
    ci.upper = estimates + width,
    loglik = list(
      cure = loglik[names(estimates)[model$cure]][names(model$cure) != "(Intercept)"],
      surv = loglik[names(estimates)[model$latency]][names(model$latency) != "(Intercept)"],
      cure.est = restricted[names(estimates)[model$cure], , drop = FALSE],
      surv.est = restricted[names(estimates)[model$latency], , drop = FALSE],
      full = -fit$minimum
    ),
    terms = names(estimates),
    alpha.level = 0.05,
    cov = covariance,
    lrt = cbind(chisq = lr, p.value = stats::pchisq(lr, 1, lower.tail = FALSE)),
    profile_model = model,
    profile_penalized = pl,
    profile_iterlim = iterlim,
    cure_only = cure_only,
    latency_only = latency_only
  )
  structure(result, class = c("mixcure", "list"))
}

clip_parameter_names <- function(x) sub("^(cure|surv)\\. +", "\\1.", x)

clip_likelihood_ratio <- function(full_loglik, constrained_loglik) {
  difference <- full_loglik - constrained_loglik
  tolerance <- 1e-7 * pmax(1, abs(full_loglik), abs(constrained_loglik))
  if (any(difference < -tolerance)) {
    stop("A constrained fit has a higher likelihood than the full fit. Refit the full model with different starting values.",
         call. = FALSE)
  }
  2 * pmax(difference, 0)
}

clip_profile_point <- function(model, beta, loglik, term, b, pl, iterlim) {
  fit <- mixcuref::mixcure_profile_fit(model, pl = pl, init = beta,
                                       fixed = stats::setNames(b, term),
                                       iterlim = iterlim, hessian = FALSE)
  lr <- clip_likelihood_ratio(loglik, -fit$minimum)
  list(beta = b, chisq = lr, pdf = stats::pnorm(sign(b - beta[[term]]) * sqrt(lr)))
}

clip_component_pool <- function(fits, variable, pl, ci.level, pvalue,
                                bound.lo, bound.up, iternum) {
  fitted_terms <- fits[[1L]]$terms
  if (any(!vapply(fits, function(fit) {
    !is.null(fit$profile_model) && setequal(fitted_terms, fit$terms) &&
      identical(isTRUE(fit$profile_penalized), isTRUE(pl))
  }, logical(1L)))) {
    stop("CLIP requires the same component assignments, coefficient names, and penalization in every fit.",
         call. = FALSE)
  }
  model <- fits[[1L]]$profile_model
  terms <- fitted_terms[c(model$cure, model$latency)]
  if (is.null(variable)) variable <- terms
  variable <- clip_parameter_names(variable)
  if (!length(variable) || anyNA(variable) || any(!variable %in% terms)) {
    stop("'variable' must identify retained regression coefficients, such as 'cure.x' or 'surv.x'.",
         call. = FALSE)
  }
  if (length(ci.level) != 2L || any(!is.finite(ci.level)) ||
      ci.level[1L] <= 0 || ci.level[2L] >= 1 || diff(ci.level) <= 0) {
    stop("'ci.level' must contain two increasing probabilities between 0 and 1.",
         call. = FALSE)
  }

  result <- vapply(variable, function(term) {
    collect <- function(field) vapply(fits, function(fit) fit[[field]][[term]], numeric(1L))
    estimate <- mean(collect("coefficients"))
    cdf <- function(b) mean(vapply(fits, function(fit) {
      clip_profile_point(fit$profile_model, fit$coefficients, fit$loglik$full,
                          term, b, pl, iterlim = fit$profile_iterlim)$pdf
    }, numeric(1L)))

    lower <- clip_profile_limit(cdf, ci.level[1L], bound.lo, collect("ci.lower"),
                                estimate, iternum)
    upper <- clip_profile_limit(cdf, ci.level[2L], bound.up, collect("ci.upper"),
                                estimate, iternum)
    prob <- if (isTRUE(pvalue)) cdf(0) else NA_real_
    c(estimate, exp(estimate), 2 * min(prob, 1 - prob), lower, upper)
  }, numeric(5L))

  result <- t(result)
  dimnames(result) <- list(variable, c("coef", "exp(coef)", "pval(LRT)", "LCI.95%", "UCI.95%"))
  structure(result, class = "clip.mixcure")
}

clip_profile_limit <- function(cdf, level, bounds, wald, estimate, iternum) {
  if (is.null(bounds)) {
    wald <- wald[is.finite(wald)]
    bounds <- if (length(wald)) range(wald) else rep(estimate, 2L)
  } else if (length(bounds) != 2L || any(!is.finite(bounds))) {
    stop("CLIP bounds must contain two finite numbers.", call. = FALSE)
  }

  bounds <- sort(bounds)
  if (diff(bounds) == 0) bounds <- bounds + c(-0.5, 0.5)
  target <- function(b) cdf(b) - level
  values <- vapply(bounds, target, numeric(1L))
  for (i in seq_len(iternum)) {
    if (values[1L] <= 0 && values[2L] >= 0) break
    index <- if (values[1L] > 0) 1L else 2L
    bounds[index] <- bounds[index] + c(-0.5, 0.5)[index] * diff(bounds)
    values[index] <- target(bounds[index])
  }
  if (values[1L] > 0 || values[2L] < 0) return(NA_real_)
  stats::uniroot(target, interval = bounds, f.lower = values[1L],
                 f.upper = values[2L])$root
}
