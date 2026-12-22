# Esophageal cancer in the FOSP registry ----

library(survival)
library(numDeriv)
library(statmod)
library(smcure)
source("Models.R")

if (!exists("data_file")) data_file <- file.choose()
dir.create("Results", showWarnings = FALSE)

# Likelihoods and fitting routines ----

optimize_checked <- function(fn, starts, lower, upper, iter.max = 600, refine = TRUE, label = "") {
  begun <- proc.time()[3]
  rows <- list()
  opts <- list()
  starts <- starts[!duplicated(vapply(starts, function(x) paste(signif(x, 9), collapse = ","),
    character(1)))]
  for (i in seq_along(starts)) {
    st <- pmin(pmax(starts[[i]], lower + 1e-07), upper - 1e-07)
    tm <- proc.time()[3]
    msg <- ""
    z <- tryCatch(nlminb(st, fn, lower = lower, upper = upper, control = list(iter.max = iter.max,
      eval.max = 3 * iter.max, rel.tol = 1e-10, x.tol = 1e-09)), error = function(e) {
      msg <<- conditionMessage(e)
      NULL
    })
    if (!is.null(z) && is.finite(z$objective))
      opts[[length(opts) + 1L]] <- z
    rows[[i]] <- data.frame(start = i, objective = if (is.null(z))
      NA_real_ else z$objective, code = if (is.null(z))
      NA_integer_ else z$convergence, message = if (is.null(z))
      msg else z$message, seconds = proc.time()[3] - tm)
  }
  if (!length(opts))
    return(list(valid = FALSE, error = "All starts failed", attempts = do.call(rbind, rows),
      seconds = proc.time()[3] - begun))
  best <- opts[[which.min(vapply(opts, function(x) x$objective, numeric(1)))]]
  if (refine) {
    zz <- tryCatch(refine_solution(best$par, fn, lower, upper), error = function(e) NULL)
    if (!is.null(zz)) {
      th <- zz$theta
      diag <- zz$diagnostics
    } else {
      th <- best$par
      diag <- numeric_diagnostics(th, fn)
    }
  } else {
    th <- best$par
    diag <- numeric_diagnostics(th, fn)
  }
  vals <- vapply(opts, function(x) x$objective, numeric(1))
  near <- sum(abs(vals - fn(th)) < 1e-04)
  bound <- any(th - lower < 1e-04 | upper - th < 1e-04)
  valid <- diag$positive_definite && diag$scaled_score < 0.001 && diag$newton_decrement <
    0.001 && !bound && near >= 2
  list(theta = th, objective = fn(th), logLik = -fn(th), diagnostics = diag, valid = valid,
    bound = bound, near_best_starts = near, attempts = do.call(rbind, rows), seconds = proc.time()[3] -
      begun, lower = lower, upper = upper, label = label)
}

prepare_data <- function(data) {
  stopifnot(all(c("t", "event", "x") %in% names(data)))
  if (anyNA(data[, c("t", "event", "x")]) || any(!is.finite(data$t) | data$t <= 0) || any(!data$event %in%
    c(0, 1)) || any(!data$x %in% c(0, 1)) || length(unique(data$x)) != 2L)
    stop("Invalid data")
  tau <- median(data$t)
  # Aggregate identical time/stratum observations without changing the likelihood.
  tab <- aggregate(cbind(events = data$event, censored = 1 - data$event), list(t = data$t/tau,
    x = data$x), sum)
  list(tab = tab, tau = tau, n = nrow(data), events = sum(data$event), original = data)
}

unpack_theta <- function(theta, compounded) {
  j <- as.integer(compounded)
  list(lambda = if (compounded) sinh(theta[1]) else 0, alpha = theta[j + 1:2], beta = exp(theta[j +
    3:4]))
}

make_objective <- function(prepared, family, compounded) {
  tab <- prepared$tab
  id <- tab$x + 1L
  ev <- tab$events > 0
  ce <- tab$censored > 0
  function(theta) {
    if (any(!is.finite(theta)))
      return(Inf)
    q <- unpack_theta(theta, compounded)
    if (any(!is.finite(c(q$lambda, q$alpha, q$beta))) || any(q$beta <= 0))
      return(Inf)
    v <- tryCatch(model_log(tab$t, q$alpha[id], q$beta[id], q$lambda, family), error = function(e) NULL)
    if (is.null(v))
      return(Inf)
    val <- -sum(tab$events[ev] * v$log_density[ev]) - sum(tab$censored[ce] * v$log_survival[ce]) +
      prepared$events * log(prepared$tau)
    if (is.na(val))
      Inf else val
  }
}

theta_to_paper <- function(theta, tau, compounded) {
  q <- unpack_theta(theta, compounded)
  c(if (compounded) c(lambda = q$lambda), a0 = q$alpha[1]/tau, a1 = diff(q$alpha)/tau, b0 = log(q$beta[1]/tau),
    b1 = diff(log(q$beta)))
}

paper_to_theta <- function(par, tau, compounded) {
  j <- as.integer(compounded)
  q <- par[j + 1:4]
  c(if (compounded) asinh(par[1]), tau * c(q[1], q[1] + q[2]), c(q[3], q[3] + q[4]) + log(tau))
}

numeric_diagnostics <- function(theta, fn) {
  g <- numDeriv::grad(fn, theta)
  h <- numDeriv::hessian(fn, theta)
  h <- (h + t(h))/2
  ev <- eigen(h, symmetric = TRUE, only.values = TRUE)$values
  pd <- all(is.finite(ev)) && min(ev) > 0
  cov <- if (pd)
    chol2inv(chol(h)) else matrix(NA_real_, length(theta), length(theta))
  list(gradient = g, information = h, eigenvalues = ev, covariance = cov, positive_definite = pd,
    scaled_score = if (pd) max(abs(g)/sqrt(diag(h))) else Inf, newton_decrement = if (pd) sqrt(max(0,
      drop(crossprod(g, cov %*% g)))) else Inf, condition = if (pd) max(ev)/min(ev) else Inf)
}

refine_solution <- function(theta, fn, lower, upper) {
  # An independent optimizer followed by accepted Newton steps on the actual objective.
  # The information matrix is never regularized for inference.
  opt <- tryCatch(optim(theta, fn, gr = function(p) numDeriv::grad(fn, p), method = "BFGS",
    control = list(maxit = 150, reltol = 1e-12)), error = function(e) NULL)
  if (!is.null(opt) && is.finite(opt$value) && opt$value <= fn(theta) + 1e-08 && all(opt$par >
    lower & opt$par < upper))
    theta <- opt$par
  for (i in seq_len(5L)) {
    d <- numeric_diagnostics(theta, fn)
    if (!d$positive_definite || d$newton_decrement < 1e-06)
      break
    step <- drop(d$covariance %*% d$gradient)
    improved <- FALSE
    for (rate in 2^-(0:15)) {
      cand <- theta - rate * step
      if (all(cand > lower & cand < upper) && is.finite(fn(cand)) && fn(cand) <= fn(theta)) {
        theta <- cand
        improved <- TRUE
        break
      }
    }
    if (!improved)
      break
  }
  list(theta = theta, diagnostics = numeric_diagnostics(theta, fn), refinement_code = if (is.null(opt)) NA_integer_ else opt$convergence)
}

fit_cure_model <- function(data, family, compounded = TRUE, baseline = NULL, warm_starts = list(),
  label = "", extra_starts = TRUE) {
  prepared <- prepare_data(data)
  fn <- make_objective(prepared, family, compounded)
  j <- as.integer(compounded)
  lower <- c(if (compounded) -asinh(1000), -100, -100, -15, -15)
  upper <- c(if (compounded) asinh(1000), 100, 100, 15, 15)
  starts <- list()
  add <- function(z) {
    starts[[length(starts) + 1L]] <<- unname(z)
  }
  for (p in warm_starts) add(paper_to_theta(p, prepared$tau, compounded))
  rate <- sapply(0:1, function(g) sum(data$event[data$x == g])/sum(data$t[data$x == g]/prepared$tau))
  lb <- if (family == "gompertz")
    log(pmax(rate, 0.01)) else rep(0, 2)
  if (!compounded) {
    for (aa in list(c(-0.3, -0.3), c(-1, -1), c(0.2, 0.2), c(-0.3, 0.3), c(0.3, -0.3))) add(c(aa,
      lb))
  } else {
    if (is.null(baseline))
      stop("Fit baseline first")
    for (l in c(-20, -5, -1, 0, 1, 5, 20)) add(c(asinh(l), baseline$theta))
    if (extra_starts) {
      for (aa in list(c(-0.3, 0.3), c(0.3, -0.3), c(-1, -1))) for (l in c(-5, 5)) add(c(asinh(l),
        aa, lb))
    }
  }
  starts <- starts[!duplicated(vapply(starts, function(z) paste(signif(z, 10), collapse = ","),
    character(1)))]
  attempts <- list()
  results <- list()
  begun <- proc.time()[3]
  for (i in seq_along(starts)) {
    st <- pmin(pmax(starts[[i]], lower + 1e-06), upper - 1e-06)
    err <- ""
    tm <- proc.time()[3]
    fit <- tryCatch(nlminb(st, fn, lower = lower, upper = upper, control = list(eval.max = 1800,
      iter.max = 700, rel.tol = 1e-11, x.tol = 1e-10)), error = function(e) {
      err <<- conditionMessage(e)
      NULL
    })
    if (!is.null(fit))
      results[[as.character(i)]] <- fit
    attempts[[i]] <- data.frame(model = label, start = i, initial_lambda = if (compounded)
      sinh(st[1]) else 0, initial_objective = fn(st), objective = if (is.null(fit))
      NA_real_ else fit$objective, convergence = if (is.null(fit))
      NA_integer_ else fit$convergence, message = if (is.null(fit))
      err else fit$message, moved = if (is.null(fit))
      NA_real_ else max(abs(fit$par - st)), seconds = proc.time()[3] - tm)
    cat(sprintf("%s start %d/%d: nll=%.8f code=%s\n", label, i, length(starts), attempts[[i]]$objective,
      attempts[[i]]$convergence))
    flush.console()
  }
  if (!length(results))
    stop("All optimization starts failed: ", label)
  vals <- vapply(results, function(z) z$objective, numeric(1))
  good <- which(is.finite(vals))
  if (!length(good))
    stop("No finite objective: ", label)
  best <- results[[good[which.min(vals[good])]]]
  ref <- refine_solution(best$par, fn, lower, upper)
  theta <- ref$theta
  d <- ref$diagnostics
  bound <- any(theta - lower < 1e-04 | upper - theta < 1e-04)
  # Check sensitivity of uncertainty to numerical differentiation settings.
  h2 <- numDeriv::hessian(fn, theta, method.args = list(d = 0.05, r = 6))
  h2 <- (h2 + t(h2))/2
  c2 <- tryCatch(chol2inv(chol(h2)), error = function(e) NULL)
  se_sensitivity <- if (is.null(c2) || !d$positive_definite)
    Inf else max(abs(sqrt(diag(c2))/sqrt(diag(d$covariance)) - 1))
  near <- sum(abs(vals - fn(theta)) < 1e-04, na.rm = TRUE)
  valid <- d$positive_definite && d$newton_decrement < 0.001 && d$scaled_score < 0.001 &&
    !bound && se_sensitivity < 0.02 && near >= 2
  structure(list(label = label, family = family, compounded = compounded, prepared = prepared,
    theta = theta, par = theta_to_paper(theta, prepared$tau, compounded), logLik = -fn(theta),
    AIC = 2 * fn(theta) + 2 * length(theta), BIC = 2 * fn(theta) + log(prepared$n) * length(theta),
    diagnostics = d, valid = valid, bound = bound, hessian_se_sensitivity = se_sensitivity,
    near_best_starts = near, attempts = do.call(rbind, attempts), refinement_code = ref$refinement_code,
    lower = lower, upper = upper, seconds = proc.time()[3] - begun), class = "unified_cure_fit")
}

extension_design <- function(data, adjusted = FALSE, covariates = NULL) {
  # NULL preserves prediction compatibility with exploratory fits already saved.  The
  # active workflow explicitly selects sex only; age is not selected by it.
  if (is.null(covariates))
    covariates <- if (adjusted)
      c("age", "sex") else character()
  stopifnot(all(covariates %in% c("age", "sex")), !anyDuplicated(covariates))
  X <- cbind(intercept = 1, metastasis = data$x)
  if ("age" %in% covariates)
    X <- cbind(X, age10 = (data$age - 60)/10)
  if ("sex" %in% covariates)
    X <- cbind(X, sex_code = data$sex)
  stopifnot(nrow(X) == nrow(data), all(is.finite(X)))
  X
}

extension_objective <- function(data, family, compounded = TRUE, adjusted = FALSE, lambda_by_group = FALSE,
  covariates = NULL) {
  tau <- median(data$t)
  X <- extension_design(data, adjusted, covariates)
  k <- ncol(X)
  m <- if (compounded)
    if (lambda_by_group)
      2L else 1L else 0L
  decode <- function(th) {
    lam <- if (!compounded)
      rep(0, nrow(X)) else if (lambda_by_group)
      sinh(th[data$x + 1L]) else rep(sinh(th[1]), nrow(X))
    list(lambda = lam, alpha = drop(X %*% th[m + seq_len(k)]), beta = exp(drop(X %*% th[m +
      k + seq_len(k)])))
  }
  fn <- function(th) {
    z <- decode(th)
    u <- tryCatch(model_log(data$t/tau, z$alpha, z$beta, z$lambda, family), error = function(e) NULL)
    if (is.null(u))
      return(Inf)
    v <- -sum(u$log_density[data$event == 1]) - sum(u$log_survival[data$event == 0]) +
      sum(data$event) * log(tau)
    if (is.na(v))
      Inf else v
  }
  list(fn = fn, X = X, tau = tau, k = k, m = m, decode = decode)
}

fit_extension <- function(data, family, original, adjusted = FALSE, lambda_by_group = FALSE,
  label = "", covariates = NULL) {
  if (is.null(covariates))
    covariates <- if (adjusted)
      c("age", "sex") else character()
  adjusted <- length(covariates) > 0
  compounded <- original$compounded
  o <- extension_objective(data, family, compounded, adjusted, lambda_by_group, covariates)
  pa <- original$par
  alpha <- c(pa["a0"], pa["a1"]) * o$tau
  beta <- c(pa["b0"] + log(o$tau), pa["b1"])
  if (adjusted) {
    alpha <- c(alpha, rep(0, length(covariates)))
    beta <- c(beta, rep(0, length(covariates)))
  }
  theta <- c(if (compounded) rep(asinh(pa["lambda"]), o$m), alpha, beta)
  lower <- c(rep(-asinh(1000), o$m), rep(-100, o$k), rep(-15, o$k))
  upper <- -lower
  starts <- list(theta)
  if (compounded)
    for (l in c(-5, 0, 5, 20)) {
      z <- theta
      z[seq_len(o$m)] <- asinh(l)
      starts[[length(starts) + 1]] <- z
    }
  for (sign in c(-1, 1)) {
    z <- theta
    if (adjusted) {
      j <- 2L + seq_along(covariates)
      z[o$m + j] <- sign * 0.05
      z[o$m + o$k + j] <- sign * 0.1
    } else {
      z[1:2] <- z[1:2] + sign * c(0.1, -0.1)
    }
    starts[[length(starts) + 1]] <- z
  }
  f <- optimize_checked(o$fn, starts, lower, upper, label = label)
  f$family <- family
  f$compounded <- compounded
  f$adjusted <- adjusted
  f$lambda_by_group <- lambda_by_group
  f$tau <- o$tau
  f$k <- length(theta)
  f$m <- o$m
  f$p <- o$k
  f$n <- nrow(data)
  f$original <- data
  f$covariates <- covariates
  if (!is.null(f$theta)) {
    names(f$theta) <- c(if (compounded) if (lambda_by_group) c("rho_NM", "rho_M") else "rho",
      paste0("alpha_", colnames(o$X)), paste0("logbeta_", colnames(o$X)))
    f$AIC <- -2 * f$logLik + 2 * f$k
    f$BIC <- -2 * f$logLik + log(f$n) * f$k
    f$nested_LR <- 2 * (f$logLik - original$logLik)
    f$nested_df <- f$k - length(original$theta)
    f$nested_p <- pchisq(max(0, f$nested_LR), f$nested_df, lower.tail = FALSE)
  }
  f
}

# Mixture and promotion time models ----

susceptible_log <- function(t, par, dist, knots = NULL) {
  if (dist == "exponential") {
    r <- exp(par[1])
    return(list(ls = -r * t, lf = par[1] - r * t))
  }
  if (dist == "weibull") {
    k <- exp(par[1])
    sc <- exp(par[2])
    H <- (t/sc)^k
    return(list(ls = -H, lf = par[1] - par[2] + (k - 1) * (log(t) - par[2]) - H))
  }
  if (dist == "lognormal")
    return(list(ls = plnorm(t, meanlog = par[1], sdlog = exp(par[2]), lower.tail = FALSE,
      log.p = TRUE), lf = dlnorm(t, meanlog = par[1], sdlog = exp(par[2]), log = TRUE)))
  if (dist == "pwe") {
    cuts <- c(0, knots, Inf)
    exposure <- vapply(seq_along(par), function(j) pmax(0, pmin(t, cuts[j + 1]) - cuts[j]),
      numeric(length(t)))
    H <- drop(exposure %*% exp(par))
    idx <- findInterval(t, cuts, rightmost.closed = TRUE, all.inside = TRUE)
    return(list(ls = -H, lf = par[idx] - H))
  }
  stop("Unknown susceptibility distribution")
}

benchmark_log <- function(t, theta, x, dist, kind = "mixture", knots = NULL) {
  q <- length(theta)/2
  ls <- lf <- numeric(length(t))
  for (g in 0:1) {
    j <- which(x == g)
    if (!length(j))
      next
    par <- theta[g * q + seq_len(q)]
    u <- susceptible_log(t[j], par[-1], dist, knots)
    if (kind == "mixture") {
      lp <- plogis(par[1], log.p = TRUE)
      lq <- plogis(par[1], lower.tail = FALSE, log.p = TRUE)
      ls[j] <- logaddexp(lp, lq + u$ls)
      lf[j] <- lq + u$lf
    } else {
      nu <- exp(par[1])
      F <- -expm1(u$ls)
      ls[j] <- -nu * F
      lf[j] <- par[1] + u$lf + ls[j]
    }
  }
  list(log_survival = ls, log_density = lf)
}

fit_benchmark <- function(data, dist, kind = "mixture", label = "", knots = NULL) {
  pre <- prepare_data(data)
  tab <- pre$tab
  if (dist == "pwe" && is.null(knots))
    knots <- as.numeric(quantile(data$t[data$event == 1]/pre$tau, c(0.25, 0.5, 0.75)))
  q <- switch(dist, exponential = 2, weibull = 3, lognormal = 3, pwe = length(knots) + 2)
  lower <- rep(c(if (kind == "mixture") -15 else -10, rep(-12, q - 1)), 2)
  upper <- rep(c(if (kind == "mixture") 15 else 10, rep(12, q - 1)), 2)
  # More interpretable susceptibility shape bounds; these are checked, never hidden.
  if (dist %in% c("weibull", "lognormal")) {
    shapeid <- if (dist == "weibull")
      2 else 3
    lower[c(shapeid, q + shapeid)] <- -4
    upper[c(shapeid, q + shapeid)] <- 4
  }
  fn <- function(th) {
    u <- tryCatch(benchmark_log(tab$t, th, tab$x, dist, kind, knots), error = function(e) NULL)
    if (is.null(u))
      return(Inf)
    ev <- tab$events > 0
    ce <- tab$censored > 0
    z <- -sum(tab$events[ev] * u$log_density[ev]) - sum(tab$censored[ce] * u$log_survival[ce]) +
      pre$events * log(pre$tau)
    if (is.na(z))
      Inf else z
  }
  starts <- list()
  for (pc in c(0.1, 0.4, 0.75)) for (shape in c(0.7, 1.5)) {
    th <- numeric()
    for (g in 0:1) {
      d <- data[data$x == g, ]
      rate <- sum(d$event)/sum(d$t/pre$tau)
      inc <- if (kind == "mixture")
        qlogis(pc) else log(-log(pc))
      pp <- switch(dist, exponential = log(max(rate, 0.005)), weibull = c(log(shape),
        log(1/max(rate, 0.005))), lognormal = c(log(median(d$t[d$event == 1]/pre$tau)),
        log(shape)), pwe = rep(log(max(rate, 0.005)), q - 1))
      th <- c(th, inc, pp)
    }
    starts[[length(starts) + 1]] <- th
  }
  f <- optimize_checked(fn, starts, lower, upper, label = label)
  f$dist <- dist
  f$kind <- kind
  f$knots <- knots
  f$prepared <- pre
  f$k <- 2 * q
  if (!is.null(f$theta)) {
    f$AIC <- -2 * f$logLik + 2 * f$k
    f$BIC <- -2 * f$logLik + log(pre$n) * f$k
    inc <- f$theta[c(1, q + 1)]
    f$cure <- if (kind == "mixture")
      plogis(inc) else exp(-exp(inc))
  }
  class(f) <- "benchmark_cure_fit"
  f
}

regression_benchmark_objective <- function(data, dist, kind = "mixture", covariates = c("age",
  "sex"), shape = "group", knots = NULL, fixed_tau = NULL) {
  stopifnot(kind %in% c("mixture", "promotion"), shape %in% c("constant", "group", "full"))
  if (kind == "promotion")
    stopifnot(dist == "weibull")
  X <- extension_design(data, covariates = covariates)
  p <- ncol(X)
  tau <- if (is.null(fixed_tau))
    median(data$t) else fixed_tau
  stopifnot(length(tau) == 1, is.finite(tau), tau > 0)
  t <- data$t/tau
  ev <- data$event == 1
  ce <- !ev
  Z <- switch(shape, constant = X[, 1, drop = FALSE], group = X[, 1:2, drop = FALSE], full = X)
  shaped <- dist %in% c("weibull", "lognormal")
  r <- if (shaped)
    ncol(Z) else 0L
  extra <- if (p > 2)
    X[, 3:p, drop = FALSE] else matrix(numeric(), nrow(data), 0)
  if (dist == "pwe") {
    if (is.null(knots))
      knots <- unique(as.numeric(quantile(t[ev], c(0.25, 0.5, 0.75))))
    stopifnot(length(knots) > 0, all(is.finite(knots)), all(diff(c(0, knots)) > 0))
    cuts <- c(0, knots, Inf)
    J <- length(cuts) - 1L
    exposure <- vapply(seq_len(J), function(j) pmax(0, pmin(t, cuts[j + 1]) - cuts[j]),
      numeric(length(t)))
    interval <- findInterval(t, cuts, rightmost.closed = TRUE, all.inside = TRUE)
    k <- p + 2L * J + ncol(extra)
  } else k <- 2L * p + r
  evaluate <- function(theta) {
    if (length(theta) != k || any(!is.finite(theta)))
      stop("Invalid parameters")
    inc <- drop(X %*% theta[seq_len(p)])
    if (dist == "pwe") {
      hh <- matrix(theta[p + seq_len(2L * J)], nrow = 2)
      logh <- X[, 1:2, drop = FALSE] %*% hh
      if (ncol(extra))
        logh <- logh + drop(extra %*% theta[p + 2L * J + seq_len(ncol(extra))])
      H <- rowSums(exposure * exp(logh))
      ls <- -H
      lf <- logh[cbind(seq_len(nrow(data)), interval)] - H
    } else {
      loc <- drop(X %*% theta[p + seq_len(p)])
      if (shaped)
        sh <- drop(Z %*% theta[2L * p + seq_len(r)])
      if (dist == "exponential") {
        ls <- -exp(loc) * t
        lf <- loc + ls
      } else if (dist == "weibull") {
        ss <- exp(sh)
        H <- exp(ss * (log(t) - loc))
        ls <- -H
        lf <- sh - loc + (ss - 1) * (log(t) - loc) - H
      } else if (dist == "lognormal") {
        ls <- plnorm(t, loc, exp(sh), lower.tail = FALSE, log.p = TRUE)
        lf <- dlnorm(t, loc, exp(sh), log = TRUE)
      } else stop("Unknown distribution")
    }
    if (kind == "mixture") {
      lp <- plogis(inc, log.p = TRUE)
      lq <- plogis(inc, lower.tail = FALSE, log.p = TRUE)
      list(log_survival = logaddexp(lp, lq + ls), log_density = lq + lf)
    } else {
      logS <- -exp(inc) * (-expm1(ls))
      list(log_survival = logS, log_density = inc + lf + logS)
    }
  }
  fn <- function(theta) {
    u <- tryCatch(evaluate(theta), error = function(e) NULL)
    if (is.null(u))
      return(Inf)
    v <- -sum(u$log_density[ev]) - sum(u$log_survival[ce]) + sum(ev) * log(tau)
    if (is.na(v))
      Inf else v
  }
  lower <- rep(-12, k)
  upper <- rep(12, k)
  lower[seq_len(p)] <- if (kind == "mixture")
    -15 else -10
  upper[seq_len(p)] <- -lower[seq_len(p)]
  if (shaped) {
    lower[2L * p + seq_len(r)] <- -4
    upper[2L * p + seq_len(r)] <- 4
  }
  list(fn = fn, evaluate = evaluate, p = p, r = r, k = k, X = X, Z = Z, tau = tau, knots = knots,
    lower = lower, upper = upper, dist = dist, kind = kind, covariates = covariates, shape = shape)
}

benchmark_group_start <- function(previous, o) {
  q <- length(previous$theta)/2
  z <- matrix(previous$theta, nrow = q)
  expand <- function(v, n = o$p) c(v[1], diff(v), rep(0, n - 2))
  inc <- expand(z[1, ])
  if (o$dist == "pwe") {
    h <- as.vector(vapply(2:q, function(j) c(z[j, 1], z[j, 2] - z[j, 1]), numeric(2)))
    return(c(inc, h, rep(0, o$p - 2)))
  }
  locidx <- switch(o$dist, exponential = 2, weibull = 3, lognormal = 2)
  loc <- expand(z[locidx, ])
  if (!o$r)
    return(c(inc, loc))
  si <- if (o$dist == "weibull")
    2 else 3
  sh <- if (o$shape == "constant")
    mean(z[si, ]) else expand(z[si, ], o$r)
  c(inc, loc, sh)
}

fit_regression_benchmark <- function(data, dist, kind = "mixture", covariates = c("age", "sex"),
  shape = "group", previous, label = "", warm_starts = list()) {
  o <- regression_benchmark_objective(data, dist, kind, covariates, shape, previous$knots)
  theta <- benchmark_group_start(previous, o)
  starts <- c(warm_starts, list(theta))
  # Broad incidence starts plus different covariate effects; no truth-based starts.
  for (pc in c(0.15, 0.45, 0.8)) {
    z <- theta
    z[seq_len(o$p)] <- 0
    z[1] <- if (kind == "mixture")
      qlogis(pc) else log(-log(pc))
    starts[[length(starts) + 1L]] <- z
  }
  for (s in c(-1, 1)) {
    z <- theta
    z <- z + s * 0.08 * sin(seq_along(z))
    starts[[length(starts) + 1L]] <- z
  }
  f <- optimize_checked(o$fn, starts, o$lower, o$upper, label = label)
  f$dist <- dist
  f$kind <- kind
  f$covariates <- covariates
  f$shape <- shape
  f$knots <- o$knots
  f$k <- o$k
  f$n <- nrow(data)
  f$tau <- o$tau
  f$dataset <- if ("site" %in% names(data))
    paste(unique(data$site), collapse = ",") else "application"
  if (!is.null(f$theta)) {
    f$AIC <- -2 * f$logLik + 2 * f$k
    f$BIC <- -2 * f$logLik + log(f$n) * f$k
    f$nested_logLik <- previous$logLik
  }
  class(f) <- "regression_benchmark_fit"
  f
}

fosp_log_prediction <- function(fit, data, covs) {
  # Always use the TRAINING time scale; no test-set refitting or rescaling.
  if (inherits(fit, "regression_benchmark_fit")) {
    o <- regression_benchmark_objective(data, fit$dist, fit$kind, covs, fit$shape, fit$knots,
      fixed_tau = fit$tau)
    return(o$evaluate(fit$theta))
  }
  X <- extension_design(data, covariates = covs)
  p <- ncol(X)
  m <- fit$m
  th <- fit$theta
  lam <- if (fit$compounded)
    sinh(th[1]) else 0
  aa <- drop(X %*% th[m + seq_len(p)])
  bb <- exp(drop(X %*% th[m + p + seq_len(p)]))
  model_log(data$t/fit$tau, aa, bb, lam, fit$family)
}

fosp_log_contributions <- function(fit, data, covs) {
  v <- fosp_log_prediction(fit, data, covs)
  ifelse(data$event == 1, v$log_density - log(fit$tau), v$log_survival)
}

fosp_cluster_difference <- function(difference, institution) {
  ok <- is.finite(difference)
  difference <- difference[ok]
  institution <- institution[ok]
  n <- length(difference)
  mu <- mean(difference)
  sums <- tapply(difference - mu, institution, sum)
  g <- length(sums)
  se <- if (g > 1)
    sqrt(g/(g - 1) * sum(sums^2))/n else NA_real_
  data.frame(n = n, clusters = g, mean_log_score_difference = mu, SE_cluster = se, lower = mu -
    1.96 * se, upper = mu + 1.96 * se)
}
# Selection of the cohort ----

# Follow-up is in years. Cancer death is the event. Other deaths are censored.
d <- readRDS(data_file)
z <- data.frame(institution = d$INSTITU, site = d$TOPOGRUP, morph = d$MORFO, year = d$ANODIAG,
  t = (as.numeric(d$DTULTINFO) - as.numeric(d$DTDIAG))/365.25, status = d$ULTINFO, M = toupper(trimws(d$M)),
  age = d$IDADE, sex = d$SEXO)
keep <- with(z, site == "C15" & year >= 2000 & year <= 2013 & morph%%10 == 3 & age >= 18 &
  age <= 100 & sex %in% 1:2 & status %in% 1:4 & is.finite(t) & t > 0 & (M == "0" | grepl("^1[A-C]?$",
  M)))
keep[is.na(keep)] <- FALSE
z <- z[keep, ]
z$x <- as.integer(z$M != "0")
z$sex <- as.integer(z$sex == 2)
z$event <- as.integer(z$status == 3)
z$period <- ifelse(z$year <= 2009, "discovery", "confirmation")

data <- z
main <- subset(data, period == "discovery")
test <- subset(data, period == "confirmation")
print(table(data$period, data$x))

# Fit the eight models in the two cohorts ----

models <- list(covariates = c("age", "sex"), parameter_limit = 9)
for (cohort in c("main", "full")) {
  d <- if (cohort == "main")
    main else data
  label <- cohort
  fits <- list()
  for (family in c("gompertz", "inverse_gaussian")) {
    baseline <- fit_cure_model(d, family, FALSE, label = paste(label, "starting", family))
    fits[[paste0(family, "_baseline")]] <- fit_extension(d, family, baseline, covariates = c("age",
      "sex"), label = paste(label, family))
    original <- fit_cure_model(d, family, TRUE, baseline = baseline, label = paste(label,
      "starting", family, "ztp"))
    fits[[paste0(family, "_ztp")]] <- fit_extension(d, family, original, covariates = c("age",
      "sex"), label = paste(label, family, "ztp"))
  }
  for (dist in c("exponential", "weibull", "lognormal")) for (kind in if (dist == "weibull")
    c("mixture", "promotion") else "mixture") {
    previous <- fit_benchmark(d, dist, kind, label = paste(label, "starting", kind,
      dist))
    key <- paste0(kind, "_", dist, if (dist != "exponential")
      "_constant")
    fits[[key]] <- fit_regression_benchmark(d, dist, kind, c("age", "sex"), shape = "constant",
      previous = previous, label = paste(label, key))
  }

  models[[cohort]] <- fits
}
keep <- c("theta", "tau", "dist", "kind", "shape", "knots", "family", "compounded", "m",
  "p", "covariates", "lambda_by_group", "adjusted", "k", "n", "logLik", "AIC", "BIC",
  "valid", "diagnostics", "attempts", "seconds", "lower", "upper", "bound", "near_best_starts")
strip <- function(f) {
  z <- f[intersect(names(f), keep)]
  class(z) <- class(f)
  z
}
models$main <- lapply(models$main, strip)
models$full <- lapply(models$full, strip)

# Log likelihood, AIC, BIC and prediction ----

result <- list()
checks <- rows <- list()
i <- j <- 0L
for (period in c("main", "full")) {
  d <- if (period == "main")
    main else data

  for (key in names(models[[period]])) {
    f <- models[[period]][[key]]
    ll <- sum(fosp_log_contributions(f, d, c("age", "sex")))
    err <- abs(ll - f$logLik)
    i <- i + 1L
    checks[[i]] <- data.frame(cohort = period, model = key, parameters = length(f$theta),
      logLik_error = err)
    j <- j + 1L
    rows[[j]] <- data.frame(cohort = period, model = key, n = nrow(d), k = length(f$theta),
      logLik = ll, AIC = -2 * ll + 2 * length(f$theta), BIC = -2 * ll + log(nrow(d)) *
        length(f$theta))
  }
}
result$checks <- do.call(rbind, checks)
result$information_criteria <- do.call(rbind, rows)
cf <- survival::coxph(survival::Surv(t, 1 - event) ~ x + I((age - 60)/10) + sex, data = test,
  ties = "efron", x = TRUE)
bh <- survival::basehaz(cf, centered = FALSE)
risk <- as.numeric(predict(cf, newdata = test, type = "risk", reference = "zero"))
G <- function(t, left = FALSE) {
  j <- findInterval(t, bh$time, left.open = left)
  exp(-c(0, bh$hazard)[j + 1L] * risk)
}
metrics <- list()
i <- 0L
for (key in names(models$main)) {
  f <- models$main[[key]]
  score <- mean(fosp_log_contributions(f, test, c("age", "sex")))
  for (h in c(3, 5, 10)) {
    nd <- test
    nd$t <- h
    s <- exp(fosp_log_prediction(f, nd, c("age", "sex"))$log_survival)
    de <- test$event == 1 & test$t <= h
    al <- test$t > h
    gy <- G(test$t, TRUE)
    gh <- G(rep(h, nrow(test)))
    loss <- numeric(nrow(test))
    loss[de] <- s[de]^2/gy[de]
    loss[al] <- (1 - s[al])^2/gh[al]
    i <- i + 1L
    metrics[[i]] <- data.frame(model = key, years = h, mean_log_score = score, Brier = mean(loss))
  }
}
result$temporal_prediction <- do.call(rbind, metrics)
result$models <- models

application <- result

# Coefficient intervals, marginal cure fractions, survival and hazard curves.  Marginal
# predictions average over the observed age/sex profiles within M.
for (cohort in c("main", "full")) {
  d <- if (cohort == "main")
    main else data
  fits <- models[[cohort]]
  result <- list()
  z <- list(fits = fits, covariates = c("age", "sex"))
  fits <- z$fits
  core <- c("gompertz_baseline", "gompertz_ztp", "inverse_gaussian_baseline", "inverse_gaussian_ztp")
  counts <- do.call(rbind, lapply(split(d, d$x), function(v) {
    sf <- survival::survfit(survival::Surv(t, event) ~ 1, data = v)
    at <- function(t) {
      j <- findInterval(t, sf$time)
      if (j)
        sf$surv[j] else 1
    }
    data.frame(M = v$x[1], records = nrow(v), events = sum(v$event), censored = sum(1 -
      v$event), other_SOE_deaths = sum(v$status == 4), female = sum(v$sex), median_age = median(v$age),
      time_min = min(v$t), time_max = max(v$t), time_median = median(v$t), KM5 = at(5),
      KM10 = at(10), KM15 = at(15), risk5 = sum(v$t >= 5), risk10 = sum(v$t >= 10), risk15 = sum(v$t >=
        15))
  }))
  result$description <- counts
  parameters <- list()
  diagrows <- list()
  pidx <- didx <- 0L
  for (key in names(fits)) {
    f <- fits[[key]]
    if (!isTRUE(f$valid))
      next
    o <- if (inherits(f, "regression_benchmark_fit"))
      regression_benchmark_objective(d, f$dist, f$kind, z$covariates, f$shape, f$knots,
        fixed_tau = f$tau) else extension_objective(d, f$family, f$compounded, covariates = z$covariates)
    pdiff <- abs(sum(fosp_log_contributions(f, d, z$covariates)) - f$logLik)
    if (key %in% core) {
      h <- numDeriv::hessian(o$fn, f$theta, method.args = list(d = 0.05, r = 6))
      h <- (h + t(h))/2
      pos <- min(eigen(h, symmetric = TRUE, only.values = TRUE)$values) > 0
      sec <- if (pos)
        max(abs(sqrt(diag(chol2inv(chol(h)))/diag(f$diagnostics$covariance)) - 1)) else Inf
    } else {
      pos <- NA
      sec <- NA_real_
    }
    didx <- didx + 1L
    diagrows[[didx]] <- data.frame(model = key, positive_definite = f$diagnostics$positive_definite,
      alternative_Hessian_PD = pos, maximum_SE_relative_change = sec, scaled_score = f$diagnostics$scaled_score,
      newton_decrement = f$diagnostics$newton_decrement, starts = nrow(f$attempts), agreement = f$near_best_starts,
      seconds = f$seconds, logLik_prediction_error = pdiff)
    if (!key %in% core)
      next
    th <- f$theta
    se <- sqrt(diag(f$diagnostics$covariance))
    lower <- th - 1.96 * se
    upper <- th + 1.96 * se
    if (f$compounded) {
      th[1] <- sinh(th[1])
      lower[1] <- sinh(lower[1])
      upper[1] <- sinh(upper[1])
    }
    ai <- f$m + seq_len(f$p)
    bi <- f$m + f$p + seq_len(f$p)
    th[ai] <- th[ai]/f$tau
    lower[ai] <- lower[ai]/f$tau
    upper[ai] <- upper[ai]/f$tau
    th[bi[1]] <- th[bi[1]] - log(f$tau)
    lower[bi[1]] <- lower[bi[1]] - log(f$tau)
    upper[bi[1]] <- upper[bi[1]] - log(f$tau)
    pidx <- pidx + 1L
    parameters[[pidx]] <- data.frame(model = key, parameter = c(if (f$compounded) "lambda",
      paste0("zeta", 0:3), paste0("eta", 0:3)), estimate = as.numeric(th), lower = as.numeric(lower),
      upper = as.numeric(upper))
  }
  diags <- do.call(rbind, diagrows)
  result$numeric_checks <- diags
  result$coefficients <- do.call(rbind, parameters)
  profiles <- lapply(0:1, function(m) {
    v <- d[d$x == m, ]
    w <- aggregate(rep(1, nrow(v)), list(age = v$age, sex = v$sex, M = v$x), sum)
    names(w)[4] <- "weight"
    w$x <- w$M
    w$weight <- w$weight/sum(w$weight)
    w
  })
  averaged <- function(f, profile, t, theta = f$theta, density = FALSE) {
    X <- extension_design(profile, covariates = z$covariates)
    p <- f$p
    m <- f$m
    lam <- if (f$compounded)
      sinh(theta[1]) else 0
    aa <- drop(X %*% theta[m + seq_len(p)])
    bb <- exp(drop(X %*% theta[m + p + seq_len(p)]))
    if (is.infinite(t))
      return(sum(profile$weight * model_cure(aa, bb, lam, f$family)))
    v <- model_log(t/f$tau, aa, bb, lam, f$family)
    if (density)
      sum(profile$weight * exp(v$log_density))/f$tau else sum(profile$weight * exp(v$log_survival))
  }
  interval <- function(f, profile, t) {
    v <- averaged(f, profile, t)
    if (v <= 0 || v >= 1)
      return(c(estimate = v, lower = NA, upper = NA))
    g <- numDeriv::grad(function(th) qlogis(averaged(f, profile, t, th)), f$theta)
    se <- sqrt(drop(crossprod(g, f$diagnostics$covariance %*% g)))
    c(estimate = v, lower = plogis(qlogis(v) - 1.96 * se), upper = plogis(qlogis(v) + 1.96 *
      se))
  }
  pred <- curves <- list()
  i <- j <- 0L
  for (key in core) for (m in 0:1) {
    f <- fits[[key]]
    profile <- profiles[[m + 1]]
    for (t in c(Inf, 5, 10, 15)) {
      v <- interval(f, profile, t)
      i <- i + 1L
      pred[[i]] <- data.frame(model = key, M = m, years = t, estimate = v[1], lower = v[2],
        upper = v[3])
    }
    if (!grepl("_ztp$", key))
      next
    for (t in seq(0, 15, length.out = 121)) {
      v <- interval(f, profile, t)
      j <- j + 1L
      curves[[j]] <- data.frame(model = key, M = m, years = t, estimate = v[1], lower = v[2],
        upper = v[3], hazard = averaged(f, profile, t, density = TRUE)/v[1])
    }
  }
  result$marginal_survival <- do.call(rbind, pred)
  result$survival_curves <- do.call(rbind, curves)

  application[[cohort]] <- result
}

# Paired differences by hospital ----

d <- test
fits <- models$main
z <- list(fits = fits)
d$age10 <- (d$age - 60)/10
cf <- survival::coxph(survival::Surv(t, 1 - event) ~ x + age10 + sex, data = d, ties = "efron",
  x = TRUE)
bh <- survival::basehaz(cf, centered = FALSE)
risk <- as.numeric(predict(cf, newdata = d, type = "risk", reference = "zero"))
G <- function(time, left = FALSE) {
  j <- findInterval(time, bh$time, left.open = left)
  exp(-c(0, bh$hazard)[j + 1L] * risk)
}
rows <- list()
i <- 0L
for (key in "promotion_weibull_constant") {
  v <- fosp_cluster_difference(fosp_log_contributions(z$fits$gompertz_ztp, d, c("age", "sex")) -
    fosp_log_contributions(z$fits[[key]], d, c("age", "sex")), d$institution)
  names(v)[3] <- "mean_difference"
  v$metric <- "log_score_proposed_minus_comparator"
  v$years <- NA_real_
  v$comparator <- key
  i <- i + 1L
  rows[[i]] <- v
  for (j in 1:3) {
    h <- c(3, 5, 10)[j]
    de <- d$event == 1 & d$t <= h
    al <- d$t > h
    gy <- G(d$t, TRUE)
    gh <- G(rep(h, nrow(d)))
    loss <- function(k) {
      nd <- d
      nd$t <- h
      s <- exp(fosp_log_prediction(z$fits[[k]], nd, c("age", "sex"))$log_survival)
      l <- numeric(nrow(d))
      l[de] <- s[de]^2/gy[de]
      l[al] <- (1 - s[al])^2/gh[al]
      l
    }
    delta <- loss(key) - loss("gompertz_ztp")
    v <- fosp_cluster_difference(delta, d$institution)
    names(v)[3] <- "mean_difference"
    v$metric <- "Brier_comparator_minus_proposed"
    v$years <- h
    v$comparator <- key
    i <- i + 1L
    rows[[i]] <- v
  }
}
application$paired_prediction <- do.call(rbind, rows)

# Kaplan-Meier curves, Cox-Snell residuals and predictions ----

d <- data
km <- list()
residuals <- list()
curves <- list()
for (period in c("discovery", "confirmation")) for (m in 0:1) {
  v <- d[d$period == period & d$x == m, ]
  sf <- survival::survfit(survival::Surv(t, event) ~ 1, data = v)
  sf$call <- NULL
  km[[paste(period, m, sep = "_")]] <- list(sf = sf, records = nrow(v), events = sum(v$event),
    risk = vapply(c(0, 5, 10, 15), function(h) sum(v$t >= h), integer(1)))
}
v <- d[d$period == "discovery", ]
for (key in c("gompertz_baseline", "gompertz_ztp", "inverse_gaussian_baseline", "inverse_gaussian_ztp")) {
  r <- -fosp_log_prediction(models$main[[key]], v, c("age", "sex"))$log_survival
  sf <- survival::survfit(survival::Surv(r, v$event) ~ 1)
  ok <- sf$n.risk >= 20
  residuals[[key]] <- data.frame(x = sf$time[ok], y = sf$cumhaz[ok])
}
for (key in c("gompertz_ztp", "promotion_weibull_constant")) for (period in c("discovery",
  "confirmation")) for (m in 0:1) {
  v <- d[d$period == period & d$x == m, ]
  grid <- seq(0, 10, length.out = 151)
  s <- vapply(grid, function(t) {
    if (t == 0)
      return(1)
    v$t <- t
    mean(exp(fosp_log_prediction(models$main[[key]], v, c("age", "sex"))$log_survival))
  }, numeric(1))
  curves[[length(curves) + 1L]] <- data.frame(period = period, M = m, model = key, years = grid,
    survival = s)
}
application$plots <- list(km = km, residuals = residuals, temporal_curves = do.call(rbind,
  curves))

# Optimization summaries used in Appendix C.
rows <- list()
for (cohort in c("main", "full")) for (key in names(models[[cohort]])) {
  f <- models[[cohort]][[key]]
  rows[[length(rows) + 1L]] <- data.frame(cohort = cohort, model = key, starts = nrow(f$attempts),
    near_best = f$near_best_starts, accepted = f$valid, seconds = f$seconds)
}
application$optimizer_status <- do.call(rbind, rows)

application$models <- models

# Common shape, likelihood profiles and temporal prediction ----

train <- subset(data, period=="discovery")
test <- subset(data, period=="confirmation")
train$age10 <- (train$age-60)/10
test$age10 <- (test$age-60)/10

# Work in years. For a given subject, H is the Gompertz cumulative hazard.
g <- application$models$main$gompertz_ztp
g0 <- application$models$main$gompertz_baseline
X <- cbind(1,train$x,train$age10,train$sex)
tt <- train$t
delta <- train$event
annual <- function(f) {
 x <- unname(f$theta)
 if(!f$compounded) x <- c(0,x)
 x[2:5] <- x[2:5]/f$tau
 x[6] <- x[6]-log(f$tau)
 x
}
mle <- annual(g)
zero <- annual(g0)
Aprime <- function(z){
 small <- abs(z)<1e-3
 y <- -1/expm1(-z)-1/z
 v <- z[small]
 y[small] <- .5+v/12-v^3/720+v^5/30240
 y
}
obj <- function(th,score=FALSE) {
 lam <- sinh(th[1]); at <- drop(X%*%th[2:5])*tt
 lb <- drop(X%*%th[6:9])
 H <- exp(lb+log(tt)+log_exprel(at))
 s <- exp(-H)
 if(!score) return(sum(H-delta*(lb+at-lam*s)-
                      (1-delta)*log_exprel(-lam*s))+length(tt)*log_exprel(-lam))
 dH <- -1+lam*s*(delta+(1-delta)*Aprime(-lam*s))
 dl <- Aprime(-lam)-s*(delta+(1-delta)*Aprime(-lam*s))
 -c(sum(dl)*cosh(th[1]),crossprod(X,tt*(delta+dH*H*Aprime(at))),
    crossprod(X,delta+dH*H))
}
stopifnot(abs(obj(mle)+g$logLik)<1e-5,abs(obj(zero)+g0$logLik)<1e-5)
print(c(obj(mle),obj(zero),max(abs(obj(mle,TRUE)))))
# Fit either the eight nuisance parameters at fixed lambda or the six parameters
# under the common-shape restriction. Retain the best log likelihood.
fit <- function(start,fix=NULL,reduced=FALSE) {
 free <- if(reduced) c(1,2,6:9) else 2:9
 if(reduced) start[3:5] <- 0 else start[1] <- asinh(fix)
 fill <- function(x){y <- start;y[free] <- x;y}
 fn <- function(x) obj(fill(x))
 gr <- function(x) obj(fill(x),TRUE)[free]
 o <- nlminb(start[free],fn,gr,lower=c(-asinh(1000),rep(-5,4),rep(-15,4))[free],
             upper=c(asinh(1000),rep(5,4),rep(15,4))[free],
             control=list(rel.tol=1e-10,iter.max=600,eval.max=1800))
 x <- o$par
 for(i in 1:4){
   H <- optimHess(x,fn,gr)
   if(min(eigen(H,only.values=TRUE,symmetric=TRUE)$values)<=0) break
   next.x <- x-solve(H,gr(x))
   if(fn(next.x)>fn(x)+1e-9) break
   x <- next.x
   if(max(abs(gr(x)))<1e-7) break
 }
 list(th=fill(x),nll=fn(x),score=max(abs(gr(x))),H=optimHess(x,fn,gr),code=o$convergence)
}
best <- function(z) z[[which.min(sapply(z,function(f) f$nll))]]
profile.fit <- function(lam) best(lapply(list(mle,zero),fit,fix=lam))
D <- function(lam) 2*(profile.fit(lam)$nll+g$logLik)
p0 <- D(0)
print(c(LR=p0,p=pchisq(p0,1,lower.tail=FALSE)),digits=11)
root <- function(ab) uniroot(function(x) D(x)-qchisq(.95,1),ab,tol=1e-7)$root
hat <- sinh(mle[1])
ci <- c(root(c(1,hat)),root(c(hat,2.5)))
print(ci,digits=11)
for(l in c(0,ci[1],hat,ci[2])) {
 f <- profile.fit(l)
 print(c(lam=l,nll=f$nll,D=2*(f$nll+g$logLik),score=f$score,min.ev=min(eigen(f$H,symmetric=TRUE)$values)))
}
starts <- list(mle,zero,replace(mle,1,asinh(-1)),replace(mle,1,asinh(4)))
fits <- lapply(starts,fit,reduced=TRUE)
print(sapply(fits,function(f) c(nll=f$nll,score=f$score,code=f$code)))
red <- best(fits)
p <- red$th
print(c(lambda=sinh(p[1]),alpha=p[2],eta=p[6:9]))
print(eigen(red$H,symmetric=TRUE)$values)
stopifnot(red$score<1e-5,min(eigen(red$H,symmetric=TRUE)$values)>0)
reduced.parameters <- p
reduced.row <- data.frame(cohort="main",model="gompertz_constant_shape",n=nrow(train),k=6,
                         logLik=-red$nll,AIC=2*red$nll+12,BIC=2*red$nll+6*log(nrow(train)))
stat <- 2*(red$nll+g$logLik)
print(c(ll=-red$nll,AIC=2*red$nll+12,BIC=2*red$nll+6*log(nrow(train)),LR=stat,p=pchisq(stat,3,lower.tail=FALSE)),digits=11)
# Mean cure fractions by metastasis status and logit-delta intervals.
# Only rho, the intercept of alpha and the four log-beta coefficients vary.
v <- solve(red$H)
reduced.cure <- do.call(rbind, lapply(0:1, function(j) {
  group <- X[train$x == j, , drop = FALSE]
  average <- function(th) {
    beta <- exp(drop(group %*% th[3:6]))
    mean(model_cure(th[2], beta, sinh(th[1]), "gompertz"))
  }
  th <- red$th[c(1, 2, 6:9)]
  pbar <- average(th)
  grad <- numDeriv::grad(function(b) qlogis(average(b)), th)
  se <- sqrt(drop(crossprod(grad, v %*% grad)))
  ci <- plogis(qlogis(pbar) + c(-1, 1) * 1.96 * se)
  data.frame(M = j, estimate = pbar, lower = ci[1], upper = ci[2])
}))
print(reduced.cure)

# Predicted survival and the log score of the reduced model in the later cohort.
Xt <- cbind(1,test$x,test$age10,test$sex)
pred <- function(t) model_log(t,p[2],exp(drop(Xt%*%p[6:9])),sinh(p[1]),"gompertz")
v <- pred(test$t)
reduced.log <- mean(ifelse(test$event==1,v$log_density,v$log_survival))
# Pointwise one-sided tests for the reference profiles in each model.
for(f in application$models$main[c("gompertz_ztp","inverse_gaussian_ztp")]){
 for(j in 0:1) {
  h <- c(0,1,j,rep(0,6))
  z <- sum(h*f$theta)/sqrt(drop(t(h)%*%f$diagnostics$covariance%*%h))
  print(c(M=j,alpha=sum(h*f$theta)/f$tau,z=z,p=pnorm(z)))
 }
}

# Semiparametric mixture cure model ----

semifit <- smcure(Surv(t,event) ~ x + age10 + sex, cureform= ~ x + age10 + sex,
              data=train, model="ph",link="logit",Var=FALSE,emmax=500,eps=1e-7)
X <- as.matrix(test[c("x","age10","sex")])
susceptible <- plogis(drop(cbind(1,X)%*%semifit$b))
risk.ph <- exp(drop(X%*%semifit$beta))
ph.predict <- function(h) 1-susceptible+susceptible*min(semifit$s[semifit$Time<=h])^risk.ph
# Use the censoring model from the original temporal comparison.
cf <- coxph(Surv(t,1-event)~x+age10+sex,data=test,ties="efron",x=TRUE)
bh <- basehaz(cf,centered=FALSE)
risk <- predict(cf,newdata=test,type="risk",reference="zero")
G <- function(t,left=FALSE) {
 j <- findInterval(t,bh$time,left.open=left)
 exp(-c(0,bh$hazard)[j+1]*risk)
}
loss <- function(s,h) {
 de <- test$event==1 & test$t<=h
 al <- test$t>h
 out <- numeric(nrow(test))
 out[de] <- s[de]^2/G(test$t,TRUE)[de]
 out[al] <- (1-s[al])^2/G(rep(h,nrow(test)))[al]
 out
}
ztp.predict <- function(th,h) {
 Xg <- cbind(1,X)
 a <- drop(Xg%*%th[2:5])
 b <- exp(drop(Xg%*%th[6:9]))
 exp(model_log(h/median(train$t),a,b,sinh(th[1]),"gompertz")$log_survival)
}
comparison <- do.call(rbind,lapply(c(3,5),function(h){
 gg <- loss(ztp.predict(application$models$main$gompertz_ztp$theta,h),h)
 ss <- loss(ph.predict(h),h)
 diff <- gg-ss
 m <- tapply(diff-mean(diff),test$institution,sum)
 se <- sqrt(length(m)/(length(m)-1)*sum(m^2))/length(diff)
 data.frame(year=h,G=mean(gg),PH=mean(ss),difference=mean(diff),se=se,lo=mean(diff)-1.96*se,hi=mean(diff)+1.96*se)
}))
print(comparison,digits=9)

extra.scores <- rbind(
 data.frame(model="gompertz_constant_shape",years=c(3,5),mean_log_score=reduced.log,
            Brier=sapply(c(3,5),function(h) mean(loss(exp(pred(h)$log_survival),h)))),
 data.frame(model="semiparametric_PH",years=c(3,5),mean_log_score=NA_real_,Brier=comparison$PH))

extra <- list(reduced = reduced.row, coefficients = reduced.parameters,
              cure = reduced.cure, prediction = extra.scores, profile = ci,
              LR = p0, LR_simplification = stat, paired = comparison)
saveRDS(list(application = application, extra = extra), "Results/Application.rds")
message("Run Reproduce.R to prepare the tables and figures.")
