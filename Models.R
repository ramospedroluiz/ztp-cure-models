# ZTP models ----

# A negative alpha gives a cure fraction. Setting lambda to zero recovers
# the baseline distribution. Calculations near zero use expm1 and log1p.

recycle_arguments <- function(...) {
  z <- list(...)
  n <- max(lengths(z))
  if (any(lengths(z) == 0L))
    return(lapply(z, rep_len, length.out = 0L))
  if (any(!lengths(z) %in% c(1L, n)))
    stop("Incompatible vector lengths")
  lapply(z, rep_len, length.out = n)
}

log1mexp <- function(x) {
  if (anyNA(x) || any(x > 0))
    stop("log1mexp requires x <= 0")
  y <- numeric(length(x))
  j <- x < -log(2)
  y[j] <- log1p(-exp(x[j]))
  y[!j] <- log(-expm1(x[!j]))
  y
}

logaddexp <- function(a, b) {
  z <- recycle_arguments(a, b)
  a <- z[[1]]
  b <- z[[2]]
  m <- pmax(a, b)
  y <- m
  j <- is.finite(m)
  y[j] <- m[j] + log1p(exp(-abs(a[j] - b[j])))
  y
}

# log(expm1(z)/z), smooth at zero, finite for every finite real z.
log_exprel <- function(z) {
  y <- numeric(length(z))
  small <- abs(z) < 0.001
  v <- z[small]
  y[small] <- v/2 + v^2/24 - v^4/2880 + v^6/181440
  j <- !small & z > 0
  y[j] <- z[j] + log1mexp(-z[j]) - log(z[j])
  j <- !small & z < 0
  y[j] <- log1mexp(z[j]) - log(-z[j])
  y
}

baseline_log_cure <- function(alpha, beta, family) {
  z <- recycle_arguments(alpha, beta)
  alpha <- z[[1]]
  beta <- z[[2]]
  if (any(!is.finite(alpha)) || any(!is.finite(beta) | beta <= 0))
    stop("Invalid parameters")
  ans <- rep(-Inf, length(alpha))
  j <- alpha < 0
  if (family == "gompertz")
    ans[j] <- beta[j]/alpha[j] else if (family == "inverse_gaussian")
    ans[j] <- log1mexp(2 * alpha[j]/beta[j]) else stop("Unknown family")
  ans
}

baseline_log <- function(t, alpha, beta, family) {
  z <- recycle_arguments(t, alpha, beta)
  t <- z[[1]]
  a <- z[[2]]
  b <- z[[3]]
  if (anyNA(t) || any(!is.finite(a)) || any(!is.finite(b) | b <= 0))
    stop("Invalid arguments")
  ls <- rep(0, length(t))
  lf <- rep(-Inf, length(t))
  j <- is.finite(t) & t > 0
  tt <- t[j]
  aa <- a[j]
  bb <- b[j]
  if (family == "gompertz") {
    lh <- log(bb) + log(tt) + log_exprel(aa * tt)
    h <- exp(lh)
    ls[j] <- -h
    lf[j] <- log(bb) + aa * tt - h
    zero <- t == 0
    lf[zero] <- log(b[zero])
  } else if (family == "inverse_gaussian") {
    # For a<0 the hitting probability is exp(2*a/b); conditional hitting times have the
    # proper IG distribution with mean 1/abs(a).
    zz <- numeric(length(tt))
    nz <- aa != 0
    zz[nz] <- statmod::pinvgauss(tt[nz], mean = 1/abs(aa[nz]), shape = 1/bb[nz], lower.tail = FALSE,
      log.p = TRUE)
    if (any(!nz)) {
      # The a=0 Levy limit. erf representation avoids 1 - F cancellation.
      v <- 1/sqrt(bb[!nz] * tt[!nz])
      lev <- numeric(length(v))
      tiny <- v < 0.001
      w <- v[tiny]
      lev[tiny] <- 0.5 * log(2/pi) + log(w) + log1p(-w^2/6 + w^4/40 - w^6/336)
      lev[!tiny] <- pnorm(v[!tiny], log.p = TRUE) + log1mexp(pnorm(-v[!tiny], log.p = TRUE) -
        pnorm(v[!tiny], log.p = TRUE))
      zz[!nz] <- lev
    }
    neg <- aa < 0
    lp <- 2 * aa[neg]/bb[neg]
    zz[neg] <- logaddexp(log1mexp(lp), lp + zz[neg])
    ls[j] <- zz
    lf[j] <- -0.5 * (log(2 * pi) + log(bb) + 3 * log(tt)) - (1 - aa * tt)^2/(2 * bb * tt)
  } else stop("Unknown family")
  inf <- is.infinite(t) & t > 0
  ls[inf] <- baseline_log_cure(a[inf], b[inf], family)
  list(log_survival = ls, log_density = lf)
}

compose_log_survival <- function(log_s, lambda) {
  z <- recycle_arguments(log_s, lambda)
  s <- z[[1]]
  l <- z[[2]]
  if (any(!is.finite(l)))
    stop("lambda must be finite")
  s + log_exprel(-l * exp(s)) - log_exprel(-l)
}

model_log <- function(t, alpha, beta, lambda = 0, family = "gompertz") {
  z <- recycle_arguments(t, alpha, beta, lambda)
  v <- baseline_log(z[[1]], z[[2]], z[[3]], family)
  l <- z[[4]]
  list(log_survival = compose_log_survival(v$log_survival, l), log_density = v$log_density -
    l * exp(v$log_survival) - log_exprel(-l))
}

model_survival <- function(t, alpha, beta, lambda = 0, family = "gompertz", log.p = FALSE) {
  z <- model_log(t, alpha, beta, lambda, family)$log_survival
  if (log.p)
    z else exp(z)
}

model_density <- function(t, alpha, beta, lambda = 0, family = "gompertz", log.p = FALSE) {
  z <- model_log(t, alpha, beta, lambda, family)$log_density
  if (log.p)
    z else exp(z)
}

model_cure <- function(alpha, beta, lambda = 0, family = "gompertz", log.p = FALSE) {
  z <- compose_log_survival(baseline_log_cure(alpha, beta, family), lambda)
  if (log.p)
    z else exp(z)
}

# Invert the composition on a probability, including lambda=0.
uncompose_survival <- function(s, lambda) {
  z <- recycle_arguments(s, lambda)
  s <- z[[1]]
  l <- z[[2]]
  if (any(s < 0 | s > 1) || anyNA(s))
    stop("Probability outside [0,1]")
  out <- s
  j <- l != 0 & abs(l) < 30
  out[j] <- -log1p(s[j] * expm1(-l[j]))/l[j]
  j <- l >= 30
  out[j] <- -log1mexp(log(s[j]) + log1mexp(-l[j]))/l[j]
  j <- l <= -30
  out[j] <- logaddexp(0, log(s[j]) - l[j] + log1mexp(l[j]))/(-l[j])
  # These are exact endpoints, not likelihood floors.
  out[s == 0] <- 0
  out[s == 1] <- 1
  out
}

model_quantile <- function(p, alpha, beta, lambda = 0, family = "gompertz") {
  z <- recycle_arguments(p, alpha, beta, lambda)
  p <- z[[1]]
  a <- z[[2]]
  b <- z[[3]]
  l <- z[[4]]
  if (anyNA(p) || any(p < 0 | p > 1))
    stop("Probability outside [0,1]")
  cure <- model_cure(a, b, l, family)
  out <- rep(Inf, length(p))
  out[p == 0] <- 0
  j <- p > 0 & p < 1 - cure
  if (!any(j))
    return(out)
  s <- uncompose_survival(1 - p[j], l[j])
  aa <- a[j]
  bb <- b[j]
  if (family == "gompertz") {
    h <- -log(s)/bb
    w <- aa * h
    rel <- rep(1, length(w))
    k <- w != 0
    rel[k] <- log1p(w[k])/w[k]
    out[j] <- h * rel
  } else {
    lp <- baseline_log_cure(aa, bb, family)
    log_s_cond <- log(s) + log1mexp(lp - log(s)) - pmin(2 * aa/bb, 0)
    r <- numeric(length(aa))
    k <- aa != 0
    r[k] <- statmod::qinvgauss(log_s_cond[k], mean = 1/abs(aa[k]), shape = 1/bb[k], lower.tail = FALSE,
      log.p = TRUE)
    if (any(!k))
      r[!k] <- 1/(bb[!k] * qnorm(log1mexp(log(s[!k])) - log(2), log.p = TRUE)^2)
    out[j] <- r
  }
  out
}

# Simulation design ----

# For each scenario, m is the median survival time among susceptible individuals.
calibrate_ztp <- function(family, lambda, cure, m) {
  stopifnot(family %in% c("gompertz", "inverse_gaussian"), is.finite(lambda), cure > 0, cure <
    1, m > 0)
  q <- uncompose_survival(cure, lambda)
  if (family == "gompertz") {
    logq <- log(q)
    s <- uncompose_survival((1 + cure)/2, lambda)
    alpha <- log1p(-log(s)/logq)/m
    beta <- alpha * logq
  } else {
    a0 <- log1p(-q)/2
    m0 <- model_quantile((1 - cure)/2, a0, 1, lambda, family)
    scale <- m/m0
    alpha <- a0/scale
    beta <- 1/scale
  }
  stopifnot(is.finite(alpha), alpha < 0, is.finite(beta), beta > 0)
  c(alpha = alpha, beta = beta)
}

make_design <- function() {
  rows <- list()
  add <- function(block, dgp, family = NA_character_, lambda = NA_real_, n, cure = 0.25,
    censor = 0.4, m = 2, regression = FALSE, cure1 = NA_real_, m1 = NA_real_, R_target = 500L) {
    rows[[length(rows) + 1L]] <<- data.frame(block = block, dgp = dgp, family = family,
      lambda = lambda, n = as.integer(n), cure0 = cure, cure1 = cure1, susceptible_median0 = m,
      susceptible_median1 = m1, target_censor = censor, regression = regression, R_target = as.integer(R_target))
  }
  families <- c("gompertz", "inverse_gaussian")
  for (f in families) for (l in c(-1, 1)) for (n in c(100, 300, 500, 1000)) add("A_core",
    "ztp", f, l, n, R_target = 1000)
  for (f in families) for (l in c(-1, 1)) for (n in c(300, 1000)) add("B_regression", "ztp",
    f, l, n, cure = 0.35, censor = 0.5, m = 2, regression = TRUE, cure1 = 0.15, m1 = 1,
    R_target = 1000)
  for (d in c("mixture_weibull", "mixture_lognormal", "promotion_weibull")) for (n in c(300,
    1000)) add("C_misspecification", d, n = n)
  for (f in families) for (cc in c(0.5, 0.7, 0.8)) add("D_censoring", "ztp", f, 1, 1000,
    censor = cc)
  for (f in families) for (l in c(-0.05, 0.05)) add("E_lambda_zero", "ztp", f, l, 1000)
  for (f in families) for (p in c(0.05, 0.9)) add("F_cure_boundary", "ztp", f, 1, 2000, cure = p,
    censor = if (p == 0.05)
      0.3 else 0.95)
  out <- do.call(rbind, rows)
  out$scenario_id <- sprintf("S%02d", seq_len(nrow(out)))
  # Four preselected cells: routine finite-sample and low-cure boundary.
  out$bootstrap <- (out$block == "A_core" & out$lambda == 1 & out$n == 300) | (out$block ==
    "F_cure_boundary" & out$cure0 == 0.05)
  out$bootstrap[is.na(out$bootstrap)] <- FALSE
  out$R_boot_target <- ifelse(out$bootstrap, 200L, 0L)
  out$B_boot_target <- ifelse(out$bootstrap, 199L, 0L)
  out[, c("scenario_id", setdiff(names(out), "scenario_id"))]
}

make_dgp <- function(row) {
  stopifnot(nrow(row) == 1L)
  regression <- isTRUE(row$regression)
  cure <- if (regression)
    c(row$cure0, row$cure1) else row$cure0
  m <- if (regression)
    c(row$susceptible_median0, row$susceptible_median1) else row$susceptible_median0
  if (row$dgp == "ztp") {
    ab <- t(vapply(seq_along(cure), function(g) calibrate_ztp(row$family, row$lambda, cure[g],
      m[g]), numeric(2)))
    list(type = "ztp", family = row$family, lambda = row$lambda, alpha = ab[, "alpha"],
      beta = ab[, "beta"], cure = cure, m = m)
  } else if (row$dgp == "mixture_weibull") {
    list(type = row$dgp, cure = cure, m = m, shape = 1.5, scale = m/log(2)^(1/1.5))
  } else if (row$dgp == "mixture_lognormal") {
    list(type = row$dgp, cure = cure, m = m, meanlog = log(m), sdlog = 0.75)
  } else if (row$dgp == "promotion_weibull") {
    nu <- -log(cure)
    fu_m <- -log((1 + cure)/2)/nu
    list(type = row$dgp, cure = cure, m = m, nu = nu, shape = 1.5, scale = m/(-log1p(-fu_m))^(1/1.5))
  } else stop("Unknown DGP")
}

dgp_survival <- function(t, dgp, group = 0L) {
  stopifnot(length(group) == 1L, group %in% seq.int(0L, length(dgp$cure) - 1L))
  g <- group + 1L
  if (dgp$type == "ztp")
    return(model_survival(t, dgp$alpha[g], dgp$beta[g], dgp$lambda, dgp$family))
  if (dgp$type == "mixture_weibull")
    return(dgp$cure[g] + (1 - dgp$cure[g]) * pweibull(t, dgp$shape, dgp$scale[g], lower.tail = FALSE))
  if (dgp$type == "mixture_lognormal")
    return(dgp$cure[g] + (1 - dgp$cure[g]) * plnorm(t, dgp$meanlog[g], dgp$sdlog, lower.tail = FALSE))
  if (dgp$type == "promotion_weibull")
    return(exp(-dgp$nu[g] * pweibull(t, dgp$shape, dgp$scale[g])))
  stop("Unknown DGP")
}

dgp_quantile <- function(u, dgp, group = 0L) {
  stopifnot(all(is.finite(u)), all(u >= 0 & u <= 1), length(group) == 1L, group %in% seq.int(0L,
    length(dgp$cure) - 1L))
  g <- group + 1L
  if (dgp$type == "ztp")
    return(model_quantile(u, dgp$alpha[g], dgp$beta[g], dgp$lambda, dgp$family))
  ans <- rep(Inf, length(u))
  ans[u == 0] <- 0
  j <- u > 0 & u < 1 - dgp$cure[g]
  if (dgp$type == "mixture_weibull")
    ans[j] <- qweibull(u[j]/(1 - dgp$cure[g]), dgp$shape, dgp$scale[g]) else if (dgp$type == "mixture_lognormal")
    ans[j] <- qlnorm(u[j]/(1 - dgp$cure[g]), dgp$meanlog[g], dgp$sdlog) else if (dgp$type == "promotion_weibull")
    ans[j] <- qweibull(-log1p(-u[j])/dgp$nu[g], dgp$shape, dgp$scale[g]) else stop("Unknown DGP")
  ans
}

expected_censor <- function(tau, dgp) {
  mean(vapply(seq_along(dgp$cure) - 1L, function(g) integrate(function(v) dgp_survival(tau *
    v, dgp, g), 0, 1, rel.tol = 1e-09, abs.tol = 1e-10, subdivisions = 500L)$value, numeric(1)))
}

calibrate_censor <- function(target, dgp) {
  stopifnot(target > mean(dgp$cure), target < 1)
  f <- function(logtau) expected_censor(exp(logtau), dgp) - target
  mid <- log(median(dgp$m))
  lo <- mid - 2
  hi <- mid + 2
  for (i in seq_len(30)) {
    if (f(lo) > 0 && f(hi) < 0)
      break
    lo <- lo - 2
    hi <- hi + 2
  }
  exp(uniroot(f, c(lo, hi), tol = 1e-09)$root)
}

generate_dataset <- function(row, dgp, tau, n = row$n, keep_latent = FALSE) {
  # No seed is set here: the caller must use one stored RNG stream per replicate.  For
  # regression the fixed design is balanced; bootstrap should be stratified.
  stopifnot(n > 0, n == as.integer(n), is.finite(tau), tau > 0)
  if (isTRUE(row$regression)) {
    stopifnot(n%%2L == 0L)
    x <- rep(0:1, each = n/2L)
  } else x <- rep(0L, n)
  latent <- numeric(n)
  for (g in sort(unique(x))) {
    j <- x == g
    latent[j] <- dgp_quantile(runif(sum(j)), dgp, g)
  }
  censor <- runif(n, 0, tau)
  out <- data.frame(t = pmin(latent, censor), event = as.integer(latent <= censor), x = x)
  if (keep_latent) {
    out$latent_time <- latent
    out$censor_time <- censor
  }
  out
}

calibrate_design <- function(design) {
  records <- vector("list", nrow(design))
  dgps <- vector("list", nrow(design))
  for (i in seq_len(nrow(design))) {
    r <- design[i, , drop = FALSE]
    d <- make_dgp(r)
    tau <- calibrate_censor(r$target_censor, d)
    v <- list(censor_tau = tau, expected_censor = expected_censor(tau, d), alpha0 = NA_real_,
      alpha_group1 = NA_real_, beta0 = NA_real_, beta_group1 = NA_real_, zeta0 = NA_real_,
      zeta1 = NA_real_, eta0 = NA_real_, eta1 = NA_real_, dgp_shape = NA_real_, dgp_scale = NA_real_,
      dgp_meanlog = NA_real_, dgp_sdlog = NA_real_, dgp_nu = NA_real_)
    if (d$type == "ztp") {
      v$alpha0 <- v$zeta0 <- d$alpha[1]
      v$beta0 <- d$beta[1]
      v$eta0 <- log(d$beta[1])
      if (length(d$cure) == 2L) {
        v$alpha_group1 <- d$alpha[2]
        v$beta_group1 <- d$beta[2]
        v$zeta1 <- diff(d$alpha)
        v$eta1 <- diff(log(d$beta))
      }
    } else {
      for (k in c("shape", "scale", "meanlog", "sdlog", "nu")) if (!is.null(d[[k]]))
        v[[paste0("dgp_", k)]] <- d[[k]]
    }
    records[[i]] <- cbind(r, as.data.frame(v))
    dgps[[i]] <- d
  }
  names(dgps) <- design$scenario_id
  list(scenarios = do.call(rbind, records), dgps = dgps)
}

# Maximum likelihood for simulated samples ----

# Time is divided by its sample median during optimization. Several
# starting values are used because the likelihood can have local maxima.
MC_CONFIG <- list(start_lambda = c(-20, -5, -1, 0, 1, 5, 20), baseline_alpha = c(-0.3, -1,
  0.2), regression_perturb = TRUE, lambda_bound = 1000, alpha_bound = 100, logbeta_bound = 15,
  benchmark_incidence_bound = 15, benchmark_shape_bound = 4, benchmark_scale_bound = 12,
  iter_max = 600L, eval_max = 1800L, rel_tol = 1e-10, x_tol = 1e-09, refinement_iter = 100L,
  newton_steps = 3L, objective_agreement = 1e-04, minimum_agreeing_starts = 2L, scaled_gradient_tol = 0.001,
  newton_decrement_tol = 0.001, boundary_distance = 1e-04, hessian_se_relative_tol = 0.02,
  hessian_second_d = 0.05, hessian_second_r = 6L, endpoint_relative_tol = 0.02,
  fit_timeout_seconds = 180, boot_outer = 200L)

# Simulation estimator: exactly 3 parameters intercept-only, 5 for two groups.
mc_prepare <- function(data) {
  stopifnot(all(c("t", "event", "x") %in% names(data)), all(is.finite(data$t)), all(data$t >
    0), all(data$event %in% 0:1), all(data$x %in% 0:1))
  groups <- sort(unique(data$x))
  stopifnot(identical(groups, 0L) || identical(groups, c(0L, 1L)) || identical(groups, 0) ||
    identical(groups, c(0, 1)))
  scale <- median(data$t)
  # Collapse only exactly identical observed pairs within groups (bootstrap ties).
  # Integer time IDs avoid rounding continuous observations into artificial ties.
  key <- paste(match(data$t, unique(data$t)), data$event, data$x, sep = ":")
  keep <- !duplicated(key)
  weight <- tabulate(match(key, key[keep]), nbins = sum(keep))
  list(t = data$t[keep]/scale, event = data$event[keep], id = data$x[keep] + 1L, weight = weight,
    G = length(groups), scale = scale, n = nrow(data), ne = sum(data$event))
}
mc_unpack <- function(th, G) list(lambda = sinh(th[1]), alpha = th[1 + seq_len(G)], beta = exp(th[1 +
  G + seq_len(G)]))
mc_paper <- function(th, pre) {
  q <- mc_unpack(th, pre$G)
  if (pre$G == 1L)
    c(lambda = q$lambda, alpha = q$alpha/pre$scale, beta = q$beta/pre$scale) else c(lambda = q$lambda, zeta0 = q$alpha[1]/pre$scale, zeta1 = diff(q$alpha)/pre$scale,
    eta0 = log(q$beta[1]/pre$scale), eta1 = diff(log(q$beta)))
}
mc_from_paper <- function(par, pre) {
  if (pre$G == 1L)
    c(asinh(par[1]), par[2] * pre$scale, log(par[3] * pre$scale)) else c(asinh(par[1]), c(par[2], sum(par[2:3])) * pre$scale, c(par[4], sum(par[4:5])) +
    log(pre$scale))
}
# Specialized vector likelihood avoids repeated validation inside optimization.
# Numerical identities are checked against independent event/censor formulae.
mc_model_log <- function(t, a, b, l, family) {
  if (family == "gompertz") {
    H <- exp(log(b) + log(t) + log_exprel(a * t))
    ls <- -H
    lf <- log(b) + a * t - H
  } else {
    aa <- abs(a)
    nz <- aa > 0
    ls <- numeric(length(t))
    ls[nz] <- statmod::pinvgauss(t[nz], mean = 1/aa[nz], shape = 1/b[nz], lower.tail = FALSE,
      log.p = TRUE)
    if (any(!nz)) {
      ls[!nz] <- baseline_log(t[!nz], 0, b[!nz], "inverse_gaussian")$log_survival
    }
    neg <- a < 0
    if (any(neg)) {
      lp <- 2 * a[neg]/b[neg]
      ls[neg] <- logaddexp(log1mexp(lp), lp + ls[neg])
    }
    lf <- -0.5 * (log(2 * pi) + log(b) + 3 * log(t)) - (1 - a * t)^2/(2 * b * t)
  }
  list(log_survival = ls + log_exprel(-l * exp(ls)) - log_exprel(-l), log_density = lf -
    l * exp(ls) - log_exprel(-l))
}
mc_benchmark_log <- function(t, th, model) {
  if (model == "mixture_lognormal") {
    ls <- plnorm(t, th[2], exp(th[3]), lower.tail = FALSE, log.p = TRUE)
    lf <- dlnorm(t, th[2], exp(th[3]), log = TRUE)
  } else {
    k <- exp(th[2])
    H <- exp(k * (log(t) - th[3]))
    ls <- -H
    lf <- th[2] - th[3] + (k - 1) * (log(t) - th[3]) - H
  }
  if (model == "promotion_weibull") {
    nu <- exp(th[1])
    ss <- -nu * (-expm1(ls))
    list(log_survival = ss, log_density = th[1] + lf + ss)
  } else list(log_survival = logaddexp(plogis(th[1], log.p = TRUE), plogis(th[1], lower.tail = FALSE,
    log.p = TRUE) + ls), log_density = plogis(th[1], lower.tail = FALSE, log.p = TRUE) +
    lf)
}
mc_objective <- function(pre, model, baseline = FALSE) {
  ev <- pre$event == 1
  ce <- !ev
  G <- pre$G
  t <- pre$t
  id <- pre$id
  weight <- pre$weight
  jac <- pre$ne * log(pre$scale)
  proposed <- model %in% c("gompertz", "inverse_gaussian")
  fn <- function(th) {
    if (any(!is.finite(th)))
      return(Inf)
    v <- tryCatch({
      if (proposed) {
        if (baseline)
          th <- c(0, th)
        q <- mc_unpack(th, G)
        mc_model_log(t, q$alpha[id], q$beta[id], q$lambda, model)
      } else mc_benchmark_log(t, th, model)
    }, error = function(e) NULL)
    if (is.null(v))
      return(Inf)
    z <- -sum(weight[ev] * v$log_density[ev]) - sum(weight[ce] * v$log_survival[ce]) +
      jac
    if (is.finite(z))
      z else Inf
  }
  if (proposed)
    attr(fn, "gradient") <- function(th) {
      if (baseline)
        th <- c(0, th)
      q <- mc_unpack(th, G)
      a <- q$alpha[id]
      b <- q$beta[id]
      l <- q$lambda
      bl <- baseline_log(t, a, b, model)
      ls <- bl$log_survival
      S <- exp(ls)
      if (model == "gompertz") {
        H <- -ls
        dsa <- -H * t * (1 - mc_A(a * t))
        dsb <- -H
        dfa <- t + dsa
        dfb <- 1 - H
      } else {
        u <- (a * t - 1)/sqrt(b * t)
        v <- (-a * t - 1)/sqrt(b * t)
        ar <- exp(2 * a/b + pnorm(v, log.p = TRUE) - ls)
        dsa <- -2/b * ar
        dsb <- -exp(dnorm(u, log = TRUE) - ls)/sqrt(b * t) + (2 * a/b) * ar
        dfa <- (1 - a * t)/b
        dfb <- -0.5 + (1 - a * t)^2/(2 * b * t)
      }
      sc <- exp(-log_exprel(l * S))
      al <- mc_A(l)
      gl <- ifelse(ev, al - S, al - S * mc_A(l * S))
      ga <- ifelse(ev, dfa - l * S * dsa, sc * dsa)
      gb <- ifelse(ev, dfb - l * S * dsb, sc * dsb)
      ans <- -c(sum(weight * gl) * cosh(th[1]), vapply(seq_len(G), function(g) sum(weight[id ==
        g] * ga[id == g]), numeric(1)), vapply(seq_len(G), function(g) sum(weight[id ==
        g] * gb[id == g]), numeric(1)))
      if (baseline)
        ans[-1] else ans
    }
  fn
}
mc_A <- function(x) {
  # 1/x - 1/expm1(x), including the regular limit 1/2 at zero.
  z <- numeric(length(x))
  small <- abs(x) < 0.01
  v <- x[small]
  z[small] <- 0.5 - v/12 + v^3/720 - v^5/30240 + v^7/1209600
  z[!small] <- 1/x[!small] - 1/expm1(x[!small])
  z
}
mc_hessian <- function(th, fn, second = FALSE) {
  gr <- attr(fn, "gradient")
  h <- if (second)
    numDeriv::hessian(fn, th, method.args = list(d = MC_CONFIG$hessian_second_d, r = MC_CONFIG$hessian_second_r)) else if (!is.null(gr))
    numDeriv::jacobian(gr, th) else numDeriv::hessian(fn, th)
  (h + t(h))/2
}
mc_diagnostics <- function(th, fn) {
  g <- numDeriv::grad(fn, th)
  h <- mc_hessian(th, fn)
  ev <- eigen(h, symmetric = TRUE, only.values = TRUE)$values
  pd <- all(is.finite(ev)) && min(ev) > 0
  V <- if (pd)
    tryCatch(chol2inv(chol(h)), error = function(e) NULL) else NULL
  pd <- pd && !is.null(V)
  list(gradient = g, information = h, eigenvalues = ev, positive_definite = pd, covariance = V,
    scaled_score = max(abs(g)/sqrt(pmax(abs(diag(h)), 1))), newton_decrement = if (pd) sqrt(max(0,
      drop(crossprod(g, V %*% g)))) else Inf, condition = if (pd) max(ev)/min(ev) else Inf)
}
mc_fit <- function(data, model, intervals = TRUE, warm = NULL, config = MC_CONFIG) {
  started <- proc.time()[3]
  pre <- mc_prepare(data)
  fn <- mc_objective(pre, model)
  proposed <- model %in% c("gompertz", "inverse_gaussian")
  G <- pre$G
  starts <- list()
  base_attempts <- list()
  if (proposed) {
    lower <- c(-asinh(config$lambda_bound), rep(-config$alpha_bound, G), rep(-config$logbeta_bound,
      G))
    upper <- -lower
    rate <- vapply(seq_len(G), function(g) sum(pre$weight[pre$id == g] * pre$event[pre$id ==
      g])/sum(pre$weight[pre$id == g] * pre$t[pre$id == g]), numeric(1))
    lb <- if (model == "gompertz")
      log(pmax(rate, 0.01)) else rep(0, G)
    bf <- mc_objective(pre, model, TRUE)
    bases <- lapply(config$baseline_alpha, function(a) c(rep(a, G), lb))
    bz <- lapply(bases, function(st) tryCatch(nlminb(st, bf, gradient = attr(bf, "gradient"),
      lower = lower[-1], upper = upper[-1], control = list(iter.max = config$iter_max,
        eval.max = config$eval_max, rel.tol = config$rel_tol)), error = function(e) NULL))
    base_attempts <- bz
    ok <- which(vapply(bz, function(z) !is.null(z) && is.finite(z$objective), logical(1)))
    bt <- if (length(ok))
      bz[[ok[which.min(vapply(bz[ok], function(z) z$objective, numeric(1)))]]]$par else bases[[1]]
    starts <- lapply(config$start_lambda, function(l) c(asinh(l), bt))
    if (G == 2L && config$regression_perturb)
      starts <- c(starts, list(c(asinh(-5), -0.3, 0.3, lb), c(asinh(5), 0.3, -0.3, lb)))
    if (!is.null(warm) && length(warm) == 1 + 2 * G)
      starts <- c(list(mc_from_paper(warm, pre)), starts)
  } else {
    stopifnot(G == 1L)
    lower <- c(-config$benchmark_incidence_bound, -config$benchmark_shape_bound, -config$benchmark_scale_bound)
    upper <- -lower
    if (model == "mixture_lognormal") {
      lower[2:3] <- c(-config$benchmark_scale_bound, -config$benchmark_shape_bound)
      upper <- -lower
    }
    me <- if (any(pre$event == 1))
      median(pre$t[pre$event == 1]) else median(pre$t)
    for (pc in c(0.1, 0.4, 0.75)) for (sh in c(0.7, 1.5)) {
      inc <- if (model == "promotion_weibull")
        log(-log(pc)) else qlogis(pc)
      starts[[length(starts) + 1L]] <- if (model == "mixture_lognormal")
        c(inc, log(me), log(sh)) else c(inc, log(sh), log(me))
    }
  }
  attempts <- vector("list", length(starts))
  opts <- vector("list", length(starts))
  for (i in seq_along(starts)) {
    st <- pmin(pmax(starts[[i]], lower + 1e-06), upper - 1e-06)
    tm <- proc.time()[3]
    z <- tryCatch(nlminb(st, fn, gradient = attr(fn, "gradient"), lower = lower, upper = upper,
      control = list(iter.max = config$iter_max, eval.max = config$eval_max, rel.tol = config$rel_tol,
        x.tol = config$x_tol)), error = function(e) list(error = conditionMessage(e)))
    opts[[i]] <- z
    attempts[[i]] <- list(start = st, par = z$par, objective = if (is.null(z$objective)) Inf else z$objective,
      code = z$convergence, message = if (is.null(z$error)) z$message else z$error, seconds = unname(proc.time()[3] -
        tm))
  }
  vals <- vapply(attempts, function(a) a$objective, numeric(1))
  finite <- any(is.finite(vals))
  result <- list(model = model, G = G, pre = pre[c("G", "scale", "n", "ne")], finite = finite,
    stationary = FALSE, point_valid = FALSE, interval_valid = FALSE, reason = "no_finite_objective",
    attempts = attempts, baseline_attempts = base_attempts, lower = lower, upper = upper)
  if (!finite) {
    result$seconds <- unname(proc.time()[3] - started)
    return(result)
  }
  th <- opts[[which.min(vals)]]$par
  # Independent BFGS refinement and a few exact, accepted Newton corrections.
  gr <- attr(fn, "gradient")
  if (is.null(gr))
    gr <- function(p) numDeriv::grad(fn, p)
  ref <- tryCatch(optim(th, fn, gr = gr, method = "BFGS", control = list(maxit = config$refinement_iter,
    reltol = 1e-12)), error = function(e) NULL)
  if (!is.null(ref) && is.finite(ref$value) && ref$value <= fn(th) + 1e-08 && all(ref$par >
    lower & ref$par < upper))
    th <- ref$par
  d <- tryCatch(mc_diagnostics(th, fn), error = function(e) list(error = conditionMessage(e)))
  if (is.null(d$error))
    for (i in seq_len(config$newton_steps)) {
      if (!d$positive_definite || d$newton_decrement < 1e-06)
        break
      step <- drop(d$covariance %*% d$gradient)
      improved <- FALSE
      for (rate in 2^-(0:10)) {
        can <- th - rate * step
        if (all(can > lower & can < upper) && is.finite(fn(can)) && fn(can) <= fn(th)) {
          th <- can
          improved <- TRUE
          break
        }
      }
      if (!improved)
        break
      d <- mc_diagnostics(th, fn)
    }
  objective <- fn(th)
  near <- sum(abs(vals - objective) < config$objective_agreement)
  distance <- pmin(th - lower, upper - th)
  bound <- any(distance < config$boundary_distance)
  stationary <- is.null(d$error) && is.finite(d$scaled_score) && d$scaled_score < config$scaled_gradient_tol
  point <- stationary && d$positive_definite && d$newton_decrement < config$newton_decrement_tol &&
    !bound && near >= config$minimum_agreeing_starts
  h2 <- NULL
  sensitivity <- Inf
  if (intervals && point) {
    h2 <- tryCatch(mc_hessian(th, fn, TRUE), error = function(e) NULL)
    V2 <- if (!is.null(h2))
      tryCatch(chol2inv(chol(h2)), error = function(e) NULL) else NULL
    if (!is.null(V2))
      sensitivity <- max(abs(sqrt(diag(V2))/sqrt(diag(d$covariance)) - 1))
  }
  ci <- intervals && point && is.finite(sensitivity) && sensitivity < config$hessian_se_relative_tol
  reason <- if (!is.null(d$error))
    "diagnostic_error" else if (bound)
    "numeric_bound" else if (!stationary)
    "nonstationary" else if (!d$positive_definite)
    "information_not_PD" else if (d$newton_decrement >= config$newton_decrement_tol)
    "newton_decrement" else if (near < config$minimum_agreeing_starts)
    "start_disagreement" else if (intervals && !ci)
    "hessian_sensitivity" else "ok"
  result <- modifyList(result, list(theta = th, par = if (proposed) mc_paper(th, pre) else th,
    objective = objective, stationary = stationary, point_valid = point, interval_valid = ci,
    reason = reason, diagnostics = d, second_information = h2, hessian_sensitivity = sensitivity,
    near = near, bound = bound, bound_distance = distance, refinement = ref, seconds = unname(proc.time()[3] -
      started)))
  result$targets <- mc_targets(result, intervals)
  result
}
# Cure fractions, survival probabilities and intervals ----

mc_target_functions <- function(fit) {
  G <- fit$G
  pre <- fit$pre
  model <- fit$model
  proposed <- model %in% c("gompertz", "inverse_gaussian")
  out <- list()
  if (proposed) {
    namespar <- names(mc_paper(fit$theta, pre))
    for (j in seq_along(namespar)) local({
      jj <- j
      nm <- namespar[jj]
      scale <- if (nm == "lambda")
        "asinh" else if (nm == "beta")
        "log" else "identity"
      out[[nm]] <<- list(fun = function(th) unname(mc_paper(th, pre)[jj]), scale = scale,
        type = "parameter", group = NA_integer_)
    })
  }
  for (g in seq_len(G) - 1L) {
    local({
      gg <- g
      curefun <- if (proposed)
        function(th) {
          q <- mc_unpack(th, G)
          model_cure(q$alpha[gg + 1], q$beta[gg + 1], q$lambda, model)
        } else if (model == "promotion_weibull")
        function(th) exp(-exp(th[1])) else function(th) plogis(th[1])
      out[[paste0("cure_g", gg)]] <<- list(fun = curefun, scale = "logit", type = "cure",
        group = gg)
    })
    for (tt in c(1, 2, 4)) local({
      gg <- g
      time <- tt
      fn <- if (proposed)
        function(th) {
          q <- mc_unpack(th, G)
          model_survival(time/pre$scale, q$alpha[gg + 1], q$beta[gg + 1], q$lambda,
          model)
        } else function(th) exp(mc_benchmark_log(time/pre$scale, th, model)$log_survival)
      out[[paste0("S", time, "_g", gg)]] <<- list(fun = fn, scale = "logit", type = "survival",
        group = gg)
    })
  }
  out
}
# Exponentiation can amplify small Hessian differences. Check the endpoints
# of asinh/log intervals as well as the SEs on the estimation scale.
mc_endpoint_stable <- function(lower, upper, center, se_second, scale, tolerance = MC_CONFIG$endpoint_relative_tol) {
  inverse <- if (scale == "asinh") sinh else exp
  limits <- inverse(center + c(-1, 1) * qnorm(.975) * se_second)
  all(is.finite(limits)) && upper > lower &&
    max(abs(limits - c(lower, upper)))/(upper - lower) <= tolerance
}
mc_check_endpoints <- function(tab, fit) {
  if (!"endpoint_unstable" %in% names(tab)) tab$endpoint_unstable <- FALSE
  rows <- which(tab$ci_available & tab$interval %in% c("wald_asinh", "wald_log"))
  if (!length(rows)) return(tab)
  V_second <- chol2inv(chol(fit$second_information))
  for (i in rows) {
    scale <- if (tab$interval[i] == "wald_asinh") "asinh" else "log"
    coordinate <- if (scale == "asinh") 1L else 3L
    center <- if (scale == "asinh") asinh(tab$estimate[i]) else log(tab$estimate[i])
    tab$endpoint_unstable[i] <- !mc_endpoint_stable(tab$lower[i], tab$upper[i],
      center, sqrt(V_second[coordinate, coordinate]), scale)
    tab$ci_available[i] <- !tab$endpoint_unstable[i]
  }
  tab
}
mc_targets <- function(fit, intervals = TRUE) {
  funcs <- mc_target_functions(fit)
  V <- fit$diagnostics$covariance
  th <- fit$theta
  rows <- list()
  z <- qnorm(0.975)
  for (nm in names(funcs)) {
    tar <- funcs[[nm]]
    v <- tar$fun(th)
    se <- lo <- hi <- NA_real_
    available <- FALSE
    endpoint_unstable <- FALSE
    sc <- tar$scale
    interior <- sc != "logit" || (is.finite(v) && v > 0 && v < 1)
    if (intervals && fit$interval_valid && interior) {
      gr <- tryCatch(numDeriv::grad(tar$fun, th), error = function(e) rep(NA_real_, length(th)))
      variance <- drop(crossprod(gr, V %*% gr))
      if (is.finite(variance) && variance > 0) {
        se <- sqrt(variance)
        if (sc == "identity") {
          lo <- v - z * se
          hi <- v + z * se
        }
        if (sc == "asinh") {
          w <- z * se/sqrt(1 + v^2)
          lo <- sinh(asinh(v) - w)
          hi <- sinh(asinh(v) + w)
        }
        if (sc == "log") {
          w <- z * se/v
          lo <- exp(log(v) - w)
          hi <- exp(log(v) + w)
        }
        if (sc == "logit") {
          w <- z * se/(v * (1 - v))
          lo <- plogis(qlogis(v) - w)
          hi <- plogis(qlogis(v) + w)
        }
        available <- all(is.finite(c(lo, hi)))
      }
    }
    rows[[length(rows) + 1L]] <- data.frame(target = nm, type = tar$type, group = tar$group,
      interval = if (tar$type == "cure")
        "delta_logit" else paste0("wald_", sc), estimate = v, se = se, lower = lo, upper = hi, ci_available = available,
      point_valid = fit$point_valid, boundary = (tar$type == "cure" && v %in% c(0, 1)),
      endpoint_unstable = endpoint_unstable)
    if (tar$type == "cure") {
      a <- rows[[length(rows)]]
      a$interval <- "delta_usual"
      a$lower <- if (available)
        v - z * se else NA_real_
      a$upper <- if (available)
        v + z * se else NA_real_
      rows[[length(rows) + 1L]] <- a
    }
  }
  mc_check_endpoints(do.call(rbind, rows), fit)
}

fit_sample <- function(data, model, intervals = TRUE, warm = NULL) {
  begun <- proc.time()[3]
  tryCatch({
    setTimeLimit(elapsed = MC_CONFIG$fit_timeout_seconds, transient = TRUE)
    on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
    mc_fit(data, model, intervals, warm)
  }, error = function(e) list(model = model, finite = FALSE, stationary = FALSE, point_valid = FALSE,
    interval_valid = FALSE, reason = if (grepl("time limit", conditionMessage(e))) "timeout" else "exception",
    error = conditionMessage(e), seconds = unname(proc.time()[3] - begun)))
}
mc_truth <- function(row, dgp, model) {
  out <- numeric()
  if (row$dgp == "ztp") {
    if (row$regression)
      out <- c(lambda = unname(dgp$lambda), zeta0 = unname(dgp$alpha[1]), zeta1 = unname(diff(dgp$alpha)),
        eta0 = unname(log(dgp$beta[1])), eta1 = unname(diff(log(dgp$beta)))) else out <- c(lambda = unname(dgp$lambda), alpha = unname(dgp$alpha[1]), beta = unname(dgp$beta[1]))
  }
  for (g in seq_along(dgp$cure) - 1L) {
    out[paste0("cure_g", g)] <- dgp$cure[g + 1]
    for (t in c(1, 2, 4)) out[paste0("S", t, "_g", g)] <- dgp_survival(t, dgp, g)
  }
  out
}

# Monte Carlo summaries ----

mc_prop_se <- function(q, n) if (n > 0 && is.finite(q)) sqrt(q * (1 - q)/n) else NA_real_
mc_scaled_sd <- function(x) {
  if (length(x) < 2L || any(!is.finite(x)))
    return(NA_real_)
  scale <- max(abs(x))
  if (scale == 0)
    return(0)
  scale * sd(x/scale)
}
mc_metrics <- function(tab, planned) {
  n <- nrow(tab)
  ok <- tab$point_valid & is.finite(tab$estimate)
  ci <- tab$ci_available & is.finite(tab$lower) & is.finite(tab$upper)
  nv <- sum(ok)
  nc <- sum(ci)
  err <- tab$estimate[ok] - tab$truth[ok]
  sq <- err^2
  rmse <- if (nv)
    sqrt(mean(sq)) else NA_real_
  cv <- if (nc)
    tab$lower[ci] <= tab$truth[ci] & tab$upper[ci] >= tab$truth[ci] else logical()
  q <- if (nc)
    mean(cv) else NA_real_
  joint <- sum(cv)/n
  wid <- tab$upper[ci] - tab$lower[ci]
  av <- nc/n
  pv <- nv/n
  sdv <- if (nv > 1)
    sd(tab$estimate[ok]) else NA_real_
  data.frame(planned = planned, attempted = n, verified = nv, intervals = nc, point_without_interval = sum(ok &
    !ci), candidate_count = sum(is.finite(tab$estimate)), mean = if (nv)
    mean(tab$estimate[ok]) else NA_real_, bias = if (nv)
    mean(err) else NA_real_, rmse = rmse, empirical_sd = sdv, mean_se = if (any(ok & is.finite(tab$se)))
    mean(tab$se[ok & is.finite(tab$se)]) else NA_real_, mean_se_count = sum(ok & is.finite(tab$se)), mcse_bias = if (nv > 1)
    sdv/sqrt(nv) else NA_real_, mcse_rmse = if (nv > 1 && is.finite(rmse) && rmse > 0)
    sd(sq)/sqrt(nv)/(2 * rmse) else if (nv > 0 && rmse == 0)
    0 else NA_real_, coverage_conditional = q, mcse_coverage = mc_prop_se(q, nc), interval_availability = av,
    mcse_availability = mc_prop_se(av, n), joint_available_and_covers = joint, mcse_joint = mc_prop_se(joint,
      n), point_availability = pv, mcse_point = mc_prop_se(pv, n), mean_width = if (nc)
      mean(wid) else NA_real_, mcse_width = if (nc > 1)
      mc_scaled_sd(wid)/sqrt(nc) else NA_real_, boundary_zero = sum(ok & tab$estimate == 0 & grepl("^cure", tab$target)),
    boundary_one = sum(ok & tab$estimate == 1 & grepl("^cure", tab$target)), candidate_mean = if (any(is.finite(tab$estimate)))
      mean(tab$estimate[is.finite(tab$estimate)]) else NA_real_, complete = n == planned)
}
mc_placeholder <- function(fit) {
  truth <- fit$truth
  out <- list()
  for (nm in names(truth)) {
    type <- if (grepl("^cure", nm))
      "cure" else if (grepl("^S", nm))
      "survival" else "parameter"
    scales <- if (type == "cure")
      c("delta_logit", "delta_usual") else if (type == "survival")
      "wald_logit" else if (nm == "lambda")
      "wald_asinh" else if (nm == "beta")
      "wald_log" else "wald_identity"
    for (interval in scales) out[[length(out) + 1L]] <- data.frame(target = nm, type = type,
      group = if (grepl("_g", nm))
        as.integer(sub(".*_g", "", nm)) else NA_integer_, interval = interval, estimate = NA_real_, se = NA_real_, lower = NA_real_,
      upper = NA_real_, ci_available = FALSE, point_valid = FALSE, boundary = FALSE,
      truth = unname(truth[nm]), endpoint_unstable = FALSE)
  }
  do.call(rbind, out)
}
