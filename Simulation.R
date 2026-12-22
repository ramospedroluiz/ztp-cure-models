# Simulation study ----

library(parallel)
source("Models.R")

workers <- 2
resume <- TRUE
batch_size <- 25
dir.create("Results/work", recursive = TRUE, showWarnings = FALSE)

# Calibrate alpha, beta and the uniform censoring limit in each scenario.  In regression
# scenarios, both groups share the same censoring distribution.
design <- calibrate_design(make_design())
saveRDS(design, "Results/work/Simulation_design.rds")

# Give each sample its own random stream. The ordering is scenario first, then
# replication. This reproduces the seeds used in the published study and gives the same
# samples regardless of the number of workers.
RNGkind("L'Ecuyer-CMRG")
set.seed(20260922)
seed <- .Random.seed
seeds <- vector("list", nrow(design$scenarios))
for (scenario in seq_len(nrow(design$scenarios))) {
  n_rep <- design$scenarios$R_target[scenario]
  seeds[[scenario]] <- vector("list", n_rep)
  for (replicate in seq_len(n_rep)) {
    seeds[[scenario]][[replicate]] <- seed
    seed <- nextRNGStream(seed)
  }
}

# One simulated sample. Failed estimates remain in the saved results and in the attempted
# denominator; a new sample is not drawn to replace a failure.
simulate_sample <- function(task, scenario, generator) {
  assign(".Random.seed", task$seed, envir = .GlobalEnv)
  data <- generate_dataset(scenario, generator, scenario$censor_tau, keep_latent = TRUE)

  models <- if (scenario$dgp == "ztp")
    scenario$family else c("gompertz", "inverse_gaussian", scenario$dgp)
  fits <- setNames(vector("list", length(models)), models)
  for (model in models) {
    fit <- fit_sample(data[, c("t", "event", "x")], model)
    fit$truth <- mc_truth(scenario, generator, model)
    if (!is.null(fit$targets)) {
      fit$targets$truth <- unname(fit$truth[fit$targets$target])
    }
    fits[[model]] <- fit
  }

  # Record censoring in the whole sample (group = -1) and within each group.
  censoring <- lapply(c(-1, sort(unique(data$x))), function(group) {
    observed <- if (group == -1)
      data else data[data$x == group, ]
    data.frame(group = group, n = nrow(observed), events = sum(observed$event), censor = mean(observed$event ==
      0), latent_cure = mean(is.infinite(observed$latent_time)))
  })

  list(scenario_id = scenario$scenario_id, id = task$id, seed = task$seed, data = data, fits = fits,
    censor = do.call(rbind, censoring))
}

# Start independent R workers. They use the same functions as this session.
cluster <- makeCluster(workers)
clusterCall(cluster, function(folder, libraries) {
  .libPaths(libraries)
  setwd(folder)
  source("Models.R")
  NULL
}, getwd(), .libPaths())

for (i in seq_len(nrow(design$scenarios))) {
  scenario <- design$scenarios[i, ]
  generator <- design$dgps[[i]]
  n_rep <- scenario$R_target
  filename <- paste0("Results/work/Simulation_", scenario$scenario_id, ".rds")
  samples <- if (resume && file.exists(filename))
    readRDS(filename) else list()

  completed <- which(!vapply(samples, is.null, logical(1)))
  remaining <- setdiff(seq_len(n_rep), completed)
  batches <- split(remaining, ceiling(seq_along(remaining)/batch_size))

  for (ids in batches) {
    tasks <- lapply(ids, function(id) list(id = id, seed = seeds[[i]][[id]]))
    fitted <- parLapply(cluster, tasks, simulate_sample, scenario = scenario, generator = generator)
    samples[ids] <- fitted
    saveRDS(samples, filename)
    cat(scenario$scenario_id, ":", max(ids), "of", n_rep, "samples saved\n")
  }
}

stopCluster(cluster)

# Bias, RMSE and coverage ----

calibration <- readRDS("Results/work/Simulation_design.rds")
generators <- calibration$dgps
result <- list(design = calibration)
design <- calibration$scenarios
calibration_rows <- list()
for (i in seq_len(nrow(design))) {
  row <- design[i, , drop = FALSE]
  dgp <- generators[[i]]
  for (g in seq_along(dgp$cure) - 1L) {
    expected <- integrate(function(v) dgp_survival(row$censor_tau * v, dgp, g), 0, 1, rel.tol = 1e-09,
      abs.tol = 1e-10, subdivisions = 500L)$value
    calibration_rows[[length(calibration_rows) + 1L]] <- data.frame(scenario_id = row$scenario_id,
      group = g, generator = row$dgp, family = row$family, lambda = row$lambda, cure = dgp$cure[g +
        1], susceptible_median = dgp$m[g + 1], alpha = if (row$dgp == "ztp")
        dgp$alpha[g + 1] else NA_real_, beta = if (row$dgp == "ztp")
        dgp$beta[g + 1] else NA_real_, censor_tau = row$censor_tau, expected_censor_group = expected)
  }
}
calibration <- do.call(rbind, calibration_rows)
result$calibrated_parameters <- calibration
metrics <- list()
censors <- list()
diags <- list()
longparts <- list()
regime_parts <- list()
for (i in seq_len(nrow(design))) {
  row <- design[i, , drop = FALSE]
  filename <- paste0("Results/work/Simulation_", row$scenario_id, ".rds")
  if (!file.exists(filename))
    next
  samples <- Filter(Negate(is.null), readRDS(filename))
  all <- list()
  for (x in samples) {
    cs <- x$censor
    cs$scenario_id <- row$scenario_id
    cs$id <- x$id
    censors[[length(censors) + 1L]] <- cs
    for (model in names(x$fits)) {
      f <- x$fits[[model]]
      # Under misspecification, record whether the fitted baseline is defective.
      if (row$block == "C_misspecification" && model %in% c("gompertz", "inverse_gaussian")) {
        cure <- if (isTRUE(f$point_valid))
          f$targets$estimate[f$targets$target == "cure_g0" & f$targets$interval == "delta_logit"] else NA_real_
        regime_parts[[length(regime_parts) + 1L]] <- data.frame(
          scenario_id = row$scenario_id, model = model, point_valid = isTRUE(f$point_valid),
          alpha = if (isTRUE(f$point_valid)) unname(f$par["alpha"]) else NA_real_, cure = cure)
      }
      t <- f$targets
      if (is.null(t))
        t <- mc_placeholder(f)
      # Also checks checkpoints created before the endpoint-stability audit.
      t <- mc_check_endpoints(t, f)
      # External generators have no true lambda or baseline parameter.
      t <- t[!is.na(t$truth), , drop = FALSE]
      t$scenario_id <- row$scenario_id
      t$id <- x$id
      t$model <- model
      all[[length(all) + 1L]] <- t
      dg <- f$diagnostics
      diags[[length(diags) + 1L]] <- data.frame(scenario_id = row$scenario_id, id = x$id,
        model = model, finite = isTRUE(f$finite), stationary = isTRUE(f$stationary),
        point_valid = isTRUE(f$point_valid), interval_valid = isTRUE(f$interval_valid),
        reason = f$reason, seconds = f$seconds, starts = length(f$attempts), near = if (is.null(f$near))
          0L else f$near, boundary = isTRUE(f$bound), scaled_score = if (is.null(dg$scaled_score))
          NA_real_ else dg$scaled_score, newton = if (is.null(dg$newton_decrement))
          NA_real_ else dg$newton_decrement, eigen_min = if (is.null(dg$eigenvalues))
          NA_real_ else min(dg$eigenvalues), condition = if (is.null(dg$condition))
          NA_real_ else dg$condition, hessian_sensitivity = if (is.null(f$hessian_sensitivity))
          NA_real_ else f$hessian_sensitivity)
    }
  }
  if (!length(all))
    next
  tab <- do.call(rbind, all)
  longparts[[length(longparts) + 1L]] <- tab
  groups <- split(seq_len(nrow(tab)), interaction(tab$model, tab$target, tab$interval, drop = TRUE))
  for (j in groups) {
    q <- tab[j, , drop = FALSE]
    res <- mc_metrics(q, row$R_target)
    metrics[[length(metrics) + 1L]] <- cbind(row[, c("scenario_id", "block", "dgp", "family",
      "lambda", "n", "cure0", "target_censor")], q[1, c("model", "target", "interval",
      "truth")], res)
  }
  cat("Aggregated", row$scenario_id, length(samples), "replicates\n")
  flush.console()
}

out <- do.call(rbind, metrics)
cs <- do.call(rbind, censors)
dg <- do.call(rbind, diags)
long <- do.call(rbind, longparts)
result$summary_metrics <- out
result$target_results <- long

# Inspect large parameter estimates without removing them from bias or RMSE.
parameters <- long[long$type == "parameter" & long$point_valid & is.finite(long$estimate), ]
tails <- lapply(split(parameters, interaction(parameters$scenario_id, parameters$model,
  parameters$target, drop = TRUE)), function(a) {
  q <- quantile(a$estimate, c(0, 0.01, 0.5, 0.99, 1), names = FALSE)
  j <- which.max(abs(a$estimate - a$truth))
  data.frame(scenario_id = a$scenario_id[1], model = a$model[1], target = a$target[1],
    verified = nrow(a), minimum = q[1], q01 = q[2], median = q[3], q99 = q[4], maximum = q[5],
    count_abs_over20 = sum(abs(a$estimate) > 20), count_abs_over100 = sum(abs(a$estimate) > 100),
    extreme_id = a$id[j], extreme_estimate = a$estimate[j], extreme_truth = a$truth[j])
})
result$parameter_tail_diagnostics <- do.call(rbind, tails)

if (length(regime_parts)) {
  regimes <- do.call(rbind, regime_parts)
  counts <- lapply(split(regimes, interaction(regimes$scenario_id, regimes$model, drop = TRUE)),
    function(a) {
      valid <- a[a$point_valid, ]
      data.frame(scenario_id = a$scenario_id[1], model = a$model[1], attempted = nrow(a),
        verified = nrow(valid), proper_regime = sum(valid$alpha >= 0),
        defective_regime = sum(valid$alpha < 0), zero_cure = sum(valid$cure == 0),
        zero_cure_with_negative_alpha = sum(valid$cure == 0 & valid$alpha < 0),
        min_alpha = if (nrow(valid)) min(valid$alpha) else NA_real_,
        max_alpha = if (nrow(valid)) max(valid$alpha) else NA_real_)
    })
  result$misspecification_regime_diagnostics <- do.call(rbind, counts)
}
joint <- list()
for (sid in design$scenario_id[design$dgp == "ztp"]) {
  a <- long[long$scenario_id == sid & long$interval != "delta_usual" & long$point_valid,
    ]
  if (!nrow(a))
    next
  aa <- a[a$target == "lambda", c("id", "estimate")]
  for (tar in setdiff(unique(a$target), "lambda")) {
    zz <- merge(aa, a[a$target == tar, c("id", "estimate")], by = "id", suffixes = c("_lambda",
      "_target"))
    zz <- zz[is.finite(zz$estimate_lambda) & is.finite(zz$estimate_target), ]
    useful <- nrow(zz) > 2 && sd(zz$estimate_lambda) > 0 && sd(zz$estimate_target) > 0
    joint[[length(joint) + 1L]] <- data.frame(scenario_id = sid, target = tar, paired_verified = nrow(zz),
      pearson = if (useful)
        cor(zz$estimate_lambda, zz$estimate_target) else NA_real_, spearman = if (useful)
        cor(zz$estimate_lambda, zz$estimate_target, method = "spearman") else NA_real_)
  }
}
if (length(joint)) result$joint_estimation_diagnostics <- do.call(rbind, joint)
result$fit_diagnostics <- dg
cc <- lapply(split(cs, interaction(cs$scenario_id, cs$group, drop = TRUE)), function(a) {
  row <- design[match(a$scenario_id[1], design$scenario_id), ]
  expected <- if (a$group[1] == -1)
    row$target_censor else calibration$expected_censor_group[calibration$scenario_id == a$scenario_id[1] & calibration$group ==
    a$group[1]]
  data.frame(scenario_id = a$scenario_id[1], group = a$group[1], planned = row$R_target,
    attempted = nrow(a), target_censor = row$target_censor, expected_censor_group = expected,
    censor_tau = row$censor_tau, censor_mean = mean(a$censor), censor_sd = sd(a$censor),
    censor_min = min(a$censor), censor_max = max(a$censor), censor_mcse = sd(a$censor)/sqrt(nrow(a)),
    events_mean = mean(a$events), latent_cure_mean = mean(a$latent_cure), complete = nrow(a) ==
      row$R_target)
})
result$censoring_realized <- do.call(rbind, cc)
convergence <- lapply(split(dg, interaction(dg$scenario_id, dg$model, drop = TRUE)), function(a) {
  data.frame(scenario_id = a$scenario_id[1], model = a$model[1], attempted = nrow(a), finite = sum(a$finite),
    stationary = sum(a$stationary), verified = sum(a$point_valid), interval_valid = sum(a$interval_valid),
    point_without_interval = sum(a$point_valid & !a$interval_valid), numeric_bound = sum(a$boundary),
    mean_seconds = mean(a$seconds), total_seconds = sum(a$seconds), mean_starts = mean(a$starts),
    median_condition = median(a$condition, na.rm = TRUE))
})
result$convergence_summary <- do.call(rbind, convergence)
failures <- as.data.frame(table(dg$scenario_id, dg$model, dg$reason), stringsAsFactors = FALSE)
names(failures) <- c("scenario_id", "model", "reason", "count")
failures <- failures[failures$count > 0, ]
result$failure_categories <- failures
# Paired comparison in block C, using exactly the intersection of verified targets.
paired <- list()
for (sid in design$scenario_id[design$block == "C_misspecification"]) {
  for (tar in c("cure_g0", "S1_g0", "S2_g0", "S4_g0")) {
    a <- long[long$scenario_id == sid & long$target == tar & long$interval != "delta_usual",
      ]
    ref <- design$dgp[match(sid, design$scenario_id)]
    for (model in c("gompertz", "inverse_gaussian")) {
      z <- merge(a[a$model == model, ], a[a$model == ref, ], by = "id", suffixes = c("_model",
        "_reference"))
      ok <- z$point_valid_model & z$point_valid_reference & is.finite(z$estimate_model) &
        is.finite(z$estimate_reference)
      de <- (z$estimate_model[ok] - z$truth_model[ok])^2 - (z$estimate_reference[ok] -
        z$truth_reference[ok])^2
      paired[[length(paired) + 1L]] <- data.frame(scenario_id = sid, model = model, reference = ref,
        target = tar, attempted = nrow(z), paired_verified = sum(ok), mean_squared_error_difference = if (length(de))
          mean(de) else NA_real_, mcse = if (length(de) > 1)
          sd(de)/sqrt(length(de)) else NA_real_)
    }
  }
}
if (length(paired)) result$paired_misspecification <- do.call(rbind, paired)

simulation <- result

# Bootstrap within covariate groups ----

outer_samples <- MC_CONFIG$boot_outer
stability_samples <- 1:10
scenarios <- c("S06", "S14", "S41", "S43")

# Each outer sample has its own random stream.
bootstrap_sample <- function(outer, B) {
  data <- outer$data[, c("t", "event", "x")]
  model <- names(outer$fits)[1]
  draws <- vector("list", B)
  seed <- nextRNGSubStream(outer$seed)

  for (b in seq_len(B)) {
    draw_seed <- seed
    seed <- nextRNGSubStream(seed)

    assign(".Random.seed", draw_seed, envir = .GlobalEnv)
    indices <- unlist(lapply(split(seq_len(nrow(data)), data$x), function(ids) sample(ids,
      length(ids), replace = TRUE)), use.names = FALSE)
    sample <- data[indices, ]
    rownames(sample) <- NULL
    fit <- fit_sample(sample, model, intervals = FALSE, warm = outer$fits[[model]]$par)

    cure <- NA_real_
    if (isTRUE(fit$finite) && !is.null(fit$theta)) {
      parameters <- mc_unpack(fit$theta, fit$G)
      cure <- model_cure(parameters$alpha, parameters$beta, parameters$lambda, model)
    }
    draws[[b]] <- list(cure = cure, point_valid = isTRUE(fit$point_valid), reason = fit$reason,
      seconds = fit$seconds)
  }
  draws
}

# Keep one file per scenario. The first ten samples have 399 draws.
bootstrap_batch <- function(scenario, ids, B, resume) {
  samples <- readRDS(paste0("Results/work/Simulation_", scenario, ".rds"))
  file <- paste0("Results/work/Bootstrap_", scenario, ".rds")
  draws <- if (resume && file.exists(file)) readRDS(file) else list()
  todo <- ids[lengths(draws[ids]) < B]
  for (batch in split(todo, ceiling(seq_along(todo) / workers))) {
    draws[batch] <- parLapply(cluster, samples[batch], bootstrap_sample, B = B)
    saveRDS(draws, file)
    cat(scenario, "bootstrap sample", max(batch), "of", max(ids), "\n")
  }
  draws
}

cluster <- makeCluster(workers)
clusterCall(cluster, function(folder, libraries) {
  .libPaths(libraries)
  setwd(folder)
  library(parallel)
  source("Models.R")
  NULL
}, getwd(), .libPaths())

# Compare percentile endpoints using the first 199 and first 399 draws.
stability <- list()
for (scenario in scenarios) {
  batch <- bootstrap_batch(scenario, stability_samples, 399, resume)
  for (id in stability_samples) {
    draws <- batch[[id]]
    limits <- lapply(c(199, 399), function(B) {
      selected <- draws[seq_len(B)]
      valid <- vapply(selected, function(draw) draw$point_valid && is.finite(draw$cure),
        logical(1))
      if (sum(valid) < ceiling(0.95 * B))
        return(c(NA_real_, NA_real_))
      quantile(vapply(selected[valid], function(draw) draw$cure, numeric(1)), c(0.025,
        0.975), names = FALSE, type = 7)
    })
    width <- diff(limits[[1]])
    ratio <- if (all(is.finite(unlist(limits))) && width > 0)
      max(abs(limits[[1]] - limits[[2]]))/width else NA_real_
    stability[[length(stability) + 1]] <- data.frame(scenario = scenario, id = id, lower199 = limits[[1]][1],
      upper199 = limits[[1]][2], lower399 = limits[[2]][1], upper399 = limits[[2]][2],
      ratio = ratio, unstable = if (is.finite(ratio))
        ratio > 0.1 else TRUE)
  }
}
stability <- do.call(rbind, stability)

# Use 399 draws if more than 20% of the 40 comparisons move an endpoint by more than 10%
# of the initial width. Unavailable or zero-width intervals count as unstable in this
# comparison.
B <- if (mean(stability$unstable) > 0.2) 399 else 199

decision <- list(B = B, checks = stability)
for (scenario in scenarios)
  bootstrap_batch(scenario, seq_len(outer_samples), B, TRUE)
stopCluster(cluster)

# Compare the three confidence intervals on the same samples ----

result <- list()
design <- simulation$design$scenarios
inventory <- list()
records <- list()
pairrows <- list()
failure_parts <- list()
boundary_rows <- list()
interval_rows <- list()
for (i in which(design$bootstrap)) {
  samples <- readRDS(paste0("Results/work/Simulation_", design$scenario_id[i], ".rds"))
  draws <- readRDS(paste0("Results/work/Bootstrap_", design$scenario_id[i], ".rds"))
  for (id in seq_len(outer_samples)) {
    row <- design[i, , drop = FALSE]
    x <- list(draws = draws[[id]])
    n <- if (is.null(x))
      0L else length(x$draws)
    done <- min(B, n)
    dd <- if (done)
      x$draws[seq_len(done)] else list()
    valid <- vapply(dd, function(a) isTRUE(a$point_valid) && length(a$cure) == 1 && is.finite(a$cure),
      logical(1))
    values <- if (any(valid))
      vapply(dd[valid], function(a) a$cure, numeric(1)) else numeric()
    raw <- if (length(values))
      quantile(values, c(0.025, 0.975), names = FALSE, type = 7) else c(NA_real_, NA_real_)
    available <- n >= B && sum(valid) >= ceiling(0.95 * B) && !is.null(decision)
    inventory[[length(inventory) + 1L]] <- data.frame(scenario_id = row$scenario_id, id = id,
      B_target = B, attempted_all = n, attempted_used = done, usable = sum(valid), failures = done -
        sum(valid), seconds = if (n)
        sum(vapply(x$draws, function(a) a$seconds, numeric(1))) else 0, raw_lower = raw[1], raw_upper = raw[2], ci_available = available, degenerate = all(is.finite(raw)) &&
        diff(raw) == 0, quantile_decision_complete = !is.null(decision))
    outer <- samples[[id]]
    f <- outer$fits[[row$family]]
    target <- if (!is.null(f$targets))
      f$targets[f$targets$target == "cure_g0", ] else mc_placeholder(f)
    target <- target[target$target == "cure_g0", ]
    target$scenario_id <- row$scenario_id
    target$id <- id
    target$model <- row$family
    boot <- target[1, , drop = FALSE]
    boot$interval <- "bootstrap_percentile"
    boot$lower <- if (available)
      raw[1] else NA_real_
    boot$upper <- if (available)
      raw[2] else NA_real_
    boot$ci_available <- available
    boot$se <- NA_real_
    records[[length(records) + 1L]] <- rbind(target, boot)

    # Keep failures and boundary estimates in the diagnostics for every outer sample.
    if (n) {
      reasons <- vapply(x$draws, function(a) a$reason, character(1))
      usable <- vapply(x$draws, function(a) isTRUE(a$point_valid) && length(a$cure) == 1 &&
        is.finite(a$cure), logical(1))
      counts <- as.data.frame(table(phase = ifelse(seq_len(n) <= B, "used", "stability_extra"),
        reason = reasons, usable = usable), stringsAsFactors = FALSE)
      counts <- counts[counts$Freq > 0, ]
      counts$scenario_id <- row$scenario_id
      failure_parts[[length(failure_parts) + 1L]] <- counts
    }
    boundary_rows[[length(boundary_rows) + 1L]] <- data.frame(
      scenario_id = row$scenario_id, id = id, used = done, usable = sum(valid),
      usable_cure_zero = sum(values == 0), usable_cure_one = sum(values == 1),
      outer_estimate = target$estimate[1], outer_point_valid = isTRUE(f$point_valid),
      percentile_available = available, percentile_lower_zero = available && raw[1] == 0,
      percentile_upper_one = available && raw[2] == 1,
      percentile_degenerate = available && raw[1] == raw[2])
    intervals <- rbind(target, boot)
    intervals$lower[intervals$interval == "bootstrap_percentile"] <- raw[1]
    intervals$upper[intervals$interval == "bootstrap_percentile"] <- raw[2]
    interval_rows[[length(interval_rows) + 1L]] <- data.frame(
      scenario_id = row$scenario_id, id = id, method = intervals$interval,
      available = intervals$ci_available, lower = intervals$lower, upper = intervals$upper,
      truth = intervals$truth, covered = intervals$ci_available &
        intervals$lower <= intervals$truth & intervals$upper >= intervals$truth,
      width = ifelse(intervals$ci_available, intervals$upper - intervals$lower, NA_real_))
  }
}
inv <- do.call(rbind, inventory)
result$bootstrap_inventory <- inv

tab <- do.call(rbind, records)
out <- list()
for (ix in split(seq_len(nrow(tab)), interaction(tab$scenario_id, tab$interval, drop = TRUE))) {
  a <- tab[ix, ]
  row <- design[match(a$scenario_id[1], design$scenario_id), ]
  z <- mc_metrics(a, MC_CONFIG$boot_outer)
  # Complete comparisons require all predefined outer datasets and all inner draws.
  ib <- inv[inv$scenario_id == row$scenario_id, ]
  z$complete <- nrow(a) == MC_CONFIG$boot_outer && all(ib$attempted_all >= B) && !is.null(decision)
  out[[length(out) + 1L]] <- cbind(data.frame(scenario_id = row$scenario_id, model = row$family,
    interval = a$interval[1], B = B), z)
}
result$bootstrap_comparison <- do.call(rbind, out)
for (sid in unique(tab$scenario_id)) for (method in c("delta_usual", "delta_logit")) {
  a <- tab[tab$scenario_id == sid & tab$interval == method, ]
  b <- tab[tab$scenario_id == sid & tab$interval == "bootstrap_percentile", ]
  z <- merge(a, b, by = "id", suffixes = c("_delta", "_bootstrap"))
  ok <- z$ci_available_delta & z$ci_available_bootstrap
  ca <- z$lower_delta <= z$truth_delta & z$upper_delta >= z$truth_delta
  cb <- z$lower_bootstrap <= z$truth_bootstrap & z$upper_bootstrap >= z$truth_bootstrap
  dc <- as.integer(cb[ok]) - as.integer(ca[ok])
  dw <- (z$upper_bootstrap - z$lower_bootstrap - z$upper_delta + z$lower_delta)[ok]
  pairrows[[length(pairrows) + 1L]] <- data.frame(scenario_id = sid, delta_method = method,
    paired_intervals = sum(ok), bootstrap_minus_delta_coverage = if (length(dc))
      mean(dc) else NA_real_, mcse_coverage_difference = if (length(dc) > 1)
      sd(dc)/sqrt(length(dc)) else NA_real_, bootstrap_minus_delta_width = if (length(dw))
      mean(dw) else NA_real_, mcse_width_difference = if (length(dw) > 1)
      sd(dw)/sqrt(length(dw)) else NA_real_)
}
result$bootstrap_paired_comparison <- do.call(rbind, pairrows)
result$bootstrap_outer_intervals <- do.call(rbind, interval_rows)
result$bootstrap_boundary_diagnostics <- do.call(rbind, boundary_rows)
if (length(failure_parts)) {
  failures <- aggregate(Freq ~ scenario_id + phase + reason + usable,
    do.call(rbind, failure_parts), sum)
  names(failures)[names(failures) == "Freq"] <- "count"
  result$bootstrap_failure_categories <- failures
}

result$bootstrap_decision <- decision
result$bootstrap_quantile_stability <- decision$checks
simulation[names(result)] <- result

saveRDS(simulation, "Results/Simulation.rds")
message("Run Reproduce.R to prepare the tables and figures.")
