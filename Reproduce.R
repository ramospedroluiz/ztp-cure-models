# Tables and figures ----
# Run this script from the folder containing Results.rds.

library(survival)
dir.create("Results", showWarnings = FALSE)
study <- readRDS("Results.rds")
simulation <- study$simulation
application <- study$application
extra <- study$extra

# Use a local fit when the corresponding study has been run here.
if (file.exists("Results/Simulation.rds")) {
  message("Using the simulation in Results/Simulation.rds")
  simulation <- readRDS("Results/Simulation.rds")
}
if (file.exists("Results/Application.rds")) {
  message("Using the fits in Results/Application.rds")
  fit <- readRDS("Results/Application.rds")
  application <- fit$application
  extra <- fit$extra
}

# Table 1. Cure fraction without covariates ----

results <- simulation$summary_metrics
selected <- subset(results, block == "A_core" & target == "cure_g0" & interval == "delta_logit" &
  n %in% c(300, 1000))
table1 <- selected[, c("model", "lambda", "n", "bias", "rmse", "coverage_conditional", "mean_width",
  "verified", "intervals")]

write.csv(table1, "Results/Table1.csv", row.names = FALSE)

# Table 2. Parameters without covariates ----

selected <- subset(simulation$summary_metrics,
  block == "A_core" & target %in% c("alpha", "beta", "lambda") &
  n %in% c(300, 1000))
selected <- selected[order(selected$model, selected$lambda, selected$n,
                           match(selected$target, c("alpha", "beta", "lambda"))), ]
table2 <- selected[, c("scenario_id", "model", "lambda", "n", "target", "truth",
  "bias", "rmse", "coverage_conditional", "verified", "intervals")]

write.csv(table2,"Results/Table2.csv",row.names=FALSE)

# Distribution of the estimates of lambda ----

x <- subset(simulation$target_results, target=="lambda" & point_valid)
summaries <- lapply(split(x,x$scenario_id),function(a) {
  u <- a$estimate
  e <- u-a$truth
  data.frame(scenario=a$scenario_id[1], N=length(u), bias=mean(e), RMSE=sqrt(mean(e^2)),
             median=median(u), MAD=mad(u,constant=1), wrong_sign=mean(u*a$truth<0))
})
summary_lambda <- do.call(rbind,summaries)
write.csv(summary_lambda,"Results/Lambda.csv",row.names=FALSE)

# Table 3. Cure fraction by group ----

results <- simulation$summary_metrics
selected <- subset(results, block == "B_regression" & grepl("^cure", target) & interval ==
  "delta_logit" & n %in% c(300, 1000))
selected <- selected[order(selected$model, selected$lambda, selected$n, selected$target), ]
table3 <- selected[, c("scenario_id", "model", "lambda", "n", "target", "bias", "rmse", "coverage_conditional",
  "intervals")]

usual <- subset(results,block=="B_regression" & grepl("^cure",target) & interval=="delta_usual")
k <- match(paste(selected$scenario_id,selected$target),paste(usual$scenario_id,usual$target))
table3$usual <- usual$coverage_conditional[k]
table3$joint_logit <- selected$joint_available_and_covers
table3$joint_usual <- usual$joint_available_and_covers[k]
write.csv(table3, "Results/Table3.csv", row.names = FALSE)

# Table 4. Gompertz regression ----

selected <- subset(simulation$summary_metrics, block == "B_regression" &
  model == "gompertz" & target %in% c("lambda", "zeta0", "zeta1", "eta0", "eta1"))
selected <- selected[order(selected$lambda, selected$n,
  match(selected$target, c("lambda", "zeta0", "zeta1", "eta0", "eta1"))), ]
table4 <- selected[, c("scenario_id", "model", "lambda", "n", "target", "truth",
  "bias", "rmse", "coverage_conditional", "verified", "intervals")]
write.csv(table4, "Results/Table4.csv", row.names = FALSE)

# Table 5. Inverse Gaussian regression ----

selected <- subset(simulation$summary_metrics, block == "B_regression" &
  model == "inverse_gaussian" & target %in% c("lambda", "zeta0", "zeta1", "eta0", "eta1"))
selected <- selected[order(selected$lambda, selected$n,
  match(selected$target, c("lambda", "zeta0", "zeta1", "eta0", "eta1"))), ]
table5 <- selected[, c("scenario_id", "model", "lambda", "n", "target", "truth",
  "bias", "rmse", "coverage_conditional", "verified", "intervals")]
write.csv(table5, "Results/Table5.csv", row.names = FALSE)

# Table 6. Confidence intervals for the cure fraction ----

results <- subset(simulation$bootstrap_comparison, scenario_id %in% c("S06", "S14"))
results <- results[order(results$scenario_id,
  match(results$interval, c("delta_usual", "delta_logit", "bootstrap_percentile"))), ]
table6 <- results[, c("scenario_id", "interval", "intervals", "attempted", "coverage_conditional",
  "mcse_coverage", "mean_width", "mcse_width","joint_available_and_covers")]

write.csv(table6, "Results/Table6.csv", row.names = FALSE)

# Table 7. Model misspecification ----

s <- subset(simulation$summary_metrics,scenario_id %in% c("S26","S28","S30") &
            model %in% c("gompertz","inverse_gaussian"))
t7 <- subset(s,target=="cure_g0" & interval=="delta_logit",
             select=c(scenario_id,model,bias,rmse,intervals,coverage_conditional))
s4 <- subset(s,target=="S4_g0")
t7$bias_survival_4 <- s4$bias[match(paste(t7$scenario_id,t7$model),paste(s4$scenario_id,s4$model))]
write.csv(t7,"Results/Table7.csv",row.names=FALSE)

# Table 8. Parameter estimates and marginal cure fractions ----

results <- application$main
selected <- subset(results$coefficients, grepl("_ztp$", model))
p <- subset(results$marginal_survival, is.infinite(years) & grepl("_ztp$", model))
p$parameter <- ifelse(p$M == 0, "cure_NM", "cure_M")
table8 <- rbind(selected, p[, names(selected)])

write.csv(table8, "Results/Table8.csv", row.names = FALSE)

# Table 9. Marginal survival probabilities ----

results <- application$main$marginal_survival
selected <- reshape(results[, c("model", "M", "years", "estimate")], idvar = c("model", "M"),
  timevar = "years", direction = "wide")
names(selected) <- sub("estimate.Inf", "cure", names(selected), fixed = TRUE)
names(selected) <- sub("estimate.", "S", names(selected), fixed = TRUE)
table9 <- selected

write.csv(table9, "Results/Table9.csv", row.names = FALSE)

# Table 10. AIC and BIC in 2000-2009 ----

results <- application$information_criteria
selected <- subset(results, cohort == "main")
selected <- rbind(selected,extra$reduced)
selected <- selected[order(selected$AIC), ]
table10 <- selected

write.csv(table10, "Results/Table10.csv", row.names = FALSE)

# Section 6.2. Group means and 95% logit-delta intervals for the reduced model.
write.csv(extra$cure, "Results/Reduced_cure.csv", row.names = FALSE)

# Table 11. Prediction in 2010-2013 ----

results <- rbind(subset(application$temporal_prediction, years %in% c(3,5)), extra$prediction)
selected <- reshape(results, idvar = c("model", "mean_log_score"), timevar = "years", direction = "wide")
table11 <- selected
table11$rank_log <- rank(-table11$mean_log_score,na.last="keep")
table11$rank_3 <- rank(table11$Brier.3)
table11$rank_5 <- rank(table11$Brier.5)

write.csv(table11, "Results/Table11.csv", row.names = FALSE)

# Tables C1-C3. Optimization, baselines and the full cohort ----

a <- application
tablec1 <- subset(a$optimizer_status, cohort == "main")
write.csv(tablec1, "Results/TableC1.csv", row.names = FALSE)
tablec2 <- subset(a$main$coefficients, grepl("_baseline$", model))
write.csv(tablec2, "Results/TableC2.csv", row.names = FALSE)
x <- subset(a$information_criteria, cohort == "full")
tablec3 <- x[order(x$AIC), ]
write.csv(tablec3, "Results/TableC3.csv", row.names = FALSE)

# Tables S1-S10. Additional simulation results ----

s <- simulation
design <- s$design$scenarios

# S1: full scenario design; S2: paired comparison under other generators.
write.csv(s$design$scenarios, "Results/TableS1.csv", row.names = FALSE)
ids <- with(s$summary_metrics,
  unique(scenario_id[block == "C_misspecification" & n == 1000]))
paired <- subset(s$paired_misspecification, scenario_id %in% ids & target == "cure_g0")
write.csv(paired, "Results/TableS2.csv", row.names = FALSE)

# S3: joint estimation at increasing censoring levels.
joint <- subset(s$summary_metrics, block == "D_censoring" & target == "cure_g0" &
  interval == "delta_logit")
joint <- joint[, c("scenario_id", "model", "target_censor", "intervals", "attempted")]
joint$censor_tau <- s$calibrated_parameters$censor_tau[
  match(joint$scenario_id, s$calibrated_parameters$scenario_id)]
for (target in c("alpha", "beta", "cure_g0")) {
  correlations <- s$joint_estimation_diagnostics[s$joint_estimation_diagnostics$target == target, ]
  joint[[paste0("Spearman_lambda_", target)]] <- correlations$spearman[
    match(joint$scenario_id, correlations$scenario_id)]
}
joint$median_condition <- s$convergence_summary$median_condition[
  match(joint$scenario_id, s$convergence_summary$scenario_id)]
write.csv(joint, "Results/TableS3.csv", row.names = FALSE)

# S4-S6. Bootstrap intervals and paired comparisons

tableS4 <- s$bootstrap_comparison[, c("scenario_id", "interval", "B", "intervals", "attempted",
  "coverage_conditional", "mcse_coverage", "joint_available_and_covers", "mean_width", "mcse_width")]
write.csv(tableS4, "Results/TableS4.csv", row.names = FALSE)
tableS5 <- s$bootstrap_paired_comparison
write.csv(tableS5, "Results/TableS5.csv", row.names = FALSE)
x <- lapply(split(s$bootstrap_inventory, s$bootstrap_inventory$scenario_id), function(q) data.frame(scenario_id = q$scenario_id[1],
  all_draws = sum(q$attempted_all), used = sum(q$attempted_used), failed = sum(q$failures),
  minimum_valid = min(q$usable), maximum_valid = max(q$usable), intervals = sum(q$ci_available),
  degenerate = sum(q$ci_available & q$degenerate)))
tableS6 <- do.call(rbind, x)
write.csv(tableS6, "Results/TableS6.csv", row.names = FALSE)

# S7-S10. Censoring, convergence and estimation errors

censor <- subset(s$censoring_realized, group == -1)
x <- merge(design[, c("scenario_id", "dgp", "family", "n", "lambda", "cure0", "target_censor")],
  censor[, c("scenario_id", "attempted", "censor_tau", "censor_mean", "censor_sd", "censor_mcse",
    "events_mean")], by = "scenario_id")
tableS7 <- x
write.csv(tableS7, "Results/TableS7.csv", row.names = FALSE)
tableS8 <- subset(s$censoring_realized, group != -1)[, c("scenario_id", "group", "attempted",
  "expected_censor_group", "censor_mean", "censor_sd", "censor_mcse", "censor_min", "censor_max",
  "events_mean", "latent_cure_mean")]
write.csv(tableS8, "Results/TableS8.csv", row.names = FALSE)
tableS9 <- s$convergence_summary[, c("scenario_id", "model", "attempted", "finite", "stationary",
  "verified", "interval_valid", "point_without_interval", "numeric_bound", "mean_seconds")]
write.csv(tableS9, "Results/TableS9.csv", row.names = FALSE)
tableS10 <- subset(s$summary_metrics, interval != "delta_usual")[, c("scenario_id", "model",
  "target", "truth", "verified", "attempted", "bias", "mcse_bias", "rmse", "mcse_rmse")]
# Tables 2 and S10 include all accepted estimates, including both extremes in S04.
write.csv(tableS10, "Results/TableS10.csv", row.names = FALSE)

# Table S11. Usual and logit-delta intervals ----

intervals <- simulation$summary_metrics
replicates <- simulation$target_results
cell <- function(x) paste(x$scenario_id, x$model, x$target, x$interval, sep = "|")
rows <- split(seq_len(nrow(replicates)), cell(replicates))

# Add distribution summaries for interval length. The original means, MCSEs,
# coverage probabilities and denominators are kept in the complete CSV file.
widths <- lapply(cell(intervals), function(k) {
  a <- replicates[rows[[k]], ]
  a <- a[a$ci_available & is.finite(a$lower) & is.finite(a$upper), ]
  w <- a$upper - a$lower
  if (!length(w)) return(rep(NA_real_, 5))
  c(quantile(w, c(.25, .5, .75, .95), names = FALSE), max(w))
})
widths <- as.data.frame(do.call(rbind, widths))
names(widths) <- c("width_q25", "median_width", "width_q75", "width_q95", "max_width")
intervals <- cbind(intervals, widths)
intervals$endpoint_failures <- vapply(cell(intervals), function(k) {
  sum(replicates$endpoint_unstable[rows[[k]]])
}, integer(1))
write.csv(intervals, "Results/Intervals.csv", row.names = FALSE)

# Pair the two methods for each scenario, fitted model and covariate group.
usual <- subset(intervals, interval == "delta_usual")
logit <- subset(intervals, interval == "delta_logit")
pair <- function(x) paste(x$scenario_id, x$model, x$target, sep = "|")
logit <- logit[match(pair(usual), pair(logit)), ]
stopifnot(identical(pair(usual), pair(logit)),
          all(usual$intervals == logit$intervals),
          all(usual$attempted == logit$attempted))
table_s11 <- data.frame(
  scenario_id = usual$scenario_id, block = usual$block, model = usual$model,
  group = ifelse(usual$block == "B_regression", sub("cure_g", "", usual$target), "-"),
  intervals = usual$intervals, attempted = usual$attempted,
  usual_coverage = usual$coverage_conditional, usual_mcse = usual$mcse_coverage,
  usual_median_width = usual$median_width,
  logit_coverage = logit$coverage_conditional, logit_mcse = logit$mcse_coverage,
  logit_median_width = logit$median_width)
write.csv(table_s11, "Results/TableS11.csv", row.names = FALSE)

# Figure 1. Illustration of a defective distribution ----

writeBin(study$illustration, "Results/Figure1.png")

# Figure 2. Density, hazard and survival ----

g <- data.frame(alpha=c(-2,-2,-.7,-.7),beta=c(1,2,2,3),lambda=c(1,1,2,2))
ig <- data.frame(alpha=c(-.5,-1,-.5,-1),beta=c(4,4,2,2),lambda=c(1,1,2,2))
t <- seq(.00001,4,length.out=2001)
curves <- function(model,a,b,l) {
 if(model==1) {
    s <- exp(-b*expm1(a*t)/a)
    f <- b*exp(a*t)*s
 } else {
    s <- 1-pnorm((a*t-1)/sqrt(b*t))-exp(2*a/b)*pnorm((-a*t-1)/sqrt(b*t))
    f <- exp(-(1-a*t)^2/(2*b*t))/sqrt(2*pi*b*t^3)
 }
 S <- expm1(-l*s)/expm1(-l)
 density <- l*f*exp(-l*s)/(-expm1(-l))
 cbind(density,density/S,S)
}
cairo_pdf("Results/Figure2.pdf",width=8.4,height=4,pointsize=11)
par(mfrow=c(2,3),mar=c(2.35,2.55,1.65,.55),mgp=c(1.6,.48,0),tcl=-.25,cex=1,las=1)
ink <- c("#bd560e","#42645e","#73519a","#206399")
for(i in 1:2) for(j in 1:3) {
  p <- list(g,ig)[[i]]
  mat <- sapply(1:4,function(k) curves(i,p$alpha[k],p$beta[k],p$lambda[k])[,j])
  plot(t,mat[,1],type="n",xlim=c(0,4),ylim=c(0,max(mat)*1.045),xaxs="i",yaxs="i",
       bty="l",xlab="",ylab="",cex.axis=.91)
  abline(h=axTicks(2),v=1:4,col="grey91",lwd=.6)
  matlines(t,mat,col=ink,lty=c(1,2,3,4),lwd=1.8)
  title(main=paste(c("ZTP-Gompertz","ZTP-IG")[i],c("density","hazard","survival")[j]),line=.44,cex.main=1.02)
  if(j==1) legend("topright",legend=as.expression(lapply(1:4,function(k)
    bquote(alpha==.(p$alpha[k])*","~~beta==.(p$beta[k])*","~~lambda==.(p$lambda[k])))),
    col=ink,lty=1:4,lwd=1.8,bty="n",cex=.86,seg.len=1.45,x.intersp=.55,y.intersp=.95)
  if(i==2) mtext("Time",side=1,line=1.48,cex=.92)
}
dev.off()

# Figure 3. RMSE of the cure fraction ----

d <- subset(simulation$summary_metrics, block == "A_core" &
  target == "cure_g0" & interval == "delta_logit")

pdf("Results/Figure3.pdf", width = 7.3, height = 3.65,
    pointsize = 11, useDingbats = FALSE)
par(mfrow = c(1, 2), mar = c(4.1, 4.4, 2.4, 0.7),
    oma = c(0, 0, 0, 0), mgp = c(2.5, 0.7, 0))
families <- c("gompertz", "inverse_gaussian")
titles <- c("(a) Gompertz", "(b) Inverse Gaussian")
colors <- c("#1F5B99", "#C65A19")
ylim <- c(0, max(d$rmse + 1.96 * d$mcse_rmse) * 1.06)
for (i in 1:2) {
  a <- d[d$model == families[i], ]
  plot(c(65, 1035), ylim, type = "n", axes = FALSE,
       xlab = "Sample size", ylab = "RMSE", main = titles[i])
  axis(1, at = c(100, 300, 500, 1000))
  axis(2, las = 1)
  box(col = "#888888")
  for (j in 1:2) {
    true_lambda <- c(-1, 1)[j]
    v <- a[a$lambda == true_lambda, ]
    v <- v[order(v$n), ]
    x <- v$n + c(-5.4, 5.4)[j]
    symbol <- if (i == 1) c(1, 16)[j] else c(2, 17)[j]
    lines(x, v$rmse, col = colors[i], lty = j, lwd = 1.3)
    arrows(x, v$rmse - 1.96 * v$mcse_rmse,
           x, v$rmse + 1.96 * v$mcse_rmse,
           angle = 90, code = 3, length = 0.035, col = colors[i])
    points(x, v$rmse, col = colors[i], pch = symbol, cex = 0.85)
  }
  legend("topright", legend = c("lambda = -1", "lambda = +1"),
         title = "True values", col = colors[i], lty = 1:2,
         pch = if (i == 1) c(1, 16) else c(2, 17),
         bty = "n", cex = 0.8)
}
dev.off()

# Figure 4. Kaplan-Meier curves ----

cairo_pdf(file.path("Results", "Figure4.pdf"), width = 7.1, height = 3.9, family = "Arial")
par(mfrow = c(1, 2), mar = c(4, 4, 4, 1), cex = 0.8)
for (metastasis in 0:1) {
  group <- application$plots$km[[paste0("discovery_", metastasis)]]
  km_curve <- group$sf
  plot(km_curve$time, km_curve$surv, type = "s", xlim = c(0, 15), ylim = c(0, 1), col = "#303030",
    lwd = 1.4, xlab = "Time (years)", ylab = "Cancer-specific survival", main = "")
  lines(km_curve$time, km_curve$lower, type = "s", lty = 2, col = "#303030")
  lines(km_curve$time, km_curve$upper, type = "s", lty = 2, col = "#303030")
  title(line=2.1,main = paste0(if (metastasis ==
      0)
      "Non-metastatic (NM)" else "Metastatic (M)"))
  legend("topright", legend = c(paste("Records:", group$records), paste("Cancer deaths:",
    group$events)), bty = "n", cex = 0.78)
  mtext(paste("At risk, 5/10/15 years:", paste(group$risk[2:4], collapse = "/")), side = 3,
    line = 0.45, cex = 0.78)
}
dev.off()

# Figure 5. Fitted survival by metastasis status ----

survival_curves <- application$main$survival_curves
colors <- c(gompertz_ztp = "#B9382C", inverse_gaussian_ztp = "#196A96")

pdf(file.path("Results", "Figure5.pdf"), width = 7.1, height = 4.1, family = "Helvetica", useDingbats = FALSE)
layout(matrix(c(1, 2, 3, 3), ncol = 2, byrow = TRUE), heights = c(1, 0.2))
par(mar = c(4, 4, 2, 1), cex = 0.8)
for (metastasis in 0:1) {
  group <- application$plots$km[[paste0("discovery_", metastasis)]]
  km_curve <- group$sf
  plot(km_curve$time, km_curve$surv, type = "s", xlim = c(0, 15), ylim = c(0, 1), lwd = 1.2,
    col = "#303030", xlab = "Time (years)", ylab = "Cancer-specific survival", main = if (metastasis ==
      0)
      "Non-metastatic (NM)" else "Metastatic (M)")
  for (j in 1:2) {
    key <- names(colors)[j]
    fitted_curve <- survival_curves[survival_curves$model == key & survival_curves$M ==
      metastasis & survival_curves$years > 0, ]
    polygon(c(fitted_curve$years, rev(fitted_curve$years)), c(fitted_curve$lower, rev(fitted_curve$upper)),
      col = adjustcolor(colors[key], alpha.f = 0.14), border = NA)
    lines(fitted_curve$years, fitted_curve$estimate, col = colors[key], lwd = 1.8, lty = j +
      1)
  }
  lines(km_curve$time, km_curve$surv, type = "s", col = "#303030", lwd = 1.1)
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", c("Kaplan-Meier", "ZTP-Gompertz", "ZTP-IG"), col = c("#303030", colors), lty = 1:3,
  lwd = c(1.1, 1.8, 1.8), bty = "n", horiz = TRUE, cex = 0.9)
dev.off()

# Figure 6. Marginal hazards ----

survival_curves <- application$main$survival_curves

pdf(file.path("Results", "Figure6.pdf"), width = 7.1, height = 3.4, family = "Helvetica",
  useDingbats = FALSE)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1), cex = 0.8)
ylim <- c(0, max(survival_curves$hazard[survival_curves$model == "gompertz_ztp"]))
for (metastasis in 0:1) {
  fitted_curve <- survival_curves[survival_curves$model == "gompertz_ztp" & survival_curves$M ==
    metastasis, ]
  plot(fitted_curve$years, fitted_curve$hazard, type = "l", xlim = c(0, 15), ylim = ylim,
    col = "#B9382C", lwd = 1.8, xlab = "Time (years)", ylab = "Marginal hazard (per year)",
    main = if (metastasis == 0)
      "Non-metastatic (NM)" else "Metastatic (M)")
}
dev.off()

# Figure A1. Sensitivity of the cure fraction to lambda ----

lambda <- seq(-6, 6, length.out = 401)
p <- c(0.1, 0.3, 0.6, 0.9)
curves <- sapply(p, function(q) {
  z <- -expm1(-lambda * q)/(-expm1(-lambda))
  z[lambda == 0] <- q
  z
})
cairo_pdf(file.path("Results", "FigureA1.pdf"), width = 7, height = 4.5)
par(mar=c(4,4,1.2,1.1),mgp=c(2.35,0.8,0))
matplot(lambda, curves, type = "l", lty = 1:4, lwd = 2, col = c("#196A96", "#B9382C", "#317653",
  "#8A6094"), xlab = expression(lambda), ylab = "Induced cure fraction", ylim = c(0, 1))
abline(v = 0, col = "grey70", lty = 3)
legend("topleft", cex=0.85, legend = paste("q =", p), lty = 1:4, lwd = 2, col = c("#196A96",
  "#B9382C", "#317653", "#8A6094"), bty = "n")
dev.off()

# Figure B1. Cox-Snell residuals ----

pdf(file.path("Results", "FigureB1.pdf"), width = 7.1, height = 6.1, family = "Helvetica",
  useDingbats = FALSE)
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1), cex = 0.78)
keys <- c("gompertz_baseline", "gompertz_ztp", "inverse_gaussian_baseline", "inverse_gaussian_ztp")
labels <- c("Defective Gompertz", "ZTP-Gompertz", "Defective IG", "ZTP-IG")
for (j in seq_along(keys)) {
  r <- application$plots$residuals[[keys[j]]]
  xx <- r$x
  yy <- r$y
  lim <- c(0, max(c(xx, yy)))
  plot(xx, yy, type = "s", xlim = lim, ylim = lim, xlab = "Cox-Snell residual", ylab = "Nelson-Aalen cumulative hazard",
    main = labels[j], lwd = 1.4)
  abline(0, 1, lty = 2, col = "#777777")
}
dev.off()

# Figure B2. Survival in the two cohorts ----

curves <- application$plots$temporal_curves
selected <- "gompertz_ztp"
comparator <- "promotion_weibull_constant"
labels <- c(gompertz_ztp = "ZTP-Gompertz", promotion_weibull_constant = "Promotion Weibull (common shape)")

plotfile <- file.path("Results", "FigureB2.png")
png(plotfile, width = 1800, height = 1400, res = 180)
layout(matrix(c(1, 2, 3, 4, 5, 5), ncol = 2, byrow = TRUE), heights = c(1, 1, 0.22))
par(mar = c(4, 4, 2.8, 1), oma = c(0, 0, 2, 0), family = "sans", cex = 0.97)
for (period in c("discovery", "confirmation")) for (m in 0:1) {
  v <- application$plots$km[[paste(period, m, sep = "_")]]
  sf <- v$sf
  plot(sf$time, sf$surv, type = "s", xlim = c(0, 10), ylim = c(0, 1), xlab = "Years since diagnosis", ylab = "Cancer-specific survival",
    col = "#555555", lwd = 1.25, main = paste(if (period ==
      "discovery")
      "2000-2009: fitting cohort" else "2010-2013: temporal evaluation", paste0(" | M", m)), cex.main = 0.94)
  lines(sf$time, sf$lower, type = "s", lty = 2, col = "#555555")
  lines(sf$time, sf$upper, type = "s", lty = 2, col = "#555555")
  for (j in 1:2) {
    u <- curves[curves$period == period & curves$M == m & curves$model == c(selected, comparator)[j],
      ]
    lines(u$years, u$survival, col = c("#B9382C", "#166B96")[j], lwd = 2.3, lty = j)
  }
  legend("topright", legend = paste0("n = ", v$records, "; cancer deaths = ", v$events),
    bty = "n", cex = 0.82)
  rr <- v$risk[1:3]
  mtext(paste("At risk at 0 / 5 / 10 years:", paste(rr, collapse = " / ")), side = 3, line = 0.15,
    cex = 0.72)
}
mtext("FOSP esophagus (C15): fixed model predictions, adjusted for M, age and sex", outer = TRUE,
  side = 3, line = 0.4, cex = 1.1)
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = c("Kaplan-Meier (95% pointwise CI)", unname(labels[selected]), unname(labels[comparator])),
  col = c("#555555", "#B9382C", "#166B96"), lty = c(1, 1, 2), lwd = c(1.25, 2.3, 2.3), bty = "n",
  horiz = FALSE, cex = 0.9)
dev.off()

message("Tables and figures saved in Results/")
