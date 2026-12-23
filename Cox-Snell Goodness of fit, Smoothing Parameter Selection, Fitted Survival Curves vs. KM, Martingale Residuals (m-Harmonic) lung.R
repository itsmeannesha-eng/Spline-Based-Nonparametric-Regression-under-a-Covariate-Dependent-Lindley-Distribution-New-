## Spline-Based Nonparametric Regression under a Covariate-Dependent Lindley
## Distribution — Real-Data Application on survival::lung (R)

interactive_plot <- TRUE   # Set FALSE to only write PNG files to Rplots/

if (!requireNamespace("survival", quietly = TRUE)) {
  stop("Package 'survival' is required. Install it with install.packages('survival').")
}
suppressPackageStartupMessages({
  library(survival)
  library(splines)
})


## 1. Lindley Survival Function & Right-Censored Log-Likelihood

lindley_surv <- function(t, theta) {
  theta <- pmax(theta, 1e-12)
  ((1 + theta + theta * t) / (1 + theta)) * exp(-theta * t)
}

lindley_loglik_obs <- function(t, delta, eta, eps = 1e-12) {
  theta <- pmax(exp(eta), eps)
  ll_uncens <- 2 * log(theta) - log1p(theta) + log1p(t) - theta * t
  ll_cens   <- log1p(theta + theta * t) - log1p(theta) - theta * t
  ifelse(delta == 1, ll_uncens, ll_cens)
}

lindley_neg_loglik <- function(t, delta, eta) {
  -sum(lindley_loglik_obs(t, delta, eta))
}


## 2. Basis & Penalty Constructors

make_bspline_spec <- function(z_scaled, n_int_knots = 5, degree = 3) {
  probs <- seq(0, 1, length.out = n_int_knots + 2)[-c(1, n_int_knots + 2)]
  iknots <- unique(as.numeric(quantile(z_scaled, probs = probs, names = FALSE)))
  B <- bs(z_scaled, knots = iknots, degree = degree,
          Boundary.knots = c(0, 1), intercept = TRUE)
  K <- ncol(B)
  D2 <- if (K >= 3) diff(diag(K), differences = 2) else matrix(0, nrow = 1, ncol = K)
  P <- crossprod(D2)
  list(
    type = "B",
    B = B,
    P = P,
    eval_basis = function(z_new) predict(B, newx = z_new)
  )
}

make_harmonic_spec <- function(z_scaled, df = 8, m = 2, n_quad = 401) {
  Phi <- ns(z_scaled, df = df, Boundary.knots = c(0, 1), intercept = TRUE)
  attr_knots <- attr(Phi, "knots")
  attr_bknots <- attr(Phi, "Boundary.knots")
  
  grid_q <- seq(0, 1, length.out = n_quad)
  h <- grid_q[2] - grid_q[1]
  w <- rep(h, n_quad)
  w[c(1, n_quad)] <- h / 2
  
  eval_deriv <- function(z_vec, order) {
    eps_d <- 1e-4
    base_mat <- ns(z_vec, knots = attr_knots, Boundary.knots = attr_bknots, intercept = TRUE)
    if (order == 0) return(base_mat)
    if (order == 1) {
      zp <- pmin(z_vec + eps_d, 1)
      zm <- pmax(z_vec - eps_d, 0)
      mp <- ns(zp, knots = attr_knots, Boundary.knots = attr_bknots, intercept = TRUE)
      mm <- ns(zm, knots = attr_knots, Boundary.knots = attr_bknots, intercept = TRUE)
      return((mp - mm) / (zp - zm))
    }
    if (order == 2) {
      zp <- pmin(z_vec + eps_d, 1)
      zm <- pmax(z_vec - eps_d, 0)
      mp <- ns(zp, knots = attr_knots, Boundary.knots = attr_bknots, intercept = TRUE)
      mm <- ns(zm, knots = attr_knots, Boundary.knots = attr_bknots, intercept = TRUE)
      denom <- (0.5 * (zp - zm))^2
      return((mp - 2 * base_mat + mm) / denom)
    }
    stop("Only m = 0, 1, 2 supported in finite-difference quadrature.")
  }
  
  Dm <- eval_deriv(grid_q, order = m)
  R_m <- crossprod(Dm * sqrt(w))
  R_m <- 0.5 * (R_m + t(R_m))
  
  list(
    type = "H",
    B = Phi,
    P = R_m,
    eval_basis = function(z_new) {
      ns(z_new, knots = attr_knots, Boundary.knots = attr_bknots, intercept = TRUE)
    }
  )
}


## 3. Penalized MLE Solver

fit_spline_lindley <- function(t, delta, C_mat, P_mat, lambda = 0, init = NULL) {
  p <- ncol(C_mat)
  if (is.null(init)) init <- rep(log(1 / max(mean(t), 1e-3)), p)
  
  obj <- function(coef) {
    eta <- pmin(pmax(as.vector(C_mat %*% coef), -15), 15)
    nll <- lindley_neg_loglik(t, delta, eta)
    pen <- 0.5 * lambda * as.numeric(crossprod(coef, P_mat %*% coef))
    nll + pen
  }
  
  opt <- optim(
    par = init,
    fn = obj,
    method = "BFGS",
    control = list(maxit = 1000, reltol = 1e-10)
  )
  
  list(
    coef = opt$par,
    converged = (opt$convergence == 0),
    pen_nll = opt$value,
    nll = lindley_neg_loglik(t, delta, as.vector(C_mat %*% opt$par))
  )
}


## 4. Leave-One-Out Cross-Validation

loo_cv_spline_lindley <- function(t, delta, z_scaled, spec_builder, lambda, ...) {
  n <- length(t)
  cv_nll <- 0
  conv_ok <- 0
  
  for (i in seq_len(n)) {
    spec_i <- spec_builder(z_scaled[-i], ...)
    fit_i <- fit_spline_lindley(
      t = t[-i],
      delta = delta[-i],
      C_mat = spec_i$B,
      P_mat = spec_i$P,
      lambda = lambda
    )
    if (fit_i$converged) conv_ok <- conv_ok + 1
    B_i <- spec_i$eval_basis(z_scaled[i])
    eta_i <- as.numeric(B_i %*% fit_i$coef)
    cv_nll <- cv_nll - lindley_loglik_obs(t[i], delta[i], eta_i)
  }
  
  list(cv_nll = cv_nll, conv_rate = conv_ok / n)
}


## 5. Load & Prepare survival::lung Data

raw_lung <- survival::lung
dat <- subset(raw_lung, !is.na(time) & !is.na(age) & time > 0)

scale_t <- 100
t_vec <- dat$time / scale_t
delta_vec <- as.integer(dat$status == 2)  # 2 = dead/event in survival::lung
z_raw <- dat$age
z_scaled <- (z_raw - min(z_raw)) / (max(z_raw) - min(z_raw))

cat(sprintf("Dataset: survival::lung | n = %d | events = %d (%.1f%%)\n",
            length(t_vec), sum(delta_vec), 100 * mean(delta_vec)))


## 6. Baseline: Constant-theta Lindley Model

const_opt <- optimize(
  f = function(eta0) lindley_neg_loglik(t_vec, delta_vec, rep(eta0, length(t_vec))),
  interval = c(-10, 10)
)
eta0_hat <- const_opt$minimum
theta0_hat <- exp(eta0_hat)
nll_const <- const_opt$objective
aic_const <- 2 * 1 + 2 * nll_const
bic_const <- log(length(t_vec)) * 1 + 2 * nll_const


## 7. Tune Lambda via LOO-CV

lambda_grid <- 10^seq(-3, 2, length.out = 10)

b_cv_df <- do.call(rbind, lapply(lambda_grid, function(lam) {
  res <- loo_cv_spline_lindley(
    t_vec, delta_vec, z_scaled,
    spec_builder = make_bspline_spec,
    lambda = lam, n_int_knots = 5, degree = 3
  )
  data.frame(lambda = lam, cv_nll = res$cv_nll, conv_rate = res$conv_rate)
}))
best_lam_B <- b_cv_df$lambda[which.min(b_cv_df$cv_nll)]
spec_B_full <- make_bspline_spec(z_scaled, n_int_knots = 5, degree = 3)
fit_B_full <- fit_spline_lindley(t_vec, delta_vec, spec_B_full$B, spec_B_full$P, lambda = best_lam_B)

h_cv_df <- do.call(rbind, lapply(lambda_grid, function(lam) {
  res <- loo_cv_spline_lindley(
    t_vec, delta_vec, z_scaled,
    spec_builder = make_harmonic_spec,
    lambda = lam, df = 8, m = 2
  )
  data.frame(lambda = lam, cv_nll = res$cv_nll, conv_rate = res$conv_rate)
}))
best_lam_H <- h_cv_df$lambda[which.min(h_cv_df$cv_nll)]
spec_H_full <- make_harmonic_spec(z_scaled, df = 8, m = 2)
fit_H_full <- fit_spline_lindley(t_vec, delta_vec, spec_H_full$B, spec_H_full$P, lambda = best_lam_H)


## 8. Summary Table (Console + LaTeX Export)

calc_edf <- function(B, P, lam) {
  A <- crossprod(B) + lam * P + diag(1e-8, ncol(B))
  sum(diag(B %*% solve(A, t(B))))
}
edf_B <- calc_edf(spec_B_full$B, spec_B_full$P, best_lam_B)
edf_H <- calc_edf(spec_H_full$B, spec_H_full$P, best_lam_H)

summary_tbl <- data.frame(
  Model = c("Constant Lindley", "Penalized Cubic B-spline", "m-Harmonic Spline (m=2)"),
  Best_Lambda = c(NA, best_lam_B, best_lam_H),
  Approx_EDF = c(1.00, round(edf_B, 2), round(edf_H, 2)),
  NLL = c(nll_const, fit_B_full$nll, fit_H_full$nll),
  LOO_CV_NLL = c(NA, min(b_cv_df$cv_nll), min(h_cv_df$cv_nll)),
  AIC = c(aic_const, 2 * edf_B + 2 * fit_B_full$nll, 2 * edf_H + 2 * fit_H_full$nll),
  BIC = c(bic_const, log(length(t_vec)) * edf_B + 2 * fit_B_full$nll,
          log(length(t_vec)) * edf_H + 2 * fit_H_full$nll)
)
print(summary_tbl, row.names = FALSE, digits = 4)

dir.create("Rplots", showWarnings = FALSE)

fmt_lam <- function(x) if (is.na(x)) "---" else sprintf("%.6f", x)
fmt_cv  <- function(x) if (is.na(x)) "---" else sprintf("%.1f", x)

tex_lines <- c(
  "\\begin{table}[H]",
  "\\centering",
  "\\caption{Comparison of constant-parameter Lindley and spline-based covariate-dependent Lindley models on the \\texttt{lung} survival dataset.}",
  "\\label{tab:lung_comparison}",
  "\\scriptsize",
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  "Model & Best $\\lambda$ & Approx.\\ EDF & NLL & LOO-CV NLL & AIC & BIC \\\\",
  "\\midrule",
  sprintf("Constant Lindley & %s & %.2f & %.1f & %s & %.1f & %.1f \\\\",
          fmt_lam(summary_tbl$Best_Lambda[1]), summary_tbl$Approx_EDF[1], summary_tbl$NLL[1],
          fmt_cv(summary_tbl$LOO_CV_NLL[1]), summary_tbl$AIC[1], summary_tbl$BIC[1]),
  sprintf("Penalized Cubic B-spline & %s & %.2f & %.1f & %s & %.1f & %.1f \\\\",
          fmt_lam(summary_tbl$Best_Lambda[2]), summary_tbl$Approx_EDF[2], summary_tbl$NLL[2],
          fmt_cv(summary_tbl$LOO_CV_NLL[2]), summary_tbl$AIC[2], summary_tbl$BIC[2]),
  sprintf("$m$-Harmonic Spline ($m=2$) & %s & %.2f & %.1f & %s & %.1f & %.1f \\\\",
          fmt_lam(summary_tbl$Best_Lambda[3]), summary_tbl$Approx_EDF[3], summary_tbl$NLL[3],
          fmt_cv(summary_tbl$LOO_CV_NLL[3]), summary_tbl$AIC[3], summary_tbl$BIC[3]),
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(tex_lines, "Rplots/lung_comparison_table.tex")


## 9. Figure 1: Estimated Parameter Curve & Conditional Mean Survival Time

z_grid_scaled <- seq(0, 1, length.out = 200)
z_grid_raw <- z_grid_scaled * (max(z_raw) - min(z_raw)) + min(z_raw)

theta_B <- exp(as.vector(spec_B_full$eval_basis(z_grid_scaled) %*% fit_B_full$coef))
theta_H <- exp(as.vector(spec_H_full$eval_basis(z_grid_scaled) %*% fit_H_full$coef))

lindley_mean <- function(th) (th + 2) / (th * (1 + th)) * scale_t
mean_B <- lindley_mean(theta_B)
mean_H <- lindley_mean(theta_H)
mean_0 <- rep(lindley_mean(theta0_hat), length(z_grid_raw))

draw_curve_plots <- function() {
  op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1.5))
  on.exit(par(op), add = TRUE)
  
  plot(z_grid_raw, theta_B, type = "l", lwd = 2, col = "#1b9e77",
       xlab = "Age (years)", ylab = expression(hat(theta)(z)),
       main = "",
       ylim = range(c(theta_B, theta_H, theta0_hat)))
  lines(z_grid_raw, theta_H, lwd = 2, lty = 2, col = "#d95f02")
  abline(h = theta0_hat, lty = 3, col = "gray40")
  legend("topright", legend = c("Cubic B-spline", "m-Harmonic (m=2)", "Constant Lindley"),
         col = c("#1b9e77", "#d95f02", "gray40"), lty = c(1, 2, 3), lwd = 2, bty = "n")
  
  plot(z_grid_raw, mean_B, type = "l", lwd = 2, col = "#1b9e77",
       xlab = "Age (years)", ylab = "Estimated Conditional Mean E(T | Age) [days]",
       main = " ",
       ylim = range(c(mean_B, mean_H, mean_0)))
  lines(z_grid_raw, mean_H, lwd = 2, lty = 2, col = "#d95f02")
  lines(z_grid_raw, mean_0, lty = 3, col = "gray40")
}

png("Rplots/lung_spline_fit.png", width = 1100, height = 480, res = 120)
draw_curve_plots()
dev.off()
if (interactive_plot && interactive()) draw_curve_plots()


## 10. Figure 2: 4-Panel Diagnostic Suite

theta_hat_B <- exp(as.vector(spec_B_full$B %*% fit_B_full$coef))
theta_hat_H <- exp(as.vector(spec_H_full$B %*% fit_H_full$coef))
theta_hat_0 <- rep(theta0_hat, length(t_vec))

cs_B <- -log(pmax(lindley_surv(t_vec, theta_hat_B), 1e-15))
cs_H <- -log(pmax(lindley_surv(t_vec, theta_hat_H), 1e-15))
cs_0 <- -log(pmax(lindley_surv(t_vec, theta_hat_0), 1e-15))

na_cumhaz <- function(cs_res, delta) {
  sf <- survfit(Surv(cs_res, delta) ~ 1, type = "fleming-harrington")
  data.frame(r = sf$time, H = sf$cumhaz)
}
na_B <- na_cumhaz(cs_B, delta_vec)
na_H <- na_cumhaz(cs_H, delta_vec)
na_0 <- na_cumhaz(cs_0, delta_vec)
mart_H <- delta_vec - cs_H

draw_diagnostic_plots <- function() {
  op <- par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.0, 1.5))
  on.exit(par(op), add = TRUE)
  
  r_max <- quantile(c(na_B$r, na_H$r), 0.95)
  plot(na_B$r, na_B$H, type = "s", lwd = 2, col = "#1b9e77",
       xlim = c(0, r_max), ylim = c(0, r_max),
       xlab = "Cox-Snell Residual", ylab = "Nelson-Aalen Cumulative Hazard",
       main = " ")
  lines(na_H$r, na_H$H, type = "s", lwd = 2, lty = 2, col = "#d95f02")
  lines(na_0$r, na_0$H, type = "s", lwd = 1.5, lty = 3, col = "gray45")
  abline(0, 1, lwd = 1.5, col = "black")
  legend("topleft",
         legend = c("Cubic B-spline", "m-Harmonic (m=2)", "Constant Lindley", "45° Reference"),
         col = c("#1b9e77", "#d95f02", "gray45", "black"),
         lty = c(1, 2, 3, 1), lwd = c(2, 2, 1.5, 1.5), bty = "n", cex = 0.85)
  
  log10_lam <- log10(b_cv_df$lambda)
  plot(log10_lam, b_cv_df$cv_nll, type = "b", pch = 16, lwd = 2, col = "#1b9e77",
       ylim = range(c(b_cv_df$cv_nll, h_cv_df$cv_nll)),
       xlab = expression(log[10](lambda)), ylab = "LOO-CV Negative Log-Likelihood",
       main = " ")
  lines(log10_lam, h_cv_df$cv_nll, type = "b", pch = 17, lwd = 2, lty = 2, col = "#d95f02")
  abline(v = log10(best_lam_B), lty = 3, col = "#1b9e77")
  abline(v = log10(best_lam_H), lty = 3, col = "#d95f02")
  legend("topright", legend = c("Cubic B-spline", "m-Harmonic (m=2)"),
         col = c("#1b9e77", "#d95f02"), pch = c(16, 17), lty = c(1, 2), lwd = 2, bty = "n", cex = 0.85)
  
  t_grid <- seq(0, max(t_vec), length.out = 200)
  q_probs <- c(0.25, 0.50, 0.75)
  q_raw <- quantile(z_raw, q_probs)
  q_scaled <- (q_raw - min(z_raw)) / (max(z_raw) - min(z_raw))
  th_q_H <- exp(as.vector(spec_H_full$eval_basis(q_scaled) %*% fit_H_full$coef))
  
  km_fit <- survfit(Surv(t_vec * scale_t, delta_vec) ~ 1)
  plot(km_fit, conf.int = FALSE, lwd = 2, col = "black",
       xlab = "Time (days)", ylab = "Survival Probability S(t | z)",
       main = " ")
  cols_q <- c("#1b9e77", "#d95f02", "#7570b3")
  for (j in seq_along(q_probs)) {
    lines(t_grid * scale_t, lindley_surv(t_grid, th_q_H[j]),
          lwd = 2, lty = j + 1, col = cols_q[j])
  }
  legend("topright",
         legend = c("Overall KM",
                    sprintf("m-Harmonic (Age = %.0f)", q_raw[1]),
                    sprintf("m-Harmonic (Age = %.0f)", q_raw[2]),
                    sprintf("m-Harmonic (Age = %.0f)", q_raw[3])),
         col = c("black", cols_q), lty = c(1, 2, 3, 4), lwd = 2, bty = "n", cex = 0.82)
  
  plot(z_raw, mart_H, pch = 16, col = adjustcolor("#d95f02", alpha.f = 0.55),
       xlab = "Age (years)", ylab = "Martingale Residual",
       main = " ")
  abline(h = 0, lty = 2, col = "gray40", lwd = 1.5)
  lines(lowess(z_raw, mart_H, f = 2/3), lwd = 2, col = "black")
  legend("bottomleft", legend = c("Residuals", "LOWESS trend"),
         col = c(adjustcolor("#d95f02", alpha.f = 0.7), "black"),
         pch = c(16, NA), lty = c(NA, 1), lwd = c(NA, 2), bty = "n", cex = 0.85)
}

png("Rplots/lung_diagnostics.png", width = 1200, height = 950, res = 130)
draw_diagnostic_plots()
dev.off()
if (interactive_plot && interactive()) draw_diagnostic_plots()

cat("Saved Rplots/lung_comparison_table.tex, Rplots/lung_spline_fit.png, and Rplots/lung_diagnostics.png\n")
