# COMPARATIVE MONTE CARLO SIMULATION
# Cubic B-Spline vs m-Harmonic Smoothing-Spline Estimator
# Covariate-Dependent Lindley Distribution

rm(list = ls())

library(splines)

set.seed(12345)

# 1. SIMULATION SETTINGS

n_values <- c(50, 100, 200, 500, 1000, 2000)

B_rep <- 1000

J_values <- c(3, 5, 8)

m_values <- c(1, 2, 3)

# Fixed number of interior knots for the harmonic basis
J_H <- 8

# Candidate smoothing parameters
lambda_grid <- c(
  0,
  10^seq(-5, 3, length.out = 9)
)

degree <- 3

eval_grid <- seq(0.05, 0.95, by = 0.05)

fine_grid <- seq(0, 1, length.out = 501)

# Numerical integration grid for derivative penalties
penalty_grid <- seq(0, 1, length.out = 401)


# 2. TRUE PARAMETER FUNCTIONS

theta_function <- function(z, scenario) {
  
  if (scenario == 1) {
    return(rep(2.0, length(z)))
  }
  
  if (scenario == 2) {
    return(1.5 + 2.0 * z)
  }
  
  if (scenario == 3) {
    return(3.5 - 2.0 * z)
  }
  
  if (scenario == 4) {
    return(1.5 + 2.0 * (z - 0.5)^2)
  }
  
  if (scenario == 5) {
    return(2.0 + 0.75 * sin(2 * pi * z))
  }
  
  if (scenario == 6) {
    return(1.25 + 1.5 * z +
             0.75 * sin(2 * pi * z))
  }
  
  stop("Invalid scenario.")
}

scenario_names <- c(
  "Constant",
  "Linear increasing",
  "Linear decreasing",
  "Quadratic",
  "Sinusoidal",
  "Trend plus oscillation"
)


# 3. GENERATE LINDLEY RANDOM VARIABLES

rlindley <- function(theta) {
  
  n <- length(theta)
  
  U <- runif(n)
  
  X <- numeric(n)
  
  ind <- U <= theta / (1 + theta)
  
  # Exponential component
  X[ind] <- rexp(
    sum(ind),
    rate = theta[ind]
  )
  
  # Gamma component
  X[!ind] <- rgamma(
    sum(!ind),
    shape = 2,
    rate = theta[!ind]
  )
  
  return(X)
}

# 4. LINDLEY LOG-LIKELIHOOD

lindley_loglik <- function(x, eta) {
  
  theta <- exp(eta)
  
  log_density <-
    2 * eta -
    log1p(theta) +
    log1p(x) -
    theta * x
  
  return(sum(log_density))
}


# 5. CUBIC B-SPLINE BASIS

make_basis <- function(z, J) {
  
  probs <- seq(
    0,
    1,
    length.out = J + 2
  )[-c(1, J + 2)]
  
  internal_knots <- as.numeric(
    quantile(z, probs = probs)
  )
  
  internal_knots <- sort(unique(
    internal_knots[
      internal_knots > 0 &
        internal_knots < 1
    ]
  ))
  
  Bmat <- splines::bs(
    z,
    knots = internal_knots,
    degree = degree,
    Boundary.knots = c(0, 1),
    intercept = TRUE
  )
  
  return(list(
    B = Bmat,
    knots = internal_knots
  ))
}

# 6. SECOND-ORDER DIFFERENCE PENALTY

make_difference_penalty <- function(p) {
  
  D2 <- diff(
    diag(p),
    differences = 2
  )
  
  return(crossprod(D2))
}

# 7. m-HARMONIC DERIVATIVE PENALTY
#
# J_m(eta) = integral_0^1 [eta^(m)(z)]^2 dz
#
# The integral is approximated by numerical
# finite differences on a dense grid.

make_harmonic_penalty <- function(knots, m) {
  
  Bg <- splines::bs(
    penalty_grid,
    knots = knots,
    degree = degree,
    Boundary.knots = c(0, 1),
    intercept = TRUE
  )
  
  h <- penalty_grid[2] - penalty_grid[1]
  
  # Approximation of the m-th derivative
  Dm <- diff(
    Bg,
    differences = m
  ) / h^m
  
  # Numerical approximation to integral
  Pm <- crossprod(Dm) * h
  
  return(Pm)
}

# 8. PENALIZED MAXIMUM LIKELIHOOD ESTIMATION
fit_penalized <- function(x, Bmat, P, lambda) {
  
  p <- ncol(Bmat)
  
  beta_initial <- rep(log(2), p)
  
  # Negative penalized log-likelihood
  objective <- function(beta) {
    
    eta <- as.vector(Bmat %*% beta)
    
    theta <- exp(eta)
    
    loglik <- sum(
      2 * eta -
        log1p(theta) +
        log1p(x) -
        theta * x
    )
    
    penalty <- lambda *
      as.numeric(crossprod(beta, P %*% beta)) / 2
    
    return(-loglik + penalty)
  }
  
  # Analytical gradient
  gradient <- function(beta) {
    
    eta <- as.vector(Bmat %*% beta)
    
    theta <- exp(eta)
    
    score_eta <-
      2 -
      theta / (1 + theta) -
      theta * x
    
    grad <- -crossprod(Bmat, score_eta) +
      lambda * P %*% beta
    
    return(as.vector(grad))
  }
  
  result <- tryCatch(
    optim(
      par = beta_initial,
      fn = objective,
      gr = gradient,
      method = "BFGS",
      control = list(
        maxit = 2000,
        reltol = 1e-9
      )
    ),
    error = function(e) NULL
  )
  
  if (is.null(result) ||
      any(!is.finite(result$par)) ||
      !is.finite(result$value)) {
    
    return(list(
      beta = rep(NA_real_, p),
      convergence = 99,
      objective = Inf
    ))
  }
  
  return(list(
    beta = result$par,
    convergence = result$convergence,
    objective = result$value
  ))
}

# 9. APPROXIMATE LEAVE-ONE-OUT CROSS-VALIDATION
#
# One-step approximation to leave-one-out estimates.
#
# eta_loo_i approximately equals:
# eta_i - h_i * score_eta_i
#
# where h_i is the generalized leverage.

calculate_ALO <- function(x, Bmat, P, lambda) {
  
  fit <- fit_penalized(
    x = x,
    Bmat = Bmat,
    P = P,
    lambda = lambda
  )
  
  if (fit$convergence != 0) {
    return(Inf)
  }
  
  beta <- fit$beta
  
  eta <- as.vector(Bmat %*% beta)
  
  theta <- exp(eta)
  
  score_eta <-
    2 -
    theta / (1 + theta) -
    theta * x
  
  # Negative second derivative of the log-likelihood
  weight <-
    theta / (1 + theta)^2 +
    theta * x
  
  # Penalized information matrix
  A <- crossprod(
    Bmat,
    Bmat * weight
  ) + lambda * P
  
  A <- A + diag(1e-9, ncol(A))
  
  Ainv_Bt <- tryCatch(
    solve(A, t(Bmat)),
    error = function(e) NULL
  )
  
  if (is.null(Ainv_Bt)) {
    return(Inf)
  }
  
  # Generalized leverage
  h <- rowSums(
    Bmat * t(Ainv_Bt)
  )
  
  # Approximate leave-one-out linear predictor
  eta_loo <- eta - h * score_eta
  
  # Numerical protection
  eta_loo <- pmax(
    pmin(eta_loo, 20),
    -20
  )
  
  theta_loo <- exp(eta_loo)
  
  log_density_loo <-
    2 * eta_loo -
    log1p(theta_loo) +
    log1p(x) -
    theta_loo * x
  
  CV <- -sum(log_density_loo)
  
  return(CV)
}

# 10. SELECT CUBIC B-SPLINE MODEL
select_B_spline <- function(x, z) {
  
  best_CV <- Inf
  
  best_model <- NULL
  
  for (J in J_values) {
    
    basis_info <- make_basis(z, J)
    
    Bmat <- basis_info$B
    
    p <- ncol(Bmat)
    
    P <- make_difference_penalty(p)
    
    for (lambda in lambda_grid) {
      
      CV <- calculate_ALO(
        x = x,
        Bmat = Bmat,
        P = P,
        lambda = lambda
      )
      
      if (is.finite(CV) && CV < best_CV) {
        
        best_CV <- CV
        
        best_model <- list(
          J = J,
          lambda = lambda,
          knots = basis_info$knots,
          P = P,
          B = Bmat
        )
      }
    }
  }
  
  if (is.null(best_model)) {
    return(list(
      beta = NULL,
      convergence = 99,
      CV = Inf,
      J = NA,
      lambda = NA
    ))
  }
  
  final_fit <- fit_penalized(
    x = x,
    Bmat = best_model$B,
    P = best_model$P,
    lambda = best_model$lambda
  )
  
  return(list(
    beta = final_fit$beta,
    convergence = final_fit$convergence,
    CV = best_CV,
    J = best_model$J,
    lambda = best_model$lambda,
    knots = best_model$knots
  ))
}

# 11. SELECT m-HARMONIC SPLINE MODEL

select_H_spline <- function(x, z) {
  
  # Fixed basis configuration
  basis_info <- make_basis(
    z,
    J_H
  )
  
  Bmat <- basis_info$B
  
  best_CV <- Inf
  
  best_model <- NULL
  
  for (m in m_values) {
    
    # Construct m-th derivative penalty
    P <- make_harmonic_penalty(
      knots = basis_info$knots,
      m = m
    )
    
    for (lambda in lambda_grid) {
      
      CV <- calculate_ALO(
        x = x,
        Bmat = Bmat,
        P = P,
        lambda = lambda
      )
      
      if (is.finite(CV) && CV < best_CV) {
        
        best_CV <- CV
        
        best_model <- list(
          m = m,
          lambda = lambda,
          knots = basis_info$knots,
          P = P,
          B = Bmat
        )
      }
    }
  }
  
  if (is.null(best_model)) {
    return(list(
      beta = NULL,
      convergence = 99,
      CV = Inf,
      m = NA,
      lambda = NA
    ))
  }
  
  final_fit <- fit_penalized(
    x = x,
    Bmat = best_model$B,
    P = best_model$P,
    lambda = best_model$lambda
  )
  
  return(list(
    beta = final_fit$beta,
    convergence = final_fit$convergence,
    CV = best_CV,
    m = best_model$m,
    lambda = best_model$lambda,
    knots = best_model$knots
  ))
}

# 12. PREDICT PARAMETER FUNCTION
predict_theta <- function(z_new, model) {
  
  if (is.null(model$beta) ||
      any(!is.finite(model$beta))) {
    
    return(rep(NA_real_, length(z_new)))
  }
  
  B_new <- splines::bs(
    z_new,
    knots = model$knots,
    degree = degree,
    Boundary.knots = c(0, 1),
    intercept = TRUE
  )
  
  eta_hat <- as.vector(
    B_new %*% model$beta
  )
  
  return(exp(eta_hat))
}


# 13. NUMERICAL INTEGRATION

calculate_ISE <- function(est, truth, grid) {
  
  error_squared <- (est - truth)^2
  
  return(
    sum(
      diff(grid) *
        (head(error_squared, -1) +
           tail(error_squared, -1)) / 2
    )
  )
}

# 14. PERFORMANCE MEASURES
calculate_metrics <- function(estimates, truth, grid) {
  
  # Remove unsuccessful replications
  valid <- apply(
    estimates,
    1,
    function(x) all(is.finite(x))
  )
  
  estimates <- estimates[valid, , drop = FALSE]
  
  B_valid <- nrow(estimates)
  
  if (B_valid < 2) {
    
    return(list(
      Bias = rep(NA_real_, length(truth)),
      Variance = rep(NA_real_, length(truth)),
      RMSE = rep(NA_real_, length(truth)),
      MCSE = rep(NA_real_, length(truth)),
      MISE = NA_real_,
      RMISE = NA_real_,
      Mean_Bias = NA_real_,
      Mean_Absolute_Bias = NA_real_,
      valid = B_valid
    ))
  }
  
  errors <- sweep(
    estimates,
    2,
    truth,
    "-"
  )
  
  Bias <- colMeans(errors)
  
  Variance <- apply(
    estimates,
    2,
    var
  )
  
  RMSE <- sqrt(
    colMeans(errors^2)
  )
  
  MCSE <- sqrt(Variance) / sqrt(B_valid)
  
  ISE <- apply(
    errors,
    1,
    function(e) {
      
      calculate_ISE(
        est = e + truth,
        truth = truth,
        grid = grid
      )
    }
  )
  
  MISE <- mean(ISE)
  
  RMISE <- sqrt(MISE)
  
  Mean_Bias <- mean(Bias)
  
  Mean_Absolute_Bias <- mean(abs(Bias))
  
  return(list(
    Bias = Bias,
    Variance = Variance,
    RMSE = RMSE,
    MCSE = MCSE,
    MISE = MISE,
    RMISE = RMISE,
    Mean_Bias = Mean_Bias,
    Mean_Absolute_Bias = Mean_Absolute_Bias,
    valid = B_valid
  ))
}

# 15. STORAGE OBJECTS

summary_results <- list()

pointwise_results <- list()

tuning_results <- list()

counter <- 1

# 16. MAIN MONTE CARLO SIMULATION

for (scenario in 1:6) {
  
  cat("\n=\n")
  
  cat(
    "SCENARIO:",
    scenario_names[scenario],
    "\n"
  )
  
  cat("=\n")
  
  for (n in n_values) {
    
    cat("\nSample size:", n, "\n")
    
    # Storage for cubic B-spline estimates
    estimates_B <- matrix(
      NA_real_,
      nrow = B_rep,
      ncol = length(eval_grid)
    )
    
    # Storage for harmonic spline estimates
    estimates_H <- matrix(
      NA_real_,
      nrow = B_rep,
      ncol = length(eval_grid)
    )
    
    # Fine-grid estimates
    fine_B <- matrix(
      NA_real_,
      nrow = B_rep,
      ncol = length(fine_grid)
    )
    
    fine_H <- matrix(
      NA_real_,
      nrow = B_rep,
      ncol = length(fine_grid)
    )
    
    # Model selection information
    J_selected <- rep(NA_real_, B_rep)
    
    lambda_B <- rep(NA_real_, B_rep)
    
    m_selected <- rep(NA_real_, B_rep)
    
    lambda_H <- rep(NA_real_, B_rep)
    
    CV_B <- rep(NA_real_, B_rep)
    
    CV_H <- rep(NA_real_, B_rep)
    
    convergence_B <- rep(FALSE, B_rep)
    
    convergence_H <- rep(FALSE, B_rep)
    
    # MONTE CARLO REPLICATIONS
     
    for (b in seq_len(B_rep)) {
      
      # Step 1: Generate covariates
      z <- runif(n, 0, 1)
      
      # Step 2: Calculate true parameters
      theta_true <- theta_function(
        z,
        scenario
      )
      
      # Step 3: Generate Lindley responses
      x <- rlindley(theta_true)
      
      # Step 4: Fit cubic B-spline model
      model_B <- select_B_spline(
        x = x,
        z = z
      )
      
      # Step 5: Fit m-harmonic spline model
      model_H <- select_H_spline(
        x = x,
        z = z
      )
      
      # Step 6: Cubic B-spline predictions
      if (model_B$convergence == 0) {
        
        estimates_B[b, ] <- predict_theta(
          eval_grid,
          model_B
        )
        
        fine_B[b, ] <- predict_theta(
          fine_grid,
          model_B
        )
        
        convergence_B[b] <- TRUE
      }
      
      # Step 7: m-harmonic predictions
      if (model_H$convergence == 0) {
        
        estimates_H[b, ] <- predict_theta(
          eval_grid,
          model_H
        )
        
        fine_H[b, ] <- predict_theta(
          fine_grid,
          model_H
        )
        
        convergence_H[b] <- TRUE
      }
      
      # Step 8: Store tuning parameters
      J_selected[b] <- model_B$J
      
      lambda_B[b] <- model_B$lambda
      
      m_selected[b] <- model_H$m
      
      lambda_H[b] <- model_H$lambda
      
      CV_B[b] <- model_B$CV
      
      CV_H[b] <- model_H$CV
      
      if (b %% 50 == 0) {
        
        cat(
          "Scenario:", scenario,
          "| n:", n,
          "| Replication:", b,
          "\n"
        )
      }
    }
    
   
    # 17. TRUE PARAMETER FUNCTIONS ON GRIDS
     
    true_eval <- theta_function(
      eval_grid,
      scenario
    )
    
    true_fine <- theta_function(
      fine_grid,
      scenario
    )
    
    # 18. CALCULATE PERFORMANCE MEASURES
      
    metric_B <- calculate_metrics(
      estimates = estimates_B,
      truth = true_fine,
      grid = fine_grid
    )
    
    # Pointwise measures use evaluation grid
    metric_B_point <- calculate_metrics(
      estimates = estimates_B,
      truth = true_eval,
      grid = eval_grid
    )
    
    metric_H <- calculate_metrics(
      estimates = fine_H,
      truth = true_fine,
      grid = fine_grid
    )
    
    metric_H_point <- calculate_metrics(
      estimates = estimates_H,
      truth = true_eval,
      grid = eval_grid
    )
    
    
    # 19. CONVERGENCE PERCENTAGE
     
    convergence_rate_B <- mean(
      convergence_B
    ) * 100
    
    convergence_rate_H <- mean(
      convergence_H
    ) * 100
    
    
    # 20. SUMMARY TABLE
    
    
    summary_results[[counter]] <- data.frame(
      
      Scenario = scenario_names[scenario],
      
      Scenario_Number = scenario,
      
      Sample_Size = n,
      
      Method = c(
        "Cubic B-spline",
        "m-Harmonic spline"
      ),
      
      MISE = c(
        metric_B$MISE,
        metric_H$MISE
      ),
      
      RMISE = c(
        metric_B$RMISE,
        metric_H$RMISE
      ),
      
      Mean_Bias = c(
        metric_B_point$Mean_Bias,
        metric_H_point$Mean_Bias
      ),
      
      Mean_Absolute_Bias = c(
        metric_B_point$Mean_Absolute_Bias,
        metric_H_point$Mean_Absolute_Bias
      ),
      
      Mean_CV = c(
        mean(CV_B[is.finite(CV_B)]),
        mean(CV_H[is.finite(CV_H)])
      ),
      
      Convergence_Percentage = c(
        convergence_rate_B,
        convergence_rate_H
      ),
      
      Mean_Selected_Lambda = c(
        mean(lambda_B, na.rm = TRUE),
        mean(lambda_H, na.rm = TRUE)
      ),
      
      Mean_Selected_J = c(
        mean(J_selected, na.rm = TRUE),
        J_H
      ),
      
      Mean_Selected_m = c(
        NA,
        mean(m_selected, na.rm = TRUE)
      )
      
    )
    
    
    # 21. POINTWISE PERFORMANCE TABLE
     
    pointwise_results[[counter]] <- rbind(
      
      data.frame(
        Scenario = scenario_names[scenario],
        Sample_Size = n,
        Method = "Cubic B-spline",
        z = eval_grid,
        True_Theta = true_eval,
        Bias = metric_B_point$Bias,
        Variance = metric_B_point$Variance,
        RMSE = metric_B_point$RMSE,
        MCSE = metric_B_point$MCSE
      ),
      
      data.frame(
        Scenario = scenario_names[scenario],
        Sample_Size = n,
        Method = "m-Harmonic spline",
        z = eval_grid,
        True_Theta = true_eval,
        Bias = metric_H_point$Bias,
        Variance = metric_H_point$Variance,
        RMSE = metric_H_point$RMSE,
        MCSE = metric_H_point$MCSE
      )
      
    )
    
   
    # 22. TUNING PARAMETER TABLE
    
    tuning_results[[counter]] <- rbind(
      
      data.frame(
        Scenario = scenario_names[scenario],
        Sample_Size = n,
        Replication = seq_len(B_rep),
        Method = "Cubic B-spline",
        Selected_J = J_selected,
        Selected_m = NA_real_,
        Selected_Lambda = lambda_B,
        CV_Score = CV_B,
        Converged = convergence_B
      ),
      
      data.frame(
        Scenario = scenario_names[scenario],
        Sample_Size = n,
        Replication = seq_len(B_rep),
        Method = "m-Harmonic spline",
        Selected_J = J_H,
        Selected_m = m_selected,
        Selected_Lambda = lambda_H,
        CV_Score = CV_H,
        Converged = convergence_H
      )
      
    )
    
 
    # 23. SAVE INTERMEDIATE RESULTS
    
    if (counter %% 3 == 0) {
      
      saveRDS(
        summary_results,
        "Intermediate_Summary.rds"
      )
      
      saveRDS(
        pointwise_results,
        "Intermediate_Pointwise.rds"
      )
      
      saveRDS(
        tuning_results,
        "Intermediate_Tuning.rds"
      )
    }
    
    cat(
      "\nCompleted:",
      scenario_names[scenario],
      "| n =", n,
      "\n"
    )
    
    counter <- counter + 1
    
  }
}

# 24. COMBINE RESULTS

summary_table <- do.call(
  rbind,
  summary_results
)

pointwise_table <- do.call(
  rbind,
  pointwise_results
)

tuning_table <- do.call(
  rbind,
  tuning_results
)

# 25. DISPLAY RESULTS

cat("\n=\n")
cat("FINAL SUMMARY RESULTS\n")
cat("=\n")

print(summary_table)

cat("\n=\n")
cat("POINTWISE PERFORMANCE RESULTS\n")
cat("=\n")

print(head(pointwise_table, 20))

cat("\n=\n")
cat("TUNING PARAMETER RESULTS\n")
cat("=\n")

print(head(tuning_table, 20))

# 26. SAVE FINAL CSV FILES
write.csv(
  summary_table,
  "Comparative_Simulation_Summary.csv",
  row.names = FALSE
)

write.csv(
  pointwise_table,
  "Comparative_Pointwise_Performance.csv",
  row.names = FALSE
)

write.csv(
  tuning_table,
  "Comparative_Tuning_Parameters.csv",
  row.names = FALSE
)

# 27. SAVE FINAL R OBJECTS
saveRDS(
  list(
    Summary = summary_table,
    Pointwise = pointwise_table,
    Tuning = tuning_table
  ),
  "Complete_Comparative_Simulation.rds"
)

cat("\n=\n")
cat("SIMULATION COMPLETED SUCCESSFULLY\n")
cat("=\n")

