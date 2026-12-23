# Cubic B-spline versus m-harmonic smoothing spline
# Covariate-dependent Lindley distribution


# 1. PACKAGES

library(splines)
library(ggplot2)

set.seed(12345)

# 2. SIMULATION SETTINGS

B <- 1000

sample_sizes <- c(50, 100, 200, 500, 1000, 2000)

scenarios <- c(
  "Constant",
  "Linear increasing",
  "Linear decreasing",
  "Quadratic",
  "Sinusoidal",
  "Trend plus oscillation"
)

grid <- seq(0, 1, length.out = 101)

# Fixed computational configuration
J <- 5
lambda_B <- 0.1
lambda_H <- 0.1

# Representative sample size for curve plot
n_plot <- 500

# Set B <- 20 initially to test the code.
# Use B <- 1000 for final simulation.

# 3. TRUE PARAMETER FUNCTIONS

theta_true <- function(z, scenario) {
  
  switch(as.character(scenario),
         
         "1" = rep(2, length(z)),
         
         "2" = 1.5 + 2*z,
         
         "3" = 3.5 - 2*z,
         
         "4" = 1.5 + 2*(z - 0.5)^2,
         
         "5" = 2 + 0.75*sin(2*pi*z),
         
         "6" = 1.25 + 1.5*z +
           0.75*sin(2*pi*z)
  )
}


# 4. GENERATE LINDELY RANDOM VARIABLES


rLindley <- function(theta) {
  
  n <- length(theta)
  
  component <- runif(n) <= theta/(1 + theta)
  
  x <- numeric(n)
  
  x[component] <- rexp(
    sum(component),
    rate = theta[component]
  )
  
  x[!component] <- rgamma(
    sum(!component),
    shape = 2,
    rate = theta[!component]
  )
  
  x
}


# 5. CONSTRUCT B-SPLINE BASIS

make_basis <- function(z, knots) {
  
  bs(
    z,
    knots = knots,
    degree = 3,
    Boundary.knots = c(0, 1),
    intercept = TRUE
  )
}


# 6. CONSTRUCT BOTH PENALTY MATRICES

make_penalties <- function(knots) {
  
  # Dense grid for numerical integration
  zz <- seq(0, 1, length.out = 501)
  
  X <- make_basis(zz, knots)
  
  Q <- ncol(X)
  
  # B-spline second-order difference penalty
  D2 <- diff(diag(Q), differences = 2)
  
  P_B <- crossprod(D2)
  
  # m-harmonic penalty: m = 2
  h <- zz[2] - zz[1]
  
  D2X <- (
    X[3:501, , drop = FALSE] -
      2*X[2:500, , drop = FALSE] +
      X[1:499, , drop = FALSE]
  ) / h^2
  
  P_H <- crossprod(D2X) * h
  
  # Normalize penalty matrices
  P_B <- P_B / mean(diag(P_B))
  
  P_H <- P_H / mean(diag(P_H))
  
  list(
    B = P_B,
    H = P_H
  )
}


# 7. FAST PENALIZED MAXIMUM LIKELIHOOD ESTIMATION
fit_model <- function(X, y, P, lambda) {
  
  Q <- ncol(X)
  
  objective <- function(alpha) {
    
    eta <- drop(X %*% alpha)
    
    theta <- exp(pmax(pmin(eta, 25), -25))
    
    ll <- sum(
      2*eta -
        log1p(theta) +
        log1p(y) -
        theta*y
    )
    
    penalty <- 0.5*lambda*
      drop(crossprod(alpha, P %*% alpha))
    
    -(ll - penalty)
  }
  
  gradient <- function(alpha) {
    
    eta <- drop(X %*% alpha)
    
    theta <- exp(pmax(pmin(eta, 25), -25))
    
    score <- 2 -
      theta/(1 + theta) -
      y*theta
    
    -drop(
      crossprod(X, score) -
        lambda*P %*% alpha
    )
  }
  
  result <- optim(
    par = rep(log(2), Q),
    fn = objective,
    gr = gradient,
    method = "BFGS",
    control = list(
      maxit = 200,
      reltol = 1e-7
    )
  )
  
  list(
    beta = result$par,
    convergence = result$convergence
  )
}

# 8. PREDICTION

predict_model <- function(fit, z, knots) {
  
  Xnew <- make_basis(z, knots)
  
  eta <- drop(Xnew %*% fit$beta)
  
  exp(pmax(pmin(eta, 25), -25))
}

# 9. INTEGRATED SQUARED ERROR

calculate_ISE <- function(estimate, truth, grid) {
  
  error2 <- (estimate - truth)^2
  
  sum(
    diff(grid) *
      (error2[-length(error2)] +
         error2[-1]) / 2
  )
}

# 10. MONTE CARLO SIMULATION

results <- data.frame()

curve_data <- data.frame()

for (s in 1:6) {
  
  cat("\nSCENARIO:", scenarios[s], "\n")
  
  for (n in sample_sizes) {
    
    cat("Sample size:", n, "\n")
    
    # Storage
    ISE_B <- numeric(B)
    ISE_H <- numeric(B)
    
    curve_B <- matrix(
      NA_real_, B, length(grid)
    )
    
    curve_H <- matrix(
      NA_real_, B, length(grid)
    )
    
    # True parameter function
    truth <- theta_true(grid, s)
    
    for (b in 1:B) {
      
      # Generate observations
      z <- runif(n)
      
      theta <- theta_true(z, s)
      
      y <- rLindley(theta)
      
      # Empirical quantile knots
      knots <- as.numeric(
        quantile(
          z,
          probs = seq(
            0, 1,
            length.out = J + 2
          )[-c(1, J + 2)]
        )
      )
      
      knots <- sort(unique(knots))
      
      # Basis matrix
      X <- make_basis(z, knots)
      
      # Penalty matrices
      penalties <- make_penalties(knots)
      
      # Cubic B-spline estimation
      fit_B <- fit_model(
        X, y,
        penalties$B,
        lambda_B
      )
      
      # m-harmonic spline estimation
      fit_H <- fit_model(
        X, y,
        penalties$H,
        lambda_H
      )
      
      # Estimated parameter functions
      theta_B <- predict_model(
        fit_B, grid, knots
      )
      
      theta_H <- predict_model(
        fit_H, grid, knots
      )
      
      # Integrated squared errors
      ISE_B[b] <- calculate_ISE(
        theta_B, truth, grid
      )
      
      ISE_H[b] <- calculate_ISE(
        theta_H, truth, grid
      )
      
      # Store estimated curves
      curve_B[b, ] <- theta_B
      
      curve_H[b, ] <- theta_H
      
    }
    
    # MISE and RMISE
    MISE_B <- mean(ISE_B)
    MISE_H <- mean(ISE_H)
    
    RMISE_B <- sqrt(MISE_B)
    RMISE_H <- sqrt(MISE_H)
    
    # Mean absolute pointwise bias
    mean_bias_B <- mean(
      colMeans(curve_B) - truth
    )
    
    mean_bias_H <- mean(
      colMeans(curve_H) - truth
    )
    
    MAB_B <- mean(
      abs(colMeans(curve_B) - truth)
    )
    
    MAB_H <- mean(
      abs(colMeans(curve_H) - truth)
    )
    
    # Store results
    results <- rbind(
      results,
      
      data.frame(
        Scenario = scenarios[s],
        n = n,
        Method = "Cubic B-spline",
        MISE = MISE_B,
        RMISE = RMISE_B,
        Mean_Bias = mean_bias_B,
        MAB = MAB_B
      ),
      
      data.frame(
        Scenario = scenarios[s],
        n = n,
        Method = "m-harmonic spline",
        MISE = MISE_H,
        RMISE = RMISE_H,
        Mean_Bias = mean_bias_H,
        MAB = MAB_H
      )
    )
    
    # Save average fitted curves at n = 500
    if (n == n_plot) {
      
      curve_data <- rbind(
        curve_data,
        
        data.frame(
          Scenario = scenarios[s],
          z = grid,
          True = truth,
          Estimated = colMeans(curve_B),
          Method = "Cubic B-spline"
        ),
        
        data.frame(
          Scenario = scenarios[s],
          z = grid,
          True = truth,
          Estimated = colMeans(curve_H),
          Method = "m-harmonic spline"
        )
      )
    }
    
    cat(
      "Completed:", scenarios[s],
      "| n =", n,
      "| MISE B =", round(MISE_B, 5),
      "| MISE H =", round(MISE_H, 5),
      "\n"
    )
  }
}

# 11. SAVE NUMERICAL RESULTS

write.csv(
  results,
  "Spline_Simulation_Results.csv",
  row.names = FALSE
)

write.csv(
  curve_data,
  "Spline_Estimated_Curves.csv",
  row.names = FALSE
)

# 12. FIGURE 1: TRUE VERSUS ESTIMATED CURVES

p1 <- ggplot(
  curve_data,
  aes(x = z)
) +
  
  geom_line(
    aes(y = True, colour = "True function"),
    linewidth = 0.9
  ) +
  
  geom_line(
    aes(
      y = Estimated,
      colour = Method,
      linetype = Method
    ),
    linewidth = 0.8
  ) +
  
  facet_wrap(
    ~Scenario,
    scales = "free_y",
    ncol = 2
  ) +
  
  scale_colour_manual(
    values = c(
      "True function" = "black",
      "Cubic B-spline" = "blue",
      "m-harmonic spline" = "red"
    )
  ) +
  
  scale_linetype_manual(
    values = c(
      "Cubic B-spline" = "dashed",
      "m-harmonic spline" = "dotted"
    )
  ) +
  
  labs(
    title = "",
    subtitle = paste(""),
    x = "Covariate (z)",
    y = expression(theta(z)),
    colour = "Method",
    linetype = "Method"
  ) +
  
  theme_bw(base_size = 11) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    strip.text = element_text(
      face = "bold"
    ),
    legend.position = "bottom"
  )

print(p1)

ggsave(
  "Figure_1_Parameter_Curves.png",
  p1,
  width = 10,
  height = 9,
  dpi = 300
)


# 13. FIGURE 2: MISE VERSUS SAMPLE SIZE
p2 <- ggplot(
  results,
  aes(
    x = n,
    y = MISE,
    colour = Method,
    group = Method
  )
) +
  
  geom_line(linewidth = 0.9) +
  
  geom_point(size = 2) +
  
  facet_wrap(
    ~Scenario,
    scales = "free_y",
    ncol = 2
  ) +
  
  scale_x_continuous(
    breaks = sample_sizes
  ) +
  
  scale_colour_manual(
    values = c(
      "Cubic B-spline" = "blue",
      "m-harmonic spline" = "red"
    )
  ) +
  
  labs(
    title = " ",
    x = "Sample size (n)",
    y = "Mean Integrated Squared Error",
    colour = "Method"
  ) +
  
  theme_bw(base_size = 11) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    strip.text = element_text(
      face = "bold"
    ),
    legend.position = "bottom"
  )

print(p2)

ggsave(
  "Figure_2_MISE.png",
  p2,
  width = 10,
  height = 9,
  dpi = 300
)


# 14. FIGURE 3: RMISE VERSUS SAMPLE SIZE


p3 <- ggplot(
  results,
  aes(
    x = n,
    y = RMISE,
    colour = Method,
    group = Method
  )
) +
  
  geom_line(linewidth = 0.9) +
  
  geom_point(size = 2) +
  
  facet_wrap(
    ~Scenario,
    scales = "free_y",
    ncol = 2
  ) +
  
  scale_x_continuous(
    breaks = sample_sizes
  ) +
  
  scale_colour_manual(
    values = c(
      "Cubic B-spline" = "blue",
      "m-harmonic spline" = "red"
    )
  ) +
  
  labs(
    title = " ",
    x = "Sample size (n)",
    y = "Root Mean Integrated Squared Error",
    colour = "Method"
  ) +
  
  theme_bw(base_size = 11) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    strip.text = element_text(
      face = "bold"
    ),
    legend.position = "bottom"
  )

print(p3)

ggsave(
  "Figure_3_RMISE.png",
  p3,
  width = 10,
  height = 9,
  dpi = 300
)


# 15. DISPLAY FINAL RESULTS
print(results)

cat("\nSIMULATION COMPLETED SUCCESSFULLY\n")

cat("\nFiles generated:\n")

cat("1. Spline_Simulation_Results.csv\n")
cat("2. Spline_Estimated_Curves.csv\n")
cat("3. Figure_1_Parameter_Curves.png\n")
cat("4. Figure_2_MISE.png\n")
cat("5. Figure_3_RMISE.png\n")

