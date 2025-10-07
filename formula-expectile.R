## Define function to generate W matrix
W_born <- function(τ, X, Y, β) {
  # First generate a diagonal matrix
  W <- diag(length(Y))
  # Fitted values vector
  Y_pre <- X %*% β
  # Residual vector, δ[i] represents the residual of the i-th data point
  δ <- Y - Y_pre
  for (j in 1:length(δ)) {
    W[j, j] <- ifelse(δ[j] < 0, 1 - τ, τ)
  }
  return(W)
}

# Modified dir_solve function that accepts formula, tau and data parameters
dir_solve <- function(formula, tau, data, tol = 1e-8, max_iter = 1000) {
  # Extract model matrices
  mf <- model.frame(formula, data)
  X <- model.matrix(formula, mf)
  Y <- model.response(mf)
  
  # Check tau validity
  if(tau <= 0 || tau >= 1) {
    stop("tau must be between 0 and 1")
  }
  
  # Set initial coefficient vector
  β_fixed <- rep(0, ncol(X))
  
  # Call original algorithm
  W <- W_born(tau, X, Y, β_fixed)
  β_iter <- β_fixed
  
  # Iterative solution
  for (i in 1:max_iter) {
    β0 <- β_iter
    β_iter <- solve(t(X) %*% W %*% X) %*% (t(X) %*% W %*% Y) 
    β_fixed <- β_iter
    W <- W_born(tau, X, Y, β_iter)
    diff_norm <- sqrt(sum((β_iter - β0)^2))
    
    if (diff_norm < tol) {
      break
    }
  }
  
  if (i == max_iter && diff_norm >= tol) {
    warning("Maximum iterations reached without convergence")
  }
  
  # Calculate fitted values and residuals
  fitted_values <- X %*% β_iter
  residuals <- Y - fitted_values
  
  # Calculate covariance matrix
  # First calculate kernel density function of residuals
  h <- 1.364 * sd(residuals) * (length(residuals))^(-1/5)  # Silverman's rule
  kernel_weights <- as.numeric(abs(residuals) < h) / (2 * h)
  
  # Calculate covariance matrix for expectile regression
  J_matrix <- t(kernel_weights * X) %*% X / length(Y)
  S_matrix <- tau * (1 - tau) * t(X) %*% X / length(Y)
  cov_matrix <- solve(J_matrix) %*% S_matrix %*% solve(J_matrix) / length(Y)
  
  # Calculate standard errors
  se <- sqrt(diag(cov_matrix))
  
  # Create result object with only necessary components
  result <- list()
  result$coefficients <- β_iter
  names(result$coefficients) <- colnames(X)
  result$cov <- cov_matrix
  result$se <- se
  result$residuals <- residuals
  result$fitted.values <- fitted_values
  
  # Keep minimal necessary metadata
  result$tau <- tau
  result$formula <- formula
  result$iterations <- i
  result$converged <- (diff_norm < tol)
  
  # These matrices are used by summary.expectreg
  result$J_matrix <- J_matrix
  result$S_matrix <- S_matrix
  
  # Remove if not needed by any calling function
  # result$call <- match.call()  
  # result$method <- "expectile"
  
  # Set class attributes - critical for method dispatch
  class(result) <- c("expectreg", "rq")
  
  return(result)
}

# Add print method to display results
# print.expectreg <- function(x, ...) {
#   cat("\nExpectile Regression\n")
#   cat("\nExpectile Level:", x$tau, "\n")
#   cat("\nFormula:", deparse(x$formula), "\n\n")
#   
#   coef_table <- cbind(x$coefficients, x$se, 
#                       x$coefficients/x$se, 
#                       2 * (1 - pnorm(abs(x$coefficients/x$se))))
#   dimnames(coef_table) <- list(names(x$coefficients), 
#                                c("Coefficient", "Std. Error", "t value", "Pr(>|t|)"))
#   
#   print(coef_table, digits = 4)
#   
#   cat("\nConvergence Status:", ifelse(x$converged, "Converged", "Not Converged"), 
#       ", Number of Iterations:", x$iterations, "\n")
# }
# 
# # Add summary method
summary.expectreg <- function(object, ...) {
  # Create result object similar to summary.rq
  result <- list()
  result$coefficients <- cbind(object$coefficients,
                               object$se,
                               object$coefficients/object$se,
                               2 * (1 - pnorm(abs(object$coefficients/object$se))))
  dimnames(result$coefficients) <- list(names(object$coefficients),
                                        c("Value", "Std. Error", "t value", "Pr(>|t|)"))
  result$tau <- object$tau
  result$formula <- object$formula
  result$iterations <- object$iterations
  result$converged <- object$converged
  result$cov <- object$cov
  result$method <- "expectile"
  
  class(result) <- "summary.expectreg"
  return(result)
}

# Add summary print method
# print.summary.expectreg <- function(x, ...) {
#   cat("\nExpectile Regression Summary\n")
#   cat("\nExpectile Level:", x$tau, "\n")
#   cat("\nFormula:", deparse(x$formula), "\n\n")
#   
#   cat("Coefficients:\n")
#   printCoefmat(x$coefficients, P.values = TRUE, has.Pvalue = TRUE)
#   
#   cat("\nConvergence Status:", ifelse(x$converged, "Converged", "Not Converged"), 
#       ", Number of Iterations:", x$iterations, "\n")
# }

# Test code
# library(quantreg)  # For comparison
# 
# # Create example data
# set.seed(123)
# n <- 100
# x1 <- rnorm(n)
# x2 <- rnorm(n)
# y <- 2 + 1*x1 + 2*x2 + rt(n, df=3)
# data <- data.frame(y=y, x1=x1, x2=x2)
# 
# # Use modified expectile regression function
# expect_fit <- dir_solve(y ~ x1 + x2, tau=0.75, data=data)
# 
# # View results
# expect_fit
# summary(expect_fit)
# 
# # Compare with quantile regression
# qr_fit <- rq(y ~ x1 + x2, tau=0.75, data=data)
# summary(qr_fit)