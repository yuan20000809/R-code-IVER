# Clear environment
# rm(list = ls())
# gc()

library(expectreg)

generate_sqar_data <- function(n, w_type = "rook", dist_type = "normal") {
  # Parameters:
  # n: Sample size
  # w_type: Type of weight matrix ("rook" or "group")
  # dist_type: Type of error distribution ("normal", "t3", "chi3")
  
  # Generate x variables
  x0 <- rnorm(n)
  X <- cbind(1, x0)
  
  # Generate random variables vn,i from U(0,1)
  v <- runif(n)
  
  # Generate spatial weight matrix
  if(w_type == "rook") {
    # Rook contiguity: Randomly generate n integers, arrange into 5 rows, create adjacency matrix based on rook's move
    n_rows <- 5
    n_cols <- ceiling(n/n_rows)
    positions <- sample(1:n, n)  # Randomly arrange positions
    
    # Create adjacency matrix
    W <- matrix(0, n, n)
    for(i in 1:n) {
      row_i <- ceiling(i/n_cols)
      col_i <- i %% n_cols
      if(col_i == 0) col_i <- n_cols
      
      # Add top, bottom, left, right neighbors
      # Top neighbor
      if(row_i > 1) {
        neighbor <- i - n_cols
        if(neighbor > 0 && neighbor <= n) W[i, neighbor] <- 1
      }
      # Bottom neighbor
      if(row_i < n_rows) {
        neighbor <- i + n_cols
        if(neighbor > 0 && neighbor <= n) W[i, neighbor] <- 1
      }
      # Left neighbor
      if(col_i > 1) {
        neighbor <- i - 1
        if(neighbor > 0 && neighbor <= n) W[i, neighbor] <- 1
      }
      # Right neighbor
      if(col_i < n_cols) {
        neighbor <- i + 1
        if(neighbor > 0 && neighbor <= n) W[i, neighbor] <- 1
      }
    }
  } else {
    # Large group interaction
    R <- floor(n^0.6)  # Number of groups
    m <- n/R           # Average group size
    
    # Generate group sizes
    group_sizes <- round(runif(R, m/2, 3*m/2))
    group_sizes <- round(group_sizes * (n/sum(group_sizes)))  # Adjust to ensure total is n
    
    # Create interaction matrix between groups
    W <- matrix(0, n, n)
    current_pos <- 1
    for(r in 1:R) {
      group_size <- group_sizes[r]
      group_indices <- current_pos:(current_pos + group_size - 1)
      # All members within the group are connected
      for(i in group_indices) {
        for(j in group_indices) {
          if(i != j && i <= n && j <= n) W[i,j] <- 1
        }
      }
      current_pos <- current_pos + group_size
    }
  }
  
  # Row standardization
  W <- W/rowSums(W)
  W[is.na(W)] <- 0  # Handle possible NA values
  
  # Calculate quantiles based on different distribution types
  Fn_inv <- switch(dist_type,
                   "normal" = enorm(v),
                   "t3" = et(v, df = 3) / sqrt(3),
                   "chi3" = (echisq(v, df = 3) - 3) / sqrt(6))  # Corrected to "chi3"
  
  # Directly calculate lambda values
  # lambda_values <- 0.5 + 0.1 * Fn_inv
  # lambda_values <- 0.1 + 0.1 * Fn_inv
  lambda_values <- 0.9 + 0.1 * Fn_inv
  
  # Directly calculate beta values
  beta1_values <- 2.0 + 0.5 * Fn_inv
  beta2_values <- 1.0 + 0.5 * Fn_inv
  beta_values <- cbind(beta1_values, beta2_values)
  
  # Solve for Y using matrix inversion
  Lambda <- diag(lambda_values)
  I_n <- diag(n)
  
  # Calculate Xbeta
  Xbeta <- numeric(n)
  for(i in 1:n) {
    Xbeta[i] <- X[i,] %*% beta_values[i,]
  }
  
  # Solve for Y
  Y <- solve(I_n - Lambda %*% W) %*% Xbeta
  # Y 和 XBETA重新估计
  
  # Store parameters for specific tau values
  specific_taus <- c(0.25, 0.5, 0.75)
  lambda_taus <- numeric(length(specific_taus))
  beta1_taus <- numeric(length(specific_taus))
  beta2_taus <- numeric(length(specific_taus))
  
  for(i in 1:length(specific_taus)) {
    tau <- specific_taus[i]
    
    # Calculate quantile for specific tau value
    tau_Fn_inv <- switch(dist_type,
                         "normal" = enorm(tau),
                         "t3" = et(tau, df = 3) / sqrt(3),
                         "chi3" = (echisq(tau, df = 3) - 3) / sqrt(6))  # Corrected to "chi3"
    
    # Calculate parameters for specific tau value
    # lambda_taus[i] <- 0.5 + 0.1 * tau_Fn_inv
    # lambda_taus[i] <- 0.1 + 0.1 * tau_Fn_inv
    lambda_taus[i] <- 0.9 + 0.1 * tau_Fn_inv
    
    # Directly calculate beta parameters, no need to create beta_tau array
    beta1_taus[i] <- 2.0 + 0.5 * tau_Fn_inv
    beta2_taus[i] <- 1.0 + 0.5 * tau_Fn_inv
  }
  
  # Return result list - Move return outside the loop
  return(list(
    Y = Y,
    X = X,
    W = W,
    lambda = lambda_values,
    beta = beta_values,
    v = v,
    dist_type = dist_type,  # Return distribution type for verification
    specific_taus = specific_taus,
    lambda_taus = lambda_taus,
    beta1_taus = beta1_taus,
    beta2_taus = beta2_taus
  ))
}

# Modified function - Only print parameter table, no plotting
display_data_and_params <- function(data_result, plot_title = NULL) {
  # Extract data
  specific_taus <- data_result$specific_taus
  lambda_taus <- data_result$lambda_taus
  beta1_taus <- data_result$beta1_taus
  beta2_taus <- data_result$beta2_taus
  dist_type <- data_result$dist_type
  
  # Create parameter table
  params_table <- data.frame(
    tau = specific_taus,
    lambda = round(lambda_taus, 4),
    beta1 = round(beta1_taus, 4),
    beta2 = round(beta2_taus, 4)
  )
  
  # Print parameter table
  cat("\n====== True Parameter Values for Specific Quantiles =======\n")
  if(!is.null(plot_title)) {
    cat("Data Type:", plot_title, "\n")
  }
  cat("Distribution Type:", dist_type, "\n\n")
  print(params_table)
  cat("====================================\n")
  
  return(invisible(params_table))
}

# # Example usage
set.seed(123)  # Set random seed for reproducibility
n <- 100  # Sample size

# Generate data with three different distributions
normal_data <- generate_sqar_data(n, w_type = "rook", dist_type = "normal")
t3_data <- generate_sqar_data(n, w_type = "rook", dist_type = "t3")
chi3_data <- generate_sqar_data(n, w_type = "rook", dist_type = "chi3")

# Display data and parameters for three different distributions - Only print parameter tables
display_data_and_params(normal_data, "Normal Distribution")
display_data_and_params(t3_data, "t Distribution (df=3)")
display_data_and_params(chi3_data, "Chi-Square Distribution (df=3)")