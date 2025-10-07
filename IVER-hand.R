library(Formula)
source("formula-expectile.R")

iver <- function(formula, taus=0.5, data, grid){
  formula <- Formula(formula)
  if(length(formula)[2] < 3){
    stop("If there's no control variable, specify the model like y ~ d | z | 1")
  }
  
  # Check if taus has appropriate range
  eps <- .Machine$double.eps ^ (2/3)
  if (length(taus) > 1){
    if (any(taus < 0) || any(taus > 1))
      stop("invalid taus:  taus should be >= 0 and <= 1")
  }
  if (any(taus == 0)) taus[taus == 0] <- eps
  if (any(taus == 1)) taus[taus == 1] <- 1 - eps
  
  # By default, we use D projection on (X,Z) as instrument
  # Add the instruments to the data and update the formula respectively
  XZ <- formula(formula, lhs = 1, rhs = c(2,3), collapse = TRUE)
  XZ <- model.matrix(XZ, data)
  D  <- update(formula(formula, lhs = 1, rhs = 1), . ~ . - 1)
  D  <- model.matrix(D, data)
  
  D_hat <- D
  for (i in 1:dim(D)[2]){
    beta <- solve(crossprod(XZ), crossprod(XZ, D[,i]))
    D_hat[,i] <- XZ %*% beta
  }
  
  if (any(grepl(".iver_dhat", colnames(data)))){
    stop("No names of variables in the data set should include .iver_dhat")
  }
  dhat_formula <- c("~")
  
  copy_data <- data.frame(data)  # 使用data.frame()确保创建副本
  for (i in 1:dim(D)[2]){
    data[,paste(".iver_dhat", i, sep="")] <- D_hat[,i]
    dhat_formula <- cbind(dhat_formula, paste(".iver_dhat", i, sep=""))
    if (i < dim(D)[2]) dhat_formula <- cbind(dhat_formula, "+")
  }
  
  dhat_formula <- formula(paste(dhat_formula, collapse=""))
  
  iqr_formula <- as.Formula(formula(formula, lhs=1, rhs=1),
                            dhat_formula, formula(formula, lhs=0, rhs=3))
  
  # Define variables to store coef estimates and names
  coef <- list()
  
  endg_varnames <- formula(iqr_formula, lhs = 1, rhs = 1)
  endg_varnames <- update(endg_varnames, .~.-1)
  inst_varnames <- formula(iqr_formula, lhs = 1, rhs = 2)
  inst_varnames <- update(inst_varnames, .~.-1)
  exog_varnames <- formula(iqr_formula, lhs = 1, rhs = 3)
  
  D <- model.matrix(endg_varnames, data)
  PHI <- model.matrix(inst_varnames, data)
  X <- model.matrix(exog_varnames, data)
  
  coef$endg_var <- matrix(NA_real_, ncol(D), length(taus))
  coef$inst_var <- matrix(NA_real_, ncol(PHI), length(taus))
  coef$exog_var <- matrix(NA_real_, ncol(X), length(taus))
  
  if (ncol(D) != ncol(PHI)){
    warning("Shouldn't ncol(D) always equal ncol(PHI)?")
  }
  
  # Check the provided grid has appropriate dim
  if (ncol(D) == 1) {
    if (!is.vector(grid)) {
      stop("Dimension of the grid does not match the numbers of endogenous variables. Grid should be a vector for dim(D) = 1")
    }
  } else if (ncol(D) == 2) { # Grid search on a square when dim(D) == 2
    if (!is.list(grid))
      stop("Dimension of the grid does not match the number of endogenous variables. Grid should be a matrix with 2 rows for dim(D) == 2")
  } else if (ncol(D) >= 2) {
    stop("Complexity grows exponentially in the number of endogenous variables. This version only deals with cases when dim(D) <= 2")
  }
  
  fitted <- matrix(NA_real_, nrow(X), length(taus))
  residuals <- matrix(NA_real_, nrow(X), length(taus))
  if (!is.list(grid)){
    grid_value <- matrix(NA_real_, length(grid), length(taus))
  } else {
    grid_value <- array(NA_real_, dim = c(length(grid[[1]]), length(grid[[2]]), length(taus)))
  }
  error_tau_flag <- rep(TRUE, length(taus))
  
  for (i in 1:length(taus)) {
    # cat("Processing tau =", taus[i], "\n")
    iver_est <- iver.fit.iqr(iqr_formula, tau = taus[i], data, grid)
    
    if (!is.null(iver_est) && is.list(iver_est)){
      # 确保数值类型
      coef$endg_var[,i] <- as.numeric(iver_est$coef_endg_var)
      coef$inst_var[,i] <- as.numeric(iver_est$coef_inst_var)
      coef$exog_var[,i] <- as.numeric(iver_est$coef_exog_var)
      
      # Name labeling
      rownames(coef$endg_var) <- names(iver_est$coef_endg_var)
      rownames(coef$inst_var) <- names(iver_est$coef_inst_var)
      rownames(coef$exog_var) <- names(iver_est$coef_exog_var)
      
      residuals[,i] <- as.numeric(iver_est$residuals)
      fitted[,i] <- as.numeric(iver_est$fitted)
      
      if (!is.list(grid)){
        grid_value[,i] <- iver_est$grid_value
      } else {
        grid_value[,,i] <- iver_est$grid_value
      }
      error_tau_flag[i] <- FALSE
    } else {
      cat("Estimation failed for tau =", taus[i], "\n")
      # 保持NA值
    }
  }
  
  # Column names
  taulabs <- paste("tau=", format(round(taus, 3)))
  colnames(coef$endg_var) <- colnames(coef$inst_var) <- colnames(coef$exog_var) <- taulabs
  
  # Preparing for standard errors
  fit <- list()
  class(fit) <- "iver"
  fit$coef <- coef
  fit$fitted <- fitted
  fit$residuals <- residuals
  fit$formula <- formula
  fit$taus <- taus
  fit$error_tau_flag <- error_tau_flag
  fit$data <- data
  fit$dim_d_d_k <- c(ncol(D), ncol(D), ncol(X))
  fit$n <- nrow(X)
  fit$obj_fcn <- grid_value
  fit$grid <- grid
  fit$copy_data <- copy_data
  PSI <- cbind(PHI, X)
  DX <- cbind(D, X)
  
  fit$DX <- DX
  fit$PSI <- PSI
  
  return(fit)
}

iver.fit.iqr <- function(iqr_formula, tau, data, grid){
  # Grid Search
  objFcn <- GetObjFcn(iqr_formula, tau, data)
  grid_search <- GridSearch(objFcn, tau, grid)
  coef_endg_var <- grid_search$coef_endg_var
  grid_value <- grid_search$grid_value
  
  # 检查是否全为Inf或NA
  if (all(is.infinite(grid_value)) || all(is.na(grid_value))) {
    cat("All grid values are invalid (Inf or NA), estimation failed\n")
    return(NULL)
  }
  
  # reg again to get theta = (beta,gamma) and residuals
  inv_formula <- formula(iqr_formula, lhs=1, rhs=c(2,3), collapse=TRUE)
  response_varname <- as.character(inv_formula[[2]])
  
  Y <- c(data[[response_varname]])
  
  D <- formula(iqr_formula, lhs = 1, rhs = 1)
  D <- update(D, .~.-1)
  D <- model.matrix(D, data)
  names(coef_endg_var) <- colnames(D)
  
  X <- formula(iqr_formula, lhs = 1, rhs = 3)
  X <- model.matrix(X, data)
  
  dim_inst_var <- formula(iqr_formula, lhs = 1, rhs = 2)
  dim_inst_var <- update(dim_inst_var, .~.-1)
  dim_inst_var <- ncol(model.matrix(dim_inst_var, data))
  
  # 创建数据副本以避免修改原始数据 --- 修改
  temp_data <- data.frame(data)
  temp_data[[response_varname]] <- Y - D %*% coef_endg_var
  # data[[response_varname]] <- Y - D %*% coef_endg_var
  
  fit_eq <- tryCatch(
    withCallingHandlers(
      dir_solve(inv_formula, tau, temp_data),
      dir_solve(inv_formula, tau, data),
      warning = Suppress_Sol_not_Unique
    ),
    error = function(e){
      cat("ERROR:", conditionMessage(e), "\n")
      cat(paste("Singular Design Matrix for whole grid", tau), "\n")
      cat(paste("This occurs at tau=", tau), "\n")
      return(NULL)
    }
  )
  
  # 检查fit_eq是否有效
  if (is.null(fit_eq)) {
    cat("dir_solve returned NULL\n")
    return(NULL)
  }
  
  # 确认class属性
  fit_eq_class <- class(fit_eq)
  if (!is.null(fit_eq_class)) {
    has_valid_class <- any(grepl("expectreg", fit_eq_class))
    if (!has_valid_class) {
      cat("fit_eq does not have expectreg or class\n")
      return(NULL)
    }
  } else {
    cat("fit_eq has no class attribute\n")
    return(NULL)
  }
  
  # 确认coefficients存在
  if (is.null(fit_eq$coefficients) || length(fit_eq$coefficients) < 2) {
    cat("fit_eq$coefficients is null or too short\n")
    return(NULL)
  }
  
  # 提取系数
  if(length(fit_eq$coefficients) >= (2 + dim_inst_var)){
    coef_exog_var <- c(fit_eq$coefficients[1], fit_eq$coefficients[(2 + dim_inst_var):length(fit_eq$coefficients)])
  } else {
    coef_exog_var <- c(fit_eq$coefficients[1])
  }
  
  coef_inst_var <- fit_eq$coefficients[2:(2 + dim_inst_var - 1)]
  
  # 计算拟合值和残差
  fitted <- as.numeric(D %*% coef_endg_var + X %*% coef_exog_var)
  residuals <- as.numeric(Y - fitted)
  
  return(list(coef_endg_var = coef_endg_var, 
              coef_exog_var = coef_exog_var,
              coef_inst_var = coef_inst_var, 
              fitted = fitted, 
              residuals = residuals,
              grid_value = grid_value))
}

GetObjFcn <- function(iqr_formula, taus, data) {
  
  inv_formula <- formula(iqr_formula, lhs=1, rhs=c(2,3), collapse=TRUE)
  response_varname <- as.character(inv_formula[[2]])
  
  Y <- c(data[[response_varname]])
  
  D <- formula(iqr_formula, lhs = 1, rhs = 1)
  D <- update(D, .~.-1)
  D <- model.matrix(D, data)
  
  dim_inst_var <- formula(iqr_formula, lhs = 1, rhs = 2)
  dim_inst_var <- update(dim_inst_var, .~.-1)
  dim_inst_var <- ncol(model.matrix(dim_inst_var, data))
  
  objFcn <- function(tau, alpha){
    #cat("Evaluating at tau =", tau, ", alpha =", paste(alpha, collapse=", "), "\n")
    
    # 创建数据副本
    temp_data <- data.frame(data)
    temp_data[[response_varname]] <- Y - D %*% alpha
    # data[[response_varname]] <- Y - D %*% alpha
    
    # 尝试使用dir_solve
    eq_fit <- tryCatch(
      withCallingHandlers(
        dir_solve(inv_formula, tau, temp_data),
        warning = Suppress_Sol_not_Unique
      ),
      error = function(e){
        cat("ERROR:", conditionMessage(e), "\n")
        cat(paste("This occurs at tau=", tau,
                  "when evaluating grid value alpha=", paste(alpha, collapse=", ")), "\n")
        return(NULL)
      }
    )
    
    # 检查eq_fit是否有效
    if (is.null(eq_fit)) {
      cat("eq_fit is NULL\n")
      return(Inf)
    }
    
    # 确认class属性
    eq_fit_class <- class(eq_fit)
    if (!is.null(eq_fit_class)) {
      has_valid_class <- any(grepl("expectreg", eq_fit_class))
      if (!has_valid_class) {
        cat("eq_fit does not have expectreg class\n")
        return(Inf)
      }
    } else {
      cat("eq_fit has no class attribute\n")
      return(Inf)
    }
    
    # 检查系数
    if (is.null(eq_fit$coefficients) || length(eq_fit$coefficients) < (2 + dim_inst_var - 1)) {
      cat("Not enough coefficients in eq_fit\n")
      return(Inf)
    }
    
    # 尝试计算Wald统计量
    tryCatch({
      gamma <- eq_fit$coefficients[2:(2 + dim_inst_var - 1)]
      
      # 获取协方差矩阵
      sum_result <- summary.expectreg(eq_fit, covariance = TRUE)
      if (is.null(sum_result) || is.null(sum_result$cov)) {
        cat("Covariance matrix is NULL\n")
        return(Inf)
      }
      
      # 检查协方差矩阵尺寸
      if (nrow(sum_result$cov) < (2 + dim_inst_var - 1) || 
          ncol(sum_result$cov) < (2 + dim_inst_var - 1)) {
        cat("Covariance matrix too small\n")
        return(Inf)
      }
      
      cov_mat <- sum_result$cov[2:(2 + dim_inst_var - 1), 2:(2 + dim_inst_var - 1)]
      
      # 检查矩阵是否可逆
      if (inherits(try(solve(cov_mat), silent=TRUE), "try-error")) {
        cat("Singular covariance matrix\n")
        return(Inf)
      }
      
      wald_stat <- t(gamma) %*% solve(cov_mat) %*% gamma
      #cat("Wald stat:", wald_stat, "\n")
      return(as.numeric(wald_stat))
    }, error = function(e) {
      cat("ERROR in Wald calculation:", conditionMessage(e), "\n")
      return(Inf)
    })
  }
  return(objFcn)
}

GridSearch <- function(objFcn, tau, grid){
  if (!is.list(grid)) {
    grid_value <- rep(NA_real_, length(grid))
    for (i in 1:length(grid)) {
      grid_value[i] <- objFcn(tau, grid[i])
    }
    
    print(paste("grid length:", length(grid)))
    print(paste("grid_value length:", length(grid_value)))
    
    # 检查是否全为Inf或NA
    if (all(is.infinite(grid_value)) || all(is.na(grid_value))) {
      cat("Warning: All grid values are Inf or NA\n")
      return(list(coef_endg_var = NA_real_, grid_value = grid_value))
    }
    
    # 查找最小值
    min_idx <- which.min(abs(grid_value))
    print(paste("which.min result:", min_idx))
    
    output <- list()
    output$coef_endg_var <- grid[min_idx]
    output$grid_value <- grid_value
    return(output)
  } else if (is.list(grid)) {
    grid_value <- matrix(NA_real_, length(grid[[1]]), length(grid[[2]]))
    for (i in 1:length(grid[[1]])) {
      for (j in 1:length(grid[[2]])) {
        alpha <- c(grid[[1]][i], grid[[2]][j])
        grid_value[i,j] <- objFcn(tau, alpha)
      }
    }
    
    print(paste("grid[[1]] length:", length(grid[[1]])))
    print(paste("grid[[2]] length:", length(grid[[2]])))
    
    # 检查是否全为Inf或NA
    if (all(is.infinite(grid_value)) || all(is.na(grid_value))) {
      cat("Warning: All grid values are Inf or NA\n")
      return(list(coef_endg_var = c(NA_real_, NA_real_), grid_value = grid_value))
    }
    
    # 查找最小值
    idx <- which.min(abs(grid_value))
    print(paste("which.min result:", idx))
    
    row_idx <- idx %% length(grid[[1]])
    if (row_idx == 0) row_idx <- length(grid[[1]])
    col_idx <- (idx - row_idx) / length(grid[[1]]) + 1
    
    output <- list()
    output$coef_endg_var <- c(grid[[1]][row_idx], grid[[2]][col_idx])
    output$grid_value <- grid_value
    return(output)
  }
}

Suppress_Sol_not_Unique <- function(w) {
  if(any(grepl("Solution may be nonunique", w))) invokeRestart("muffleWarning")
}

# 添加必要的summary.expectreg函数（确保与formula-expectile.R中的定义一致）
if (!exists("summary.expectreg")) {
  summary.expectreg <- function(object, ..., se = "ker", covariance = FALSE) {
    # 检查输入对象
    if (is.null(object) || !is.list(object)) {
      cat("Invalid object passed to summary.expectreg\n")
      return(NULL)
    }
    
    # 检查必要的元素
    if (is.null(object$coefficients) || is.null(object$se)) {
      cat("Object missing coefficients or standard errors\n")
      return(NULL)
    }
    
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
    
    # 总是返回协方差矩阵
    result$cov <- object$cov
    
    result$method <- "expectile"
    
    class(result) <- "summary.expectreg"
    return(result)
  }
}

# 创建打印和绘图函数
print.iver <- function(x, ...) {
  cat("\nInstrumental Variable Expectile Regression\n")
  cat("\nFormula:", deparse(x$formula), "\n\n")
  
  # 打印系数表
  cat("Endogenous Variable Coefficients:\n")
  print(x$coef$endg_var, digits = 4)
  
  cat("\nInstrument Variable Coefficients:\n")
  print(x$coef$inst_var, digits = 4)
  
  cat("\nExogenous Variable Coefficients:\n")
  print(x$coef$exog_var, digits = 4)
  
  cat("\nNumber of observations:", x$n, "\n")
  cat("Error flags:", sum(x$error_tau_flag), "out of", length(x$taus), "tau values\n")
}

summary.iver <- function(object, ...) {
  result <- object
  class(result) <- "summary.iver"
  return(result)
}

print.summary.iver <- function(x, ...) {
  print.iver(x)
  # 可以添加更多摘要信息
}

# 测试代码

# n <- 100
# set.seed(123)
# # 
# # 创建更真实的测试数据
# error <- rnorm(n)
# z <- rnorm(n)  # 工具变量
# x <- rnorm(n)  # 外生变量
# d <- 0.5*z + 0.3*error + rnorm(n)  # 内生变量
# y <- 1.0*d + 0.5*x + error + rnorm(n)  # 响应变量
# test_data <- data.frame(y=y, d=d, z=z, x=x)

# cat("\n==== 测试更真实的数据 ====\n")
# fit_test <- iver(y ~ d | z | x, taus=0.5, grid = seq(-1,1,0.5), data = test_data)
# print(fit_test)
# print(fit_test$coef)

#测试1
# data(ivqr_eg)
# fit <- iver(y ~ d | z | x, taus=seq(0.1,0.9,0.1), grid = seq(-2,2,0.5), data = ivqr_eg)
# summary(fit)
# fit$coef