# 加载必要的包
library(Matrix)
library(MASS)
library(ggplot2)
library(reshape2)
library(gridExtra)
library(xtable)
library(parallel)
library(doParallel)
library(foreach)

# 加载DGP函数
source("ER-DGP.R")
# source("random-ER-DGP.R")
source("IVER-hand.R")

# 设置随机种子
set.seed(123)

# 检测CPU核心数并设置并行计算
num_cores <- detectCores() - 1  # 保留一个核心给系统
cat(sprintf("Detected %d cores, using %d cores for parallel computing\n", detectCores(), num_cores))

# 注册并行后端
cl <- makeCluster(num_cores)
registerDoParallel(cl)

# 在集群中加载必要的包
clusterEvalQ(cl, {
  library(Matrix)
  library(MASS)
})

# 在集群中加载源文件
clusterCall(cl, source, "ER-DGP.R")
clusterCall(cl, source, "IVER-hand.R")

# 模拟参数设置-比较
n_list <- c(100,200,500)
dist_list <- c("normal","t3","chi3")
weight_list <- c("rook")
tau_list <- c(0.25, 0.50, 0.75)
MC_times <- 500

# 创建存储结果的列表
results <- list()
# 创建存储所有原始模拟结果的数据框
all_simulation_results <- data.frame()

# 模拟主函数（并行化版本）
run_simulation_parallel <- function(n, dist_type, weight_type, tau, MC_times) {
  cat(sprintf("\nStarting parallel simulation for n=%d, dist=%s, tau=%.2f...\n", n, dist_type, tau))
  
  # 并行执行所有迭代
  start_time <- Sys.time()
  
  # 使用foreach进行并行计算，直接在内部定义单次迭代逻辑
  simulation_results <- foreach(i = 1:MC_times, 
                                .combine = 'rbind',
                                .packages = c('Matrix', 'MASS'),
                                .errorhandling = 'pass') %dopar% {
                                  
                                  # 单次迭代逻辑（直接在foreach内部定义）
                                  tryCatch({
                                    # 生成数据
                                    dgp_data <- generate_sqar_data(n = n, 
                                                                   w_type = weight_type, 
                                                                   dist_type = dist_type)
                                    
                                    # 提取变量
                                    Y <- dgp_data$Y
                                    X <- dgp_data$X[, 2]  # 非常数项X
                                    W <- dgp_data$W
                                    WY <- W %*% Y
                                    
                                    # 构建工具变量
                                    WX <- W %*% X
                                    WWX <- W %*% WX
                                    WWWX <- W %*% WWX
                                    Z_full <- cbind(WX, WWX, WWWX)
                                    Z <- Z_full[, qr(Z_full)$pivot[1:rankMatrix(Z_full)], drop = FALSE]
                                    
                                    # 准备数据框
                                    data_df <- data.frame(Y = as.vector(Y), 
                                                          WY = as.vector(WY), 
                                                          Z = Z, 
                                                          X = X)
                                    
                                    # iver估计
                                    iver_result <- iver(formula = Y ~ WY | Z | X, 
                                                        tau = tau, 
                                                        data = data_df, 
                                                        grid = seq(-0.99, 0.99, length.out = 200))
                                    
                                    endogenous_coef <- iver_result$coef$endg[, 1]
                                    control_coef <- iver_result$coef$exog[, 1]
                                    
                                    # 返回结果
                                    data.frame(
                                      iteration = i,
                                      lambda_est = endogenous_coef[1],
                                      beta1_est = control_coef[1],
                                      beta2_est = control_coef[2],
                                      success = TRUE,
                                      error_msg = NA,
                                      stringsAsFactors = FALSE
                                    )
                                    
                                  }, error = function(e) {
                                    # 错误处理
                                    data.frame(
                                      iteration = i,
                                      lambda_est = NA,
                                      beta1_est = NA,
                                      beta2_est = NA,
                                      success = FALSE,
                                      error_msg = as.character(e$message),
                                      stringsAsFactors = FALSE
                                    )
                                  })
                                }
  
  end_time <- Sys.time()
  cat(sprintf("Parallel computation completed in %.2f seconds\n", 
              as.numeric(difftime(end_time, start_time, units = "secs"))))
  
  # 检查结果
  if(is.null(simulation_results) || nrow(simulation_results) == 0) {
    cat("WARNING: No simulation results returned!\n")
    return(NULL)
  }
  
  # 统计成功和失败的次数
  success_count <- sum(simulation_results$success, na.rm = TRUE)
  failure_count <- sum(!simulation_results$success, na.rm = TRUE)
  cat(sprintf("Successful iterations: %d/%d (%.1f%%)\n", 
              success_count, MC_times, success_count/MC_times*100))
  
  if(failure_count > 0) {
    cat(sprintf("Failed iterations: %d\n", failure_count))
    # 显示一些错误信息样本
    error_sample <- simulation_results[!simulation_results$success & !is.na(simulation_results$error_msg), "error_msg"]
    if(length(error_sample) > 0) {
      cat("Sample error messages:\n")
      print(head(unique(error_sample), 3))
    }
  }
  
  # 提取估计值
  lambda_est <- simulation_results$lambda_est
  beta1_est <- simulation_results$beta1_est
  beta2_est <- simulation_results$beta2_est
  
  # 创建数据框存储这组参数配置下的每次模拟结果
  iteration_results <- data.frame(
    n = rep(n, MC_times),
    dist = rep(dist_type, MC_times),
    weight = rep(weight_type, MC_times),
    tau = rep(tau, MC_times),
    iteration = 1:MC_times,
    lambda_est = lambda_est,
    beta1_est = beta1_est,
    beta2_est = beta2_est,
    stringsAsFactors = FALSE
  )
  
  cat("Calculating results...\n")
  
  # 计算特定分位数下的真实参数值
  # 根据不同分布类型定义系数函数
  if(dist_type == "normal") {
    # lambda_true <- 0.1 + 0.1 * enorm(tau)
    lambda_true <- 0.9 + 0.1 * enorm(tau)
    beta1_true <- 2.0 + 0.5 * enorm(tau)
    beta2_true <- 1.0 + 0.5 * enorm(tau)
  } else if(dist_type == "t3") {
    # lambda_true <- 0.1 + 0.1 * (et(tau, df=3) / sqrt(3))
    lambda_true <- 0.9 + 0.1 * (et(tau, df=3) / sqrt(3))
    beta1_true <- 2.0 + 0.5 * (et(tau, df=3) / sqrt(3))
    beta2_true <- 1.0 + 0.5 * (et(tau, df=3) / sqrt(3))
  } else if(dist_type == "chi3") {
    # lambda_true <- 0.1 + 0.1 * ((echisq(tau, df=3) - 3) / sqrt(6))
    lambda_true <- 0.9 + 0.1 * ((echisq(tau, df=3) - 3) / sqrt(6))
    beta1_true <- 2.0 + 0.5 * ((echisq(tau, df=3) - 3) / sqrt(6))
    beta2_true <- 1.0 + 0.5 * ((echisq(tau, df=3) - 3) / sqrt(6))
  } else {
    stop("please choose 'normal', 't3', or 'chi3'")
  }
  
  # 向迭代结果数据框添加真实值列
  iteration_results$lambda_true <- lambda_true
  iteration_results$beta1_true <- beta1_true
  iteration_results$beta2_true <- beta2_true
  
  # 计算评估指标
  lambda_bias <- mean(lambda_est - lambda_true, na.rm = TRUE)
  lambda_std <- sd(lambda_est, na.rm = TRUE)
  lambda_rmse <- sqrt(mean((lambda_est - lambda_true)^2, na.rm = TRUE))
  
  beta1_bias <- mean(beta1_est - beta1_true, na.rm = TRUE)
  beta1_std <- sd(beta1_est, na.rm = TRUE)
  beta1_rmse <- sqrt(mean((beta1_est - beta1_true)^2, na.rm = TRUE))
  
  beta2_bias <- mean(beta2_est - beta2_true, na.rm = TRUE)
  beta2_std <- sd(beta2_est, na.rm = TRUE)
  beta2_rmse <- sqrt(mean((beta2_est - beta2_true)^2, na.rm = TRUE))
  
  # 计算收敛率
  convergence_rate <- sum(!is.na(lambda_est))/MC_times
  
  cat(sprintf("Convergence rate: %.2f%%\n", convergence_rate * 100))
  
  return(list(
    config = list(n = n, 
                  dist = dist_type, 
                  weight = weight_type, 
                  tau = tau),
    true_values = list(lambda = lambda_true, 
                       beta1 = beta1_true, 
                       beta2 = beta2_true),
    estimates = list(lambda = lambda_est,
                     beta1 = beta1_est,
                     beta2 = beta2_est),
    lambda = list(bias = lambda_bias, 
                  std = lambda_std, 
                  rmse = lambda_rmse),
    beta1 = list(bias = beta1_bias, 
                 std = beta1_std, 
                 rmse = beta1_rmse),
    beta2 = list(bias = beta2_bias, 
                 std = beta2_std, 
                 rmse = beta2_rmse),
    convergence = convergence_rate,
    iteration_results = iteration_results
  ))
}

# 创建汇总数据框函数
create_summary_df <- function(results) {
  # 过滤掉NULL结果
  valid_results <- results[!sapply(results, is.null)]
  
  if(length(valid_results) == 0) {
    cat("WARNING: No valid results to summarize!\n")
    return(data.frame())
  }
  
  summary_df <- data.frame(
    n = numeric(),
    Distribution = character(),
    Weight = character(),
    tau = numeric(),
    lambda_true = numeric(),
    lambda_bias = numeric(),
    lambda_std = numeric(),
    lambda_rmse = numeric(),
    beta1_true = numeric(),
    beta1_bias = numeric(),
    beta1_std = numeric(),
    beta1_rmse = numeric(),
    beta2_true = numeric(),
    beta2_bias = numeric(),
    beta2_std = numeric(),
    beta2_rmse = numeric(),
    convergence = numeric(),
    stringsAsFactors = FALSE
  )
  
  for(res in valid_results) {
    new_row <- data.frame(
      n = res$config$n,
      Distribution = res$config$dist,
      Weight = res$config$weight,
      tau = res$config$tau,
      lambda_true = res$true_values$lambda,
      lambda_bias = res$lambda$bias,
      lambda_std = res$lambda$std,
      lambda_rmse = res$lambda$rmse,
      beta1_true = res$true_values$beta1,
      beta1_bias = res$beta1$bias,
      beta1_std = res$beta1$std,
      beta1_rmse = res$beta1$rmse,
      beta2_true = res$true_values$beta2,
      beta2_bias = res$beta2$bias,
      beta2_std = res$beta2$std,
      beta2_rmse = res$beta2$rmse,
      convergence = res$convergence
    )
    summary_df <- rbind(summary_df, new_row)
  }
  return(summary_df)
}

# 执行模拟
cat("\nStarting Monte Carlo simulations with parallel computing...\n")
total_start_time <- Sys.time()

result_index <- 1
for(n in n_list) {
  for(dist in dist_list) {
    for(weight in weight_list) {
      for(tau in tau_list) {
        cat(sprintf("\n=== Configuration %d: n=%d, dist=%s, weight=%s, tau=%.2f ===\n",
                    result_index, n, dist, weight, tau))
        
        sim_result <- run_simulation_parallel(n, dist, weight, tau, MC_times)
        
        if(!is.null(sim_result)) {
          results[[result_index]] <- sim_result
          
          # 将每次迭代的结果追加到总数据框中
          all_simulation_results <- rbind(all_simulation_results, 
                                          sim_result$iteration_results)
        } else {
          cat(sprintf("WARNING: Simulation failed for configuration %d\n", result_index))
        }
        
        result_index <- result_index + 1
      }
    }
  }
}

total_end_time <- Sys.time()
cat(sprintf("\nTotal simulation time: %.2f minutes\n", 
            as.numeric(difftime(total_end_time, total_start_time, units = "mins"))))

# 关闭并行集群
stopCluster(cl)

# 创建汇总表格
cat("\nCreating summary tables...\n")
summary_df <- create_summary_df(results)

# 检查是否有有效结果
if(nrow(summary_df) == 0) {
  cat("ERROR: No valid simulation results to analyze!\n")
  cat("Please check your source files and function definitions.\n")
} else {
  # 保存结果
  save(results, summary_df, all_simulation_results, file = "iver_simulation_results.RData")
  write.csv(summary_df, "iver_simulation_summary.csv", row.names = FALSE)
  write.csv(all_simulation_results, "iver_all_simulation_results.csv", row.names = FALSE)
  
  # 打印汇总表格
  print(summary_df)
  
  # 创建详细汇总
  create_detailed_summary <- function(summary_df) {
    if(nrow(summary_df) == 0) {
      cat("No data to create detailed summary.\n")
      return(NULL)
    }
    
    # 按样本量分组的统计量
    n_summary <- aggregate(cbind(lambda_rmse, beta1_rmse, beta2_rmse, convergence) ~ n, 
                           data = summary_df,
                           FUN = function(x) c(mean = mean(x), sd = sd(x)))
    
    # 按分位点分组的统计量
    tau_summary <- aggregate(cbind(lambda_rmse, beta1_rmse, beta2_rmse, convergence) ~ tau, 
                             data = summary_df,
                             FUN = function(x) c(mean = mean(x), sd = sd(x)))
    
    # 创建更易读的数据框
    n_summary_clean <- data.frame(
      Sample_Size = n_summary$n,
      Lambda_RMSE_Mean = n_summary$lambda_rmse[,1],
      Lambda_RMSE_SD = n_summary$lambda_rmse[,2],
      Beta1_RMSE_Mean = n_summary$beta1_rmse[,1],
      Beta1_RMSE_SD = n_summary$beta1_rmse[,2],
      Beta2_RMSE_Mean = n_summary$beta2_rmse[,1],
      Beta2_RMSE_SD = n_summary$beta2_rmse[,2],
      Convergence_Rate = n_summary$convergence[,1]
    )
    
    tau_summary_clean <- data.frame(
      Quantile = tau_summary$tau,
      Lambda_RMSE_Mean = tau_summary$lambda_rmse[,1],
      Lambda_RMSE_SD = tau_summary$lambda_rmse[,2],
      Beta1_RMSE_Mean = tau_summary$beta1_rmse[,1],
      Beta1_RMSE_SD = tau_summary$beta1_rmse[,2],
      Beta2_RMSE_Mean = tau_summary$beta2_rmse[,1],
      Beta2_RMSE_SD = tau_summary$beta2_rmse[,2],
      Convergence_Rate = tau_summary$convergence[,1]
    )
    
    # 保存结果
    write.csv(n_summary_clean, "sample_size_results.csv", row.names = FALSE)
    write.csv(tau_summary_clean, "quantile_results.csv", row.names = FALSE)
    
    # 创建LaTeX表格
    print(xtable(n_summary_clean, 
                 caption = "Summary Statistics by Sample Size",
                 digits = 4),
          file = "sample_size_results.tex")
    
    print(xtable(tau_summary_clean, 
                 caption = "Summary Statistics by Quantile",
                 digits = 4),
          file = "quantile_results.tex")
    
    return(list(
      n_summary = n_summary_clean,
      tau_summary = tau_summary_clean
    ))
  }
  
  # 执行详细汇总
  cat("\nCreating detailed summaries...\n")
  detailed_summaries <- create_detailed_summary(summary_df)
  
  # 修改后的箱线图函数 - 显示RMSE而不是偏差
  create_boxplots <- function(all_simulation_results) {
    if(nrow(all_simulation_results) == 0) {
      cat("No data available for creating boxplots.\n")
      return(NULL)
    }
    
    # 计算每次迭代的平方误差
    all_simulation_results$lambda_squared_error <- (all_simulation_results$lambda_est - all_simulation_results$lambda_true)^2
    all_simulation_results$beta1_squared_error <- (all_simulation_results$beta1_est - all_simulation_results$beta1_true)^2
    all_simulation_results$beta2_squared_error <- (all_simulation_results$beta2_est - all_simulation_results$beta2_true)^2
    
    # 计算每次迭代的RMSE（即平方误差的平方根）
    all_simulation_results$lambda_rmse_individual <- sqrt(all_simulation_results$lambda_squared_error)
    all_simulation_results$beta1_rmse_individual <- sqrt(all_simulation_results$beta1_squared_error)
    all_simulation_results$beta2_rmse_individual <- sqrt(all_simulation_results$beta2_squared_error)
    
    # 创建lambda参数RMSE的箱线图
    lambda_boxplot <- ggplot(all_simulation_results, 
                             aes(x = factor(n), y = lambda_rmse_individual, fill = factor(tau))) +
      geom_boxplot() +
      facet_grid(dist ~ ., scales = "free") +
      labs(title = "Lambda RMSE Distribution",
           x = "Sample Size",
           y = "RMSE",
           fill = "Quantile") +
      theme_bw()
    
    # 创建beta1参数RMSE的箱线图
    beta1_boxplot <- ggplot(all_simulation_results, 
                            aes(x = factor(n), y = beta1_rmse_individual, fill = factor(tau))) +
      geom_boxplot() +
      facet_grid(dist ~ ., scales = "free") +
      labs(title = "Beta1 RMSE Distribution",
           x = "Sample Size",
           y = "RMSE",
           fill = "Quantile") +
      theme_bw()
    
    # 创建beta2参数RMSE的箱线图
    beta2_boxplot <- ggplot(all_simulation_results, 
                            aes(x = factor(n), y = beta2_rmse_individual, fill = factor(tau))) +
      geom_boxplot() +
      facet_grid(dist ~ ., scales = "free") +
      labs(title = "Beta2 RMSE Distribution",
           x = "Sample Size",
           y = "RMSE",
           fill = "Quantile") +
      theme_bw()
    
    # 保存图形
    ggsave("lambda_rmse_boxplot.pdf", lambda_boxplot, width = 10, height = 6)
    ggsave("beta1_rmse_boxplot.pdf", beta1_boxplot, width = 10, height = 6)
    ggsave("beta2_rmse_boxplot.pdf", beta2_boxplot, width = 10, height = 6)
    
    # 创建一个组合图
    combined_plot <- grid.arrange(lambda_boxplot, beta1_boxplot, beta2_boxplot, 
                                  ncol = 1, heights = c(1, 1, 1))
    ggsave("combined_rmse_boxplots.pdf", combined_plot, width = 10, height = 15)
    
    return(list(
      lambda_boxplot = lambda_boxplot,
      beta1_boxplot = beta1_boxplot,
      beta2_boxplot = beta2_boxplot,
      combined_plot = combined_plot
    ))
  }
  
  # 创建箱线图
  cat("\nCreating boxplots...\n")
  boxplots <- create_boxplots(all_simulation_results)
  
  # 打印关键统计量
  cat("\n=== Key Statistics ===\n")
  cat("\nMean RMSE by Sample Size:\n")
  print(tapply(summary_df$lambda_rmse, summary_df$n, mean))
  cat("\nMean RMSE by Quantile:\n")
  print(tapply(summary_df$lambda_rmse, summary_df$tau, mean))
  cat("\nConvergence Rates by Sample Size:\n")
  print(tapply(summary_df$convergence, summary_df$n, mean))
}

cat("\nParallel simulation completed!\n")