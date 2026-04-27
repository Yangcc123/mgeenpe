
#' @title Calculate the  correlation matrix for imbalance clustered failure time
#'
#' @param formula a formula expression, of the form \code{response ~ predictors}. The \code{response} is a \code{Surv} object with right censoring.
#' @param data data a data frame in which to interpret the variables named in the \code{formula}.
#' @param beta_Lambda A dataframe contains regression parameters and cumulative risk functions when using an independent working matrix
#' @param bda_max The maximum value of lambda
#' @param bda_step The step of lambda traversal
#'
#' @return correlation matrix for clustered failure time
#' @export
#' @import MASS
#' @import Matrix
#' @importFrom survival Surv
#' @importFrom ncvreg ncvfit
imbgeemat <- function(formula,data,beta_Lambda,bda_max = 1,bda_step = 0.01) {
  library(MASS)
  library(ncvreg)
  library(msgps)
  library(msaenet)
  library(dplyr)

  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required but not installed.")
  }

  mf <- stats::model.frame(formula, data)

  Covariates<- stats::model.matrix(attr(mf, "terms"), mf)[,-1]
  beta_name <- colnames(Covariates)
  Y <- stats::model.extract(mf, "response")

  if (!inherits(Y, "Surv")) {
    stop("The response variable must be a 'Surv' object.")
  }
  time <- Y[, 1]
  cens <- Y[, 2]


  cluster1= data

  xxx = matrix(Covariates,nrow(Covariates),ncol(Covariates))

  #这里的betainint为列向量
  betainit=matrix(beta_Lambda$df_beta$betainit,ncol=1)#设定的beta值，需要在先使用在独立结构下的beta系数

  new_lambda_ind <- beta_Lambda$df_Lambda
  new_lambda_ind_vec <- unlist(new_lambda_ind[1, ])
  cluster1$new_lambda_ind_vec = new_lambda_ind_vec

  X1_unb<-matrix(Covariates,nrow(Covariates),ncol(Covariates))
  mu_unb <- exp(X1_unb %*% betainit)
  cluster1$mu_unb = mu_unb


  fill_data_hotdeck <- function(data, add_noise = TRUE, noise_factor = 0.5) {
    library(dplyr)

    df <- data

    # 1. 确定需要填充的连续变量（数值型），但排除 id, time, cens, mu_unb
    exclude_vars <- c("id", "time", "cens", "mu_unb")   # mu_unb 不添加噪声
    all_vars <- names(df)

    # 需要添加噪声的变量：数值型且不在排除列表中
    continuous_vars <- all_vars[sapply(df, is.numeric) & !(all_vars %in% exclude_vars)]

    # 分类变量（非数值型）直接复制，不添加噪声
    categorical_vars <- all_vars[!sapply(df, is.numeric)]

    # 特殊变量 time 和 cens 单独处理
    time_var <- "time"
    cens_var <- "cens"

    # 2. 计算每个群组的最大个体数
    max_per_group <- df %>%
      group_by(id) %>%
      summarise(n = n()) %>%
      pull(n) %>%
      max()

    # 3. 对每个群组进行热卡填充
    filled_df <- df %>%
      group_by(id) %>%
      group_modify(~ {
        current_size <- nrow(.x)
        needed_fill <- max_per_group - current_size

        if (needed_fill > 0) {
          existing <- .x

          # 计算每个连续变量在组内的标准差（用于噪声）
          if (add_noise && length(continuous_vars) > 0) {
            sd_list <- existing %>%
              summarise(across(all_of(continuous_vars), sd, na.rm = TRUE))
            sd_list <- as.list(sd_list)
          }

          # 有放回抽样生成填充行（保留所有列）
          sample_idx <- sample(seq_len(nrow(existing)), size = needed_fill, replace = TRUE)
          new_rows <- existing[sample_idx, , drop = FALSE]  # 保留全部变量

          # 对连续变量添加噪声（如果启用，且变量不在排除列表中）
          if (add_noise && length(continuous_vars) > 0) {
            for (var in continuous_vars) {
              sd_val <- sd_list[[var]]
              if (!is.na(sd_val) && sd_val > 0) {
                noise <- rnorm(needed_fill, mean = 0, sd = sd_val * noise_factor)
                new_rows[[var]] <- new_rows[[var]] + noise
              }
            }
          }

          # 特殊处理 cens：强制设为 0
          if (cens_var %in% names(new_rows)) {
            new_rows[[cens_var]] <- 0
          }

          # time 和 mu_unb 不添加任何噪声（已经通过排除列表实现，这里无需额外操作）

          # 合并原始数据与填充行
          bind_rows(.x, new_rows)
        } else {
          .x
        }
      }) %>%
      ungroup() %>%
      arrange(id)

    return(filled_df)
  }
  cluster2= fill_data_hotdeck(cluster1)

  # 假设响应变量是 Surv(time, cens) 形式
  if(all(c("time", "cens") %in% names(cluster2))) {
    # 获取所有预测变量（排除 time, cens, id, mu_unb, new_lambda_ind_vec 等）
    predictor_vars <- names(cluster2)[!names(cluster2) %in% c("time", "cens", "id", "mu_unb", "new_lambda_ind_vec")]

    # 构建公式
    formula_new <- as.formula(paste("Surv(time, cens) ~", paste(predictor_vars, collapse = " + ")))
  } else {
    stop("cluster2中缺少 time 或 cens 变量")
  }

  # 使用新公式
  mf_new <- stats::model.frame(formula_new, cluster2)
  Covariates_new<- stats::model.matrix(attr(mf_new, "terms"), mf_new)[,-1]

  t2<-cluster2$time
  c1<-cluster2$cens

  X1<- matrix(Covariates_new,nrow(Covariates_new),ncol(Covariates_new))
  id<-cluster2$id
  K <- length(unique(id))          # 集群数
  N <- length(id)                  # 总样本量
  n <- N / K                       # 每个集群内的样本量
  p_x = ncol(X1)

  # 参数初始化
  betainit <- matrix(beta_Lambda$df_beta$betainit, ncol = 1)
  Lambda <- cluster2$new_lambda_ind_vec
  newY1 <- c1 / Lambda
  mu <- cluster2$mu_unb
  S1 <- newY1 - mu

  # 构建 D1 矩阵（n×p_x 每集群）
  D1_list <- list()
  B_diag_list <- list()
  Lambda_list <- list()
  S1_list <- list()
  for (i in 1:K) {
    idx <- which(id == i)
    # D1 = mu_i * X1_i，逐元素乘法（向量化）
    D1_i <- mu[idx] * X1[idx, ]                # n × p_x
    D1_list[[i]] <- D1_i
    B_diag_list[[i]] <- 1 / sqrt(mu[idx])     # n 维向量
    Lambda_list[[i]] <- Lambda[idx]
    S1_list[[i]] <- S1[idx]
  }

  # ----------------------------- 相关性矩阵（n×n） -----------------------------
  # 残差矩阵（K × n），按集群排列
  indepence_y <- newY1
  ##计算样本相关性矩阵的逆
  sample_correlative_matrix = function(K,n,t2){
    mat_time = matrix(0,nrow =K,ncol = n )
    for (i in 1:n) {
      for (j in 1:K) {
        #cluster2["id"==1][1]
        mat_time[j,i] = t2[id==j][i]
      }
    }
    return(cor(mat_time,method = "kendall"))
  }

  cor_matrix = sample_correlative_matrix(K,n,(indepence_y-mu))
  # 求解相关性矩阵的逆
  cor_matrix_inverse = ginv(cor_matrix)


  # ========================= 优化后的核心函数 =========================
  # 1. 优化 Y_variabel：返回 (p_x * K) × 1 的向量
  Y_variabel_opt <- function(K, p_x, D1_list, B_diag_list, cor_matrix_inverse, Lambda_list, S1_list) {
    Y <- numeric(0)
    for (i in 1:K) {
      B_i <- B_diag_list[[i]]
      Lambda_i <- Lambda_list[[i]]
      S1_i <- S1_list[[i]]
      D1_i <- D1_list[[i]]           # n × p_x

      # a = B_i * (Lambda_i * S1_i)   (长度为 n)
      a <- B_i * (Lambda_i * S1_i)
      # b = cor_matrix_inverse %*% a   (n 维向量)
      b <- cor_matrix_inverse %*% a
      # tem_y = t(D1_i) %*% (B_i * b)   (p_x × 1)
      tem_y <- crossprod(D1_i, B_i * b)   # 等价于 t(D1_i) %*% (B_i * b)
      Y <- c(Y, as.vector(tem_y))
    }
    return(matrix(Y, ncol = 1))
  }

  # 2. 优化 X_variable：返回 (p_x * K) × (m+1) 的矩阵
  X_variable_opt <- function(m, K, p_x, D1_list, B_diag_list, Lambda_list, S1_list, eigen_vectors) {
    if (m == 0) {
      X <- matrix(0, nrow = p_x * K, ncol = 1)
      for (i in 1:K) {
        w <- B_diag_list[[i]] * Lambda_list[[i]] * S1_list[[i]]
        v <- w
        tem <- crossprod(D1_list[[i]], B_diag_list[[i]] * v)   # p_x × 1
        X[(p_x*(i-1)+1):(p_x*i), 1] <- as.vector(tem)
      }
      return(X)
    }

    X <- matrix(0, nrow = p_x * K, ncol = m + 1)
    for (i in 1:K) {
      w <- B_diag_list[[i]] * Lambda_list[[i]] * S1_list[[i]]
      # 第1列：单位矩阵
      v1 <- w
      tem1 <- crossprod(D1_list[[i]], B_diag_list[[i]] * v1)
      X[(p_x*(i-1)+1):(p_x*i), 1] <- as.vector(tem1)
      # 后续列：每个特征向量
      for (j in 1:m) {
        u <- eigen_vectors[, j]
        c_val <- sum(u * w)          # u^T w
        v <- u * c_val
        tem <- crossprod(D1_list[[i]], B_diag_list[[i]] * v)
        X[(p_x*(i-1)+1):(p_x*i), j+1] <- as.vector(tem)
      }
    }
    return(X)
  }

  # 3. 优化 matrix_estimated：利用秩1结构累加
  matrix_estimated_opt <- function(n, m, beta_estimate, eigen_vectors) {
    corr_matrix_estimated <- diag(beta_estimate[1], n)
    if (m > 0) {
      for (j in 1:m) {
        u <- eigen_vectors[, j]
        corr_matrix_estimated <- corr_matrix_estimated + beta_estimate[j+1] * (u %*% t(u))
      }
    }
    return(corr_matrix_estimated)
  }

  # 4. BIC 函数（保持不变）
  BIC_lamada <- function(K, beta_eatimate, cor_matrix_inverse, corr_matrix_estimated) {
    non_zero_count <- length(which(unlist(list(beta_eatimate)) != 0))
    BIC <- K * (norm(as.vector(cor_matrix_inverse - corr_matrix_estimated), type = "2")) /
      norm(as.vector(cor_matrix_inverse + corr_matrix_estimated), type = "2") +
      log(K) * non_zero_count
    return(list(BIC, corr_matrix_estimated))
  }

  # ----------------------------- 主循环 -----------------------------
  # 预计算 Y_1（不依赖 m）
  Y_1 <- Y_variabel_opt(K, p_x, D1_list, B_diag_list, cor_matrix_inverse, Lambda_list, S1_list)

  # 计算特征向量（按特征值降序）
  eigen_res <- eigen(cor_matrix)
  sorted_idx <- order(eigen_res$values, decreasing = TRUE)
  eigen_vectors_full <- eigen_res$vectors[, sorted_idx, drop = FALSE]

  result_k_bda <- data.frame()

  for (m in 0:n) {
    # 选取前 m 个特征向量
    if (m == 0) {
      eigen_vectors_sel <- NULL
    } else {
      eigen_vectors_sel <- eigen_vectors_full[, 1:m, drop = FALSE]
    }
    # 计算 X_1（仅一次）
    X_1 <- X_variable_opt(m, K, p_x, D1_list, B_diag_list, Lambda_list, S1_list, eigen_vectors_sel)

    for (bda in seq(0, bda_max, bda_step)) {
      fit <- ncvfit(X_1, Y_1, penalty = "SCAD", lambda = bda,
                    penalty.factor = c(0, rep(0.5, ncol(X_1)-1)))
      corr_matrix_estimated <- matrix_estimated_opt(n, m, fit$beta, eigen_vectors_sel)
      bic_bda <- BIC_lamada(K, fit$beta, cor_matrix_inverse, corr_matrix_estimated)
      result_k_bda <- rbind(result_k_bda, c(m, bda, bic_bda[[1]]))
    }
  }

  # ----------------------------- 选择最优结果 -----------------------------
  min_value <- min(result_k_bda[, 3])
  row_index <- which(result_k_bda[, 3] == min_value)[1]
  m_opt <- result_k_bda[row_index, 1]
  bda_opt <- result_k_bda[row_index, 2]

  if (m_opt == 0) {
    eigen_vectors_sel <- NULL
  } else {
    eigen_vectors_sel <- eigen_vectors_full[, 1:m_opt, drop = FALSE]
  }
  X_1_opt <- X_variable_opt(m_opt, K, p_x, D1_list, B_diag_list, Lambda_list, S1_list, eigen_vectors_sel)
  Y_1_opt <- Y_variabel_opt(K, p_x, D1_list, B_diag_list, cor_matrix_inverse, Lambda_list, S1_list)
  fit_opt <- ncvfit(X_1_opt, Y_1_opt, penalty = "SCAD", lambda = bda_opt,
                    penalty.factor = c(0, rep(0.5, ncol(X_1_opt)-1)))
  corr_matrix_estimated_opt <- matrix_estimated_opt(n, m_opt, fit_opt$beta, eigen_vectors_sel)
  eigen_vectors_mat <- eigen_vectors_sel

  # ----------------------------- 返回结果 -----------------------------
  corr_matrix_all <- list(
    corr_matrix_estimated = corr_matrix_estimated_opt,
    eigen_vectors_mat = eigen_vectors_mat,
    result_k_bda = result_k_bda)
  return(corr_matrix_all)
}
