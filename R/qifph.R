#' @title fit marginal proportional hazard model for clustered survival data under QIF
#'
#' @param formula a formula expression, of the form \code{response ~ predictors}. The \code{response} is a \code{Surv} object with right censoring.
#' @param data a data frame in which to interpret the variables named in the \code{formula}.
#' @param corstr  a character string specifying the correlation structure. The following are permitted: \code{def},\code{IND}, \code{EXC} and \code{AR1}.
#' @param M_list_def Customized base matrix list
#' @param maxit  the maximum number of iterations
#' @param maxit_beta the maximum number of iterations for beta
#' @param tol tolerance for convergence. The default is \code{eps = 1e-6}
#'
#' @return return beta parameters
#' @export
#'
#' @import MASS
#' @import Matrix
#' @importFrom survival Surv
qifph = function(formula,data,corstr = "AR1",M_list_def = NULL,maxit = 100, maxit_beta = 100,tol = 1e-6)
{
  library(MASS)
  library(Matrix)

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


  cluster2= data
  t2<- time
  c1<- cens
  xxx = matrix(Covariates,nrow(Covariates),ncol(Covariates))
  id<-cluster2$id

  K=length(unique(id))
  n=length(id)/K

  if(corstr == "AR1"){
    M1 <- diag(n)
    M2<-matrix(0,n,n)
    for(i in 1:(n-1))
    { M2[i,i+1]=1
    M2[i+1,i]=1
    }
    M3=matrix(0,n,n)
    M3[1,1]=1
    M3[n,n]=1

    M_list <- list(M1, M2, M3)
  }else if (corstr == "EXC") {
    M1 <- diag(n)
    M2 <- matrix(1,n,n)
    diag(M2) <- 0
    M2[1,n]<-1
    M2[n,1]<-1
    M_list <- list(M1, M2)
  }else if (corstr == "def") {
    M_list = M_list_def
  }

  t11=sort(t2)
  c11=c1[order(t2)]
  x111=xxx[order(t2),]

  tt1=unique(t11[c11==1])
  kk=length(table(t11[c11==1]))
  #dd=as.matrix(table(t11[c11==1]))
  # 注意：dd 最好转为向量形式
  dd <- as.vector(table(t11[c11 == 1]))          # 每个事件时间对应的死亡数

  gg1=rep(1,length(c1))
  g11=gg1[order(t2)]


  X1=xxx


  Lambda=t2
  #beta=matrix(rep(0,dim(xxx)[2]),ncol=1)
  beta=matrix(rep(0,dim(xxx)[2]),ncol=1)

  # beta=matrix(rep(0,dim(xxx)[2]),ncol=1)

  gSSS1=rep(0,kk)
  KK1=1

  #beta0=matrix(rep(0,dim(xxx)[2]),ncol=1)
  #beta0=matrix(coxphresult$coef,ncol=1)
  beta0=matrix(rep(0,dim(xxx)[2]),ncol=1)
  betainit=beta0

  p_x = nrow(betainit)

  repeat{
    step=0
    gSS=rep(0,kk)
    gSS1=rep(1,kk)

    # 1. 计算所有个体的风险分数
    risk <- exp(x111 %*% betainit)                 # 长度为 N 的向量

    # 2. 计算从后向前的累积风险分数
    cumrisk_rev <- rev(cumsum(rev(risk)))          # cumrisk_rev[j] = sum_{k=j}^N risk_k

    # 3. 找到每个事件时间在排序数据中的起始位置（首次出现）
    idx_event <- match(tt1, t11)                          # 事件时间对应的行索引

    # 4. 直接提取对应的风险集和
    denom <- cumrisk_rev[idx_event]                       # 每个事件时间的风险集和

    # 5. 计算累积基准风险（gSS）
    gSS <- cumsum(dd / denom)                       # 一次性得到累积和

    #
    gSS1=exp(-gSS)

    # 预计算线性预测（所有个体）
    eta <- xxx %*% betainit   # 长度为 K*n 的向量

    # 定位每个个体在事件时间中的区间索引（0 ~ kk）
    pos <- findInterval(t2, tt1)

    # 初始化结果向量
    gSS2 <- numeric(K*n)
    gSS3 <- numeric(K*n)

    # 情况1：t2 < tt1[1]
    idx0 <- pos == 0
    gSS2[idx0] <- 1
    gSS3[idx0] <- 1e-8   # 保持原代码中的极小值

    # 情况2：t2 >= tt1[kk]
    idxK <- pos == kk
    gSS2[idxK] <- 0
    gSS3[idxK] <- gSS[kk]

    # 情况3：中间区间（1 <= pos <= kk-1）
    idxMid <- pos >= 1 & pos <= kk-1
    if (any(idxMid)) {
      k_mid <- pos[idxMid]                # 这些个体对应的索引 k
      gSS2[idxMid] <- (gSS1[k_mid]) ^ exp(eta[idxMid])
      gSS3[idxMid] <- gSS[k_mid]
    }

    Lambda<-gSS3

    Y1=c1/Lambda
    W1=diag(Lambda)

    mu=exp(X1%*%betainit)

    repeat
    {
      # 初始化累加器
      G_total <- matrix(0, nrow = length(M_list) * ncol(xxx), ncol = 1)
      C_total <- matrix(0, nrow = length(M_list) * ncol(xxx), ncol = length(M_list) * ncol(xxx))

      S1=Y1-mu

      # 对每个群组循环（替代 lapply + Reduce）
      for (i in unique(id)) {
        idx <- which(id == i)

        X_i <- X1[idx, , drop = FALSE]          # n_i × p
        mu_i <- mu[idx]                         # n_i 向量
        Lambda_i <- Lambda[idx]                 # n_i 向量
        S1_i <- S1[idx]                         # n_i 向量

        # 1. 计算公共部分（向量化）
        sqrt_mu_i <- sqrt(mu_i)
        inv_sqrt_mu_i <- 1 / sqrt_mu_i
        # D1_i = diag(mu_i) %*% X_i 等价于 mu_i * X_i
        D1_i <- X_i * mu_i                      # n_i × p

        # 2. 计算每个 M 的贡献，并合并成一个大向量 G_i
        G_i_list <- list()
        for (m in seq_along(M_list)) {
          M <- M_list[[m]]
          # 核心计算：t(D1_i) %*% (inv_sqrt_mu_i %*% M %*% inv_sqrt_mu_i %*% diag(Lambda_i) %*% S1_i)
          # 优化：利用向量化，避免构造对角阵
          # 计算 w = inv_sqrt_mu_i * (Lambda_i * S1_i)
          w <- inv_sqrt_mu_i * (Lambda_i * S1_i)
          # 计算 M %*% w
          Mw <- M %*% w
          # 乘以 inv_sqrt_mu_i
          temp <- inv_sqrt_mu_i * Mw
          # 左乘 t(D1_i) 得到 p × 1
          G_i_part <- t(D1_i) %*% temp
          G_i_list[[m]] <- G_i_part
        }
        G_i <- do.call(rbind, G_i_list)         # (length(M_list)*p) × 1

        # 3. 累加 G_total 和 C_total
        G_total <- G_total + G_i
        C_total <- C_total + G_i %*% t(G_i)
      }

      # 最终结果
      G <- G_total
      C <- C_total


      # 预计算各组数据（与原代码一致）
      unique_ids <- unique(id)
      group_data <- list()
      for (i in unique_ids) {
        idx <- which(id == i)
        group_data[[as.character(i)]] <- list(
          z = X1[idx, , drop = FALSE],
          c = c1[idx],
          Lam = Lambda[idx],
          mu = as.vector(mu[idx, , drop = FALSE])
        )
      }

      # 初始化结果列表
      n_M <- length(M_list)
      G_results <- lapply(1:n_M, function(k) matrix(0, p_x, p_x))

      # 遍历每个群组，同时计算所有 M 的贡献
      for (i in unique_ids) {
        group <- group_data[[as.character(i)]]
        z <- group$z
        c <- group$c
        Lam <- group$Lam
        mu <- group$mu
        n_i <- length(mu)

        # 公共量（与 M 无关）
        sqrt_mu <- sqrt(mu)
        inv_sqrt_mu <- 1 / sqrt_mu

        for (k in 1:n_M) {
          M <- M_list[[k]]

          # 计算 BB1 = (sqrt_mu %*% t(inv_sqrt_mu)) * M
          BB1 <- (sqrt_mu %*% t(inv_sqrt_mu)) * M   # n_i × n_i

          # 公共向量（与 w 无关）
          G2_C2 <- c - Lam * mu                     # 原代码中的 diag(Lam) %*% ((c/Lam)-mu) 化简
          E2 <- z * mu
          D2_E2 <- BB1 %*% (Lam * E2)              # n_i × p_x

          BB1_G2C2 <- BB1 %*% G2_C2                # n_i × 1

          # 初始化当前 M 的 G 矩阵
          G_current <- matrix(0, p_x, p_x)

          # 对协变量 w 循环
          for (w in 1:p_x) {
            zw <- z[, w]
            BB1_zw_G2C2 <- BB1 %*% (zw * G2_C2)    # n_i × 1

            for (v in 1:p_x) {
              zv <- z[, v]
              # term1 = t(zv) %*% (B2 %*% G2_C2)
              # 利用推导公式：B2 %*% G2_C2 = 0.5 * (zw * BB1_G2C2 - BB1_zw_G2C2)
              temp <- 0.5 * (zw * BB1_G2C2 - BB1_zw_G2C2)
              term1 <- sum(zv * temp)

              # term2 = t(zv) %*% D2_E2[, w]
              term2 <- sum(zv * D2_E2[, w])

              G_current[v, w] <- term1 - term2
            }
          }

          # 累加到对应 M 的结果中
          G_results[[k]] <- G_results[[k]] + G_current
        }
      }

      # 垂直堆叠所有 M 的结果得到 G1
      G1 <- do.call(rbind, G_results)

      #G1=rbind(G11,G12,G13)

      C_inv <- tryCatch(solve(C), error = function(e) ginv(C))

      # 预先计算 C_inv 与 G、G1 的乘积，避免重复计算
      C_inv_G <- C_inv %*% G
      C_inv_G1 <- C_inv %*% G1

      Q <- crossprod(G, C_inv_G)        # t(G) %*% C_inv %*% G
      Q1 <- crossprod(G1, C_inv_G)      # t(G1) %*% C_inv %*% G
      Q2 <- crossprod(G1, C_inv_G1)     # t(G1) %*% C_inv %*% G1

      #Q =t(G)%*%ginv(C)%*%G
      #Q1=t(G1)%*%ginv(C)%*%G
      #Q2=t(G1)%*%ginv(C)%*%G1

      step=step+1
      beta1=betainit
      betainit=betainit-ginv(Q2)%*%Q1
      beta0=betainit

      if(any(abs(beta1-betainit)>tol) && (step< maxit_beta))
      {
        mu=exp(X1%*%betainit)
        # print(c(step,beta1,betainit))
        # print(beta1)
        # print(betainit)
      }
      else
      {
        # print(c(beta1,betainit))
        break
      }
    }

    if ((any(abs(betainit-beta)>tol) || any(abs(gSS1-gSSS1)>tol) ) && KK1< maxit )
    {
      #print(c(KK1,beta,betainit))
      # print(beta)
      # print(betainit)
      beta<-betainit
      gSSS1<-gSS1
      Lambda<-gSS3
      KK1<-KK1+1
    }

    else  break
  }



  #######################################for  Asymptotic covariance matrix

  ###
  #  for beta variance
  ###

  # betacorr=rho
  # betascale=pphi
  # betascale=1
  # betacorr=0

  be=beta
  gS=c(gSS[1],gSS[2:kk]-gSS[1:(kk-1)])

  gg1=rep(1,K*n)
  xxxx=xxx

  z2=cbind(xxx)

  c2=c1

  mu2=exp(z2%*%beta)

  B2=matrix(0,n,n)
  ABC1=rep(0,K)
  VA1=matrix(0,1,1)

  sdm=(1/K)*Q2

  # 计算BBC
  if (!exists("p_x")) p_x <- nrow(betainit)          # 协变量个数
  be <- betainit                                     # 系数估计值
  if (is.vector(be)) be <- matrix(be, ncol = 1)      # 转为列向量

  # 从原代码获取排序后的数据（假设已排序，若无则重新排序）
  if (!exists("x111") || !exists("t11") || !exists("c11")) {
    # 按时间排序
    ord <- order(t2)
    t11 <- t2[ord]
    c11 <- c1[ord]
    x111 <- as.matrix(xxx[ord, ])
  }
  # 确保 x111 是矩阵
  if (!is.matrix(x111)) x111 <- as.matrix(x111)

  # 事件时间点（唯一且已排序）
  tt1 <- as.numeric(unique(t11[c11 == 1]))
  kk <- length(tt1)

  # 基准风险增量（gS）
  gS <- c(gSS[1], diff(gSS))      # 等价于原代码 gS = c(gSS[1], gSS[2:kk]-gSS[1:(kk-1)])

  # gg1 为全 1 向量（原代码中已定义）
  if (!exists("gg1")) gg1 <- rep(1, length(c11))

  # ---------- 2. 预计算 ----------
  N <- nrow(x111)
  p_x <- ncol(x111)

  # 确保 gg1 长度正确
  if (length(gg1) != N) {
    warning("gg1 length mismatch, reset to 1")
    gg1 <- rep(1, N)
  }

  # 确保 x111 是数值矩阵
  if (!is.numeric(x111)) {
    x111 <- matrix(as.numeric(x111), nrow = N, ncol = p_x)
  }

  # 计算 exp_eta 并转为向量
  exp_eta_vec <- as.vector(exp(x111 %*% be))

  # 计算加权后的 exp_eta_x（gg1全为1，可省略，但保留通用性）
  exp_eta_x <- sweep(x111, 1, exp_eta_vec * gg1, "*")

  # 从后向前的累积和（风险集求和）
  cum_exp_eta_x <- matrix(0, N, p_x)
  for (j in 1:p_x) {
    cum_exp_eta_x[, j] <- rev(cumsum(rev(exp_eta_x[, j])))
  }

  # 事件时间点在排序数据中的起始索引
  pos <- match(tt1, t11)
  if (anyNA(pos)) stop("Some tt1 not found in t11")

  # ---------- 3. 事件观测数据 ----------
  event_idx <- which(c11 == 1)
  event_times <- t11[event_idx]
  event_exp_eta <- exp_eta_vec[event_idx]
  event_x <- x111[event_idx, , drop = FALSE]

  # ---------- 4. 初始化结果 ----------
  BBC <- matrix(0, nrow = kk, ncol = p_x)

  # ---------- 5. 主循环 ----------
  for (s in 1:kk) {
    # 风险集贡献：直接取累积和对应位置
    risk_contrib <- cum_exp_eta_x[pos[s], ]

    # 事件贡献：只处理该时间点的事件个体
    idx_event <- which(event_times == tt1[s])
    if (length(idx_event) > 0) {
      exp_eta_event <- event_exp_eta[idx_event]
      x_event <- event_x[idx_event, , drop = FALSE]

      BCm <- gS[s] * exp_eta_event
      # 数值稳定计算权重
      exp_neg_BCm <- exp(-BCm)
      numerator <- exp_eta_event * (exp_neg_BCm + BCm * exp_neg_BCm - 1)
      denominator <- (1 - exp_neg_BCm)^2
      # 当分母接近 0 时（BCm 很小），用近似值避免除零
      weight <- ifelse(denominator > 1e-12, numerator / denominator, 0.5 * exp_eta_event * BCm)
      event_contrib <- colSums(weight * x_event)
    } else {
      event_contrib <- rep(0, p_x)
    }

    BBC[s, ] <- event_contrib + risk_contrib
  }



  #计算CCC
  CCC=rep(0,(kk))

  for(s in 1:(kk))
  {
    CCm=gS[s]*exp(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)
    CCC[s]=sum(exp(2*(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)-CCm)/(1-exp(-CCm))^2)
  }

  # ============================================
  # 使用 outer 和矩阵乘法批量计算 BC
  # ============================================

  p_x <- ncol(xxx)                  # 协变量个数
  M_len <- length(M_list)           # M 的个数
  unique_ids <- unique(id)
  K <- length(unique_ids)
  kk <- length(tt1)                 # 事件时间点数

  # 1. 预计算每个个体的数据（保持原始顺序）
  individual_data <- list()
  for (i in unique_ids) {
    idx <- which(id == i)
    t_i <- t2[idx]                     # 原始顺序
    mu_i <- mu2[idx]                   # 原始顺序
    sqrt_mu_i <- sqrt(mu_i)
    X_i <- as.matrix(xxx[idx, , drop = FALSE])   # n_i × p_x
    # A_i = X_i * sqrt_mu_i (逐行乘，结果 n_i × p_x)
    A_i <- X_i * sqrt_mu_i
    individual_data[[as.character(i)]] <- list(
      t = t_i,
      A = A_i,
      sqrt_mu = sqrt_mu_i,
      n_i = length(t_i)
    )
  }

  # 2. 对每个 M 计算 BC_m
  BC_all <- matrix(0, nrow = M_len * p_x, ncol = kk)

  for (m in 1:M_len) {
    M <- M_list[[m]]

    # 初始化 BC_m 矩阵 (p_x × kk)
    BC_m <- matrix(0, nrow = p_x, ncol = kk)

    # 对每个个体计算贡献
    for (i in unique_ids) {
      data_i <- individual_data[[as.character(i)]]
      t_i <- data_i$t
      A_i <- data_i$A                     # n_i × p_x
      sqrt_mu_i <- data_i$sqrt_mu
      n_i <- data_i$n_i

      # 计算 D_i = (A_i^T %*% M) * sqrt_mu_i (逐列乘)
      # A_i^T 是 p_x × n_i, M 是 n_i × n_i（注意每个个体的 n_i 相同）
      # 但原始 M 是全局的 n × n，这里假设每个个体都使用同一个 M（即 M_list 中的 M）
      # 且 n_i = n，所以可以直接用
      C_i <- crossprod(A_i, M)            # p_x × n_i
      D_i <- sweep(C_i, 2, sqrt_mu_i, "*")  # 逐列乘 sqrt_mu_i

      # 构建指示矩阵 I_i: n_i × kk, I_i[j,s] = 1 if t_i[j] >= tt1[s]
      # 利用 outer 生成逻辑矩阵，并转换为数值 0/1
      I_i <- outer(t_i, tt1, ">=") * 1.0   # n_i × kk

      # 计算该个体对 BC_m 的贡献：BC_m_i = D_i %*% I_i (p_x × kk)
      BC_m_i <- D_i %*% I_i
      BC_m <- BC_m + BC_m_i
    }

    # 将 BC_m 存入 BC_all 的对应行块
    start_row <- (m-1)*p_x + 1
    end_row <- m*p_x
    BC_all[start_row:end_row, ] <- BC_m
  }

  # 3. 最终计算 BC
  BC <- (1 / K) * t(G1) %*% ginv(C) %*% BC_all


  M22=-sdm
  M23=BC
  M32=t(t(BBC))
  M33=diag(CCC)

  M=rbind(cbind(M22,M23),cbind(M32,M33))


  ################################### 相对快速fdm，结果正确

  # 预计算全局矩阵 H = (1/K) * t(G1) %*% ginv(C)
  H <- (1 / K) * t(G1) %*% ginv(C)   # p_x × (M_len * p_x)

  # 基础维度
  K <- length(unique(id))
  kk <- length(tt1)
  p_x <- ncol(xxx)

  # 存储每个个体的组合向量
  all_vecs <- vector("list", K)

  # 循环每个个体（与原始代码完全相同的顺序）
  for (i in unique(id)) {
    idx <- which(id == i)

    # ---------- fdv 部分：严格按原始公式计算，但预计算公共矩阵 ----------
    # 提取该个体的数据（原始顺序）
    xxx1 <- xxx[idx, , drop = FALSE]   # n_i × p_x
    t21 <- t2[idx]
    c111 <- c1[idx]
    g11 <- Lambda[idx]
    z22 <- z2[idx, , drop = FALSE]     # 与 xxx1 相同
    mu22 <- mu2[idx]

    # 原始代码中的中间矩阵（对角阵）
    mu22m <- diag(mu22)
    sqrt_mu22m <- diag(sqrt(mu22))
    sqrt_mu22m_inv <- ginv(sqrt_mu22m)   # 对角阵，对角线为 1/sqrt(mu22)
    G2 <- diag(g11)
    c22 <- c111
    C2 <- (c22 / g11) - mu22

    # 原始公式：A_fdv0 = t(mu22m %*% z22) %*% ginv(sqrt(mu22m))
    mu22m_z22 <- mu22m %*% z22           # n_i × p_x
    A_fdv0 <- t(mu22m_z22) %*% sqrt_mu22m_inv   # p_x × n_i

    # 原始公式：B_fdv0 = ginv(sqrt(mu22m)) %*% G2 %*% C2
    G2_C2 <- G2 %*% C2                   # n_i × 1
    B_fdv0 <- sqrt_mu22m_inv %*% G2_C2   # n_i × 1

    # 对每个 M 计算 fdv0 = A_fdv0 %*% M %*% B_fdv0，并垂直堆叠
    fdv0 <- do.call(rbind, lapply(M_list, function(M) A_fdv0 %*% M %*% B_fdv0))
    fdv <- as.vector(H %*% fdv0)        # p_x × 1

    # ---------- d11 部分：严格按原始循环，但预计算 exp_eta ----------
    exp_eta <- as.vector(exp(xxx1 %*% be))   # 预计算指数，避免重复
    gg_i <- gg1[idx]

    d11 <- numeric(kk)
    for (s in 1:kk) {
      # 事件部分（原始公式）
      idx_event <- which(c111 == 1 & t21 == tt1[s])
      part1 <- if (length(idx_event) > 0) {
        eta_event <- exp_eta[idx_event]
        sum(eta_event / (1 - exp(-gS[s] * eta_event)))
      } else 0

      # 风险集部分（原始公式）
      idx_risk <- which(t21 >= tt1[s])
      part2 <- sum(gg_i[idx_risk] * exp_eta[idx_risk])

      d11[s] <- part1 - part2
    }

    # 存储该个体的组合向量
    all_vecs[[which(unique(id) == i)]] <- c(fdv, d11)
  }

  # 一次性计算 fdm = sum_i vec_i %*% t(vec_i)
  U <- do.call(rbind, all_vecs)      # K × (p_x + kk)
  fdm <- crossprod(U)                # (p_x+kk) × (p_x+kk)

  # 1. 提取分块
  M11_block <- -sdm                     # p_x × p_x
  M12_block <- BC                       # p_x × kk
  M21_block <- BBC                      # kk × p_x
  M22_inv_vec <- 1 / CCC                # kk 维向量（对角元倒数）

  # 2. 计算 Schur complement: S = M11 - M12 * diag(M22_inv_vec) * M21
  M12_times_Dinv <- sweep(M12_block, 2, M22_inv_vec, "*")   # p_x × kk
  Schur_mat <- M11_block - M12_times_Dinv %*% M21_block      # p_x × p_x

  # 3. 求 Schur 补的逆（即 Minv 的左上角）
  Minv_11_mat <- tryCatch(solve(Schur_mat), error = function(e) MASS::ginv(Schur_mat))

  # 4. 计算 naive 方差（V2）
  naive_var_vec <- diag(Minv_11_mat)

  # 5. 计算 Minv 的前 p_x 行
  Minv_12_mat <- - Minv_11_mat %*% M12_times_Dinv            # p_x × kk
  Minv_top_mat <- cbind(Minv_11_mat, Minv_12_mat)            # p_x × (p_x + kk)

  # 6. 计算 sandwich 方差（V1）
  sandwich_var_vec <- numeric(p_x)
  for (j in 1:p_x) {
    row_vec <- Minv_top_mat[j, ]          # 行向量
    temp_vec <- fdm %*% row_vec           # 矩阵乘向量
    sandwich_var_vec[j] <- row_vec %*% temp_vec
  }
  # 输出结果
  sandv <- sandwich_var_vec
  naivv <- naive_var_vec
  niuCI_lower <- betainit - 1.96 * sqrt(sandv)
  niuCI_upper <- betainit + 1.96 * sqrt(sandv)
  p_value = 2*(1-pnorm(abs(betainit/sqrt(sandv))))
  df_beta = data.frame(betainit,p_value,sandv,KK1,naivv,niuCI_lower,niuCI_upper)
  row.names(df_beta) = beta_name
  return(df_beta)
}
