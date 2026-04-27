#' @title fit marginal proportional hazard model for imbalance clustered survival data under QIF
#'
#' @param formula a formula expression, of the form \code{response ~ predictors}. The \code{response} is a \code{Surv} object with right censoring.
#' @param data a data frame in which to interpret the variables named in the \code{formula}.
#' @param corstr  a character string specifying the correlation structure. The following are permitted: \code{def},\code{IND}, \code{EXC} and \code{AR1}.
#' @param M_list_def Customized base matrix list
#' @param maxit the maximum number of iterations
#' @param maxit_beta the maximum number of iterations for beta
#' @param tol tolerance for convergence. The default is \code{eps = 1e-6}
#'
#' @return return beta parameters
#' @export
#'
#' @import MASS
#' @import Matrix
#' @importFrom survival Surv
imbqifph = function(formula,data,corstr = "EXC",M_list_def = NULL,maxit = 100, maxit_beta = 100,tol = 1e-6)
{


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
  # n=length(id)/K

  new_id<-cluster2$id
  new_uid<-sort(unique(new_id))
  Kn<- dim(cluster2)[1]
  n<- rep(0,length(new_uid))
  for(i in 1:length(new_uid))
  { n[i]<- sum(id==i) }

  n_max=max(n)

  t11=sort(t2)
  c11=c1[order(t2)]
  x111=xxx[order(t2),]

  tt1=unique(t11[c11==1])
  kk=length(table(t11[c11==1]))
  dd=as.matrix(table(t11[c11==1]))

  gg1=rep(1,length(c1))
  g11=gg1[order(t2)]

  X1=xxx

  generate_basis_matrices <- function(n_i, corstr = corstr,mat_list = M_list_def) {
    if (corstr == "EXC") {
      # 可交换结构（EXC）的基矩阵
      M1 <- diag(n_i)
      M2 <- matrix(1, n_i, n_i)
      diag(M2) <- 0
      if (n_i > 1) {
        # 与原代码一致：首尾元素为 0.955
        M2[1, n_i] <- 0.955
        M2[n_i, 1] <- 0.955
      }
      return(list(M1, M2))

    } else if (corstr == "AR1") {
      # 一阶自回归结构（AR1）的基矩阵（不依赖 ρ）
      M1 <- diag(n_i)                               # 单位矩阵
      M2 <- matrix(0, n_i, n_i)                     # 相邻观测矩阵
      if (n_i > 1) {
        for (j in 1:(n_i-1)) {
          M2[j, j+1] <- 1
          M2[j+1, j] <- 1
        }
      }
      M3 <- matrix(0, n_i, n_i)                     # 边界效应矩阵

      M3[1, 1] <- 1
      if (n_i > 1) M3[n_i, n_i] <- 1
      return(list(M1, M2, M3))

    } else if (corstr == "def"){
      submatrices <- lapply(mat_list, function(mat) {
        # 检查 n 是否超出矩阵维度，如果超出则取整个矩阵（或根据需求报错）
        if (n_i > nrow(mat) || n_i > ncol(mat)) {
          stop("n 大于矩阵维度，返回原矩阵")
        }
        mat[1:n_i, 1:n_i, drop = FALSE]  # drop = FALSE 确保结果仍是矩阵
      })
      return(submatrices)
    }else {
      stop("Unsupported correlation structure. Please choose 'EXC' or 'AR1'.")
    }
  }

  Lambda=t2
  beta=matrix(rep(0,dim(xxx)[2]),ncol=1)

  gSSS1=rep(0,kk)
  KK1=1

  beta0=matrix(rep(0,dim(xxx)[2]),ncol=1)
  betainit=beta0

  repeat{
    step=0
    gSS=rep(0,kk)
    gSS1=rep(1,kk)

    # 1. 计算所有个体的风险分数
    risk <- exp(x111 %*% betainit)

    # 2. 计算从后向前的累积风险分数
    cumrisk_rev <- rev(cumsum(rev(risk)))

    # 3. 找到每个事件时间在排序数据中的起始位置
    idx_event <- match(tt1, t11)

    # 4. 提取每个事件时间的风险集和
    denom <- cumrisk_rev[idx_event]

    # 5. 计算累积基准风险和 gSS1
    gSS <- cumsum(dd / denom)
    gSS1 <- exp(-gSS)

    # 优化计算 gSS2 和 gSS3（使用向量化操作）
    # 预计算线性预测
    eta <- xxx %*% betainit   # 长度为 Kn 的向量

    # 定位每个个体在事件时间中的区间索引（0 ~ kk）
    pos <- findInterval(t2, tt1)

    # 初始化结果向量
    gSS2 <- numeric(Kn)
    gSS3 <- numeric(Kn)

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

    Lambda <- gSS3


    Y1=c1/Lambda
    W1=diag(Lambda)

    mu=exp(X1%*%betainit)

    repeat
    {
      S1=Y1-mu

      # ================= 基矩阵生成函数 =================


      # ================= 计算 G 和 C =================
      # 假设已在外部定义了以下变量：
      #   corstr : "EXC" 或 "AR1"
      #   X1     : 协变量矩阵
      #   mu     : 均值向量（长度为 Kn）
      #   Lambda : 基准累积风险（长度为 Kn）
      #   S1     : 残差向量（长度为 Kn）
      #   id     : 个体编号向量（长度为 Kn）

      # 根据 corstr 确定基矩阵个数
      #n_M <- ifelse(corstr == "EXC", 2, 3)
      n_M <- switch(corstr,
                    EXC = 2,
                    AR1 = 3,
                    length(M_list_def))   # 默认值

      p_x <- ncol(X1)

      # 初始化累加器
      G_total <- matrix(0, nrow = n_M * p_x, ncol = 1)
      C_total <- matrix(0, nrow = n_M * p_x, ncol = n_M * p_x)

      # 对每个群组循环
      unique_ids <- unique(id)
      for (i in unique_ids) {
        idx <- which(id == i)
        n_i <- length(idx)

        # 提取当前簇的变量
        X_i <- X1[idx, , drop = FALSE]      # n_i × p
        mu_i <- mu[idx]                     # n_i 向量
        Lambda_i <- Lambda[idx]             # n_i 向量
        S1_i <- S1[idx]                     # n_i 向量

        # 公共部分（向量化）
        sqrt_mu_i <- sqrt(mu_i)
        inv_sqrt_mu_i <- 1 / sqrt_mu_i      # 数值稳定性可加 pmax
        D1_i <- X_i * mu_i                  # n_i × p，等于 diag(mu_i) %*% X_i

        # 生成当前簇的基矩阵列表
        M_list_i <- generate_basis_matrices(n_i, corstr = corstr,mat_list = M_list_def)

        # 公共的 w = inv_sqrt_mu_i * (Lambda_i * S1_i)
        w <- inv_sqrt_mu_i * (Lambda_i * S1_i)   # n_i × 1

        # 计算每个基矩阵的贡献
        G_i_parts <- list()
        for (m in seq_along(M_list_i)) {
          M_m <- M_list_i[[m]]
          Mw <- M_m %*% w                       # n_i × 1
          temp <- inv_sqrt_mu_i * Mw            # n_i × 1
          G_m_i <- t(D1_i) %*% temp             # p × 1
          G_i_parts[[m]] <- G_m_i
        }

        # 合并成一个大列向量 G_i（(n_M * p) × 1）
        G_i <- do.call(rbind, G_i_parts)

        # 累加 G_total 和 C_total
        G_total <- G_total + G_i
        C_total <- C_total + G_i %*% t(G_i)
      }

      # 最终结果
      G <- G_total
      C <- C_total

      # ========== 计算 G1（导数矩阵）适配多基矩阵 ==========
      # 假设已有：
      #   p_x        : 协变量个数（即 ncol(X1)）
      #   corstr     : "EXC" 或 "AR1"
      #   M_list     : 基矩阵列表（针对最大簇大小的预定义矩阵，或动态生成）
      #   unique_ids : 所有个体的唯一 ID
      #   group_data : 可选，但我们可以直接使用原始数据

      # 获取基矩阵个数
      n_M <- switch(corstr,
                    EXC = 2,
                    AR1 = 3,
                    length(M_list_def))   # 默认值

      # 初始化结果列表，每个元素是一个 p_x × p_x 的矩阵
      G_results <- lapply(1:n_M, function(k) matrix(0, p_x, p_x))

      # 遍历每个群组
      for (i in unique_ids) {
        idx <- which(id == i)
        n_i <- length(idx)

        # 提取当前群组的数据
        z <- X1[idx, , drop = FALSE]          # n_i × p_x
        c <- c1[idx]                          # n_i
        Lam <- Lambda[idx]                    # n_i
        mu_i <- mu[idx]                       # n_i

        # 公共量（与基矩阵无关）
        sqrt_mu <- sqrt(mu_i)
        inv_sqrt_mu <- 1 / sqrt_mu

        # 生成当前簇的基矩阵列表（按大小动态生成）
        M_list_i <- generate_basis_matrices(n_i, corstr = corstr ,mat_list = M_list_def)

        # 对每个基矩阵 k
        for (k in 1:n_M) {
          M <- M_list_i[[k]]

          # 计算 BB1 = diag(sqrt_mu) %*% M %*% diag(inv_sqrt_mu)
          BB1 <- (sqrt_mu %*% t(inv_sqrt_mu)) * M   # n_i × n_i

          # 公共向量（简化原代码中的 G2_C2 = diag(Lam) %*% ((c/Lam)-mu)）
          G2_C2 <- c - Lam * mu_i                   # n_i × 1

          # E2 = z * mu_i（n_i × p_x）
          E2 <- z * mu_i

          # D2_E2 = BB1 %*% (Lam * E2)  → n_i × p_x
          D2_E2 <- BB1 %*% (Lam * E2)

          # BB1_G2C2 = BB1 %*% G2_C2  → n_i × 1
          BB1_G2C2 <- BB1 %*% G2_C2

          # 初始化当前基矩阵的导数矩阵 G_current（p_x × p_x）
          G_current <- matrix(0, p_x, p_x)

          # 对协变量 w 循环
          for (w in 1:p_x) {
            zw <- z[, w]
            # BB1_zw_G2C2 = BB1 %*% (zw * G2_C2)  → n_i × 1
            BB1_zw_G2C2 <- BB1 %*% (zw * G2_C2)

            for (v in 1:p_x) {
              zv <- z[, v]
              # term1 = t(zv) %*% (B2 %*% G2_C2)
              # 利用公式：B2 %*% G2_C2 = 0.5 * (zw * BB1_G2C2 - BB1_zw_G2C2)
              temp <- 0.5 * (zw * BB1_G2C2 - BB1_zw_G2C2)
              term1 <- sum(zv * temp)

              # term2 = t(zv) %*% (D2_E2[, w])
              term2 <- sum(zv * D2_E2[, w])

              G_current[v, w] <- term1 - term2
            }
          }

          # 累加结果到对应的 G_results[[k]]
          G_results[[k]] <- G_results[[k]] + G_current
        }
      }

      # 垂直堆叠所有基矩阵的导数矩阵，得到 G1
      G1 <- do.call(rbind, G_results)
      #print(dim(G1))


      # 预计算 C 的广义逆（若可逆则用 solve，否则 ginv）
      C_inv <- tryCatch(solve(C), error = function(e) ginv(C))

      # 计算公共部分，避免重复
      C_inv_G  <- C_inv %*% G
      C_inv_G1 <- C_inv %*% G1

      # 计算 Q、Q1、Q2
      Q  <- crossprod(G,  C_inv_G)   # 等价于 t(G) %*% C_inv %*% G
      Q1 <- crossprod(G1, C_inv_G)   # 等价于 t(G1) %*% C_inv %*% G
      Q2 <- crossprod(G1, C_inv_G1)  # 等价于 t(G1) %*% C_inv %*% G1

      step <- step + 1
      beta1 <- betainit

      # 求解线性方程组 Q2 * delta = Q1，避免显式求逆
      delta <- tryCatch(solve(Q2, Q1), error = function(e) ginv(Q2) %*% Q1)
      betainit <- betainit - delta
      beta0 <- betainit

      if((any(abs(beta1-betainit)>tol)) &&(step <maxit_beta) )
      {
        mu=exp(X1%*%betainit)
        #print(c('##',step))
        #print(beta1)
        #print(betainit)
      }
      else
      {
        # print(c(beta1,betainit))
        break
      }
    }

    if ((any(abs(betainit-beta)>tol) || any(abs(gSS1-gSSS1)>tol) ) &&(KK1 < maxit))
    {
      #print(c("######",KK1))
      # print(beta)
      #  print(betainit)
      beta<-betainit
      gSSS1<-gSS1
      Lambda<-gSS3
      KK1<-KK1+1
    }

    else  break
  }

  "##############for  Asymptotic covariance matrix###############################"


  be=beta
  gS=c(gSS[1],gSS[2:kk]-gSS[1:(kk-1)])

  # gg1=rep(1,K*n)
  gg1=rep(1,Kn)
  xxxx=xxx

  z2=cbind(xxx)

  c2=c1

  mu2=exp(z2%*%beta)

  #   B2=matrix(0,n,n)
  ABC1=rep(0,K)
  #   VA1=matrix(0,1,1)
  VA1=matrix(0,dim(z2)[2],dim(z2)[2])

  sdm=(1/K)*Q2

  BBC=matrix(0,kk,dim(xxxx)[2])
  for(j in 1:dim(z2)[2])
  {
    for(s in 1:(kk))
    {
      BCm=gS[s]*exp(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)
      BBC[s,j]=sum(exp(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)*(exp(-BCm)+BCm*exp(-BCm)-1)/((1-exp(-BCm))^2)*xxxx[(c1==1)&(t2==tt1[s]),j])+
        sum(gg1[t2>=tt1[s]]*exp(xxxx[t2>=tt1[s],]%*%be)*xxxx[t2>=tt1[s],j])
    }
  }


  CCC=rep(0,(kk))

  for(s in 1:(kk))
  {
    CCm=gS[s]*exp(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)
    CCC[s]=sum(exp(2*(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)-CCm)/(1-exp(-CCm))^2)
  }

  # ============================================
  # 在每个簇内动态生成基矩阵，计算 BC
  # ============================================

  # 假设已有变量：
  #   xxx        : 协变量矩阵（原始顺序）
  #   t2         : 时间变量（原始顺序）
  #   mu2        : 均值向量（原始顺序，即最终迭代的 mu）
  #   id         : 个体标识
  #   tt1        : 唯一事件时间点（已排序）
  #   K          : 个体数
  #   kk         : 事件时间点个数
  #   p_x        : 协变量个数
  #   corstr     : 相关结构类型 ("EXC" 或 "AR1")
  #   G1         : 最终迭代的导数矩阵
  #   C          : 最终迭代的协方差矩阵

  # 基矩阵个数（根据 corstr 确定）
  M_len <- n_M

  unique_ids <- unique(id)
  K <- length(unique_ids)

  # 1. 预计算每个个体的数据（原始顺序，避免重复计算）
  individual_data <- list()
  for (i in unique_ids) {
    idx <- which(id == i)
    t_i <- t2[idx]                     # 该个体时间向量
    mu_i <- mu2[idx]                   # 该个体均值向量
    sqrt_mu_i <- sqrt(mu_i)            # 平方根
    X_i <- as.matrix(xxx[idx, , drop = FALSE])   # n_i × p_x
    # A_i = X_i * sqrt_mu_i
    A_i <- X_i * sqrt_mu_i
    individual_data[[as.character(i)]] <- list(
      t = t_i,
      A = A_i,
      sqrt_mu = sqrt_mu_i,
      n_i = length(t_i)
    )
  }

  # 2. 对每个基矩阵 m 计算 BC_m（p_x × kk）
  BC_all <- matrix(0, nrow = M_len * p_x, ncol = kk)

  for (m in 1:M_len) {
    BC_m <- matrix(0, nrow = p_x, ncol = kk)

    # 对每个个体累加贡献
    for (i in unique_ids) {
      data_i <- individual_data[[as.character(i)]]
      t_i <- data_i$t
      A_i <- data_i$A                  # n_i × p_x
      sqrt_mu_i <- data_i$sqrt_mu
      n_i <- data_i$n_i

      # 动态生成当前簇的基矩阵列表
      M_list_i <- generate_basis_matrices(n_i, corstr = corstr,mat_list = M_list_def)
      # 取出第 m 个基矩阵
      M_i <- M_list_i[[m]]             # n_i × n_i

      # 计算 D_i = t(A_i) %*% M_i   （p_x × n_i）
      D_i <- crossprod(A_i, M_i)
      # 对列乘以 sqrt_mu_i
      D_i <- sweep(D_i, 2, sqrt_mu_i, "*")

      # 构建指示矩阵 I_i：n_i × kk, I_i[j,s] = 1 if t_i[j] >= tt1[s]
      I_i <- outer(t_i, tt1, ">=") * 1.0

      # 该个体对 BC_m 的贡献
      BC_m_i <- D_i %*% I_i            # p_x × kk
      BC_m <- BC_m + BC_m_i
    }

    # 将 BC_m 存入 BC_all 的对应行块
    start_row <- (m-1)*p_x + 1
    end_row <- m * p_x
    BC_all[start_row:end_row, ] <- BC_m
  }

  # 3. 最终计算 BC（与原公式一致）
  C_inv <- tryCatch(solve(C), error = function(e) ginv(C))
  BC <- (1 / K) * t(G1) %*% C_inv %*% BC_all

  M22=-sdm
  M23=BC
  M32=t(t(BBC))
  M33=diag(CCC)

  M=rbind(cbind(M22,M23),cbind(M32,M33))

  # ============================================
  # 向量化计算 fdm（每个簇动态生成基矩阵）
  # ============================================
  # 确保 gS 已定义（基准风险增量）
  if (!exists("gS")) {
    gS <- c(gSS[1], diff(gSS))
  }

  # 预计算全局矩阵 H = (1/K) * t(G1) %*% ginv(C)
  C_inv <- tryCatch(solve(C), error = function(e) ginv(C))
  H <- (1 / K) * t(G1) %*% C_inv   # p_x × (M_len * p_x)

  # 基础维度
  K <- length(unique(id))
  kk <- length(tt1)
  p_x <- ncol(xxx)
  M_len <- ifelse(corstr == "EXC", 2, 3)   # 基矩阵个数

  # 存储每个个体的组合向量
  all_vecs <- vector("list", K)

  # 循环每个个体（与原始顺序一致）
  unique_ids <- unique(id)
  for (i in seq_along(unique_ids)) {
    idx <- which(id == unique_ids[i])
    n_i <- length(idx)

    # ---------- fdv 部分 ----------
    xxx1 <- xxx[idx, , drop = FALSE]   # n_i × p_x
    t21 <- t2[idx]
    c111 <- c1[idx]
    g11 <- Lambda[idx]                 # 基准风险
    mu22 <- mu2[idx]                   # 均值
    sqrt_mu22 <- sqrt(mu22)
    inv_sqrt_mu22 <- 1 / sqrt_mu22     # 对角线元素倒数

    # 计算 A = t(mu22m %*% z22) %*% diag(inv_sqrt_mu22)
    mu22m_z22 <- mu22 * xxx1           # n_i × p_x
    A <- t(mu22m_z22) %*% diag(inv_sqrt_mu22)   # p_x × n_i

    # 计算 B = diag(inv_sqrt_mu22) %*% G2 %*% C2
    G2_C2 <- g11 * ((c111 / g11) - mu22)   # n_i × 1
    B <- diag(inv_sqrt_mu22) %*% G2_C2     # n_i × 1

    # 为当前簇生成基矩阵列表（动态生成）
    M_list_i <- generate_basis_matrices(n_i, corstr = corstr,mat_list = M_list_def)

    # 对每个基矩阵计算 fdv0 的分量
    fdv0_parts <- lapply(M_list_i, function(M) A %*% M %*% B)   # 每个是 p_x × 1
    fdv0 <- do.call(rbind, fdv0_parts)      # (M_len * p_x) × 1
    fdv <- as.vector(H %*% fdv0)            # p_x × 1

    # ---------- d11 部分 ----------
    exp_eta <- as.vector(exp(xxx1 %*% betainit))   # 预计算指数
    gg_i <- gg1[idx]   # 原代码中 gg1 为全1向量

    d11 <- numeric(kk)
    for (s in 1:kk) {
      # 事件部分
      idx_event <- which(c111 == 1 & t21 == tt1[s])
      part1 <- if (length(idx_event) > 0) {
        eta_event <- exp_eta[idx_event]
        sum(eta_event / (1 - exp(-gS[s] * eta_event)))
      } else 0

      # 风险集部分
      idx_risk <- which(t21 >= tt1[s])
      part2 <- sum(gg_i[idx_risk] * exp_eta[idx_risk])

      d11[s] <- part1 - part2
    }

    # 存储该个体的组合向量
    all_vecs[[i]] <- c(fdv, d11)
  }

  # 一次性计算 fdm = sum_i vec_i %*% t(vec_i)
  U <- do.call(rbind, all_vecs)   # K × (p_x + kk)
  fdm <- crossprod(U)             # (p_x+kk) × (p_x+kk)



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
