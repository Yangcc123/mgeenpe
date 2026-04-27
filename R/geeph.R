#' @title fit marginal proportional hazard model for clustered survival data under Generalized estimating equations
#'
#' @param formula a formula expression, of the form \code{response ~ predictors}. The \code{response} is a \code{Surv} object with right censoring.
#' @param data a data frame in which to interpret the variables named in the \code{formula}.
#' @param corstr a character string specifying the correlation structure. The following are permitted: \code{def},\code{IND}, \code{EXC} and \code{AR1}.
#' @param R_def the specified correlation matrix or the estimated correlation matrix
#' @param maxit the maximum number of iterations
#' @param maxit_rho the maximum number of iterations for rho
#' @param maxit_beta the maximum number of iterations for beta
#' @param tol tolerance for convergence. The default is \code{eps = 1e-6}
#'
#' @return If IND, return both beta and Lambda parameters as a list;For other correlation structures, return only beta parameters
#' @export
#'
#' @import MASS
#' @import Matrix
#' @importFrom survival Surv
#'
geeph <- function(formula,data, corstr = "AR1", R_def = NULL,maxit = 100, maxit_rho = 30, maxit_beta = 100,tol = 1e-6)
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
  n=length(id)/K

  cens=c1

  t11=sort(t2)
  c11=c1[order(t2)]
  x111=xxx[order(t2),]

  #tt1=unique(t11[c11==1])
  #转化为数值向量
  tt1 <- as.numeric(unique(t11[c11==1]))
  kk=length(table(t11[c11==1]))
  #dd=as.matrix(table(t11[c11==1]))
  # 注意：dd 最好转为向量形式
  dd <- as.vector(table(t11[c11 == 1]))          # 每个事件时间对应的死亡数

  gg1=rep(1,length(c1))
  g11=gg1[order(t2)]

  X1=xxx
  Y1=matrix(cluster2$cens,ncol=1)

  betainit=matrix(rep(0,dim(xxx)[2]),ncol=1)
  p_x = nrow(betainit)
  beta2=matrix(rep(0,dim(xxx)[2]),ncol=1)
  gSSS1=rep(0,kk)
  KK1=1


  # ----- 辅助函数 -----
  AR1 <- function(n, rho) {
    exponent <- abs(0:(n-1))
    toeplitz(rho^exponent)
  }

  repeat{

    gSS=rep(0,kk)
    gSS1=rep(1,kk)

    # 假设已有排序后的数据：t11, x111, c11, betainit, tt1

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

    gSS1=exp(-gSS)
    #
    gSS2=rep(0,K*n)
    gSS3=rep(0,K*n)
    #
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

    W1=diag(Lambda)

    SK1=1
    beta1=matrix(rep(0,dim(xxx)[2]),ncol=1)

    repeat{
      mu=exp(X1%*%betainit)
      newY1=c1/Lambda

      res=as.vector((newY1-mu)/sqrt(mu))
      rres=0

      pphi=(sum(res^2)/(K*n-dim(X1)[2]))#这里散步参数的估计方式是多维的情况下，需要减去p的维度
      #  pphi=1

      res=matrix(res,ncol=K)
      res=t(res)

      if(corstr == "AR1"){
        for(i in 1:K)
        {
          for(j in 1:(n-1))
            rres=rres+res[i,j]*(res[i,(j+1)])
        }
        #rho=(pphi^(-1))*rres/(K*n*(n-1)/2-dim(X1)[2])
        rho=(pphi^(-1))*rres/(K*n*-K-dim(X1)[2])#AR1相关系数的估计值
      }else if (corstr == "EXC") {
        for(i in 1:K)
        {
          for(j in 1:(n-1))
            rres=rres+res[i,j]*sum(res[i,(j+1):n])
        }
        rho=(pphi^(-1))*rres/(K*n*(n-1)/2-dim(X1)[2])
      }else if (corstr == "def") {
        rho = 0
      }else if (corstr == "IND") {
        rho = 0
      }

      SK=1
      repeat{

        #初始化累加矩阵和向量
        A_all <- matrix(0, nrow = p_x, ncol = p_x)
        b_all <- numeric(p_x)

        # 生成当前相关矩阵（所有聚类相同）
        if(corstr == "AR1"){
          #rho=(pphi^(-1))*rres/(K*n*-K-dim(X1)[2])#AR1相关系数的估计值
          R1 <- AR1(n, rho)
        }else if (corstr == "EXC") {
          #rho=(pphi^(-1))*rres/(K*n*(n-1)/2-dim(X1)[2])
          R1=matrix(rho,n,n)
          diag(R1)=1
        }else if (corstr == "def") {
          R1 = R_def
        }else if (corstr == "IND") {
          R1 = diag(n)
        }

        # 循环每个聚类
        for (i in 1:K) {
          idx <- which(id == i)                     # 该聚类的观测索引（长度为 n）

          # 提取子集数据
          mu_i      <- mu[idx]
          sqrt_mu_i <- sqrt(mu_i)
          X_i       <- X1[idx, , drop = FALSE]      # n x p 矩阵
          newY_i    <- newY1[idx]
          Lambda_i  <- Lambda[idx]

          # 构造该聚类的加权设计矩阵 D_i (n x p)
          D_i <- mu_i * X_i   # 相当于 diag(mu_i) %*% X_i

          # 构造协方差矩阵 V_i (n x n)
          # V_i = diag(sqrt_mu_i) %*% R1 %*% diag(sqrt_mu_i) * pphi
          V_i <- outer(sqrt_mu_i, sqrt_mu_i) * R1 * pphi

          # 求逆（优先使用 Cholesky 分解，若失败则回退到广义逆）
          invV_i <- tryCatch({
            cholV <- chol(V_i)
            chol2inv(cholV)
          }, error = function(e) {
            MASS::ginv(V_i)   # 需要加载 MASS 包
          })

          # 计算加权逆矩阵 invV_i %*% W_i，其中 W_i = diag(Lambda_i)
          invV_i_w <- sweep(invV_i, 2, Lambda_i, "*")

          # 计算该聚类的工作响应向量 Z_i
          Z_i <- D_i %*% betainit + (newY_i - mu_i)

          # 累加贡献
          A_all <- A_all + crossprod(D_i, invV_i_w %*% D_i)   # t(D_i) %*% invV_i_w %*% D_i
          b_all <- b_all + crossprod(D_i, invV_i_w %*% Z_i)   # t(D_i) %*% invV_i_w %*% Z_i
        }

        # 求解更新后的回归系数
        geebeta <- solve(A_all, b_all)

        if(any(abs(geebeta-betainit)>tol) && (SK< maxit_beta))
        {
          betainit<-geebeta
          mu=exp(X1%*%betainit)
          SK=SK+1
        }
        else break

      }

      if(any(abs(betainit-beta1)>tol) && (SK1< maxit_rho))

      {  beta1=betainit
      # mu=exp(X1%*%betainit)
      SK1=SK1+1
      }

      else break
    }


    if ((any(abs(betainit-beta2)>tol) || any(abs(gSS1-gSSS1)>tol ) )&&(KK1 < maxit))
    {
      beta2<-betainit
      gSSS1<-gSS1
      # Lambda<-gSS3
      KK1<-KK1+1
    }


    else  break
  }


  ############################
  ##    variance estimate   ##
  ############################
  ###
  # #  for beta variance
  betacorr=rho
  # betascale=pphi
  betascale=1
  # betacorr=0

  be=betainit
  gS=c(gSS[1],gSS[2:kk]-gSS[1:(kk-1)])

  gg1=rep(1,K*n)
  xxxx=xxx

  # 调整最终相关性结构
  ###################################
  if(corstr == "AR1"){
    Q1 <- AR1(n, rho)
    IQ1=ginv(Q1)
  }else if (corstr == "EXC") {
    Q1=matrix(rho,n,n)
    diag(Q1)=1
    IQ1=ginv(Q1)
  }else if (corstr == "def") {
    Q1 = R_def
    IQ1=ginv(R_def)
  }else if (corstr == "IND") {
    Q1 = diag(n)
    IQ1= diag(n)
  }


  # 计算 sdm
  z2=cbind(xxx)
  c2=c1
  mu2=exp(z2%*%betainit)

  B2=matrix(0,n,n)
  ABC1=rep(0,K)
  VA1=matrix(0,dim(z2)[2],dim(z2)[2])

  for(v in 1:(dim(z2)[2]))
  {
    for(w in 1:(dim(z2)[2]))
    {
      for(i in 1:K)
      {
        z22=z2[id==i,]

        A2=t(z22[,v])

        c22=c2[id==i]
        Lam22=Lambda[id==i]
        # t22=t2[id==i]

        mu22=mu2[id==i,]

        BB1=(mu22^(1/2))%*%((t(mu22))^(-1/2))*IQ1

        for(s in 1:n)
        {
          for(l in 1:n)
          {
            B2[s,l]=(1/2)*(z22[s,w]-z22[l,w])*BB1[s,l]
          }
        }

        C2=(c22/Lam22)-mu22
        D2=BB1
        E2=z22[,w]*mu22
        G2=diag(Lam22)
        ABC1[i]=A2%*%(B2%*%G2%*%C2-D2%*%G2%*%E2)

      }
      VA1[v,w]=sum(ABC1)*(betascale^(-1))

      ABC1=rep(0,K)
    }

  }

  sdm=VA1



  # 假设排序后的数据：t11, x111, c11
  # 已定义：p_x = nrow(betainit)
  # 已计算：be = betainit, gS, tt1, gg1（全1向量，此处忽略）

  # ==================== 优化 BBC 计算（向量化、累积和） ====================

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


  # 计算CCC
  CCC=rep(0,(kk))

  for(s in 1:(kk))
  {
    CCm=gS[s]*exp(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)
    CCC[s]=sum(exp(2*(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)-CCm)/(1-exp(-CCm))^2)
  }


  # 计算BC
  betascale_inv <- 1 / betascale
  BC <- matrix(0, p_x, kk)

  for (r in 1:p_x) {
    for (i in 1:K) {
      idx <- which(id == i)
      mu22 <- mu2[idx]
      xxx1 <- xxx[idx, r]
      t21 <- t2[idx]

      sqrt_mu <- sqrt(mu22)
      v <- sqrt_mu * xxx1
      w <- as.vector(IQ1 %*% v)
      contrib <- sqrt_mu * betascale_inv * w

      # 构造指示矩阵 ind_mat: n × kk, 元素为 1 当 t21[j] >= tt1[s]
      ind_mat <- outer(t21, tt1, ">=")
      # 累加贡献
      BC[r, ] <- BC[r, ] + colSums(contrib * ind_mat)
    }
  }

  # 构造M矩阵
  M22=-sdm
  M23=BC
  M32=BBC
  M33=diag(CCC)

  M=rbind(cbind(M22,M23),cbind(M32,M33))


  # ========== 优化 fdm 计算（收集向量版） ==========
  combined_list <- vector("list", K)   # 预分配列表

  for (i in 1:K) {
    idx <- which(id == i)

    # 提取聚类数据
    xxx1 <- xxxx[idx, , drop = FALSE]
    gg11 <- gg1[idx]
    c111 <- c1[idx]
    t21 <- as.numeric(t2[idx])          # 确保数值型
    g11 <- Lambda[idx]
    z22 <- z2[idx, , drop = FALSE]
    mu22 <- mu2[idx]
    c22 <- c2[idx]

    # ----- 计算 fdv -----
    sqrt_mu22 <- sqrt(mu22)
    A <- outer(sqrt_mu22, sqrt_mu22) * Q1 * betascale
    V_inv <- tryCatch({
      chol_A <- chol(A)
      chol2inv(chol_A)
    }, error = function(e) {
      ginv(A)
    })

    tmp1 <- mu22 * z22
    G2_C2 <- g11 * ((c22 / g11) - mu22)
    fdv <- t(tmp1) %*% (V_inv %*% G2_C2)

    # ----- 计算 d11 -----
    eta <- xxx1 %*% be
    exp_eta <- as.numeric(exp(eta))
    gg11_exp <- gg11 * exp_eta

    # 风险集矩阵（数值化）
    risk_mat <- outer(t21, tt1, ">=")
    storage.mode(risk_mat) <- "numeric"
    term2 <- colSums(risk_mat * gg11_exp)

    # 事件指示矩阵
    event_mat <- outer(t21, tt1, "==") & (c111 == 1)

    term1 <- numeric(kk)
    for (s in 1:kk) {
      idx_event <- event_mat[, s]
      if (any(idx_event)) {
        exp_eta_event <- exp_eta[idx_event]
        denom <- 1 - exp(-gS[s] * exp_eta_event)
        term1[s] <- sum(exp_eta_event / denom)
      } else {
        term1[s] <- 0
      }
    }
    d11 <- term1 - term2

    # 存储 combined 向量
    combined_list[[i]] <- c(fdv, d11)
  }

  # 合并所有向量为矩阵 U (K × (p_x+kk))
  U <- do.call(rbind, combined_list)

  # 一次性计算 fdm = U^T U
  fdm <- crossprod(U)

  # 计算sand
  # 1. 提取分块
  M11_block <- -sdm                     # 左上角 p_x × p_x
  M12_block <- BC                       # 右上角 p_x × kk
  M21_block <- BBC                      # 左下角 kk × p_x
  M22_inv_vec <- 1 / CCC                # 对角阵的逆（向量形式，kk 维）

  # 2. 计算 Schur complement: S = M11 - M12 * diag(M22_inv_vec) * M21
  # 先计算 M12 * diag(M22_inv_vec)
  M12_times_Dinv <- sweep(M12_block, 2, M22_inv_vec, "*")   # p_x × kk
  # 再计算 (M12 * diag(M22_inv_vec)) * M21
  Schur_mat <- M11_block - M12_times_Dinv %*% M21_block      # p_x × p_x

  # 3. 求 Schur 补的逆（即 Minv 的左上角子矩阵）
  Minv_11_mat <- tryCatch(solve(Schur_mat), error = function(e) MASS::ginv(Schur_mat))

  # 4. 计算 naive 方差（V2）
  naive_var_vec <- diag(Minv_11_mat)

  # 5. 计算 Minv 的前 p_x 行（用于 sandwich 方差）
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
  df_Lambda = data.frame(t(Lambda))
  df_beta = data.frame(betainit,p_value,sandv,rho,pphi,KK1,naivv,niuCI_lower,niuCI_upper)
  row.names(df_beta) = beta_name
  if(corstr =="IND"){
    beta_Lambda = list(df_Lambda = df_Lambda,df_beta = df_beta)
    return(beta_Lambda)
  }
  else{
    return(df_beta)
  }
}
