#' @title fit marginal proportional hazard model for imbalance clustered survival data under Generalized estimating equations
#'
#' @param formula a formula expression, of the form \code{response ~ predictors}. The \code{response} is a \code{Surv} object with right censoring
#' @param data  a data frame in which to interpret the variables named in the \code{formula}.
#' @param corstr a character string specifying the correlation structure. The following are permitted: \code{def},\code{IND}, \code{EXC} and \code{AR1}.
#' @param custom_mat the specified correlation matrix or the estimated correlation matrix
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
imbgeeph <- function(formula,data,corstr = "EXC",custom_mat= NULL,maxit = 100, maxit_rho = 30, maxit_beta = 100,tol = 1e-6)
{    if (!requireNamespace("survival", quietly = TRUE)) {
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
  xxx<-matrix(Covariates,nrow(Covariates),ncol(Covariates))


  n<- rep(0,length(new_uid))
  for(i in 1:length(new_uid)) #计算每个群的个体数
  { n[i]<- sum(id==i) }

  make_corr_matrix <- function(n, rho, corstr, custom_mat_in = NULL) {
    #n 是每个群内部的个体数量，ni
    if (corstr == "EXC") {
      R <- matrix(rho, n, n)
      diag(R) <- 1
    } else if (corstr == "AR1") {
      R <- rho^abs(outer(1:n, 1:n, "-"))
    } else if (corstr == "IND") {
      R <- diag(n)
    } else if (corstr == "def") {
      R <- custom_mat_in[1:n,1:n]
      diag(R) = 1
    } else {
      stop("Unsupported corstr")
    }
    return(R)
  }

  cens=c1

  t11=sort(t2)
  c11=c1[order(t2)]
  x111=xxx[order(t2),]

  tt1=unique(t11[c11==1])
  kk=length(table(t11[c11==1]))
  dd=as.matrix(table(t11[c11==1]))

  gg1=rep(1,length(c1))
  g11=gg1[order(t2)]

  X1=xxx
  Y1=matrix(cluster2$cens,ncol=1)
  p_x <- ncol(X1)  # 协变量个数
  ###################

  betainit=matrix(rep(0,dim(xxx)[2]),ncol=1)
  beta2=matrix(rep(0,dim(xxx)[2]),ncol=1)
  gSSS1=rep(0,kk)
  KK1=1

  repeat{

    gSS=rep(0,kk)
    gSS1=rep(1,kk)

    # 计算风险分数和累积基准风险（向量化版本）
    risk <- exp(x111 %*% betainit)           # 所有个体的风险分数
    weighted_risk <- g11 * risk               # 加权风险分数（g11通常全为1）

    # 从后向前累积加权风险分数
    cumrisk_rev <- rev(cumsum(rev(weighted_risk)))

    # 找到每个事件时间的起始位置
    idx_event <- match(tt1, t11)              # tt1是唯一事件时间，t11是排序后的时间

    # 提取分母并计算累积基准风险
    denom <- cumrisk_rev[idx_event]
    gSS <- cumsum(dd / denom)                 # dd是每个事件时间的事件数
    gSS1 <- exp(-gSS)
    # ========== 向量化计算 gSS2 和 gSS3 ==========

    # 预计算线性预测（所有个体）
    eta <- xxx %*% betainit  # 长度为 Kn 的向量

    # 使用 findInterval 定位每个个体在事件时间中的区间索引
    # findInterval 返回：0 表示 t2 < tt1[1],
    #                 kk 表示 t2 >= tt1[kk],
    #                 1:(kk-1) 表示在对应区间
    pos <- findInterval(t2, tt1)  # pos 取值范围 0,1,2,...,kk

    # 初始化结果向量
    gSS2 <- numeric(Kn)
    gSS3 <- numeric(Kn)

    # 情况1：t2 < tt1[1] (pos == 0)
    idx0 <- pos == 0
    gSS2[idx0] <- 1
    gSS3[idx0] <- 1e-8  # 保持原代码中的极小值

    # 情况2：t2 >= tt1[kk] (pos == kk)
    idxK <- pos == kk
    gSS2[idxK] <- 0
    gSS3[idxK] <- gSS[kk]

    # 情况3：中间区间 (1 <= pos <= kk-1)
    idxMid <- pos >= 1 & pos <= kk-1
    if (any(idxMid)) {
      # pos[idxMid] 就是 kk1-1 的值
      k_index <- pos[idxMid]  # 这些个体对应的区间索引（对应原始代码中的 kk1-1）

      # 计算 gSS2: (gSS1[k_index])^(exp(eta[idxMid]))
      gSS2[idxMid] <- (gSS1[k_index]) ^ exp(eta[idxMid])

      # 计算 gSS3: gSS[k_index]
      gSS3[idxMid] <- gSS[k_index]
    }

    # 注意：原始代码中对于中间区间使用了 repeat 循环来找到正确的 kk1
    # 使用 findInterval 可以精确得到相同的结果，因为数据已经按 t2 排序
    # 且 tt1 是唯一的递增事件时间

    Lambda<-gSS3

    W1=diag(Lambda)

    SK1=1
    #  beta1=matrix(c(0,0,0,0,0),ncol=1)
    beta1=matrix(rep(0,dim(xxx)[2]),ncol=1)

    repeat{
      mu=exp(X1%*%betainit)
      newY1=c1/Lambda

      res=as.vector((newY1-mu)/sqrt(mu))
      rres=0

      # pphi=(sum(res^2)/(K*n-dim(X1)[2]))
      pphi=(sum(res^2)/(sum(n)-dim(X1)[2]))  # 这里是可交互的结构的算法

      #  pphi=1

      resm=matrix(0,ncol=K,nrow=max(n))
      for(i in 1:K)
      {
        resm[1:n[i],i]=res[id==i]
      }
      res=resm
      res=t(res)

      # 根据 corstr 计算 rho
      if (corstr %in% c("IND", "def")) {
        rho <- 0
      } else if (corstr == "AR1") {
        # 计算相邻残差乘积和
        rres_adj <- 0
        # 需确保残差按时间顺序排列（在聚类内）
        # 方法：对每个聚类，提取残差并按其时间排序
        for (i in 1:K) {
          idx <- which(id == i)
          n_i <- length(idx)
          if (n_i > 1) {
            # 获取该聚类的残差（原始顺序）
            res_i <- res[id == i]   # 注意：res 是向量，需与 id 对应
            # 获取对应的时间
            t_i <- t2[idx]
            # 按时间排序残差
            order_t <- order(t_i)
            res_i_sorted <- res_i[order_t]
            # 计算相邻对乘积之和
            for (j in 1:(n_i-1)) {
              rres_adj <- rres_adj + res_i_sorted[j] * res_i_sorted[j+1]
            }
          }
        }
        # 分母：相邻对总数减去自由度调整（可选）
        total_adj_pairs <- sum(n - 1)   # 每个聚类内相邻对数量 = n_i-1
        rho <- (pphi^(-1)) * rres_adj / (total_adj_pairs - ncol(X1))
      } else if (corstr == "EXC") {
        # 原有可交换结构估计
        rres <- 0
        for (i in 1:K) {
          if (n[i] == 1) {
            rres <- rres + res[i,1]
          } else {
            for (j in 1:(n[i]-1)) {
              rres <- rres + res[i,j] * sum(res[i,(j+1):n[i]])
            }
          }
        }
        rho <- (pphi^(-1)) * rres / (sum(n*(n-1))/2 - ncol(X1))
      } else {
        stop("Unsupported corstr for rho estimation")
      }



      SK=1

      repeat{
        # 初始化累加矩阵和向量
        A_all <- matrix(0, nrow = p_x, ncol = p_x)
        b_all <- numeric(p_x)

        # 循环每个聚类
        for (i in 1:K) {
          idx <- which(id == i)  # 该聚类的观测索引
          n_i <- length(idx)     # 该聚类的观测数

          # 提取子集数据
          mu_i      <- mu[idx]
          sqrt_mu_i <- sqrt(mu_i)
          X_i       <- X1[idx, , drop = FALSE]  # n_i x p_x 矩阵
          newY_i    <- newY1[idx]
          Lambda_i  <- Lambda[idx]

          # 构造该聚类的加权设计矩阵 D_i (n_i x p_x)
          # D_i = diag(mu_i) %*% X_i
          D_i <- mu_i * X_i  # 向量化乘法，自动广播

          # 构造工作相关矩阵 R_i
          # R_i <- matrix(rho, n_i, n_i)
          # diag(R_i) <- 1
          R_i = make_corr_matrix(n_i,rho,corstr = corstr,custom_mat_in = custom_mat)

          # 构造协方差矩阵 V_i (n_i x n_i)
          # V_i = diag(sqrt_mu_i) %*% R_i %*% diag(sqrt_mu_i) * pphi
          # 使用外积优化计算：sqrt_mu_i %*% t(sqrt_mu_i) 等价于 outer(sqrt_mu_i, sqrt_mu_i)
          V_i <- outer(sqrt_mu_i, sqrt_mu_i) * R_i * pphi

          # 构造权重矩阵 W_i (n_i x n_i) = diag(Lambda_i)
          W_i <- diag(Lambda_i)

          # 计算 V_i 的逆矩阵
          # 使用 tryCatch 处理可能的数值问题
          invV_i <- tryCatch({
            # 尝试 Cholesky 分解（更稳定）
            cholV <- chol(V_i)
            chol2inv(cholV)
          }, error = function(e) {
            # 如果 Cholesky 失败，使用广义逆
            MASS::ginv(V_i)
          })

          # 计算加权逆矩阵 invV_i %*% W_i
          # 使用 sweep 或矩阵乘法
          invV_i_w <- invV_i %*% W_i

          # 计算该聚类的工作响应向量 Z_i
          Z_i <- D_i %*% betainit + (newY_i - mu_i)

          # 累加贡献
          # A_all = sum( t(D_i) %*% invV_i_w %*% D_i )
          A_all <- A_all + crossprod(D_i, invV_i_w %*% D_i)

          # b_all = sum( t(D_i) %*% invV_i_w %*% Z_i )
          b_all <- b_all + crossprod(D_i, invV_i_w %*% Z_i)
        }

        # 求解更新后的回归系数
        #geebeta <- solve(A_all, b_all)

        geebeta <- tryCatch({
          solve(A_all, b_all)
        }, error = function(e) {
          warning("A_all singular at iteration ", SK, ", using pseudo-inverse.")
          MASS::ginv(A_all) %*% b_all
        })


        #geebeta=ginv(t(D1)%*%ginv(V1)%*%W1%*%D1)%*%t(D1)%*%ginv(V1)%*%W1%*%Z1

        if(any(abs(geebeta-betainit)>1e-6) && (SK< maxit_beta))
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


    if ( (any(abs(betainit-beta2)>tol) || any(abs(gSS1-gSSS1)>tol) )&& KK1 < maxit)
    {
      beta2<-betainit
      gSSS1<-gSS1
      # Lambda<-gSS3
      KK1<-KK1+1
      #print(c(KK1,beta2))
    }


    else  break
  }

  #print(betainit)
  ############################
  ##    variance estimate   ##
  ############################

  ###
  #  for beta variance
  ###

  betacorr=rho
  # betascale=pphi
  betascale=1
  # betacorr=0

  be=betainit
  gS=c(gSS[1],gSS[2:kk]-gSS[1:(kk-1)])

  # gg1=rep(1,K*n)
  gg1=rep(1,Kn)
  xxxx=xxx

  #  weight1=Lambda

  #  Q1=matrix(betacorr,n,n)
  #  diag(Q1)=1
  #  IQ1=ginv(Q1)

  z2=cbind(xxx)

  c2=c1

  mu2=exp(z2%*%betainit)

  #  B2=matrix(0,n,n)
  ABC1=rep(0,K)
  VA1=matrix(0,dim(z2)[2],dim(z2)[2])

  for(v in 1:(dim(z2)[2]))
  {
    for(w in 1:(dim(z2)[2]))
    {
      for(i in 1:K)
      {
        # Q1=matrix(betacorr,n[i],n[i])
        # diag(Q1)=1
        Q1 = make_corr_matrix(n[i],betacorr,corstr = corstr,custom_mat_in =custom_mat)
        IQ1=ginv(Q1)

        B2=matrix(0,n[i],n[i])

        # z22=z2[id==i,]
        z22=matrix(z2[id==i,],nrow=n[i],)

        A2=t(z22[,v])

        c22=c2[id==i]
        Lam22=Lambda[id==i]
        # mu22=mu2[id==i,]
        mu22=mu2[id==i]

        BB1=(mu22^(1/2))%*%((t(mu22))^(-1/2))*IQ1

        for(s in 1:n[i])
        {
          for(l in 1:n[i])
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

  # ========== 极简版 BBC 计算 ==========
  be <- betainit
  if (is.vector(be)) be <- matrix(be, ncol = 1)

  # 计算 exp(eta)
  exp_eta_vec <- as.vector(exp(x111 %*% be))

  # 计算累积风险集贡献
  exp_eta_x <- sweep(x111, 1, exp_eta_vec * gg1, "*")
  cum_exp_eta_x <- apply(exp_eta_x, 2, function(col) rev(cumsum(rev(col))))

  # 事件时间点的位置
  pos <- match(tt1, t11)

  # 创建事件数据框并计算事件贡献
  event_df <- data.frame(
    time = t11[c11 == 1],
    exp_eta = exp_eta_vec[c11 == 1]
  )
  event_df$x <- x111[c11 == 1, , drop = FALSE]

  # 使用 split 和 sapply 计算
  event_by_time <- split(event_df, event_df$time)

  BBC <- t(sapply(1:kk, function(s) {
    # 风险集贡献
    risk_contrib <- cum_exp_eta_x[pos[s], ]

    # 事件贡献
    event_contrib <- rep(0, p_x)
    time_char <- as.character(tt1[s])

    if (time_char %in% names(event_by_time)) {
      evt <- event_by_time[[time_char]]
      BCm <- gS[s] * evt$exp_eta
      exp_neg_BCm <- exp(-BCm)

      # 稳定计算权重
      denom <- (1 - exp_neg_BCm)^2
      weight <- ifelse(denom > 1e-12,
                       evt$exp_eta * (exp_neg_BCm + BCm * exp_neg_BCm - 1) / denom,
                       0.5 * evt$exp_eta * BCm)

      event_contrib <- colSums(weight * as.matrix(evt$x))
    }

    event_contrib + risk_contrib
  }))

  # 确保 BBC 是矩阵
  BBC <- matrix(BBC, nrow = kk, ncol = p_x)

  # 计算CCC
  CCC=rep(0,(kk))

  for(s in 1:(kk))
  {
    CCm=gS[s]*exp(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)
    CCC[s]=sum(exp(2*(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)-CCm)/(1-exp(-CCm))^2)
    # CCC[s]=-sum(exp(2*(xxxx[(c1==1)&(t2==tt1[s]),]%*%be)-CCm)/(1-exp(-CCm))^2)
  }


  # ========== 最高效版 BC 计算 ==========

  p_x <- ncol(xxx)
  kk <- length(tt1)
  betascale_inv <- 1 / betascale

  # 预计算每个聚类的逆相关矩阵和 sqrt(mu)
  IQ1_list <- vector("list", K)
  sqrt_mu_list <- vector("list", K)
  for (i in 1:K) {
    idx <- which(id == i)
    n_i <- length(idx)

    # 逆相关矩阵
    # Q1 <- matrix(betacorr, n_i, n_i)
    # diag(Q1) <- 1
    Q1 = make_corr_matrix(n_i,betacorr,corstr = corstr,custom_mat_in =custom_mat)
    IQ1_list[[i]] <- ginv(Q1)

    # sqrt(mu)
    sqrt_mu_list[[i]] <- sqrt(mu2[idx])
  }

  # 初始化 BC
  BC <- matrix(0, p_x, kk)

  # 使用 apply 风格计算
  for (r in 1:p_x) {
    # 计算所有聚类的贡献并累加
    for (i in 1:K) {
      idx <- which(id == i)
      sqrt_mu <- sqrt_mu_list[[i]]
      xxx1 <- xxx[idx, r]
      t21 <- t2[idx]

      # 一次性计算 contrib
      # contrib = sqrt_mu * betascale_inv * (IQ1 %*% (sqrt_mu * xxx1))
      contrib <- sqrt_mu * betascale_inv * as.vector(IQ1_list[[i]] %*% (sqrt_mu * xxx1))

      # 直接累加到 BC
      # 使用向量化比较和 colSums
      BC[r, ] <- BC[r, ] + colSums(contrib * outer(t21, tt1, ">="))
    }
  }

  M22=-sdm
  M23=BC
  M32=BBC
  M33=diag(CCC)

  M=rbind(cbind(M22,M23),cbind(M32,M33))

  ###### first derivative vector (fdv) #####

  # ========== 稳定版 fdm 计算（避免 findInterval） ==========

  # ========== 优化版 fdm 计算（保持逻辑一致，提高效率） ==========
  p_x <- ncol(xxxx)
  kk <- length(tt1)
  betascale_inv <- 1 / betascale

  # 预计算每个聚类的逆相关矩阵
  IQ1_list <- vector("list", K)
  for (i in 1:K) {
    n_i <- n[i]
    # Q1 <- matrix(betacorr, n_i, n_i)
    # diag(Q1) <- 1
    Q1 = make_corr_matrix(n_i,betacorr,corstr = corstr,custom_mat_in=custom_mat)
    IQ1_list[[i]] <- ginv(Q1)
  }

  U_list <- vector("list", K)

  for (i in 1:K) {
    idx <- which(id == i)
    n_i <- length(idx)

    # 提取聚类数据
    xxx1 <- xxxx[idx, , drop = FALSE]
    gg11 <- gg1[idx]
    c111 <- c1[idx]
    t21 <- t2[idx]
    g11 <- Lambda[idx]
    z22 <- z2[idx, , drop = FALSE]
    mu22 <- mu2[idx]
    c22 <- c2[idx]

    # ----- 计算 fdv（使用简化计算，但保持正确性）-----
    sqrt_mu22 <- sqrt(mu22)

    # 使用预计算的逆相关矩阵
    # V_inv = (1/betascale) * diag(1/sqrt_mu) %*% IQ1 %*% diag(1/sqrt_mu)
    # 因此 V_inv %*% G2_C2 = (1/betascale) * diag(1/sqrt_mu) %*% IQ1 %*% diag(1/sqrt_mu) %*% G2_C2
    diag_inv_sqrt <- diag(1/sqrt_mu22, n_i, n_i)
    temp1 <- diag_inv_sqrt %*% (g11 * ((c22 / g11) - mu22))
    temp2 <- IQ1_list[[i]] %*% temp1
    temp3 <- diag_inv_sqrt %*% temp2
    V_inv_G2C2 <- (1/betascale) * temp3

    # fdv = t(mu * z22) %*% V_inv_G2C2
    fdv <- colSums((mu22 * z22) * as.vector(V_inv_G2C2))

    # ----- 计算 d11（向量化优化）-----
    eta <- xxx1 %*% be
    exp_eta <- as.vector(exp(eta))
    mu22_computed <- exp_eta  # mu22 应该等于 exp(eta)，但为了与原代码一致，使用传入的 mu22

    # 预计算所有个体的 mu22 和 gg11
    # 注意：原代码中使用的是 mu22（从 mu2 传入），而不是重新计算的 exp_eta

    # 创建事件指示矩阵和风险集指示矩阵
    # 使用 sapply 替代循环，但保持清晰

    # 计算 term2（风险集求和）
    # 对于每个事件时间 s，term2 = sum(gg11 * mu22 for t21 >= tt1[s])
    term2 <- sapply(1:kk, function(s) {
      sum(gg11[t21 >= tt1[s]] * mu22[t21 >= tt1[s]])
    })

    # 计算 term1（事件贡献）
    term1 <- sapply(1:kk, function(s) {
      idx_event <- which(t21 == tt1[s] & c111 == 1)
      if (length(idx_event) > 0) {
        mu22_event <- mu22[idx_event]
        denominator <- 1 - exp(-gS[s] * mu22_event)
        # 数值稳定处理
        if (any(denominator < 1e-12)) {
          return(sum(mu22_event / denominator, na.rm = TRUE))
        } else {
          return(sum(mu22_event / denominator))
        }
      } else {
        return(0)
      }
    })

    d11 <- term1 - term2

    # 存储组合向量
    U_list[[i]] <- c(fdv, d11)
  }

  # 合并所有向量为矩阵 U
  U <- do.call(rbind, U_list)

  # 计算 fdm = U^T U
  fdm <- crossprod(U)

  # ========== 计算 sandv 和 naivv ==========
  p_x <- ncol(xxx)
  kk <- length(tt1)

  # 1. 提取分块
  M11_block <- -sdm                     # 左上角 p_x × p_x
  M12_block <- BC                       # 右上角 p_x × kk
  M21_block <- BBC                      # 左下角 kk × p_x
  M22_inv_vec <- 1 / CCC                # 对角阵的逆（向量形式，kk 维）
  # 处理可能的除零
  M22_inv_vec[!is.finite(M22_inv_vec)] <- 0

  # 2. 计算 Schur complement: S = M11 - M12 * diag(M22_inv_vec) * M21
  M12_times_Dinv <- sweep(M12_block, 2, M22_inv_vec, "*")   # p_x × kk
  Schur_mat <- M11_block - M12_times_Dinv %*% M21_block      # p_x × p_x

  # 3. 求 Schur 补的逆（即 Minv 的左上角子矩阵）
  Minv_11_mat <- tryCatch(solve(Schur_mat), error = function(e) MASS::ginv(Schur_mat))

  # 4. 计算 naive 方差（V2）
  naive_var_vec <- diag(Minv_11_mat)

  # 5. 计算 Minv 的前 p_x 行（用于 sandwich 方差）
  Minv_12_mat <- - Minv_11_mat %*% M12_times_Dinv            # p_x × kk
  Minv_top_mat <- cbind(Minv_11_mat, Minv_12_mat)            # p_x × (p_x + kk)

  # 6. 计算 sandwich 方差（V1）
  # 使用矩阵运算一次性计算 diag(Minv_top %*% fdm %*% t(Minv_top))
  sandwich_var_vec <- diag(Minv_top_mat %*% fdm %*% t(Minv_top_mat))
  # 只取前 p_x 个（对应 beta 的方差）
  sandwich_var_vec <- sandwich_var_vec[1:p_x]

  # 输出结果
  sandv <- sandwich_var_vec
  naivv <- naive_var_vec

  niuCI_lower = betainit-1.96*sqrt(sandv)
  niuCI_upper = betainit+1.96*sqrt(sandv)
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
