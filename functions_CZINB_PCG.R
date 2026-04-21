library(matrixStats)
OneHot_mat <- function(clust_lab, K){
  ### Generate an n \times K one-hot matrix.
  ### Inputs:
  ###   clust_lab: an n-dimensional label vector.
  ###   K: the number of clusters.
  ### Output:
  ###   result: an n x K one-hot matrix.
  
  N <- length(clust_lab)
  result <- matrix(0,N,K)
  for (n in 1:N){
    result[n, clust_lab[n]] <- 1
  }
  return(result)
}

CC_matrix <- function(z_post){
  ### Generate an n \times n co-clustering matrix.
  ### Input:
  ###   z_post: posterior samples of label vectors
  ### Output:
  ###   result: an n x n matrix whose (i, j) entry is the posterior
  ###           probability that nodes i and j are assigned to the same community.
  
  node_size <- nrow(z_post)    
  mcmc_iter <- ncol(z_post)
  CC <- matrix(0, node_size, node_size)
  for (t in 1:mcmc_iter){
    Z <- OneHot_mat(z_post[,t], max(z_post[,t]))
    CC <- CC + Z%*%t(Z)
  }
  return(CC/mcmc_iter)
}

log_psi_ga         <- function(u, ga){ -ga*log(1.0 + u) }
log_cummulants_Ga  <- function(u, gamma, n){ -(n + gamma)*log(u + 1) + lgamma(gamma + n) - lgamma(gamma) }

sample_Ga_telescope <- function(Ga, df1, df2, u, k, m, c, s_pro){
  ### Metropolis-Hastings step for the hyperparameter \gamma in Step 6 of Algorithm 1.
  ### Inputs:
  ###   Ga: the target parameter \gamma.
  ###   df1, df2: hyperparameters of the F(df1, df2) prior for \gamma.
  ###   u: latent Gamma variable, where u \sim Gamma(n, T).
  ###   k: the number of clusters.
  ###   m: the number of communities.
  ###   c: cluster label vector.
  ###   s_pro: standard deviation for the random-walk MH proposal.
  ### Output:
  ###   list: Ga is the updated value of \gamma, and acc is the acceptance indicator.
  
  c_table <- table(c)
  log_post_Ga <- function(x){
    df(x=x, df1, df2, log=TRUE) + sum(log_cummulants_Ga(u, x/m, c_table)) + (m-k)*log_psi_ga(u, x/m)
  }
  log_Ga_pro <- log(Ga) + rnorm(1, 0, s_pro)
  Ga_pro <- exp(log_Ga_pro)
  
  log_accept <- log_post_Ga(Ga_pro) - log_post_Ga(Ga) + log(Ga_pro) - log(Ga)
  accept <- exp(log_accept)
  acc <- FALSE
  if (runif(1) <= accept) {
    Ga <- Ga_pro
    acc <- TRUE
  }
  return(list(Ga = Ga, acc = acc))
}

sample_M_TS_Ga_BNB <- function(M_max, k, u, ga, al_lam, a_pi, b_pi, c){
  ### Update step for the number of communities K in Step 5 of Algorithm 1.
  ### Inputs:
  ###   M_max: a practical upper bound for sampling K
  ###   k: the number of clusters.
  ###   u: latent Gamma variable, where u \sim Gamma(n, T).
  ###   ga: the hyperparameter \gamma.
  ###   al_lam, a_pi, b_pi: hyperparameters of the BNB(al_lam, a_pi, b_pi) prior for K.
  ###   c: cluster label vector.
  ### Output:
  ###   result: the updated value of K.
  
  logprob_vec <- rep(-Inf, M_max)
  c_table <- table(c)
  log_psi_u <- log_psi_ga(u, ga)
  lquot <- function(x) {
    lgamma(x + 1) - lgamma(x - k + 1) + (x-k) * log_psi_ga(u, ga/x) + dbnbinom(x-1, al_lam, alpha = a_pi, beta = b_pi, log = TRUE)
  }
  
  log_cummulant_vec <- rep(0.0, M_max)
  for (i in k:M_max) {
    for (j in 1:k) {
      log_cummulant_vec[i] <- log_cummulant_vec[i] + log_cummulants_Ga(u, ga/i, c_table[j])
    }
  }
  
  logprob_vec[k:M_max] <- lquot(k:M_max) + log_cummulant_vec[k:M_max]
  logprob_vec[k:M_max]  <- logprob_vec[k:M_max] - max(logprob_vec[k:M_max])
  prob_vec <- exp(logprob_vec)
  result <- sample(1:M_max, 1, prob = prob_vec, replace = TRUE)
  return(result)
}

WSBM_CZINB_DMFM_PCG_rLearn <- function(mcmc_iter, K_ini, A, Y, b_0, B_0, a_r=1.0, b_r=1.0, r_init=1.0, s_pro=0.5, al_lam, a_pi, b_pi, df1, df2, K_max){
  ### Algorithm 1: a partially collapsed Gibbs sampler for ZINB-SBM
  ### Inputs:
  ###   mcmc_iter: 
  ###   A: an observed adjacency matrix
  ###   K_ini: initial value of the number of community K 
  ###   Y: an n \times n \times q covariate tensor 
  ###   b_0, B_0: hyperparameters of the N_q(b_0, B_0) prior for beta_1 and beta_2
  ###   a_r, b_r: hyperparameters of the Gamma(a_r, b_r) prior for R
  ###   r_init: initial values of R
  ###   s_pro: standard deviation for the random-walk MH proposal.
  ###   al_lam, a_pi, b_pi: hyperparameters of the BNB(al_lam, a_pi, b_pi) prior for K.
  ###   df1, df2: hyperparameters of the F(df1, df2) prior for \gamma.
  ###   K_max: a practical upper bound for sampling K
  ### Output:
  ###   z_post: posterior samples of label vectors
  
  ### setting ###
  ga <- 1
  
  sd_r_prop   <- s_pro
  sd_ga_prop  <- s_pro
  Ga          <- ga
  
  ### initial values ###
  B_0_inv <- chol2inv(chol(B_0))
  B_0_inv_b_0 <- B_0_inv %*% b_0
  
  K          <- K_ini
  node_size  <- nrow(A)
  q          <- dim(Y)[3]
  
  z          <- sample(1:K, node_size, replace = TRUE, prob = rep(1/K, K))
  Z_OneHot   <- model.matrix(~factor(z, levels=1:K) - 1); colnames(Z_OneHot) <- NULL 
  z_post     <- matrix(NA, node_size, mcmc_iter)
  
  k    <- length(unique(z))
  k_na <- K - k
  
  lambda <- 1
  S_a <- rep(1/K, K)
  if(k_na > 0){S_na <- rep(1/k_na, k_na)}
  
  r <- r_init
  r_post <- numeric(mcmc_iter)
  r_post[1] <- r
  
  XX                               <- (A == 0) * 1
  XX[XX == 1]                      <- NA            # NA indicates that data augmentation is required for the edge (i, j).
  lowerTriangle(XX, diag=TRUE)     <- 0
  
  WW                               <- A
  WW[WW == 0]                      <- NA            # NA indicates that data augmentation is required for the edge (i, j).
  lowerTriangle(WW, diag=TRUE)     <- 0
  
  AugSub     <- which(is.na(upperTriangle(XX)))  # indices for data augmentation
  len_AugSub <- length(AugSub)
  
  ## Block wise parameter ##
  Beta1_block <- array(0, c(K, K, q))
  Beta2_block <- array(0, c(K, K, q))
  
  ## pair wise parameter ## 
  Beta1_array <- array(0, c(node_size, node_size, q))
  Beta2_array <- array(0, c(node_size, node_size, q))
  Eta1_matrix <- matrix(0, node_size, node_size)
  Eta2_matrix <- matrix(0, node_size, node_size)
  
  for (i in 1:q) {
    Beta1_array[,,i] <- Z_OneHot %*% Beta1_block[,,i] %*% t(Z_OneHot)
    Eta1_matrix      <- Eta1_matrix + Y[,,i] * Beta1_array[,,i]
    
    Beta2_array[,,i] <- Z_OneHot %*% Beta2_block[,,i] %*% t(Z_OneHot)
    Eta2_matrix      <- Eta2_matrix + Y[,,i] * Beta2_array[,,i]
  }
  
  Psi_matrix   <- plogis(Eta1_matrix)
  P_matrix     <- plogis(Eta2_matrix)
  Theta_matrix <- P_matrix / (Psi_matrix^r * (1-P_matrix) + P_matrix)
  
  X                        <- XX  # X is the n x n matrix whose elements are "at-risk" indicators.
  upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
  X                        <- X + t(X)
  diag(X)                  <- 0
  
  W                        <- WW
  upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=r, prob=upperTriangle(Psi_matrix)[AugSub])
  W                        <- W + t(W)
  diag(W)                  <- 0
  
  kappa1_matrix <- (r - W) / 2;diag(kappa1_matrix) <- 0
  kappa2_matrix <- X - 0.5    ;diag(kappa2_matrix) <- 0
  
  # Omega1_matrix <- matrix(1, nrow = node_size, ncol = node_size); diag(Omega1_matrix) <- 0
  # Omega2_matrix <- matrix(1, nrow = node_size, ncol = node_size); diag(Omega2_matrix) <- 0
  
  Omega1_matrix <- matrix(0, nrow = node_size, ncol = node_size)
  upperTriangle(Omega1_matrix, diag=FALSE) <- BayesLogit::rpg(n=node_size*(node_size-1)/2,
                                                                h=upperTriangle(W,diag=FALSE) + r,
                                                                z=upperTriangle(Eta1_matrix,diag=FALSE))
  Omega1_matrix <- Omega1_matrix + t(Omega1_matrix)
  diag(Omega1_matrix) <- 0

  Omega2_matrix <- matrix(0, nrow = node_size, ncol = node_size)
  upperTriangle(Omega2_matrix, diag=FALSE) <- BayesLogit::rpg(n=node_size*(node_size-1)/2,
                                                                h=1,
                                                                z=upperTriangle(Eta2_matrix,diag=FALSE))
  Omega2_matrix <- Omega2_matrix + t(Omega2_matrix)
  diag(Omega2_matrix) <- 0
  
  for (iter in 2:mcmc_iter){
    if(k_na > 0){
      S_vector <- append(S_a, S_na)
    }else{
      S_vector <- S_a
    }
    
    ### Step 1: updating community Gamma latent variable U_n ###
    U_n <- rgamma(1, shape=node_size, rate=sum(S_vector))
    
    ### Step 2: updating community label z ###
    ## precompute blockwise quantities ##
    Sum_kappa_Y1 <- array(0, c(K, K, q))  # Y_lm^\top \kaappa_lm,1
    Sum_kappa_Y2 <- array(0, c(K, K, q))  # Y_lm^\top \kaappa_lm,2
    for(d in 1:q) {
      S1 <- crossprod(Z_OneHot, (kappa1_matrix * Y[,,d]) %*% Z_OneHot); diag(S1) <- diag(S1)/2
      S2 <- crossprod(Z_OneHot, (kappa2_matrix * Y[,,d]) %*% Z_OneHot); diag(S2) <- diag(S2)/2
      Sum_kappa_Y1[,,d] <- S1
      Sum_kappa_Y2[,,d] <- S2
    }
    
    Sum_Omega_YY1 <- array(0, c(K, K, q, q))  # Y_lm^\top \Omega_lm,1 Y_lm
    Sum_Omega_YY2 <- array(0, c(K, K, q, q))  # Y_lm^\top \Omega_lm,2 Y_lm
    for(d1 in 1:q) {
      for(d2 in 1:q) {
        if (d2 >= d1) {
          S1 <- crossprod(Z_OneHot, (Omega1_matrix * Y[,,d1] * Y[,,d2]) %*% Z_OneHot); diag(S1) <- diag(S1)/2
          S2 <- crossprod(Z_OneHot, (Omega2_matrix * Y[,,d1] * Y[,,d2]) %*% Z_OneHot); diag(S2) <- diag(S2)/2
          Sum_Omega_YY1[,,d1,d2] <- S1
          Sum_Omega_YY2[,,d1,d2] <- S2
          if (d1 != d2) {
            Sum_Omega_YY1[,,d2,d1] <- S1
            Sum_Omega_YY2[,,d2,d1] <- S2
          }
        }
      }
    }
    
    z_count <- tabulate(z, K)
    
    for (i in sample(seq_len(node_size))) {
      c_old <- which(Z_OneHot[i,] > 0)
      Z_OneHot_i <- Z_OneHot[-i, , drop=FALSE]
      Y_i <- matrix(Y[-i, i, ], ncol=q)
      
      kappa_Y1_i <- crossprod(Z_OneHot_i, kappa1_matrix[-i, i] * Y_i)  ## contribution of node i to Y_lm^\top \kappa_{lm,1} for each community
      kappa_Y2_i <- crossprod(Z_OneHot_i, kappa2_matrix[-i, i] * Y_i)  ## contribution of node i to Y_lm^\top \kappa_{lm,2} for each community
      
      Omega_YY1_i <- array(0, c(K, q, q))  ## contribution of node i to Y_lm^\top\Omega_{lm,1}Y_lm for each community
      Omega_YY2_i <- array(0, c(K, q, q))  ## contribution of node i to Y_lm^\top\Omega_{lm,2}Y_lm for each community
      for(d1 in 1:q) {
        for(d2 in 1:q) {
          if (d2 >= d1) {
            v1 <- crossprod(Z_OneHot_i, Omega1_matrix[-i, i] * Y_i[, d1] * Y_i[, d2])
            v2 <- crossprod(Z_OneHot_i, Omega2_matrix[-i, i] * Y_i[, d1] * Y_i[, d2])
            Omega_YY1_i[, d1, d2] <- v1
            Omega_YY2_i[, d1, d2] <- v2
            if (d1 != d2) {
              Omega_YY1_i[, d2, d1] <- v1
              Omega_YY2_i[, d2, d1] <- v2
            }
          }
        }
      }
      
      ## remove the effect of node i
      for (k_idx in 1:K) {
        Sum_kappa_Y1[c_old, k_idx, ] <- Sum_kappa_Y1[c_old, k_idx, ] - kappa_Y1_i[k_idx, ]
        Sum_kappa_Y1[k_idx, c_old, ] <- Sum_kappa_Y1[k_idx, c_old, ] - kappa_Y1_i[k_idx, ]
        Sum_kappa_Y2[c_old, k_idx, ] <- Sum_kappa_Y2[c_old, k_idx, ] - kappa_Y2_i[k_idx, ]
        Sum_kappa_Y2[k_idx, c_old, ] <- Sum_kappa_Y2[k_idx, c_old, ] - kappa_Y2_i[k_idx, ]
        
        Sum_Omega_YY1[c_old, k_idx, , ] <- Sum_Omega_YY1[c_old, k_idx, , ] - Omega_YY1_i[k_idx, , ]
        Sum_Omega_YY1[k_idx, c_old, , ] <- Sum_Omega_YY1[k_idx, c_old, , ] - Omega_YY1_i[k_idx, , ]
        Sum_Omega_YY2[c_old, k_idx, , ] <- Sum_Omega_YY2[c_old, k_idx, , ] - Omega_YY2_i[k_idx, , ]
        Sum_Omega_YY2[k_idx, c_old, , ] <- Sum_Omega_YY2[k_idx, c_old, , ] - Omega_YY2_i[k_idx, , ]
      }
      Sum_kappa_Y1[c_old, c_old, ] <- Sum_kappa_Y1[c_old, c_old, ] + kappa_Y1_i[c_old, ]
      Sum_kappa_Y2[c_old, c_old, ] <- Sum_kappa_Y2[c_old, c_old, ] + kappa_Y2_i[c_old, ]
      Sum_Omega_YY1[c_old, c_old, , ] <- Sum_Omega_YY1[c_old, c_old, , ] + Omega_YY1_i[c_old, , ]
      Sum_Omega_YY2[c_old, c_old, , ] <- Sum_Omega_YY2[c_old, c_old, , ] + Omega_YY2_i[c_old, , ]
      
      z_count[c_old] <- z_count[c_old] - 1
      
      ## compute the likelihood when z_i is assigned to each cluster
      log_like <- rep(0, K)
      for (c in 1:K) {
        for (m in 1:K) {
          base_O1 <- matrix(Sum_Omega_YY1[c, m, , ], q, q)
          base_k1 <- Sum_kappa_Y1[c, m, ]
          base_O2 <- matrix(Sum_Omega_YY2[c, m, , ], q, q)
          base_k2 <- Sum_kappa_Y2[c, m, ]
          
          if (c == m) {
            prop_O1 <- base_O1 + matrix(Omega_YY1_i[c, , ], q, q)
            prop_k1 <- base_k1 + kappa_Y1_i[c, ]
            prop_O2 <- base_O2 + matrix(Omega_YY2_i[c, , ], q, q)
            prop_k2 <- base_k2 + kappa_Y2_i[c, ]
          } else {
            prop_O1 <- base_O1 + matrix(Omega_YY1_i[m, , ], q, q)
            prop_k1 <- base_k1 + kappa_Y1_i[m, ]
            prop_O2 <- base_O2 + matrix(Omega_YY2_i[m, , ], q, q)
            prop_k2 <- base_k2 + kappa_Y2_i[m, ]
          }
          
          ch_b1 <- chol(B_0_inv + base_O1) # B_cm,1
          v_b1 <- B_0_inv_b_0 + base_k1    # b_cm,1
          ml_b1 <- -sum(log(diag(ch_b1))) + 0.5 * sum(v_b1 * chol2inv(ch_b1) %*% v_b1)
          
          ch_p1 <- chol(B_0_inv + prop_O1) # B_cm,2
          v_p1 <- B_0_inv_b_0 + prop_k1    # b_cm,2
          ml_p1 <- -sum(log(diag(ch_p1))) + 0.5 * sum(v_p1 * chol2inv(ch_p1) %*% v_p1)
          
          ch_b2 <- chol(B_0_inv + base_O2); v_b2 <- B_0_inv_b_0 + base_k2
          ml_b2 <- -sum(log(diag(ch_b2))) + 0.5 * sum(v_b2 * chol2inv(ch_b2) %*% v_b2)
          
          ch_p2 <- chol(B_0_inv + prop_O2); v_p2 <- B_0_inv_b_0 + prop_k2
          ml_p2 <- -sum(log(diag(ch_p2))) + 0.5 * sum(v_p2 * chol2inv(ch_p2) %*% v_p2)
          
          log_like[c] <- log_like[c] + (ml_p1 - ml_b1) + (ml_p2 - ml_b2)
        }
      }
      
      log_prob       <- log_like + log(S_vector)
      label_prob     <- exp(log_prob - max(log_prob))
      c_new          <- which(rmultinom(1, 1, label_prob) > 0)
      
      ## adjust quantities for the assignment of z_i
      Z_OneHot[i, c_old] <- 0
      Z_OneHot[i, c_new] <- 1
      z_count[c_new] <- z_count[c_new] + 1
      
      for (k_idx in 1:K) {
        Sum_kappa_Y1[c_new, k_idx, ] <- Sum_kappa_Y1[c_new, k_idx, ] + kappa_Y1_i[k_idx, ]
        Sum_kappa_Y1[k_idx, c_new, ] <- Sum_kappa_Y1[k_idx, c_new, ] + kappa_Y1_i[k_idx, ]
        Sum_kappa_Y2[c_new, k_idx, ] <- Sum_kappa_Y2[c_new, k_idx, ] + kappa_Y2_i[k_idx, ]
        Sum_kappa_Y2[k_idx, c_new, ] <- Sum_kappa_Y2[k_idx, c_new, ] + kappa_Y2_i[k_idx, ]
        
        Sum_Omega_YY1[c_new, k_idx, , ] <- Sum_Omega_YY1[c_new, k_idx, , ] + Omega_YY1_i[k_idx, , ]
        Sum_Omega_YY1[k_idx, c_new, , ] <- Sum_Omega_YY1[k_idx, c_new, , ] + Omega_YY1_i[k_idx, , ]
        Sum_Omega_YY2[c_new, k_idx, , ] <- Sum_Omega_YY2[c_new, k_idx, , ] + Omega_YY2_i[k_idx, , ]
        Sum_Omega_YY2[k_idx, c_new, , ] <- Sum_Omega_YY2[k_idx, c_new, , ] + Omega_YY2_i[k_idx, , ]
      }
      Sum_kappa_Y1[c_new, c_new, ] <- Sum_kappa_Y1[c_new, c_new, ] - kappa_Y1_i[c_new, ]
      Sum_kappa_Y2[c_new, c_new, ] <- Sum_kappa_Y2[c_new, c_new, ] - kappa_Y2_i[c_new, ]
      Sum_Omega_YY1[c_new, c_new, , ] <- Sum_Omega_YY1[c_new, c_new, , ] - Omega_YY1_i[c_new, , ]
      Sum_Omega_YY2[c_new, c_new, , ] <- Sum_Omega_YY2[c_new, c_new, , ] - Omega_YY2_i[c_new, , ]
    }
    
    z_iter         <- max.col(Z_OneHot)
    z_unique       <- as.vector(unique(z_iter))
    k              <- length(z_unique)
    
    # re-labeling
    z         <- z_iter
    z_unique  <- sort(z_unique)
    S_a       <- S_vector[z_unique]
    
    Sum_Omega_YY1 <- Sum_Omega_YY1[z_unique, z_unique, , , drop=FALSE]
    Sum_Omega_YY2 <- Sum_Omega_YY2[z_unique, z_unique, , , drop=FALSE]
    Sum_kappa_Y1  <- Sum_kappa_Y1[z_unique, z_unique, , drop=FALSE]
    Sum_kappa_Y2  <- Sum_kappa_Y2[z_unique, z_unique, , drop=FALSE]
    Beta1_block   <- Beta1_block[z_unique, z_unique, , drop=FALSE]
    Beta2_block   <- Beta2_block[z_unique, z_unique, , drop=FALSE]
    
    for (i in 1:k) {
      z[z_iter  == z_unique[i]] <- i
    }
    
    z_post[, iter] <- z
    Z_OneHot       <- model.matrix(~factor(z, levels=1:k) - 1); colnames(Z_OneHot) <- NULL 
    n_block        <- outer(tabulate(z, k), tabulate(z, k)) - diag(tabulate(z, k), k)
    diag(n_block)  <- diag(n_block)/2
    
    #### Step 3: updating beta1 and beta2 ####
    for (l in 1:k) {
      for (m in 1:l) {
        if(n_block[l,m] > 0){
          B_inv1 <- B_0_inv + matrix(Sum_Omega_YY1[l, m, , ], q, q)
          B1_lm  <- chol2inv(chol(B_inv1))
          b1_lm  <- B1_lm %*% (B_0_inv_b_0 + Sum_kappa_Y1[l, m, ])
          Beta1_block[l,m,] <- Beta1_block[m,l,] <- MASS::mvrnorm(1, b1_lm, B1_lm)
          
          B_inv2 <- B_0_inv + matrix(Sum_Omega_YY2[l, m, , ], q, q)
          B2_lm  <- chol2inv(chol(B_inv2))
          b2_lm  <- B2_lm %*% (B_0_inv_b_0 + Sum_kappa_Y2[l, m, ])
          Beta2_block[l,m,] <- Beta2_block[m,l,] <- MASS::mvrnorm(1, b2_lm, B2_lm)
        }else{
          Beta1_block[l,m,] <- Beta1_block[m,l,] <- MASS::mvrnorm(1, b_0, B_0)
          Beta2_block[l,m,] <- Beta2_block[m,l,] <- MASS::mvrnorm(1, b_0, B_0)
        }
      }
    }
    
    ### Step 4: updating r ###
    r_old  <- r
    W_vec  <- upperTriangle(W, diag=FALSE)
    Psi_vec <- upperTriangle(Psi_matrix, diag=FALSE)

    ## random-walk proposal on the log scale
    r_prop <- exp(rnorm(1, mean = log(r_old), sd = sd_r_prop))

    ## compute the log-posterior density
    ll_old  <- sum(dnbinom(W_vec, size=r_old, prob=Psi_vec, log=TRUE)) + dgamma(r_old, shape=a_r, rate=b_r, log=TRUE)
    ll_prop <- sum(dnbinom(W_vec, size=r_prop, prob=Psi_vec, log=TRUE)) + dgamma(r_prop, shape=a_r, rate=b_r, log=TRUE)

    ## acceptance probability including the Jacobian
    log_alpha <- ll_prop - ll_old + log(r_prop) - log(r_old)

    if(log(runif(1)) < log_alpha){
      r <- r_prop
    }
    r_post[iter] <- r

    ### Step 5: updating latent variables X and W ###
    Eta1_matrix <- matrix(0, node_size, node_size)
    Eta2_matrix <- matrix(0, node_size, node_size)
    for (j in 1:q) {
      Eta1_matrix <- Eta1_matrix + Y[,,j] * (Z_OneHot %*% Beta1_block[,,j] %*% t(Z_OneHot))
      Eta2_matrix <- Eta2_matrix + Y[,,j] * (Z_OneHot %*% Beta2_block[,,j] %*% t(Z_OneHot))
    }

    Psi_matrix   <- plogis(Eta1_matrix)
    P_matrix     <- plogis(Eta2_matrix)

    Theta_matrix <- P_matrix / (Psi_matrix^r * (1-P_matrix) + P_matrix)

    X                        <- XX
    upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
    X                        <- X + t(X)
    diag(X)                  <- 0

    W                        <- WW
    upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=r, prob=upperTriangle(Psi_matrix)[AugSub])
    W                        <- W + t(W)
    diag(W)                  <- 0

    kappa1_matrix <- (r - W) / 2 ;diag(kappa1_matrix) <- 0
    kappa2_matrix <- X - 0.5     ;diag(kappa2_matrix) <- 0

    ### Step 5: updating latent variables \Omega_1 and \Omega_2 ###
    Omega1_matrix <- matrix(0, nrow = node_size, ncol = node_size)
    upperTriangle(Omega1_matrix, diag=FALSE) <- BayesLogit::rpg(n=node_size*(node_size-1)/2,
                                                                h=upperTriangle(W,diag=FALSE) + r,
                                                                z=upperTriangle(Eta1_matrix,diag=FALSE))
    Omega1_matrix <- Omega1_matrix + t(Omega1_matrix)
    diag(Omega1_matrix) <- 0

    Omega2_matrix <- matrix(0, nrow = node_size, ncol = node_size)
    upperTriangle(Omega2_matrix, diag=FALSE) <- BayesLogit::rpg(n=node_size*(node_size-1)/2,
                                                                h=1,
                                                                z=upperTriangle(Eta2_matrix,diag=FALSE))
    Omega2_matrix <- Omega2_matrix + t(Omega2_matrix)
    diag(Omega2_matrix) <- 0

    ### Step 6: updating the number of communities K ###
    K    <- sample_M_TS_Ga_BNB(K_max, k, U_n, Ga, al_lam, a_pi, b_pi, z)
    k_na <- K - k
    
    ### Step 7: updating the hyperparameter \gamma ###
    MH_result_Ga <- sample_Ga_telescope(Ga, df1, df2, U_n, k, K, z, sd_ga_prop)
    Ga           <- MH_result_Ga$Ga
    acc          <- MH_result_Ga$acc
    ga           <- Ga / K
    
    ### Step 8: updating un-normalized weight vector S_a ###
    S_a <- rgamma(k, shape = tabulate(z)+ga, rate=U_n+1)
    
    if(k_na > 0){
      Z_OneHot <- cbind(Z_OneHot, matrix(0, node_size, k_na))
      S_na <- rgamma(k_na, shape = ga, rate = U_n+1)            ### Step 9 ###
      
      BeBe1 <- array(NA, c(K, K, q)); BeBe1[1:k, 1:k, ] <- Beta1_block
      BeBe2 <- array(NA, c(K, K, q)); BeBe2[1:k, 1:k, ] <- Beta2_block
      
      ### Step 10 ###
      for (rr in (k+1):K) {
        for (ss in 1:K) {
          BeBe1[rr,ss,] <- BeBe1[ss,rr,] <- MASS::mvrnorm(1, b_0, B_0)
          BeBe2[rr,ss,] <- BeBe2[ss,rr,] <- MASS::mvrnorm(1, b_0, B_0)
        }
      }
      Beta1_block <- BeBe1
      Beta2_block <- BeBe2
    }
    
    #cat("\r Iteration:", iter, " Clusters:", k, " r:", round(r, 3))
    #cat("\n", iter, "is over.","\n",table(z_post[, iter]), " r:", round(r, 3))
  }
  
  return(z_post)
}

sample_beta_r <- function(mcmc_iter, z, A, Y, b_0, B_0, a_r=1.0, b_r=1.0, r_init=1.0, sd_r_prop=0.1){
  ### Generate posterior samples of \beta_1, \beta_2 and r
  ### Inputs:
  ###   mcmc_iter: 
  ###   A: an observed adjacency matrix
  ###   Y: an n \times n \times q covariate tensor 
  ###   b_0, B_0: hyperparameters of the N_q(b_0, B_0) prior for beta_1 and beta_2
  ###   a_r, b_r: hyperparameters of the Gamma(a_r, b_r) prior for R
  ###   r_init: initial values of R
  ###   sd_r_prop: standard deviation for the random-walk MH proposal.
  ### Output:
  ###   list: Beta1_post, Beta2_post and r_post are posterior samples of \beta_1, \beta_2 and r, respectively.
  
  ### initial values ###
  B_0_inv <- chol2inv(chol(B_0))
  B_0_inv_b_0 <- as.vector(B_0_inv %*% b_0)
  
  k          <- length(unique(z))
  node_size  <- nrow(A)
  q          <- dim(Y)[3]
  
  Z_OneHot <- OneHot_mat(z, k)
  z_count  <- tabulate(z, k)
  
  XX                               <- (A == 0) * 1
  XX[XX == 1]                      <- NA
  lowerTriangle(XX, diag=TRUE)     <- 0
  
  WW                               <- A
  WW[WW == 0]                      <- NA
  lowerTriangle(WW, diag=TRUE)     <- 0
  
  AugSub     <- which(is.na(upperTriangle(XX))) # indices for data augmentation
  len_AugSub <- length(AugSub)
  
  r <- r_init
  
  ## Block wise parameter ##
  Beta1_block <- array(0, c(k, k, q))
  Beta2_block <- array(0, c(k, k, q))
  
  ## pair wise parameter ## 
  Beta1_array <- array(0, c(node_size, node_size, q))
  Beta2_array <- array(0, c(node_size, node_size, q))
  Eta1_matrix <- matrix(0, node_size, node_size)
  Eta2_matrix <- matrix(0, node_size, node_size)
  
  for (i in 1:q) {
    Beta1_array[,,i] <- Z_OneHot %*% Beta1_block[,,i] %*% t(Z_OneHot)
    Eta1_matrix      <- Eta1_matrix + Y[,,i] * Beta1_array[,,i]
    
    Beta2_array[,,i] <- Z_OneHot %*% Beta2_block[,,i] %*% t(Z_OneHot)
    Eta2_matrix      <- Eta2_matrix + Y[,,i] * Beta2_array[,,i]
  }
  
  Psi_matrix   <- plogis(Eta1_matrix)
  P_matrix     <- plogis(Eta2_matrix)
  Theta_matrix <- P_matrix / (Psi_matrix^r * (1-P_matrix) + P_matrix)
  
  X                        <- XX
  upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
  X                        <- X + t(X)
  diag(X)                  <- 0
  
  W                        <- WW
  upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=r, prob=upperTriangle(Psi_matrix)[AugSub])
  W                        <- W + t(W)
  diag(W)                  <- 0
  
  kappa1_matrix <- (r - W) / 2
  kappa2_matrix <- X - 0.5
  
  Omega1_matrix <- matrix(1, nrow = node_size, ncol = node_size); diag(Omega1_matrix) <- 0
  Omega2_matrix <- matrix(1, nrow = node_size, ncol = node_size); diag(Omega2_matrix) <- 0
  
  n_block        <- outer(tabulate(z, k), tabulate(z, k)) - diag(tabulate(z, k), k)
  diag(n_block)  <- diag(n_block)/2
  
  Beta1_post <- array(0,dim=c(k, k, q, mcmc_iter))
  Beta2_post <- array(0,dim=c(k, k, q, mcmc_iter))
  r_post     <- numeric(mcmc_iter)
  
  for (iter in 1:mcmc_iter){
    
    Sum_kappa_Y1 <- array(0, c(k, k, q)); Sum_kappa_Y2 <- array(0, c(k, k, q))
    for(d in 1:q) {
      S1 <- crossprod(Z_OneHot, (kappa1_matrix * Y[,,d]) %*% Z_OneHot); diag(S1) <- diag(S1)/2
      S2 <- crossprod(Z_OneHot, (kappa2_matrix * Y[,,d]) %*% Z_OneHot); diag(S2) <- diag(S2)/2
      Sum_kappa_Y1[,,d] <- S1; Sum_kappa_Y2[,,d] <- S2
    }
    
    Sum_Omega_YY1 <- array(0, c(k, k, q, q)); Sum_Omega_YY2 <- array(0, c(k, k, q, q))
    for(d1 in 1:q) {
      for(d2 in 1:q) {
        if (d2 >= d1) {
          S1 <- crossprod(Z_OneHot, (Omega1_matrix * Y[,,d1] * Y[,,d2]) %*% Z_OneHot); diag(S1) <- diag(S1)/2
          S2 <- crossprod(Z_OneHot, (Omega2_matrix * Y[,,d1] * Y[,,d2]) %*% Z_OneHot); diag(S2) <- diag(S2)/2
          Sum_Omega_YY1[,,d1,d2] <- S1; Sum_Omega_YY2[,,d1,d2] <- S2
          if (d1 != d2) {
            Sum_Omega_YY1[,,d2,d1] <- S1; Sum_Omega_YY2[,,d2,d1] <- S2
          }
        }
      }
    }
    
    for (l in 1:k) {
      for (m in 1:l) {
        if(n_block[l,m] > 0){
          B_inv1 <- B_0_inv + matrix(Sum_Omega_YY1[l, m, , ], q, q)
          B1_lm  <- chol2inv(chol(B_inv1))
          b1_lm  <- B1_lm %*% (B_0_inv_b_0 + Sum_kappa_Y1[l, m, ])
          Beta1_block[l,m,] <- Beta1_block[m,l,] <- MASS::mvrnorm(1, b1_lm, B1_lm)
          
          B_inv2 <- B_0_inv + matrix(Sum_Omega_YY2[l, m, , ], q, q)
          B2_lm  <- chol2inv(chol(B_inv2))
          b2_lm  <- B2_lm %*% (B_0_inv_b_0 + Sum_kappa_Y2[l, m, ])
          Beta2_block[l,m,] <- Beta2_block[m,l,] <- MASS::mvrnorm(1, b2_lm, B2_lm)
        }else{
          Beta1_block[l,m,] <- Beta1_block[m,l,] <- MASS::mvrnorm(1, b_0, B_0)
          Beta2_block[l,m,] <- Beta2_block[m,l,] <- MASS::mvrnorm(1, b_0, B_0)
        }
      }
    }
    
    Beta1_post[,,,iter] <- Beta1_block
    Beta2_post[,,,iter] <- Beta2_block
    
    r_old  <- r
    W_vec  <- upperTriangle(W, diag=FALSE)
    Psi_vec <- upperTriangle(Psi_matrix, diag=FALSE)
    
    r_prop <- exp(rnorm(1, mean = log(r_old), sd = sd_r_prop))
    
    ll_old  <- sum(dnbinom(W_vec, size=r_old, prob=Psi_vec, log=TRUE)) + dgamma(r_old, shape=a_r, rate=b_r, log=TRUE)
    ll_prop <- sum(dnbinom(W_vec, size=r_prop, prob=Psi_vec, log=TRUE)) + dgamma(r_prop, shape=a_r, rate=b_r, log=TRUE)
    
    log_alpha <- ll_prop - ll_old + log(r_prop) - log(r_old)
    
    if(log(runif(1)) < log_alpha){
      r <- r_prop
    }
    r_post[iter] <- r
    
    Eta1_matrix <- matrix(0, node_size, node_size)
    Eta2_matrix <- matrix(0, node_size, node_size)
    for (j in 1:q) {
      Eta1_matrix <- Eta1_matrix + Y[,,j] * (Z_OneHot %*% Beta1_block[,,j] %*% t(Z_OneHot))
      Eta2_matrix <- Eta2_matrix + Y[,,j] * (Z_OneHot %*% Beta2_block[,,j] %*% t(Z_OneHot))
    }
    
    Psi_matrix   <- plogis(Eta1_matrix)
    P_matrix     <- plogis(Eta2_matrix)
    Theta_matrix <- P_matrix / (Psi_matrix^r * (1-P_matrix) + P_matrix)
    
    X                        <- XX
    upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
    X                        <- X + t(X)
    diag(X)                  <- 0
    
    W                        <- WW
    upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=r, prob=upperTriangle(Psi_matrix)[AugSub])
    W                        <- W + t(W)
    diag(W)                  <- 0
    
    Omega1_matrix <- matrix(0, nrow = node_size, ncol = node_size)
    upperTriangle(Omega1_matrix, diag=FALSE) <- BayesLogit::rpg(n=node_size*(node_size-1)/2, 
                                                                h=upperTriangle(W,diag=FALSE)+r, 
                                                                z=upperTriangle(Eta1_matrix,diag=FALSE))
    Omega1_matrix <- Omega1_matrix + t(Omega1_matrix)
    
    Omega2_matrix <- matrix(0, nrow = node_size, ncol = node_size)
    upperTriangle(Omega2_matrix, diag=FALSE) <- BayesLogit::rpg(n=node_size*(node_size-1)/2, 
                                                                h=1, 
                                                                z=upperTriangle(Eta2_matrix,diag=FALSE))
    Omega2_matrix <- Omega2_matrix + t(Omega2_matrix)
    
    
    kappa1_matrix <- (r - W) / 2
    kappa2_matrix <- X - 0.5
    
    
    
    #cat("\n", iter, "is over.")
  }
  return(list(Beta1_post = Beta1_post, Beta2_post = Beta2_post, r_post = r_post))
}

pred_A <- function(mcmc_iter, burn_in, A, Y, z, post_parameters){
  ### Generate samples for predictive mean and predictive probability.
  ### Inputs:
  ###   mcmc_iter, burn_in: MCMC setting
  ###   A: an observed adjacency matrix
  ###   Y: an n \times n \times q covariate tensor 
  ###   z: clustering solution
  ###   post_parameters:
  ### Output:
  ###   list: pre_A is used to compute predictive mean, and pre_prop is used to compute predictive probability.
  
  node_size <- dim(A)[1]
  q <- dim(Y)[3]
  
  pre_A         <- matrix(0, mcmc_iter-burn_in, node_size*(node_size-1)/2)
  pre_prop      <- matrix(0, mcmc_iter-burn_in, node_size*(node_size-1)/2)
  Z_OneHot   <- OneHot_mat(z, max(z))
  
  for (t in (burn_in+1):mcmc_iter) {
    Eta1_matrix <- matrix(0, node_size, node_size)
    Eta2_matrix <- matrix(0, node_size, node_size)
    for (d in 1:q) {
      Eta1_matrix <- Eta1_matrix + Y[,,d] * (Z_OneHot %*% post_parameters$Beta1_post[,,d,t] %*% t(Z_OneHot))
      Eta2_matrix <- Eta2_matrix + Y[,,d] * (Z_OneHot %*% post_parameters$Beta2_post[,,d,t] %*% t(Z_OneHot))
    }
    Psi_matrix   <- plogis(Eta1_matrix)
    P_matrix     <- plogis(Eta2_matrix)
    
    pre_A[t-burn_in,]    <- upperTriangle((1-P_matrix) * post_parameters$r_post[t]*(1-Psi_matrix) / Psi_matrix, diag = FALSE)
    pre_prop[t-burn_in,] <- upperTriangle((1-P_matrix) * (1-Psi_matrix^post_parameters$r_post[t]), diag = FALSE)
    
  }
  
  return(list(pre_A=pre_A, pre_prop=pre_prop))
}

plot_beta1_forest <- function(mcmc_result, burn_in, thin, true_Beta1 = NULL) {
  ### Visualization of covariate effects on edge weights
  ### Inputs:
  ###   mcmc_result: output of the function sample_beta_r.
  ###   burn_in: burn-in period
  ###   thin: thinning interval 
  ###   true_Beta1: true values in the numerical experiment
  ###   post_parameters:
  ### Output:
  ### p: a ggplot object visualizing the posterior means and 95% credible intervals
  ###    of covariate effects on edge weights for each block pair.
  
  B1 <- mcmc_result$Beta1_post
  
  k <- dim(B1)[1]
  q <- dim(B1)[3]
  mcmc_iter <- dim(B1)[4]
  
  if(burn_in >= mcmc_iter) stop("burn_in must be less than mcmc_iter")
  if(q < 2) stop("No covariates other than the intercept are included.") 
  
  valid_iters <- seq(from = burn_in + 1, to = mcmc_iter, by = thin)
  
  df_list <- list()
  counter <- 1
  Covariate_names <- c("Genetic", "Taxonomic", "Geographic")
  
  ## Exclude an intercept and loop from 2 to q
  for (d in 2:q) {
    for (l in 1:k) {
      for (m in l:k) {
        smp1 <- B1[l, m, d, valid_iters]
        df_list[[counter]] <- data.frame(
          Block_Pair = paste0(l, "-", m),
          Covariate = Covariate_names[d-1],
          Mean = mean(smp1),
          Lower = quantile(smp1, 0.025),
          Upper = quantile(smp1, 0.975),
          Type = ifelse(l == m, "Within-cluster", "Between-cluster"),
          True_Value = ifelse(!is.null(true_Beta1), true_Beta1[l, m, d], NA)
        )
        counter <- counter + 1
      }
    }
  }
  
  plot_df <- do.call(rbind, df_list)
  plot_df$Block_Pair <- factor(plot_df$Block_Pair, levels = rev(unique(plot_df$Block_Pair)))
  
  plot_df$Covariate <- factor(plot_df$Covariate, levels = Covariate_names)
  
  p <- ggplot(plot_df, aes(y = Block_Pair)) +
    geom_point(aes(x = Mean, color = Type, shape = Type), size = 2.5) + 
    geom_errorbarh(aes(xmin = Lower, xmax = Upper, color = Type, linetype = Type), height = 0.2, linewidth = 0.8) + 
    geom_vline(xintercept = 0, linetype = "dotted", color = "red", linewidth = 0.8) + 
    facet_grid(Covariate ~ .) + 
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold", size = 11),
      axis.text.y = element_text(face = "bold", size = 11),
      legend.title = element_text(, size = 11),
      legend.text = element_text(size = 11),
      legend.position = "bottom"
    ) +
    labs(
      x = "Posterior Mean of Beta1 with 95% Credible Interval",
      y = "Block Pair (l - m)",
      title = "Covariate Effects for Edge Weight",
      color = "Edge Type",
      shape = "Edge Type",
      linetype = "Edge Type"
    ) +
    scale_color_manual(values = c("Within-cluster" = "#1f77b4", "Between-cluster" = "#ff7f0e")) +
    scale_shape_manual(values = c("Within-cluster" = 16, "Between-cluster" = 17)) + 
    scale_linetype_manual(values = c("Within-cluster" = "solid", "Between-cluster" = "dashed")) 
  
  if (!is.null(true_Beta1)) {
    p <- p + geom_point(aes(x = True_Value), shape = 4, size = 3, color = "black", stroke = 1.2, na.rm = TRUE)
  }
  
  return(p)
}

plot_beta1_forest2 <- function(mcmc_result, burn_in, thin, true_Beta1 = NULL) {
  ### Visualization of covariate effects on edge weights
  ### Inputs:
  ###   mcmc_result: output of the function sample_beta_r.
  ###   burn_in: burn-in period
  ###   thin: thinning interval 
  ###   true_Beta1: true values in the numerical experiment
  ###   post_parameters:
  ### Output:
  ### p: a ggplot object visualizing the posterior means and 95% credible intervals
  ###    of covariate effects on edge weights for each block pair.
  
  B1 <- mcmc_result$Beta1_post
  
  k <- dim(B1)[1]
  q <- dim(B1)[3]
  mcmc_iter <- dim(B1)[4]
  
  if(burn_in >= mcmc_iter) stop("burn_in must be less than mcmc_iter")
  if(q < 2) stop("No covariates other than the intercept are included.") 
  
  valid_iters <- seq(from = burn_in + 1, to = mcmc_iter, by = thin)
  
  df_list <- list()
  counter <- 1
  Covariate_names <- c("Genetic", "Taxonomic", "Geographic")
  
  for (d in 2:q) {
    for (l in 1:k) {
      for (m in l:k) {
        smp1 <- B1[l, m, d, valid_iters]
        df_list[[counter]] <- data.frame(
          Block_Pair = paste0(l, "-", m),
          Covariate = Covariate_names[d-1],
          Mean = mean(smp1),
          Lower = quantile(smp1, 0.025),
          Upper = quantile(smp1, 0.975),
          Type = ifelse(l == m, "Within-cluster", "Between-cluster"),
          True_Value = ifelse(!is.null(true_Beta1), true_Beta1[l, m, d], NA)
        )
        counter <- counter + 1
      }
    }
  }
  
  plot_df <- do.call(rbind, df_list)
  plot_df$Block_Pair <- factor(plot_df$Block_Pair, levels = rev(unique(plot_df$Block_Pair)))
  plot_df$Covariate <- factor(plot_df$Covariate, levels = Covariate_names)
  
  max_abs_val <- max(abs(c(plot_df$Lower, plot_df$Upper, plot_df$True_Value)), na.rm = TRUE)
  
  x_limit <- max_abs_val * 1.05 
  
  p <- ggplot(plot_df, aes(y = Block_Pair)) +
    geom_point(aes(x = Mean, color = Type, shape = Type), size = 2.5) + 
    geom_errorbarh(aes(xmin = Lower, xmax = Upper, color = Type, linetype = Type), height = 0.2, linewidth = 0.8) + 
    geom_vline(xintercept = 0, linetype = "dotted", color = "red", linewidth = 0.8) + 
    facet_grid(Covariate ~ .) + 
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold", size = 11),
      axis.text.y = element_text(face = "bold", size = 11),
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 11),
      legend.position = "bottom"
    ) +
    labs(
      x = "Posterior Mean of Beta1 with 95% Credible Interval",
      y = "Block Pair (l - m)",
      title = "Covariate Effects for Edge Weight",
      color = "Edge Type",
      shape = "Edge Type",
      linetype = "Edge Type"
    ) +
    scale_color_manual(values = c("Within-cluster" = "#1f77b4", "Between-cluster" = "#ff7f0e")) +
    scale_shape_manual(values = c("Within-cluster" = 16, "Between-cluster" = 17)) + 
    scale_linetype_manual(values = c("Within-cluster" = "solid", "Between-cluster" = "dashed")) +
  scale_x_continuous(limits = c(-x_limit, x_limit))
  
  if (!is.null(true_Beta1)) {
    p <- p + geom_point(aes(x = True_Value), shape = 4, size = 3, color = "black", stroke = 1.2, na.rm = TRUE)
  }
  
  return(p)
}
