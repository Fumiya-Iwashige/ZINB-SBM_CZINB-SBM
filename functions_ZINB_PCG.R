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

summary <- function(mcmc_iter, burn_in, z_post, true_allo){
  result_cluster <- rep(0, mcmc_iter-burn_in)
  result_ARI     <- rep(0, mcmc_iter-burn_in)
  
  for (i in (burn_in+1):mcmc_iter) {
    result_cluster[i-burn_in] <- length(unique(z_post[,i]))
    result_ARI[i-burn_in]     <- adj.rand.index(z_post[,i], true_allo)
  }
  
  output <- data.frame(
    post.mean.cluster = mean(result_cluster),
    post.mode.cluster = as.numeric(names(table(result_cluster))[which.max(table(result_cluster))]),
    post.mean.ARI     = mean(result_ARI)
  )
  
  return(output)
}

WSBM_ZINB_DMFM_PCG_rBlock <- function(mcmc_iter, K_ini, A, a_P, b_P, a_psi, b_psi, a_r=1.0, b_r=1.0, r_init=1.0, s_pro=0.5, al_lam, a_pi, b_pi, df1, df2, K_max){
  ### Algorithm 1: a partially collapsed Gibbs sampler for ZINB-SBM
  ### Inputs:
  ###   mcmc_iter: 
  ###   K_ini: initial value of the number of community K 
  ###   A: an observed adjacency matrix
  ###   a_P, b_P: hyperparameters of the Beta(a_P, b_P) prior for P
  ###   a_psi, b_psi: hyperparameters of the Beta(a_psi, b_psi) prior for \Psi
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
  K          <- K_ini
  node_size  <- nrow(A)
  z          <- sample(1:K, node_size, replace = TRUE, prob = rep(1/K, K))
  Z_OneHot   <- OneHot_mat(z, K)
  z_post     <- matrix(NA, node_size, mcmc_iter)
  
  k    <- length(unique(z))
  k_na <- K - k
  
  lambda   <- 1
  
  S_a  <- rep(1/k, k)
  if(k_na > 0){S_na <- rep(1/k_na, k_na)}
  
  XX                               <- (A == 0) * 1
  XX[XX == 1]                      <- NA              # NA indicates that data augmentation is required for the edge (i, j).
  lowerTriangle(XX, diag=TRUE)     <- 0
  
  WW                               <- A
  WW[WW == 0]                      <- NA              # NA indicates that data augmentation is required for the edge (i, j).
  lowerTriangle(WW, diag=TRUE)     <- 0
  
  AugSub     <- which(is.na(upperTriangle(XX))) ### indices for data augmentation
  len_AugSub <- length(AugSub)
  
  ## Block wise parameter matrices ##
  P_block   <- matrix(a_P/(a_P + b_P), K, K)
  Psi_block <- matrix(a_psi/(a_psi + b_psi), K, K)
  r_block   <- matrix(r_init, K, K)  
  
  Theta_block <- P_block / (Psi_block^r_block * (1-P_block) + P_block)
  
  ## pair wise parameter matrices ## 
  Psi_matrix   <- Z_OneHot %*% Psi_block %*% t(Z_OneHot)
  Theta_matrix <- Z_OneHot %*% Theta_block %*% t(Z_OneHot)
  r_matrix     <- Z_OneHot %*% r_block %*% t(Z_OneHot)
  
  X                        <- XX   # X is the n x n matrix whose elements are "at-risk" indicators.
  upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
  X                        <- X + t(X)
  diag(X)                  <- 0
  
  W                        <- WW
  upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=upperTriangle(r_matrix)[AugSub], prob=upperTriangle(Psi_matrix)[AugSub])
  W                        <- W + t(W)
  diag(W)                  <- 0
  
  W_ast <- W %*% Z_OneHot  ## total interaction from each node to each community
  X_ast <- X %*% Z_OneHot  ## total connections from each node to each community
  
  total_W_block       <- crossprod(Z_OneHot, W_ast)  ## total interactions between communities
  diag(total_W_block) <- diag(total_W_block) / 2
  
  total_X_block       <- crossprod(Z_OneHot, X_ast)  ## total connections between communities
  diag(total_X_block) <- diag(total_X_block) / 2
  
  z_count <- tabulate(z, K)
  n_block <- outer(z_count, z_count) - diag(z_count)  ## total pairs between communities
  diag(n_block) <- diag(n_block)/2
  
  for (iter in 1:mcmc_iter) {
    if(k_na > 0){
      S_vector <- append(S_a, S_na)
    }else{
      S_vector <- S_a
    }
    
    ### Step 1: updating community Gamma latent variable U_n ###
    U_n <- rgamma(1, shape=node_size, rate=sum(S_vector))
    
    ### Step 2: updating community label z ###
    for (i in sample(seq_len(node_size))) {
      c_old <- which(Z_OneHot[i,] > 0)
      
      X_i_vec <- as.vector(crossprod(Z_OneHot[-i, , drop=FALSE], X[-i, i])) ## total connections from node i to each community
      W_i_vec <- as.vector(crossprod(Z_OneHot[-i, , drop=FALSE], W[-i, i])) ## total interactions from node i to each community
      
      W_i_full <- W[-i, i]
      nz_idx   <- which(W_i_full > 0)
      if(length(nz_idx) > 0){
        W_i_nz       <- W_i_full[nz_idx]
        Z_nz         <- Z_OneHot[-i, , drop=FALSE][nz_idx, , drop=FALSE]
        z_minus_i_nz <- max.col(Z_nz)
      }
      
      ## remove the effect of node i
      total_X_block[c_old, ] <- total_X_block[c_old, ] - X_i_vec
      total_X_block[, c_old] <- total_X_block[, c_old] - X_i_vec
      total_X_block[c_old, c_old] <- total_X_block[c_old, c_old] + X_i_vec[c_old]
      
      total_W_block[c_old, ] <- total_W_block[c_old, ] - W_i_vec
      total_W_block[, c_old] <- total_W_block[, c_old] - W_i_vec
      total_W_block[c_old, c_old] <- total_W_block[c_old, c_old] + W_i_vec[c_old]
      
      z_count[c_old] <- z_count[c_old] - 1
      n_block_i <- outer(z_count, z_count) - diag(z_count)
      diag(n_block_i) <- diag(n_block_i)/2
      
      log_like <- rep(NA, K)
      
      ## compute the likelihood when z_i is assigned to each cluster
      for (c in 1:K) {
        total_X_row_c <- total_X_block[c, ] + X_i_vec
        total_W_row_c <- total_W_block[c, ] + W_i_vec
        n_row_c       <- n_block_i[c, ] + z_count
        
        n_X_row_c <- n_row_c - total_X_row_c
        n_X_row_i <- n_block_i[c, ] - total_X_block[c, ]
        
        r_c <- r_block[c, ]
        
        ## compute the Gamma-function part for the R block, using only nonzero edges
        gamma_term <- 0
        if(length(nz_idx) > 0){
          r_c_nz <- r_c[z_minus_i_nz]
          gamma_term <- sum(lgamma(W_i_nz + r_c_nz) - lgamma(r_c_nz))
        }
        
        log_like[c] <- gamma_term +
          sum(lbeta(total_X_row_c + a_P, n_X_row_c + b_P) - 
                lbeta(total_X_block[c,] + a_P, n_X_row_i + b_P)) +
          sum(lbeta(r_c * n_row_c + a_psi, total_W_row_c + b_psi) - 
                lbeta(r_c * n_block_i[c,] + a_psi, total_W_block[c,] + b_psi))
      }
      
      log_prob   <- log_like + log(S_vector)
      label_prob <- exp(log_prob - max(log_prob))
      c_new      <- which(rmultinom(1, 1, label_prob) > 0)
      
      Z_OneHot[i, c_old] <- 0
      Z_OneHot[i, c_new] <- 1
      z_count[c_new] <- z_count[c_new] + 1
      
      ## adjust quantities for the assignment of z_i
      total_X_block[c_new, ] <- total_X_block[c_new, ] + X_i_vec
      total_X_block[, c_new] <- total_X_block[, c_new] + X_i_vec
      total_X_block[c_new, c_new] <- total_X_block[c_new, c_new] - X_i_vec[c_new]
      
      total_W_block[c_new, ] <- total_W_block[c_new, ] + W_i_vec
      total_W_block[, c_new] <- total_W_block[, c_new] + W_i_vec
      total_W_block[c_new, c_new] <- total_W_block[c_new, c_new] - W_i_vec[c_new]
    }
    
    ## adjust quantities for updating z
    n_block <- outer(z_count, z_count) - diag(z_count)
    diag(n_block) <- diag(n_block)/2
    
    z_iter   <- max.col(Z_OneHot)
    z_unique <- as.vector(unique(z_iter))
    k        <- length(z_unique)
    
    # re-labeling
    z         <- z_iter
    z_unique  <- sort(z_unique)
    S_a       <- S_vector[z_unique]
    P_block   <- as.matrix(P_block[z_unique, z_unique])
    Psi_block <- as.matrix(Psi_block[z_unique, z_unique])
    r_block   <- as.matrix(r_block[z_unique, z_unique])
    for (i in 1:k) {
      z[z_iter  == z_unique[i]] <- i
    }
    
    z_post[, iter] <- z
    
    Z_OneHot            <- OneHot_mat(z, k)
    W_ast               <- W %*% Z_OneHot
    total_W_block       <- crossprod(Z_OneHot, W_ast)
    diag(total_W_block) <- diag(total_W_block) / 2
    
    X_ast               <- X %*% Z_OneHot
    total_X_block       <- crossprod(Z_OneHot, X_ast)
    diag(total_X_block) <- diag(total_X_block) / 2
    
    z_count <- tabulate(z, k)
    n_block <- outer(z_count,z_count) - diag(z_count,k)
    diag(n_block) <- diag(n_block)/2
    
    
    ### Step 3: updating block parameters P and Psi ###
    upperTriangle(Psi_block, diag=TRUE)  <- rbeta(k*(k-1)/2+k, 
                                                  upperTriangle(r_block * n_block, diag=TRUE) + a_psi,
                                                  upperTriangle(total_W_block, diag=TRUE) + b_psi) 
    lowerTriangle(Psi_block, byrow=TRUE) <- upperTriangle(Psi_block)
    
    upperTriangle(P_block, diag=TRUE)    <- rbeta(k*(k-1)/2+k, 
                                                  upperTriangle(total_X_block, diag=TRUE) + a_P, 
                                                  upperTriangle(n_block - total_X_block, diag=TRUE) + b_P)
    lowerTriangle(P_block, byrow=TRUE)   <- upperTriangle(P_block)
    
    ### Step 4: updating block parameter R ###
    for (l in 1:k) {
      for (m in 1:l) {
        if(n_block[l, m] > 0){
          r_old  <- r_block[l, m]
          psi_lm <- Psi_block[l, m]
          
          I <- which(z == l); J <- which(z == m)
          if(l == m){
            W_lm <- upperTriangle(W[I, J, drop=FALSE], diag=FALSE)
          }else{
            W_lm <- as.vector(W[I, J, drop=FALSE])
          }
          
          ## random-walk proposal on the log scale
          r_prop <- exp(rnorm(1, mean = log(r_old), sd = sd_r_prop))
          
          ## compute the log-posterior density
          ll_old  <- sum(dnbinom(W_lm, size=r_old, prob=psi_lm, log=TRUE)) + dgamma(r_old, shape=a_r, rate=b_r, log=TRUE)
          ll_prop <- sum(dnbinom(W_lm, size=r_prop, prob=psi_lm, log=TRUE)) + dgamma(r_prop, shape=a_r, rate=b_r, log=TRUE)
          
          ## acceptance probability including the Jacobian
          log_alpha <- ll_prop - ll_old + log(r_prop) - log(r_old)
          
          if(log(runif(1)) < log_alpha){
            r_block[l, m] <- r_block[m, l] <- r_prop
          }
        }
      }
    }
    
    ## adjust quantities for updating Psi, P and R
    Theta_block  <- P_block / (Psi_block^r_block * (1-P_block) + P_block)
    Theta_matrix <- Z_OneHot %*% Theta_block %*% t(Z_OneHot)
    Psi_matrix   <- Z_OneHot %*% Psi_block %*% t(Z_OneHot)
    r_matrix     <- Z_OneHot %*% r_block %*% t(Z_OneHot)
    
    ### Step 5: updating latent variables X and W ###
    X                        <- XX
    upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
    X                        <- X + t(X)
    diag(X)                  <- 0
    
    W                        <- WW
    upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=upperTriangle(r_matrix)[AugSub], prob=upperTriangle(Psi_matrix)[AugSub])
    W                        <- W + t(W)
    diag(W)                  <- 0
    
    ### Step 6: updating the number of communities K ###
    K    <- sample_M_TS_Ga_BNB(K_max, k, U_n, Ga, al_lam, a_pi, b_pi, z)
    k_na <- K - k ## the number of empty components
    
    ### Step 7: updating the hyperparameter \gamma ###
    MH_result_Ga <- sample_Ga_telescope(Ga, df1, df2, U_n, k, K, z, sd_ga_prop)
    Ga           <- MH_result_Ga$Ga
    acc          <- MH_result_Ga$acc
    ga           <- Ga / K ## ga is practically used as Gamma (or Dirichlet) parameter
    
    ### Step 8: updating un-normalized weight vector S_a ###
    S_a <- rgamma(k, shape = tabulate(z)+ga, rate=U_n+1)
    
    
    if(k_na > 0){
      for (i in 1:k_na) {
        Z_OneHot <- cbind(Z_OneHot, rep(0, node_size))
      }
      S_na <- rgamma(k_na, shape = ga, rate = U_n+1)  ### Step 9 ###
      
      PP             <- matrix(NA, k + k_na, k + k_na)
      PP[1:k, 1:k]   <- P_block
      PsPs           <- matrix(NA, k + k_na, k + k_na)
      PsPs[1:k, 1:k] <- Psi_block
      RR             <- matrix(NA, k + k_na, k + k_na)
      RR[1:k, 1:k]   <- r_block
      
      ### Step 10 ###
      for (rr in  (k+1):(k+k_na)) {
        for (ss in 1:(k+k_na)) {
          PP[rr, ss] <- rbeta(1, a_P, b_P)
          PP[ss, rr] <- PP[rr, ss]
          
          PsPs[rr, ss] <- rbeta(1, a_psi, b_psi)
          PsPs[ss, rr] <- PsPs[rr, ss]
          
          RR[rr, ss] <- rgamma(1, shape=a_r, rate=b_r) 
          RR[ss, rr] <- RR[rr, ss]
        }
      }
      
      P_block   <- PP
      Psi_block <- PsPs
      r_block   <- RR
    }
    
    ## adjust quantities 
    Z_OneHot <- OneHot_mat(z_post[, iter], K)
    W_ast <- W %*% Z_OneHot
    total_W_block <- crossprod(Z_OneHot, W_ast)
    diag(total_W_block) <- diag(total_W_block) / 2
    
    X_ast <- X %*% Z_OneHot
    total_X_block <- crossprod(Z_OneHot, X_ast)
    diag(total_X_block) <- diag(total_X_block) / 2
    
    z_count <- tabulate(z, K)
    n_block <- outer(z_count,z_count) - diag(z_count,K)
    diag(n_block) <- diag(n_block)/2
    
    cat("\n", iter, "is over.","\n",table(z_post[, iter]))
  }
  return(z_post)
}

sample_P_Psi_R <- function(mcmc_iter, z, A, a_P, b_P, a_psi, b_psi, a_r=1.0, b_r=1.0, r_init=1.0, sd_r_prop=0.5){
  ### Generate posterior samples of P, Psi and R
  ### Inputs:
  ###   mcmc_iter:
  ###   z: clustering solution
  ###   A: an observed adjacency matrix
  ###   a_P, b_P: hyperparameters of the Beta(a_P, b_P) prior for P
  ###   a_psi, b_psi: hyperparameters of the Beta(a_psi, b_psi) prior for \Psi
  ###   a_r, b_r: hyperparameters of the Gamma(a_r, b_r) prior for R
  ###   r_init: initial values of R
  ###   s_pro: standard deviation for the random-walk MH proposal.
  ### Output:
  ###   list: P_post, Psi_post and R_post are posterior samples of P, Psi and R, respectively.
  
  ### setting ###
  node_size <- nrow(A); k <- max(z)
  Z_OneHot  <- OneHot_mat(z, k)
  
  ### initial values ###
  XX                               <- (A == 0) * 1
  XX[XX == 1]                      <- NA            ## NA indicates that data augmentation is required for the edge (i, j).
  lowerTriangle(XX, diag=TRUE)     <- 0
  
  WW                               <- A
  WW[WW == 0]                      <- NA            ## NA indicates that data augmentation is required for the edge (i, j).
  lowerTriangle(WW, diag=TRUE)     <- 0
  
  ### indices for data augmentation
  AugSub     <- which(is.na(upperTriangle(XX)))
  len_AugSub <- length(AugSub)
  
  P_block   <- matrix(a_P/(a_P + b_P), k, k)
  Psi_block <- matrix(a_psi/(a_psi + b_psi), k, k)
  r_block   <- matrix(r_init, k, k)
  
  Theta_block <- P_block / (Psi_block^r_block * (1-P_block) + P_block)
  
  Psi_matrix   <- Z_OneHot %*% Psi_block %*% t(Z_OneHot)
  Theta_matrix <- Z_OneHot %*% Theta_block %*% t(Z_OneHot)
  r_matrix     <- Z_OneHot %*% r_block %*% t(Z_OneHot)
  
  X                        <- XX
  upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
  X                        <- X + t(X)
  diag(X)                  <- 0
  
  W                        <- WW
  upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=upperTriangle(r_matrix)[AugSub], prob=upperTriangle(Psi_matrix)[AugSub])
  W                        <- W + t(W)
  diag(W)                  <- 0
  
  W_ast <- W %*% Z_OneHot ## total interaction from each node to each community
  X_ast <- X %*% Z_OneHot ## total connections from each node to each community
  
  total_W_block <- crossprod(Z_OneHot, W_ast)     ## total interactions between communities
  diag(total_W_block) <- diag(total_W_block) / 2
  
  total_X_block <- crossprod(Z_OneHot, X_ast)     ## total connections between communities
  diag(total_X_block) <- diag(total_X_block) / 2
  
  z_count <- tabulate(z, k)
  n_block <- outer(z_count,z_count) - diag(z_count) ## total pairs between communities
  diag(n_block) <- diag(n_block)/2
  
  # P_post and Psi_post store posterior samples P and Psi, respectively.
  P_post   <- array(0,dim=c(k, k, mcmc_iter))
  R_post   <- array(0,dim=c(k, k, mcmc_iter))
  Psi_post <- array(0,dim=c(k, k, mcmc_iter))
  
  for (iter in 1:mcmc_iter) {
    upperTriangle(Psi_block, diag=TRUE)  <- rbeta(k*(k-1)/2+k, 
                                                  upperTriangle(r_block * n_block, diag=TRUE)+a_psi,
                                                  upperTriangle(total_W_block, diag=TRUE)+b_psi) 
    lowerTriangle(Psi_block, byrow=TRUE) <- upperTriangle(Psi_block)
    
    upperTriangle(P_block, diag=TRUE)    <- rbeta(k*(k-1)/2+k, 
                                                  upperTriangle(total_X_block, diag=TRUE)+a_P, 
                                                  upperTriangle(n_block-total_X_block,diag=TRUE)+b_P)
    lowerTriangle(P_block, byrow=TRUE)   <- upperTriangle(P_block)
    
    for (l in 1:k) {
      for (m in 1:l) {
        if(n_block[l, m] > 0){
          r_old  <- r_block[l, m]
          psi_lm <- Psi_block[l, m]
          
          I <- which(z == l); J <- which(z == m)
          if(l == m){
            W_lm <- upperTriangle(W[I, J, drop=FALSE], diag=FALSE)
          }else{
            W_lm <- as.vector(W[I, J, drop=FALSE])
          }
          
          ## random-walk proposal on the log scale
          r_prop <- exp(rnorm(1, mean = log(r_old), sd = sd_r_prop))
          
          ## compute the log-posterior density
          ll_old  <- sum(dnbinom(W_lm, size=r_old, prob=psi_lm, log=TRUE)) + dgamma(r_old, shape=a_r, rate=b_r, log=TRUE)
          ll_prop <- sum(dnbinom(W_lm, size=r_prop, prob=psi_lm, log=TRUE)) + dgamma(r_prop, shape=a_r, rate=b_r, log=TRUE)
          
          ## acceptance probability including the Jacobian
          log_alpha <- ll_prop - ll_old + log(r_prop) - log(r_old)
          
          if(log(runif(1)) < log_alpha){
            r_block[l, m] <- r_block[m, l] <- r_prop
          }
        }
      }
    }
    
    Psi_post[,,iter] <- Psi_block
    P_post[,,iter]   <- P_block
    R_post[,,iter]   <- r_block
    
    Theta_block  <- P_block / (Psi_block^r_block * (1-P_block) + P_block)
    Theta_matrix <- Z_OneHot %*% Theta_block %*% t(Z_OneHot)
    Psi_matrix   <- Z_OneHot %*% Psi_block %*% t(Z_OneHot)
    r_matrix     <- Z_OneHot %*% r_block %*% t(Z_OneHot)
    
    X                        <- XX
    upperTriangle(X)[AugSub] <- rbinom(n=len_AugSub, size=1, prob=upperTriangle(Theta_matrix)[AugSub])
    X                        <- X + t(X)
    diag(X)                  <- 0
    
    W                        <- WW
    upperTriangle(W)[AugSub] <- upperTriangle(X)[AugSub] * rnbinom(len_AugSub, size=upperTriangle(r_matrix)[AugSub], prob=upperTriangle(Psi_matrix)[AugSub])
    W                        <- W + t(W)
    diag(W)                  <- 0
    
    W_ast <- W %*% Z_OneHot
    total_W_block <- crossprod(Z_OneHot, W_ast)
    diag(total_W_block) <- diag(total_W_block) / 2
    
    X_ast <- X %*% Z_OneHot
    total_X_block <- crossprod(Z_OneHot, X_ast)
    diag(total_X_block) <- diag(total_X_block) / 2
    
    # if (iter%%1000 == 0){cat("\n", iter, "is over.")}
  }
  
  return(list(P_post = P_post, Psi_post = Psi_post, R_post = R_post))
}
