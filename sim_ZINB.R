### library ###
library(VGAM)
library(label.switching)
library(fossil)
library(gdata)
library(mcclust.ext)
library(aricode)
library(reshape)
library(gdata)
library(igraph)
library(LaplacesDemon)
library(BayesLogit)
library(coda)
library(extraDistr)
library(dplyr)

source("functions_ZINB_PCG.R")

set.seed(12345)
mcmc_iter  <- 10000; burn_in <- 5000
valid_idx  <- (burn_in + 1):mcmc_iter
node_size  <- 150

### data generating ###
true_K         <- 3
true_Psi       <- matrix(0.2, true_K, true_K)
diag(true_Psi) <- 0.1
true_P         <- matrix(0.7, true_K, true_K) ## each element is the probability of generating zeros.
diag(true_P)   <- 0.1
true_R         <- matrix(3.0, true_K, true_K)
diag(true_R)   <- 5.0

mean_gp <- (1 - true_P) * true_R * (1-true_Psi) / true_Psi
var_gp  <- (1 - true_P) * true_R * (1-true_Psi) / true_Psi^2 + true_P * (1 - true_P) * (true_R * (1-true_Psi) / true_Psi)^2

A         <- matrix(0, node_size, node_size)
true_allo <- sample(1:true_K, size=node_size, replace=TRUE, prob=rep(1/true_K, true_K))
for (j in 2:node_size) {
  for (i in 1:(j-1)) {
    x_ij <- rbinom(n=1, size=1, prob=(true_P[true_allo[i], true_allo[j]]))
    A[i, j] <- (1-x_ij) * rnbinom(n = 1,
                                  size = true_R[true_allo[i], true_allo[j]],
                                  prob = true_Psi[true_allo[i], true_allo[j]])
    
    A[j, i] <- A[i, j]
  }
}
diag(A) <- 0

### MCMC ###
## generating posterior samples of label vector z ##
z_post <- WSBM_ZINB_DMFM_PCG_rBlock(mcmc_iter, 
                                    K_ini=10,
                                    A, 
                                    a_P=1, 
                                    b_P=1, 
                                    a_psi=1, 
                                    b_psi=1, 
                                    a_r=1.0, 
                                    b_r=1.0, 
                                    r_init=1.0, 
                                    s_pro=0.5, 
                                    al_lam=1.0, 
                                    a_pi=4, 
                                    b_pi=3, 
                                    df1=6, 
                                    df2=3, 
                                    K_max=100)

Heat_z_post <- CC_matrix(z_post[,(burn_in+1):mcmc_iter])  ## co-clustering matrix
memb_Z_post <- minVI(Heat_z_post, method="avg", max.k=20) 
sol_z <- memb_Z_post$cl  ## clustering solution

cat("\n", "the number of xluster number:",max(sol_z),
    "\n", "VI distance:",vi.dist(sol_z, true_allo),
    "\n", "Uncertainty:",credibleball(sol_z,t(z_post[,(burn_in+1):mcmc_iter]),c.dist = c("VI","Binder"),alpha = 0.05)$dist.horiz
)