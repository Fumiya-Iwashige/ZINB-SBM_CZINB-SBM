library(amen)
library(pROC)
library(VGAM)
library(fossil)
library(gdata)
library(VICatMix)
library(reshape)
library(gdata)
library(igraph)
library(LaplacesDemon)
library(BayesLogit)
library(sbm)
library(extraDistr)
library(matrixStats)
library(ggplot2)

source("functions_CZINB_PCG.R")

mcmc_iter       <- 30000
burn_in         <- 20000
mcmc_iter_chain <- 1000
burn_in_chain   <- 500

### fungus Tree Network ###
data("fungusTreeNetwork")
str(fungusTreeNetwork)
names(fungusTreeNetwork)


node_size <- dim(fungusTreeNetwork$tree_tree)[1]
q         <- 4

A <- matrix(0, node_size, node_size)
Y <- array(0, c(node_size, node_size, q))

A      <- as.matrix(fungusTreeNetwork$tree_tree)

Y[,,1] <- 1; diag(Y[,,1]) <- 0
Y[,,2] <- as.matrix(fungusTreeNetwork$covar_tree$genetic_dist)    ; diag(Y[,,2]) <- 0
Y[,,3] <- as.matrix(fungusTreeNetwork$covar_tree$taxonomic_dist)  ; diag(Y[,,3]) <- 0
Y[,,4] <- as.matrix(fungusTreeNetwork$covar_tree$geographic_dist) ; diag(Y[,,4]) <- 0

for (d in 2:q) {
  upper_vals <- Y[,,d][upper.tri(Y[,,d])]
  scaled_vals <- as.numeric(scale(upper_vals))
  Y[,,d][upper.tri(Y[,,d])] <- scaled_vals
  Y[,,d][lower.tri(Y[,,d])] <- t(Y[,,d])[lower.tri(Y[,,d])]
}

### CZINB-SBM ###
## generating posterior samples of label vector z ##
set.seed(12345)
for (rep in 1:10) {
  z_chain <- WSBM_CZINB_DMFM_PCG_rLearn(mcmc_iter=mcmc_iter_chain,
                                            K_ini=5,
                                            A,
                                            Y,
                                            b_0=rep(0, q),
                                            B_0=diag(1, q, q),
                                            a_r=1.0,
                                            b_r=0.1,
                                            r_init=1.0,
                                            s_pro=0.5,
                                            al_lam=1,
                                            a_pi=4,
                                            b_pi=3,
                                            df1=6,
                                            df2=3,
                                            K_max=100)
  if(rep == 1){mcmc_result <- z_chain[,(burn_in_chain+1):mcmc_iter_chain]
  }else{
    mcmc_result <- cbind(mcmc_result,z_chain[,(burn_in_chain+1):mcmc_iter_chain])
  }
}

Heat_z_post <- CC_matrix(mcmc_result) ## co-clustering matrix
memb_Z_post <- minVI(Heat_z_post, method="avg", max.k=51)
sol_z       <- memb_Z_post$cl ## clustering solution

## generating posterior samples of \beta_1 and \beta_2 ##
post_parameters <- sample_beta_r(mcmc_iter=30000, 
                                 sol_z, 
                                 A, 
                                 Y, 
                                 b_0=rep(0, q), 
                                 B_0=diag(1,q), 
                                 a_r=1.0, 
                                 b_r=0.1, 
                                 r_init=1.0, 
                                 sd_r_prop=0.5)

## visualization of covariate effects on edge weights ##
post_beta <- list(Beta1_post=-post_parameters$Beta1_post, Beta2_post=-post_parameters$Beta2_post)
p <- plot_beta1_forest(post_beta,
                       burn_in=20000,
                       thin=10,
                       true_Beta1 = NULL)
plot(p)

### CP-SBM ###
baseline_sbm <- sbm::estimateSimpleSBM(
  netMat = A,
  model = "poisson",
  covariates = list(Y[,,2],Y[,,3],Y[,,4]),
  estimOptions = list(verbosity = 0, plot = FALSE, exploreMax=10)
)
baseline_sbm$covarParam