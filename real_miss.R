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

mcmc_iter <- 30000
burn_in <- 20000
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
Y[,,2] <- as.matrix(fungusTreeNetwork$covar_tree$genetic_dist)   ; diag(Y[,,2]) <- 0
Y[,,3] <- as.matrix(fungusTreeNetwork$covar_tree$taxonomic_dist) ; diag(Y[,,3]) <- 0
Y[,,4] <- as.matrix(fungusTreeNetwork$covar_tree$geographic_dist); diag(Y[,,4]) <- 0

for (d in 2:q) {
  upper_vals <- Y[,,d][upper.tri(Y[,,d])]
  scaled_vals <- as.numeric(scale(upper_vals))
  Y[,,d][upper.tri(Y[,,d])] <- scaled_vals
  Y[,,d][lower.tri(Y[,,d])] <- t(Y[,,d])[lower.tri(Y[,,d])]
}

### Missing Link Prediction ###
upper_indices <- which(upper.tri(A) & A > 0, arr.ind = TRUE) ## get the indices of positive values
num_upper     <- nrow(upper_indices)

num_mask <- floor(num_upper * 0.2) ## the number of masked edges

set.seed(1234)
## generate test data ##
mask_idx     <- sample(upper_indices[,1], num_mask) ## randomly select masked edges
mask_pairs   <- upper_indices[mask_idx, ]
zero_indices <- which(upper.tri(A) & A == 0, arr.ind = TRUE)

sampled_zero_pairs <- zero_indices[sample(zero_indices[,1], num_mask), ] ## randomly select originally zero edges
test_labels <- c(rep(1, num_mask), rep(0, num_mask)) ## 0 indicates originally zero edges, and 1 indicates edges with potential weights

A_train <- A
for(k in 1:nrow(mask_pairs)) {
  i <- mask_pairs[k, 1]
  j <- mask_pairs[k, 2]
  A_train[i, j] <- 0
  A_train[j, i] <- 0
}
true_values_masked <- A[mask_pairs] ## store edges with potential weights

### Model training step ###

## CP-SBM ##
baseline_sbm <- estimateSimpleSBM(
  netMat = A_train,
  model = "poisson",
  covariates = list(Y[,,2],Y[,,3],Y[,,4]),
  estimOptions = list(verbosity = 0, plot = FALSE, exploreMax=10)
)

## CZINB-SBM ##
for (reprep in 1:10) {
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
  if(reprep == 1){mcmc_result <- z_chain[,(burn_in_chain+1):mcmc_iter_chain]
  }else{
    mcmc_result <- cbind(mcmc_result,z_chain[,(burn_in_chain+1):mcmc_iter_chain])
  }
}

Heat_z_miss <- CC_matrix(mcmc_result)
memb_Z_miss <- minVI(Heat_z_miss, method="avg", max.k=51)
sol_z_miss       <- memb_Z_miss$cl

post_parameters_miss <- sample_beta_r(mcmc_iter,
                                      sol_z_miss,
                                      A_train,
                                      Y,
                                      b_0=rep(0, q),
                                      B_0=diag(1, q, q),
                                      a_r=1.0,
                                      b_r=0.1,
                                      r_init=1.0,
                                      sd_r_prop=0.5)

### compute predictive values ###
A_pre_baseline 　　　<- fitted(baseline_sbm) ## posterior predictive means of CP-SBM based on the training data
diag(A_pre_baseline) <- 0
A_pre_ZINB <- pred_A(mcmc_iter, burn_in, A_train, Y, sol_z_miss, post_parameters_miss)

A_pre_ZINB_vec <- apply(A_pre_ZINB$pre_A, 2, mean)
A_pre_ZINB_mat <- matrix(0, node_size, node_size)
A_pre_ZINB_mat[upper.tri(A_pre_ZINB_mat)] <- A_pre_ZINB_vec
A_pre_ZINB_mat <- t(A_pre_ZINB_mat) + A_pre_ZINB_mat

### RMSE ###
rmse_baseline <- sqrt(mean((true_values_masked - A_pre_baseline[mask_pairs])^2))
rmse_ZINB     <- sqrt(mean((true_values_masked - A_pre_ZINB_mat[mask_pairs])^2))

cat("RMSE of CP-SBM:", rmse_baseline, "\n")
cat("RMSE of CZINB-SBM:", rmse_ZINB, "\n")

## posterior predictive probabilities ##
Prop_pre_ZINB_vec <- apply(A_pre_ZINB$pre_prop, 2, mean)
Prop_pre_ZINB_mat <- matrix(0, node_size, node_size)
Prop_pre_ZINB_mat[upper.tri(Prop_pre_ZINB_mat)] <- Prop_pre_ZINB_vec
Prop_pre_ZINB_mat <- t(Prop_pre_ZINB_mat) + Prop_pre_ZINB_mat

Prop_pre_base_mat <- 1 - exp(-fitted(baseline_sbm))

test_pred_baseline <- c(Prop_pre_base_mat[mask_pairs],
                        Prop_pre_base_mat[sampled_zero_pairs])
test_pred_ZINB     <- c(Prop_pre_ZINB_mat[mask_pairs],
                        Prop_pre_ZINB_mat[sampled_zero_pairs])

roc_baseline <- roc(test_labels, test_pred_baseline, quiet = TRUE)
roc_ZINB     <- roc(test_labels, test_pred_ZINB, quiet = TRUE)

cat("AUC of CP-SBM:", auc(roc_baseline), "\n")
cat("AUC of ZINB-SBM:", auc(roc_ZINB), "\n")
cat(rep,"th","repetition is over", "\n")