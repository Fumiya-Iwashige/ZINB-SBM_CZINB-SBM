This repository provides R codes for ZINB-SBM and CZINB-SBM. These methods are dealt with in the following paper.

Iwashige. F. (2026). Bayesian Modeling of the Stochastic Block Model for Weighted Network Data with Zero-Inflated Negative Binomial Distribution. 	arXiv:2604.20266

This repository has the following function files. Please refer to the comments for details on the model, inputs and outputs.

* ```functions_ZINB_PCG.R```: functions for the partially collapsed Gibbs sampler for ZINB-SBM.
* ```functions_CZINB_PCG.R```: functions for the partially collapsed Gibbs sampler for CZINB-SBM.

This repository has the following files for one shot example.

* ```sim_ZINB.R```: community detection using ZINB-SBM.
* ```real.R```: real data analysis using `fungusTreeNetwork`.
* ```real_miss.R```: missing link prediction using `fungusTreeNetwork` as a benchmark dataset.
