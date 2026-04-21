# MFM-IGau
This repository provides R codes for ZINB-SBM and CZINB-SBM. These methods are dealt with in the following paper.

Iwashige. F., Hashimoto. S. (2025). Bayesian mixture modeling using a mixture of finite mixtures with normalized inverse Gaussian weights. 	arXiv:2501.18854

This repository has the following function files. Please refer to the comments for details on the model, inputs and outputs.

* ```functions_ZINB_PCG.R```: functions for the partially collapsed Gibbs sampler for ZINB-SBM
* ```functions_CZINB_PCG.R```: functions for the partially collapsed Gibbs sampler for CZINB-SBM

This repository has the following files for one shot example.

* ```cluster_analysis_git.R```: cluster analysis via MFM-IGau, DMFM-IGau, MFM-Ga and DMFM-Ga.
* ```commu_git.R```: community detection via MFM-IGau, DMFM-IGau, MFM-Ga and DMFM-Ga.
* ```density_estimate_git.R```:density estimation for the galaxy data via MFM-IGau and MFM-Ga.
