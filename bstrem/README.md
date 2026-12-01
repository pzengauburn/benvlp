# Bayesian Scalar-on-Tensor Regression via Predictor Envelope Models

## Abstract 

We propose a Bayesian framework for scalar-on-tensor regression based on tensor predictor envelope model (BSTREM). Rather than imposing a low-rank structure on the coefficient tensor alone, BSTREM exploits the relationship between the regression coefficients and the separable covariance structure of the tensor predictor to eliminate predictor variation that is immaterial to the response, thereby improving estimation efficiency. The model accommodates additional covariates and provides full posterior uncertainty quantification. To ensure identifiability, we derive the density, an unconstrained parameterization, and the corresponding Jacobian for positive definite matrices with their (1,1) entry fixed at one. These results facilitate the development of an efficient Metropolis-within-Gibbs sampler. Envelope dimensions are selected using BIC. Simulation studies demonstrate substantial gains in estimation accuracy and well-calibrated credible intervals when the envelope structure holds, at a computational cost considerably lower than that of a vectorized envelope model. An application to data from the Osteoarthritis Initiative further illustrates the proposed method.

## List of files 

- [bstrem-v1.pdf](bstrem-v1.pdf): preprint with supplementary materials 11/30/2026

## R package 

- [bstrem_0.1.3.tar.gz](bstrem_0.1.3.tar.gz): R package 
- [demo-0.1.3.R](demo-0.1.3.R): demo for R package 

## Reference 

John Skarmeas and Peng Zeng (2026).   
Bayesian Scalar-on-Tensor Regression via Predictor Envelope Models.
- arXiv 
