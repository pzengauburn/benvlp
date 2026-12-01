# A Bayesian Approach for Robust Longitudinal Envelope Models

## Abstract 

The envelope model provides a dimension-reduction framework for multivariate linear regression. However, existing envelope methods typically assume normally distributed random errors and do not accommodate repeated measures in longitudinal studies. To address these limitations, we propose the robust longitudinal envelope model (RoLEM). RoLEM employs a scale mixture of matrix-variate normal distributions to model random errors, allowing it to handle potential outliers, and incorporates flexible correlation structures for repeated measurements. In addition, we introduce new prior and proposal distributions on the Grassmann manifold to facilitate Bayesian inference for RoLEM. Simulation studies and real data analysis demonstrate the superior performance of the proposed method.

## List of files 

- [rolem-v3.pdf](rolem-v3.pdf): preprint 3/2/2026 
- [supplement-v3.pdf](supplement-v3.pdf): supplementary material 3/1/2026
- [rolem-v2.pdf](rolem-v2.pdf): preprint 12/9/2025 
- [supplement-v2.pdf](supplement-v2.pdf): supplementary material 12/10/2025
- [demo.R](demo.R): example for fitting rolem 
- [ex-1.R](ex-1.R): example for simulation studies

## R package 

- [benvlp_0.1-0.tar.gz](benvlp_0.1-0.tar.gz): R package 
    * rolem(): robust longitudinal envelope models assuming t-distributed random errors
    * lem(): longitudinal envelope models assuming normally-distributed random errors
    * rlmm(): robust linear mixed-effect models assuming t-distributed random errors
    * summary(): compute BIC, WAIC, posterior means, HPD intervals, etc 

## Reference 

Peng Zeng and Yushan Mu (2025).   
A Bayesian Approach for Robust Longitudinal Envelope Models.
- arXiv (https://arxiv.org/abs/2512.09553)
- published in Statistics in Medicine (https://doi.org/10.1002/sim.70496)
