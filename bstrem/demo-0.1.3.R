## =====================================================================
## demo.R -- examples for the bstrem package (version 0.1.3)
##
## Bayesian scalar-on-tensor (matrix) regression via predictor envelopes:
##   bstrem()  BSTREM: matrix predictor with envelopes on Sigma1, Sigma2
##   bpem0()   vector-predictor envelope model, full Gibbs sampler
##   bpem()    the same model with Omega, Omega0 integrated out
##   blm()     matrix predictor, no envelope (exact posterior draws)
##   btreg()   rank-R CP-decomposed coefficient matrix
##   bic(), waic(), wbic(), logLik_draws()   model selection
##
## Run the whole file with  source("demo.R")  or step through it section
## by section. It runs in a few seconds with the default compiled (C)
## engine. The chains are kept short so the demo runs quickly; use longer
## chains (e.g. n_iter = 5000 or more) in real analyses.
## =====================================================================

library(bstrem)

## Small helpers used throughout the demo -------------------------------
post_mean <- function(draws) Reduce(`+`, draws) / length(draws)  # mean of a list of matrices
rel_err <- function(est, truth) norm(est - truth, "F") / norm(truth, "F")
proj <- function(G) G %*% t(G)                                    # projection onto span(G)


## ---------------------------------------------------------------------
## 1. Simulate data from the BSTREM model
## ---------------------------------------------------------------------
## y_i = gamma'Z_i + <B, X_i> + e_i,  X_i ~ MN(mu_X, Sigma1, Sigma2),
## B = Gamma1 eta Gamma2',  Sigma_j = Gamma_j Omega_j Gamma_j' + Gamma0j Omega0j Gamma0j'.
## Z has an intercept column plus (q - 1) standard-normal covariates.

sim <- simulate_bstrem_data(n = 200, p1 = 6, p2 = 5, u1 = 2, u2 = 2, q = 2, seed = 2026)
str(sim[c("y", "X", "Z")])
names(sim$truth)
sim$truth$B                      # true 6 x 5 coefficient matrix (rank 2)


## ---------------------------------------------------------------------
## 2. Fit BSTREM with the true envelope dimensions
## ---------------------------------------------------------------------
## Defaults: engine = "C" (compiled sampler), recover_engine = "C",
## beta = 1 (ordinary posterior), vague priors, and automatic step-size
## adaptation during burn-in.

fit <- bstrem(sim$y, sim$X, sim$Z, u1 = 2, u2 = 2,
              n_iter = 3000, burn = 1000, thin = 2,
              verbose = FALSE, seed = 1)
class(fit)
fit$n_save                       # number of retained draws
fit$accept                       # M-H acceptance rates for P1, P2, Omega2
names(fit$draws)

## Posterior summaries of the identifiable quantities
B_hat <- post_mean(fit$draws$B)
round(B_hat, 2)
cat("relative error of posterior mean of B:", round(rel_err(B_hat, sim$truth$B), 3), "\n")

## sigma2 and gamma
c(post_mean = mean(fit$draws$sigma2), truth = sim$truth$sigma2)
gamma_draws <- do.call(rbind, fit$draws$gamma)
rbind(post_mean = colMeans(gamma_draws), truth = sim$truth$gamma)

## 95% credible intervals for the entries of B
B_draws <- simplify2array(fit$draws$B)                 # p1 x p2 x n_save
B_lo <- apply(B_draws, c(1, 2), quantile, 0.025)
B_hi <- apply(B_draws, c(1, 2), quantile, 0.975)
cat("coverage of true B by 95% intervals:",
    mean(sim$truth$B >= B_lo & sim$truth$B <= B_hi), "\n")

## The envelope subspaces: only the projections P_j = Gamma_j Gamma_j' are
## identifiable, so compare projections, not Gamma_j themselves.
P1_hat <- post_mean(lapply(fit$draws$G1, proj))
P2_hat <- post_mean(lapply(fit$draws$G2, proj))
cat("||P1_hat - P1||_F =", round(norm(P1_hat - proj(sim$truth$G1), "F"), 3),
    "  ||P2_hat - P2||_F =", round(norm(P2_hat - proj(sim$truth$G2), "F"), 3), "\n")

## Trace plot of sigma2 (and, if the coda package is installed, an
## effective-sample-size check)
plot(fit$draws$sigma2, type = "l", xlab = "retained draw", ylab = "sigma2",
     main = "bstrem(): trace of sigma2")
if (requireNamespace("coda", quietly = TRUE)) {
  print(coda::effectiveSize(coda::mcmc(cbind(sigma2 = fit$draws$sigma2,
                                              B11 = B_draws[1, 1, ]))))
}


## ---------------------------------------------------------------------
## 3. Choosing the envelope dimensions (u1, u2)
## ---------------------------------------------------------------------
## Fit a grid of (u1, u2) and compare BIC and WAIC (smaller is better).
## Both use the ordinary beta = 1 fits.

grid <- expand.grid(u1 = 1:3, u2 = 1:3)
crit <- t(apply(grid, 1, function(g) {
  f <- bstrem(sim$y, sim$X, sim$Z, u1 = g[["u1"]], u2 = g[["u2"]],
              n_iter = 1500, burn = 500, thin = 2, verbose = FALSE, seed = 1)
  c(u1 = g[["u1"]], u2 = g[["u2"]], BIC = bic(f), WAIC = waic(f)$waic)
}))
crit <- as.data.frame(crit)
crit[order(crit$BIC), ]
cat("BIC picks  (u1, u2) =", unlist(crit[which.min(crit$BIC), 1:2]), "\n")
cat("WAIC picks (u1, u2) =", unlist(crit[which.min(crit$WAIC), 1:2]), "\n")
## Here BIC recovers the true (2, 2). WAIC rules out the too-small models
## clearly, but differs by only a few units among (2,2), (3,2), (3,3), so
## it can favor a slightly larger envelope.

## WBIC needs a separate fit of the tempered posterior with beta = 1/log(n)
n <- length(sim$y)
wbic_vals <- sapply(1:3, function(u) {
  f <- bstrem(sim$y, sim$X, sim$Z, u1 = u, u2 = 2, beta = 1 / log(n),
              n_iter = 1500, burn = 500, thin = 2, verbose = FALSE, seed = 1)
  wbic(f)
})
names(wbic_vals) <- paste0("u1=", 1:3, ",u2=2")
wbic_vals

## waic() also returns its two components
waic(fit)

## logLik_draws() gives the n_save x n matrix of per-observation joint
## log-likelihoods behind all three criteria (e.g. for the loo package)
ll <- logLik_draws(fit)
dim(ll)


## ---------------------------------------------------------------------
## 4. Priors, tuning, initial values, and engines
## ---------------------------------------------------------------------
## Hyperparameters go in prior_par, M-H tuning in tune_par, starting values
## in ini. Elements you leave out keep their defaults (see ?bstrem).

fit2 <- bstrem(sim$y, sim$X, sim$Z, u1 = 2, u2 = 2,
               n_iter = 1500, burn = 500, verbose = FALSE, seed = 1,
               prior_par = list(Lambda1 = 100 * diag(2),    # prior scale of eta
                                a = 0.01, b = 0.01),        # IG prior on sigma2
               tune_par = list(target_accept = 0.30),       # adaptation target
               ini = list(G1 = sim$truth$G1))               # start Gamma1 at the truth
fit2$accept
str(fit2$hyper[c("Lambda1", "a", "b", "M1")])               # priors actually used

## engine = "R" runs the reference R implementation of the same sampler.
## It gives the same draws (up to floating-point rounding) as the default C
## engine, only slower.
t_C <- system.time(fC <- bstrem(sim$y, sim$X, sim$Z, u1 = 2, u2 = 2, n_iter = 300,
                                burn = 100, verbose = FALSE, seed = 5))["elapsed"]
t_R <- system.time(fR <- bstrem(sim$y, sim$X, sim$Z, u1 = 2, u2 = 2, n_iter = 300,
                                burn = 100, verbose = FALSE, seed = 5,
                                engine = "R", recover_engine = "R"))["elapsed"]
cat("C engine:", t_C, "s   R engine:", t_R, "s   max |B difference|:",
    signif(max(abs(unlist(fC$draws$B) - unlist(fR$draws$B))), 2), "\n")


## ---------------------------------------------------------------------
## 5. Vector-predictor envelope models: bpem0() and bpem()
## ---------------------------------------------------------------------
## Same statistical model, two samplers: bpem0() draws Omega, Omega0 by
## Gibbs each sweep; bpem() integrates them out (usually mixes better).

set.seed(7)
n_v <- 300; p <- 8; u <- 2
Gam <- qr.Q(qr(matrix(rnorm(p * u), p, u)))
Gam0 <- qr.Q(qr(Gam), complete = TRUE)[, (u + 1):p]
Sigma <- Gam %*% diag(c(1, 0.5)) %*% t(Gam) + Gam0 %*% (5 * diag(p - u)) %*% t(Gam0)
Xv <- matrix(rnorm(n_v * p), n_v, p) %*% chol(Sigma)
b_true <- as.vector(Gam %*% c(2, -1))                       # coefficient in span(Gamma)
yv <- 1 + as.vector(Xv %*% b_true) + rnorm(n_v, sd = 0.5)

fit_b0 <- bpem0(yv, Xv, u = 2, n_iter = 4000, burn = 1000, verbose = FALSE, seed = 1)
fit_b  <- bpem(yv, Xv, u = 2, n_iter = 4000, burn = 1000, verbose = FALSE, seed = 1)
rbind(truth = b_true,
      bpem0 = post_mean(fit_b0$draws$B),
      bpem  = post_mean(fit_b$draws$B),
      OLS   = unname(lm.fit(cbind(1, Xv), yv)$coefficients[-1]))
c(bpem0 = fit_b0$accept$P, bpem = fit_b$accept$P)

## u is chosen exactly as (u1, u2) in Section 3: fit a grid of u and
## compare bic(), waic(), and wbic() (with beta = 1/log(n)). Use long chains
## for this; with short chains the criteria are noisy.
waic(fit_b)$waic


## ---------------------------------------------------------------------
## 6. Competing models for a matrix predictor: blm() and btreg()
## ---------------------------------------------------------------------
## blm(): no envelope. The posterior is available in closed form, so it
## takes independent draws (no burn-in or thinning).
fit_lm <- blm(sim$y, sim$X, sim$Z, n_draws = 2000, seed = 1)
cat("blm   relative error of B:", round(rel_err(post_mean(fit_lm$draws$B), sim$truth$B), 3), "\n")

## btreg(): B = A C' with CP rank R. Summarize only B, since A and C are not
## individually identifiable.
fit_cp <- btreg(sim$y, sim$X, sim$Z, R = 2, n_iter = 3000, burn = 1000,
                verbose = FALSE, seed = 1)
cat("btreg relative error of B:", round(rel_err(post_mean(fit_cp$draws$B), sim$truth$B), 3), "\n")

## Rank selection for btreg() by BIC
sapply(1:4, function(R)
  bic(btreg(sim$y, sim$X, sim$Z, R = R, n_iter = 1500, burn = 500,
            verbose = FALSE, seed = 1)))

## Note: blm()/btreg() criteria use p(y | X) only, while bstrem() uses the
## joint p(y, X), so compare criteria within a model family, not across.

## Comparing the three matrix-predictor fits on the same data
data.frame(model = c("bstrem (u1=2,u2=2)", "blm", "btreg (R=2)"),
           rel_err_B = round(c(rel_err(B_hat, sim$truth$B),
                               rel_err(post_mean(fit_lm$draws$B), sim$truth$B),
                               rel_err(post_mean(fit_cp$draws$B), sim$truth$B)), 3))


## ---------------------------------------------------------------------
## 7. Covariates without an intercept
## ---------------------------------------------------------------------
## Z need not contain an intercept column (version 0.1.3 handles this case
## correctly). Here the true model has no intercept and X has a nonzero mean.
set.seed(11)
n3 <- 300
X3 <- array(rnorm(n3 * 3 * 2, mean = 2), c(n3, 3, 2))
Z3 <- matrix(rnorm(n3, 1), n3, 1)                           # no intercept column
B3 <- matrix(c(1, -1, 0.5, 0, 0.3, 2), 3, 2)
y3 <- 0.7 * Z3[, 1] + apply(X3, 1, function(x) sum(B3 * x)) + rnorm(n3, sd = 0.5)
f3 <- blm(y3, X3, Z3, n_draws = 2000, seed = 1)
round(rbind(truth = as.vector(B3), blm = as.vector(post_mean(f3$draws$B))), 2)
c(sigma2_post_mean = mean(f3$draws$sigma2), truth = 0.25)

cat("\nDemo finished.\n")
