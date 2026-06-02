# Posterior-recovery study: how well does the sampler recover the truth?
# Self-contained (simulates and fits inline). Run from the repository root:
#   source("examples/02_recovery_study.R")
#
# Reports coverage / CI width / MSE for mu, theta, beta, then checks recovery
# of the variance components, then plots mu_t and a couple of student fits.

source("load_all.R")

## Simulate ---------------------------------------------------------------
N  <- 50; p0 <- 40; p1 <- 5; T <- 30
sim <- simulate_data(T, N, p0, p1, seed = 15)

mu_true    <- sim$mu       # length T
theta_true <- sim$theta    # N x T
beta_true  <- sim$beta     # N x T

## Fit --------------------------------------------------------------------
object <- fit_sirt_group_rw(sim$y, sim$ids, beta_dynamic = TRUE,
                            nsave = 1000, nburn = 1000, nskip = 0,
                            a = 0, b = 0)

## Posterior summaries ----------------------------------------------------
mu_post    <- apply(object$mu,    2,         mean)
mu_lower   <- apply(object$mu,    2,         quantile, 0.025)
mu_upper   <- apply(object$mu,    2,         quantile, 0.975)

theta_post <- apply(object$theta, c(2, 3),   mean)
theta_lower<- apply(object$theta, c(2, 3),   quantile, 0.025)
theta_upper<- apply(object$theta, c(2, 3),   quantile, 0.975)

beta_post  <- apply(object$beta,  c(2, 3),   mean)

## Coverage / width / MSE -------------------------------------------------
cat("===== Posterior Recovery Summary =====\n")
cat(sprintf("Coverage (95%% CI):   mu = %.3f, theta = %.3f, beta = %.3f\n",
            compute_coverage_stats(object$mu,    mu_true)$coverage,
            compute_coverage_stats(object$theta, theta_true)$coverage,
            compute_coverage_stats(object$beta,  beta_true)$coverage))
cat(sprintf("Mean CI width:        mu = %.3f, theta = %.3f, beta = %.3f\n",
            compute_coverage_stats(object$mu,    mu_true)$mean_width,
            compute_coverage_stats(object$theta, theta_true)$mean_width,
            compute_coverage_stats(object$beta,  beta_true)$mean_width))
cat(sprintf("MSE (posterior mean): mu = %.4f, theta = %.4f, beta = %.4f\n\n",
            mean((mu_post    - mu_true)^2),
            mean((theta_post - theta_true)^2),
            mean((beta_post  - beta_true)^2)))

## Variance-component recovery -------------------------------------------
# Global mu variances (simulate_data defaults: sigma_mu2 = 0.1, sigma_dmu2 = 0.01)
sigma_mu2_post  <- object$mu_evol_sigma_t2[, 1]
sigma_dmu2_post <- object$mu_evol_sigma_t2[, 2]
in_ci <- function(x, s) x >= quantile(s, 0.025) && x <= quantile(s, 0.975)
cat("Global mu variance parameters:\n")
cat(sprintf("  sigma^2_mu :  true = %.3f, est = %.3f, covered = %s\n",
            0.10, median(sigma_mu2_post),  ifelse(in_ci(0.10,  sigma_mu2_post),  "yes", "no")))
cat(sprintf("  sigma^2_dmu:  true = %.3f, est = %.4f, covered = %s\n\n",
            0.01, median(sigma_dmu2_post), ifelse(in_ci(0.01, sigma_dmu2_post), "yes", "no")))

# Per-student beta variances vs. their simulated truth
sigma_beta2_median  <- apply(object$beta_evol_sigma_02, 2, median)
sigma_dbeta2_median <- apply(object$beta_evol_sigma_t2, 2, median)

## Plots ------------------------------------------------------------------
# 1. group-mean trajectory mu_t
plot(mu_true, type = "l", lwd = 2, ylim = range(c(mu_lower, mu_upper)),
     xlab = "session", ylab = expression(mu[t]), main = "Recovery of mu_t")
lines(mu_post,  col = "red", lwd = 2)
lines(mu_lower, col = "red", lwd = 2, lty = 2)
lines(mu_upper, col = "red", lwd = 2, lty = 2)
legend("bottomright", c("true", "estimated (95% CI)"),
       col = c("black", "red"), lty = c(1, 1), bty = "n")

# 2. an individual student
idx <- 18
plot(theta_true[idx, ], type = "l", main = paste("Student", idx),
     ylab = expression(theta), xlab = "session", ylim = c(-3, 3))
lines(theta_post[idx, ],  col = "red",  lwd = 2)
lines(theta_lower[idx, ], col = "red",  lwd = 2, lty = 2)
lines(theta_upper[idx, ], col = "red",  lwd = 2, lty = 2)
lines(mu_post,            col = "blue", lwd = 2)
legend("bottomright", c("true theta", "estimated theta", "estimated mu"),
       col = c("black", "red", "blue"), lty = 1, bty = "n")

# 3. variance-component recovery scatter (true vs posterior median)
par(mfrow = c(1, 2))
plot(sim$sigma_beta2_i, sigma_beta2_median,
     xlab = "true sigma^2_beta", ylab = "posterior median",
     main = "sigma^2_beta recovery"); abline(0, 1, col = "red")
plot(sim$sigma_dbeta2_i, sigma_dbeta2_median,
     xlab = "true sigma^2_dbeta", ylab = "posterior median",
     main = "sigma^2_dbeta recovery"); abline(0, 1, col = "red")
par(mfrow = c(1, 1))
