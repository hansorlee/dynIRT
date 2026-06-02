# Quick start: simulate -> fit -> evaluate recovery.
# Run from the repository root:  source("examples/01_quickstart.R")

## 0. Load the model code -------------------------------------------------
source("load_all.R")   # installs/loads deps on first run, sources R/

## 1. Simulate data -------------------------------------------------------
# T  = number of time points (sessions)
# N  = number of students
# p0 = number of diagnostic items at the first session
# p1 = number of items at every later session
sim <- simulate_data(T = 30, N = 50, p0 = 40, p1 = 5, seed = 15)

# Ground truth returned alongside the data:
#   sim$y     : list[N] of list[T] of 0/1 response vectors
#   sim$ids   : list[N] of list[T] of item difficulties (d_j) seen
#   sim$theta : N x T  true abilities (theta = mu + beta)
#   sim$mu    : length-T true group-mean trajectory
#   sim$beta  : N x T  true (mean-zero) individual deviations

## 2. Fit the model -------------------------------------------------------
# fit_sirt_group_rw: random-walk group model. beta_dynamic = TRUE means
# theta_{i,t} = mu_t + beta_{i,t} with beta evolving over time.
fit <- fit_sirt_group_rw(
  y            = sim$y,
  ids          = sim$ids,
  beta_dynamic = TRUE,
  nsave        = 1000,   # posterior draws kept
  nburn        = 1000,   # burn-in
  nskip        = 4       # thinning: keep 1 of every (nskip + 1)
)
# fit$theta : [nsave, N, T];  fit$mu : [nsave, T];  fit$beta : [nsave, N, T]

## 3. Point estimates -----------------------------------------------------
theta_hat <- apply(fit$theta, c(2, 3), mean)   # N x T posterior means
mu_hat    <- colMeans(fit$mu)                  # length-T

cat(sprintf("theta: cor(est, true) = %.3f,  RMSE = %.3f\n",
            cor(as.vector(theta_hat), as.vector(sim$theta)),
            sqrt(mean((theta_hat - sim$theta)^2))))

## 4. Credible-interval coverage -----------------------------------------
theta_cov <- compute_coverage_stats(fit$theta, sim$theta)
mu_cov    <- compute_coverage_stats(fit$mu,    sim$mu)
cat(sprintf("theta 95%% coverage = %.3f (mean width %.2f)\n",
            theta_cov$coverage, theta_cov$mean_width))
cat(sprintf("mu    95%% coverage = %.3f (mean width %.2f)\n",
            mu_cov$coverage, mu_cov$mean_width))

## 5. Pairwise-dominance ranking at a chosen time point -------------------
t_star  <- 30
ranking <- rank_by_pairwise_dominance(fit$theta[, , t_star])  # [nsave, N]
cat(sprintf("ranking vs truth at t=%d: Spearman rho = %.3f\n",
            t_star,
            cor(ranking$dominance_score, sim$theta[, t_star], method = "spearman")))

## 6. Eyeball one trajectory ---------------------------------------------
i <- 1
plot(sim$theta[i, ], type = "l", lwd = 2, ylab = expression(theta),
     xlab = "session", main = paste("student", i))
lines(theta_hat[i, ], col = "red", lwd = 2)
legend("topleft", c("true", "posterior mean"),
       col = c("black", "red"), lwd = 2, bty = "n")
