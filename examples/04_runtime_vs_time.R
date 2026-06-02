# Runtime scaling as the number of time points T grows (N fixed).
# Run from the repository root:  source("examples/04_runtime_vs_time.R")

library(ggplot2)
source("load_all.R")

# Fixed settings
N  <- 50
p0 <- 40
p1 <- 5
T_vals <- seq(5, 60, by = 5)

runtimes <- numeric(length(T_vals))

for (i in seq_along(T_vals)) {
  T <- T_vals[i]
  cat("Running T =", T, "...\n")

  sim <- simulate_data(T, N, p0, p1, seed = 123)

  runtimes[i] <- system.time({
    fit_sirt_group_rw(sim$y, sim$ids, beta_dynamic = TRUE,
                      nsave = 500, nburn = 500, nskip = 0, a = 0, b = 0)
  })["elapsed"]
}

df <- data.frame(T = T_vals, Runtime = runtimes)
write.csv(df, "output/benchmark_runtime_T.csv", row.names = FALSE)

ggplot(df, aes(x = T, y = Runtime)) +
  geom_point() + geom_line() +
  labs(title = "Inference runtime vs. number of time points (T)",
       x = "T (number of time points)", y = "Runtime (seconds)") +
  theme_minimal()
