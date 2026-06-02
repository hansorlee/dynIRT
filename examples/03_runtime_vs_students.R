# Runtime scaling as the number of students N grows (T fixed).
# Run from the repository root:  source("examples/03_runtime_vs_students.R")

library(ggplot2)
source("load_all.R")

# Fixed settings
T_fixed <- 30
p0 <- 40
p1 <- 5
N_vals <- seq(50, 500, by = 50)

runtime_N <- numeric(length(N_vals))

for (i in seq_along(N_vals)) {
  N <- N_vals[i]
  cat("Running model for N =", N, "...\n")

  sim <- simulate_data(T_fixed, N, p0, p1, seed = 123)

  runtime_N[i] <- system.time({
    fit_sirt_group_rw(sim$y, sim$ids, beta_dynamic = TRUE,
                      nsave = 250, nburn = 250, nskip = 0, a = 0, b = 0)
  })["elapsed"]
}

df_N <- data.frame(N = N_vals, Runtime = runtime_N)
write.csv(df_N, "output/benchmark_runtime_N.csv", row.names = FALSE)

ggplot(df_N, aes(x = N, y = Runtime)) +
  geom_point() + geom_line() +
  labs(title = "Inference runtime vs. number of students (N)",
       x = "N (number of students)", y = "Runtime (seconds)") +
  theme_minimal()
