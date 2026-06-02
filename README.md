---
editor_options: 
  markdown: 
    wrap: 72
---

# dynIRT — Dynamic IRT for learning trajectories

Bayesian **dynamic item-response models** (Pólya–Gamma Gibbs samplers)
for estimating latent ability trajectories over time from binary
(correct/incorrect) response data.

The model decomposes each student's ability as a shared group trend plus
an individual deviation that evolves as a random walk:

```         
y_{i,t,j} ~ Bernoulli( logistic( theta_{i,t} - d_j ) )
theta_{i,t} = mu_t + beta_{i,t}          # beta_dynamic = TRUE
mu_t    ~ random walk            (shared group trajectory)
beta_{i,t} ~ random walk         (per-student deviation, mean-zero each t)
```

where `d_j` is the difficulty of item `j`. The sampler augments the
logistic likelihood with Pólya–Gamma latent variables so every full
conditional is Gaussian, giving an efficient blocked Gibbs sampler.

## Quick start

All scripts are meant to be run **from the repository root**.

``` r
source("load_all.R")     # loads the model from R/ in dependency order

sim <- simulate_data(T = 30, N = 50, p0 = 40, p1 = 5, seed = 15)
fit <- fit_sirt_group_rw(sim$y, sim$ids, nsave = 1000, nburn = 1000)

theta_hat <- apply(fit$theta, c(2, 3), mean)   # N x T posterior-mean abilities
```

See `examples/01_quickstart.R` for a full walkthrough.

## Layout

```         
R/                  Canonical model code (see R/README.md).
load_all.R          Sources R/ in dependency order.

examples/
  01_quickstart.R          Simulate -> fit -> point estimates -> coverage -> ranking.
  02_recovery_study.R      Full posterior-recovery study (mu/theta/beta coverage,
                           CI width, MSE, variance-component recovery, plots).
  03_runtime_vs_students.R Runtime scaling as the number of students N grows.
  04_runtime_vs_time.R     Runtime scaling as the number of time points T grows.

output/             Scratch dir for example outputs (gitignored).
```

## Model entry points

| Function | Model |
|------------------------------------------|------------------------------|
| `fit_sirt_group_rw` | Group mean `mu_t` + random-walk individual deviation `beta_{i,t}` (the main variant). |
| `fit_sirt_group` | Same decomposition with a static (non-random-walk) beta-variance prior. |
| `fit_sirt_ind_rw` | Individual-only random walk, no shared `mu_t`. |

Each takes the response/​item lists `y`, `ids` and returns arrays of
posterior draws indexed `[draw, ...]` — see `R/README.md` for the full
output schema.

## Dependencies

`pgdraw`, `extraDistr`, `Matrix`, `progress`, `mgcv` — auto-installed on
first `source("load_all.R")` by `R/dependencies.R`.

## License

MIT — see [LICENSE](LICENSE).
