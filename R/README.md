# `R/` — dynIRT model code

This directory is the model implementation. Load it from the repository root
with `source("load_all.R")`, which sources the files below in dependency order.

## Files

| File | Contents |
|------|----------|
| `dependencies.R`     | Package loading (`pgdraw`, `extraDistr`, `Matrix`, `progress`, `mgcv`). Sourced first. |
| `sampling-helpers.R` | Gibbs full-conditional samplers: Pólya–Gamma weights, evolution-variance updates, `sampleMu`/`sampleBeta`/`sampleTheta`, `build_Q`. |
| `sampler.R`          | Model entry points: `fit_sirt_group`, `fit_sirt_group_rw`, `fit_sirt_ind_rw`. |
| `simulate.R`         | `simulate_data()` — the data-generating process for simulation studies. |
| `recovery.R`         | `compute_coverage_stats`, `rank_by_pairwise_dominance`. |

## `fit_sirt_group_rw` — inputs

```r
fit_sirt_group_rw(y, ids,
                  beta_dynamic = TRUE,   # TRUE: theta_{i,t} = mu_t + beta_{i,t}
                  nsave = 1000,          # posterior draws kept
                  nburn = 1000,          # burn-in iterations
                  nskip = 4,             # thinning: keep 1 of every (nskip+1)
                  a = 0, b = 0)          # inverse-gamma prior on beta variances
```

- `y`   : `list[N]` of `list[T]` of 0/1 response vectors.
- `ids` : `list[N]` of `list[T]` of item difficulties (`d_j`) seen at each session.

All students must share the same number of time points `T`; the number of
items per session may differ.

## Output (arrays of posterior draws, indexed `[draw, ...]`)

| Field | Shape | Meaning |
|-------|-------|---------|
| `theta`              | `[nsave, N, T]` | ability `theta_{i,t} = mu_t + beta_{i,t}` |
| `mu`                 | `[nsave, T]`    | shared group trajectory |
| `beta`               | `[nsave, N, T]` | per-student deviation |
| `mu_evol_sigma_t2`   | `[nsave, 2]`    | `mu` initial / evolution variance |
| `beta_evol_sigma_02` | `[nsave, N]`    | per-student initial variance |
| `beta_evol_sigma_t2` | `[nsave, N]`    | per-student evolution variance |

`fit_sirt_group` instead reports `evol_sigma_t2` (`[nsave, T]`); `fit_sirt_ind_rw`
omits `mu`/`beta` and returns `theta` plus the two beta-variance arrays.

When `beta_dynamic = FALSE`, `theta` and `beta` collapse to `[nsave, T]`
(group-level only).

## Evaluation helpers (`recovery.R`)

- `compute_coverage_stats(post_samples, true_values)` — 95% credible-interval
  coverage and mean width. `post_samples` is indexed `[draw, ...]`; `true_values`
  matches the trailing dimensions (e.g. `[T]` for `mu`, `[N, T]` for `theta`).
- `rank_by_pairwise_dominance(theta_samples)` — ranks individuals by
  `P(theta_i > theta_j)`. Expects a `[draws, individuals]` matrix (e.g. a single
  time slice `fit$theta[, , t]`).
