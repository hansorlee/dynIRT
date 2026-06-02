# Posterior-recovery and ranking utilities for evaluating fits.
#   compute_coverage_stats     : credible-interval coverage + mean width
#   rank_by_pairwise_dominance : rank individuals by P(theta_i > theta_j)

compute_coverage_stats <- function(post_samples, true_values) {
  # post_samples: array of shape [iter, ...]
  # true_values: array of shape matching post_samples[1,,...] (e.g., [T], [N,T])
  
  lower <- apply(post_samples, MARGIN = seq(2, length(dim(post_samples))), quantile, probs = 0.025)
  upper <- apply(post_samples, MARGIN = seq(2, length(dim(post_samples))), quantile, probs = 0.975)
  
  coverage <- mean(true_values >= lower & true_values <= upper)
  mean_width <- mean(upper - lower)
  
  list(coverage = coverage, mean_width = mean_width)
}
rank_by_pairwise_dominance <- function(theta_samples) {
  P <- ncol(theta_samples)  # number of individuals
  S <- nrow(theta_samples)  # number of samples
  
  # Pairwise probability matrix: P(i > j)
  pairwise_prob <- matrix(0, P, P)
  
  for (i in 1:P) {
    for (j in 1:P) {
      if (i != j) {
        pairwise_prob[i, j] <- mean(theta_samples[, i] > theta_samples[, j])
      }
    }
  }
  
  # Average dominance score for each individual
  dominance_score <- rowMeans(pairwise_prob)
  
  # Rank individuals by dominance score (higher = better)
  dominance_rank <- rank(-dominance_score, ties.method = "average")
  
  return(list(
    dominance_score = dominance_score,
    dominance_rank = dominance_rank,
    pairwise_matrix = pairwise_prob
  ))
}
