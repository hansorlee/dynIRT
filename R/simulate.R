# Data-generating processes for simulation studies.
#
# simulate_data()  -- CURRENT/LIVE simulator used by all dynIRT-rw simulation
#   scripts. Heterogeneous per-student variances, mean-zero beta constraint,
#   p0 diagnostic block + p1 per-session items.

simulate_data <- function(T, N, p0, p1,
                          sigma_mu2 = 0.1,
                          sigma_dmu2 = 0.01,
                          sigma_beta2_mean = 0.5,
                          sigma_dbeta2_mean = 0.01,
                          J = 200,
                          mu = NULL,
                          seed = 4) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # Simulate or use provided mu_t
  if (is.null(mu)) {
    mu <- numeric(T)
    mu[1] <- rnorm(1, 0, sqrt(sigma_mu2))
    for (t in 2:T) {
      mu[t] <- rnorm(1, mu[t - 1], sqrt(sigma_dmu2))
    }
  } else {
    stopifnot(length(mu) == T)
  }
  
  # Sample heterogeneous variance components per individual
  sigma_beta2_i  <- rgamma(N, shape = 5, rate = 5 / sigma_beta2_mean)
  sigma_dbeta2_i <- rgamma(N, shape = 5, rate = 5 / sigma_dbeta2_mean)
  
  # Simulate beta (uncentered)
  beta <- matrix(NA, N, T)
  for (i in 1:N) {
    beta[i, 1] <- rnorm(1, 0, sqrt(sigma_beta2_i[i]))
    for (t in 2:T) {
      beta[i, t] <- rnorm(1, beta[i, t - 1], sqrt(sigma_dbeta2_i[i]))
    }
  }
  
  # Enforce mean-zero constraint: sum_i beta[i, t] = 0 for each t
  beta <- sweep(beta, 2, colMeans(beta), FUN = "-")
  
  # Compute theta = mu + beta
  theta <- sweep(beta, 2, mu, FUN = "+")
  
  # Simulate item bank based on full theta distribution
  itembank <- rnorm(J, mean = mean(theta), sd = sd(theta))
  
  # Sample items per session
  ids <- vector("list", N)
  for (i in 1:N) {
    ids[[i]] <- vector("list", T)
    for (t in 1:T) {
      K <- if (t == 1) p0 else p1
      ids[[i]][[t]] <- sample(itembank, K, replace = FALSE)
    }
  }
  
  # Simulate responses
  y <- vector("list", N)
  for (i in 1:N) {
    y[[i]] <- vector("list", T)
    for (t in 1:T) {
      d_t <- ids[[i]][[t]]
      p <- plogis(theta[i, t] - d_t)
      y[[i]][[t]] <- rbinom(length(d_t), 1, p)
    }
  }
  
  return(list(
    theta_list = split(theta, row(theta)),  # each element is a T-vector for student i
    mu = mu,
    beta = beta,
    theta = theta,
    sigma_beta2_i = sigma_beta2_i,
    sigma_dbeta2_i = sigma_dbeta2_i,
    ids = ids,
    y = y,
    itembank = itembank
  ))
}




# ============================ LEGACY simulator ============================

generate_theta_list <- function(T, N, plateau_range = c(3,5)){
  theta_list <- vector("list", N)
  for (n in 1:N) {
    theta <- numeric(T)
    theta[1] = rnorm(1,mean = -0.5,sd = 0.5)
    plateau_point = runif(1,plateau_range[1],plateau_range[2])
    for (i in 2:T) {
      sd_inc = abs(runif(1,0,1))
      if (runif(1) < 0.75) { # mostly monotonic upward
        increment <- abs(rnorm(1, mean = 0, sd = sd_inc))
      } else { # occasionally allow small downward or flat trend
        increment <- -abs(rnorm(1, mean = 0, sd = sd_inc))
      }
      theta_m1 = theta[i-1]
      if(theta_m1 >plateau_point) increment = increment*0.1
      theta[i] = theta[i-1] + increment
    }
    theta_list[[n]] <- theta
  }
  
  return(theta_list)
}
#output
#first index: individual
#second index: test 
#third index: question
#i, t, j
simulate_item_difficulties <- function(itembank, p0, p1, N, T) {
  j <- vector("list",N)
  ids <- vector("list",N)
  J <- length(itembank)
  for(i in 1:N){
    j_i <- vector("list",T)
    id_i <- vector("list",T)
    for(k in 1:T){
      if(k==1){
        j_i[[k]] = sample(J,p0,replace = FALSE)
      }else{
        j_i[[k]] = sample(J,p1,replace = FALSE)
      }
      id_i[[k]] = itembank[j_i[[k]]]
    }
    j[[i]] = j_i
    ids[[i]] = id_i
  }
  return(list(j = j, ids = ids))
}
generate_y <- function(ids,theta){
  N<- length(ids)  
  y <- vector("list",N)
  for(i in 1:N){
    ids_i <- ids[[i]]
    theta_i <- theta[[i]]
    T = length(ids_i)
    y_i = vector("list",T)
    for(t in 1:T){
      q_i_t = length(ids_i[[t]]) # number of questions
      p_i_t = plogis(theta_i[[t]] - ids_i[[t]]) # probability of getting right
      y_i[[t]] = rbinom(n = q_i_t,1,p_i_t)
    }
    y[[i]] = y_i
  }
  return(y)
}
simulate_data_adaptive <- function(T, N, j0, j,plateau_range = c(3,5)){
  theta_list <- vector("list", N)
  ids <- vector("list",N)
  y <- vector("list",N)
  for (i in 1:N) {
    d_i <- vector("list",T) 
    y_i <- vector("list",T)
    theta <- numeric(T)
    theta[1] = rnorm(1,mean = -0.5,sd = 0.5)
    
    d_i[[1]] = rnorm(j0,theta[1],1)
    y_i[[1]] = plogis(theta[[1]] - d_i[[1]])
    
    plateau_point = runif(1,plateau_range[1],plateau_range[2])
    for (t in 2:T) {
      sd_inc = abs(runif(1,0,1))
      if (runif(1) < 0.75) { # mostly monotonic upward
        increment <- abs(rnorm(1, mean = 0, sd = sd_inc))
      } else { # occasionally allow small downward or flat trend
        increment <- -abs(rnorm(1, mean = 0, sd = sd_inc))
      }
      theta_m1 = theta[t-1]
      if(theta_m1 >plateau_point) increment = increment*0.1
      theta[t] = theta[t-1] + increment
      d_i[[t]] = rnorm(j,theta[t],1)
      y_i[[t]] = rbinom(j,1, plogis(theta[[t]] - d_i[[t]]))
    }
    ids[[i]] <- d_i
    y[[i]] <- y_i
    theta_list[[i]] <- theta
  }
  
  return(list(theta_list = theta_list,
              y = y,
              ids = ids))
}
