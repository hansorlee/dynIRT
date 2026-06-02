# Gibbs-sampler helper functions for the dynIRT model:
#   PG auxiliary weights, evolution-variance updates (DSP), and the
#   mu / beta / theta full-conditional samplers + build_Q.
#

# from DSP package
initEvol0 <- function(mu0){
  p = length(mu0)
  sigma_w0 = abs(mu0)
  px_sigma_w0 = rep(1, p)
  sigma_00 = px_sigma_00 = 1
  list(sigma_w0 = sigma_w0, px_sigma_w0 = px_sigma_w0, sigma_00 = sigma_00, 
       px_sigma_00 = px_sigma_00)
}
sampleEvol0 <- function (mu0, evolParams0, commonSD = FALSE, A = 1) {
  p = length(mu0)
  mu02offset = any(mu0^2 < 10^-16) * max(10^-8, mad(mu0)/10^6)
  mu02 = mu0^2 + mu02offset
  evolParams0$sigma_w0 = 1/sqrt(rgamma(n = p, shape = 1/2 + 
                                         1/2, rate = mu02/2 + evolParams0$px_sigma_w0))
  evolParams0$px_sigma_w0 = rgamma(n = p, shape = 1/2 + 
                                     1/2, rate = 1/evolParams0$sigma_w0^2 + 1/evolParams0$sigma_00^2)
  evolParams0$sigma_00 = 1/sqrt(rgamma(n = 1, shape = p/2 + 
                                         1/2, rate = sum(evolParams0$px_sigma_w0) + evolParams0$px_sigma_00))
  evolParams0$px_sigma_00 = rgamma(n = 1, shape = 1/2 + 
                                     1/2, rate = 1/evolParams0$sigma_00^2 + 1/A^2)
  evolParams0
}
initEvolParams <- function (omega, evol_error = "HS") {
  n = length(omega)
  if (evol_error == "HS") {
    tauLambdaj = 1/omega^2
    xiLambdaj = 1/(2 * tauLambdaj)
    tauLambda = 1/(2 * colMeans(xiLambdaj))
    xiLambda = 1/(tauLambda + 1)
    return(list(sigma_wt = 1/sqrt(tauLambdaj), tauLambdaj = tauLambdaj, 
                xiLambdaj = xiLambdaj, tauLambda = tauLambda, xiLambda = xiLambda))
  }
  if (evol_error == "BL") {
    tau_j = abs(omega)
    lambda2 = mean(tau_j)
    return(list(sigma_wt = tau_j, tau_j = tau_j, lambda2 = lambda2))
  }
  if (evol_error == "SV") 
    return(initSV(omega))
  if (evol_error == "NIG") 
    return(list(sigma_wt = tcrossprod(rep(1, n), apply(omega, 
                                                       2, function(x) sd(x, na.rm = TRUE)))))
}
sampleEvolParams <- function (omega, evolParams, sigma_e = 1, evol_error = "HS"){
  omega = as.matrix(omega)
  n = nrow(omega)
  p = ncol(omega)
  if (evol_error == "HS") {
    hsOffset = tcrossprod(rep(1, n), apply(omega, 2, function(x) any(x^2 < 
                                                                       10^-16) * max(10^-8, mad(x)/10^6)))
    hsInput2 = omega^2 + hsOffset
    evolParams$tauLambdaj = matrix(rgamma(n = n * p, shape = 1, 
                                          rate = evolParams$xiLambdaj + hsInput2/2), nrow = n)
    evolParams$xiLambdaj = matrix(rgamma(n = n * p, shape = 1, 
                                         rate = evolParams$tauLambdaj + tcrossprod(rep(1, 
                                                                                       n), evolParams$tauLambda)), nrow = n)
    evolParams$tauLambda = rgamma(n = p, shape = 0.5 + n/2, 
                                  colSums(evolParams$xiLambdaj) + evolParams$xiLambda)
    evolParams$xiLambda = rgamma(n = p, shape = 1, rate = evolParams$tauLambda + 
                                   1)
    evolParams$sigma_wt = 1/sqrt(evolParams$tauLambdaj)
    return(evolParams)
  }
  if (evol_error == "BL") {
    hsOffset = tcrossprod(rep(1, n), apply(omega, 2, function(x) any(x^2 < 
                                                                       10^-16) * max(10^-8, mad(x)/10^6)))
    hsInput2 = omega^2 + hsOffset
    evolParams$tau_j = matrix(sapply(matrix(hsInput2), function(x) {
      1/sqrt(mgcv::rig(n = 1, mean = sqrt(evolParams$lambda2 * 
                                            sigma_e^2/x), scale = 1/evolParams$lambda2))
    }), nrow = n)
    evolParams$lambda2 = rgamma(n = 1, shape = 1 + n * p, 
                                rate = 2 + sum(evolParams$tau_j^2)/2)
    evolParams$sigma_wt = sigma_e * evolParams$tau_j
    return(evolParams)
  }
  if (evol_error == "SV") 
    return(sampleSVparams(omega = omega, svParams = evolParams))
  if (evol_error == "NIG") {
    evolParams = list(sigma_wt = tcrossprod(rep(1, n), apply(omega, 
                                                             2, function(x) 1/sqrt(rgamma(n = 1, shape = n/2 + 
                                                                                            0.01, rate = sum(x^2)/2 + 0.01)))))
    return(evolParams)
  }
}
#######################################################################################################################
# Initializing the PG weight for 3 dimensional list, i, t, j
init_w_g <- function(kappa,N,T,P_list){
  w <- vector("list",N)
  for (i in 1:N){
    kappa_i = kappa[[i]]
    w_i <- vector("list",T)
    for(t in 1:T){
      kappa_i_t = kappa[[i]][[t]]
      w_i[[t]] = pgdraw::pgdraw(rep(1,P_list[[i]][[t]]),kappa_i_t)
    }
    w[[i]] = w_i
  }
  return(w)
}
sample_w_g <- function(beta,mu,ids,w,beta_dynamic,N,T,P_list){
  if(beta_dynamic){
    for(i in 1:N){
      for(t in 1:T){
        for(j in (1:P_list[[i]][[t]])){
          w[[i]][[t]][[j]] = pgdraw::pgdraw(1,mu[t]  + beta[t,i] - ids[[i]][[t]][[j]])
        }
      }
    }
    }else{
      for(i in 1:N){
        for(t in 1:T){
          for(j in (1:P_list[[i]][[t]])){
            w[[i]][[t]][[j]] = pgdraw::pgdraw(1,mu[t] + beta[i] - ids[[i]][[t]][[j]])
          }
        }
      }
    }
  return(w)
}

# for beta Parameters
initBetaparams <- function(N){
  return(list(sigma_w0 = rep(2,N)))
}
sampleBetaParams <- function(beta,beta_dynamic,N,T){
  if(beta_dynamic){
    beta_squared = colSums(beta^2)
    return(
      list(sigma_w0 = sqrt(extraDistr::rinvgamma(N, T/2, beta_squared/2)))
    )
  }else{
    return(
      list(sigma_w0 = sqrt(extraDistr::rinvgamma(N, 1/2, beta^2/2)))
    )
  }
}

# for beta Params RW 
initBetaparams_rw <- function(N){
  return(list(sigma_in = rep(2,N),
              sigma_ev = rep(1,N)))
}
samplebetaParams_rw <- function(beta,N,T,a,b){
  sigma_in = numeric(N)
  sigma_ev = numeric(N)
  for(i in 1:N){
    sigma_in[i] = pmax(sqrt(extraDistr::rinvgamma(1, 1/2, beta[1,i]^2/2)),1e-7)
    sigma_ev[i] = pmax(sqrt(extraDistr::rinvgamma(1, ((T-1)/2) + a, (sum(diff(beta[,i],differences = 1)^2)/2) + b)),1e-7)
  }
  return(list(sigma_in = sigma_in,
              sigma_ev = sigma_ev))
}
# for mu Parameters
initMuparams <- function(T,D,evol_error){
  return(list(params0 = initEvol0(rep(1,D)),
              params = initEvolParams(as.matrix(rnorm(T-D,0,0.1)),evol_error))
  )
}
sampleMuParams <- function(mu,muParams,D,evol_error){
  params0 = sampleEvol0(mu[1:D],muParams$params0,commonSD = FALSE)
  params = sampleEvolParams(diff(mu,differences = D),muParams$params,1,evol_error)
  muParams$params0 = params0
  muParams$params = params
  return(muParams)
}

# sample state variables
sampleMu <- function(kappa,beta,w,ids,beta_dynamic,muParams,N,T,P_list,D){
  kappa_star <- numeric(T)
  W <- numeric(T)
  if(beta_dynamic){
    for (i in 1:N){
      for (t in 1:T) {
        for(j in 1:(P_list[[i]][[t]])){
          w_i_t_j = w[[i]][[t]][[j]]
          kappa_star[[t]] = kappa_star[[t]] +kappa[[i]][[t]][[j]] - w_i_t_j*(beta[t,i] - ids[[i]][[t]][[j]])
          W[[t]] = W[[t]] + w_i_t_j
        }
      }
    }
  }else{
    for (i in 1:N){
      for (t in 1:T) {
        for(j in 1:(P_list[[i]][[t]])){
          w_i_t_j = w[[i]][[t]][[j]]
          kappa_star[[t]] = kappa_star[[t]] +kappa[[i]][[t]][[j]] - w_i_t_j*(beta[i] - ids[[i]][[t]][[j]])
          W[[t]] = W[[t]] + w_i_t_j
        }
      }
    }
  }
  kappa_star = kappa_star/W
  mu <- sampleTheta(kappa_star,
                    1/W,
                    evol_sigma_t2 = c(muParams$params0$sigma_w0^2,
                                muParams$params$sigma_wt^2),
                    T,
                    D)
  return(mu)
}
sampleBeta <- function(kappa,mu,w,ids,beta_dynamic,betaParams, N, T){
  if(beta_dynamic){
    kappa_star <- matrix(NA, T, N)
    W <- matrix(NA, T, N)
    for (i in 1:N) {
      for (t in 1:T) {
        w_sum <- sum(w[[i]][[t]])
        kappa_sum <- sum(kappa[[i]][[t]] - w[[i]][[t]] * mu[[t]] + w[[i]][[t]] * ids[[i]][[t]])
        
        kappa_star[t, i] <- kappa_sum / w_sum
        W[t, i] <- w_sum
      }
    }
    sigma_w02 <- rep(betaParams$sigma_w0^2,each = T) # specify your sigma^2 here
    
    # Preallocate the theta matrix
    beta <- matrix(NA, T, N)
    
    # Efficient vectorized sampling (no loops necessary)
    beta[] <- rnorm(T * N,
                            mean = (sigma_w02 * as.vector(W) * as.vector(kappa_star)) / (1 + sigma_w02 * as.vector(W)),
                            sd = sqrt(sigma_w02 / (1 + sigma_w02 * as.vector(W))))
  }else{
    kappa_star <- numeric(N)
    W <- numeric(N)
    for (i in 1:N) {
      numerator <- 0
      denominator <- 0
      
      for (t in 1:T) {
        numerator <- numerator + sum(kappa[[i]][[t]] - w[[i]][[t]] * mu[[t]] + w[[i]][[t]] * ids[[i]][[t]])
        denominator <- denominator + sum(w[[i]][[t]])
      }
      
      kappa_star[i] <- numerator/denominator
      W[i] <- denominator
    }
    beta = sampleTheta(kappa_star,
                        obs_sigma_t2 = 1/W,
                        evol_sigma_t2 = betaParams$sigma_w0^2,
                        N,
                        D = 0)
  }
  return(beta)
}
sampleBeta_rw <- function(kappa,mu,w,ids,betaParams, N, T){
  kappa_star <- matrix(NA, T, N)
  W <- matrix(NA, T, N)
  beta <- matrix(NA, T, N)
  for (i in 1:N) {
    for (t in 1:T) {
      w_sum <- sum(w[[i]][[t]])
      kappa_sum <- sum(kappa[[i]][[t]] - w[[i]][[t]] * mu[[t]] + w[[i]][[t]] * ids[[i]][[t]])
      
      kappa_star[t, i] <- kappa_sum / w_sum
      W[t, i] <- w_sum
    }
    beta[,i] <- sampleTheta(kappa_star[,i],
                            1/W[,i],
                            evol_sigma_t2 = c(betaParams$sigma_in[i]^2,
                                              rep(betaParams$sigma_ev[i]^2,T-1)),
                            T,
                            D = 1)
  }
  beta <- beta - rowMeans(beta)
  return(beta)
}

# General RW sampler
sampleTheta <- function(kappa_star, obs_sigma_t2, evol_sigma_t2, T, D = 1){
  linht = kappa_star/obs_sigma_t2
  if (D == 0){
    postSD = 1/sqrt(1/obs_sigma_t2 + 1/evol_sigma_t2)
    postMean = (linht) * postSD^2
    mu = rnorm(n = T, mean = postMean, sd = postSD)
  }else{
    QHt_Matrix = build_Q(obs_sigma_t2 = obs_sigma_t2, evol_sigma_t2 = evol_sigma_t2, 
                         D = D)
    
    chQht_Matrix = Matrix::chol(QHt_Matrix)
    mu = as.matrix(Matrix::solve(chQht_Matrix, Matrix::solve(Matrix::t(chQht_Matrix), linht) + rnorm(T)))
  }
  return(mu)
}
build_Q = function(obs_sigma_t2, evol_sigma_t2, D = 1){
  
  if(!(D == 1 || D == 2)) stop('build_Q requires D = 1 or D = 2')
  
  T = length(evol_sigma_t2)
  
  # For reference: first and second order difference matrices (not needed below)
  #H1 = bandSparse(T, k = c(0,-1), diag = list(rep(1, T), rep(-1, T)), symmetric = FALSE)
  #H2 = bandSparse(T, k = c(0,-1, -2), diag = list(rep(1, T), c(0, rep(-2, T-1)), rep(1, T)), symmetric = FALSE)
  
  # Quadratic term: can construct directly for D = 1 or D = 2 using [diag(1/obs_sigma_t2, T) + (t(HD)%*%diag(1/evol_sigma_t2, T))%*%HD]
  if(D == 1){
    # D = 1 case:
    Q = Matrix::bandSparse(T, k = c(0,1),
                           diagonals= list(1/obs_sigma_t2 + 1/evol_sigma_t2 + c(1/evol_sigma_t2[-1], 0),
                                           -1/evol_sigma_t2[-1]),
                           symmetric = TRUE)
  } else {
    # D = 2 case:
    Q = Matrix::bandSparse(T, k = c(0,1,2),
                           diagonals= list(1/obs_sigma_t2 + 1/evol_sigma_t2 + c(0, 4/evol_sigma_t2[-(1:2)], 0) + c(1/evol_sigma_t2[-(1:2)], 0, 0),
                                           c(-2/evol_sigma_t2[3], -2*(1/evol_sigma_t2[-(1:2)] + c(1/evol_sigma_t2[-(1:3)],0))),
                                           1/evol_sigma_t2[-(1:2)]),
                           symmetric = TRUE)
  }
  Q
}

# --- per-student (independent) RW beta sampler, used by fit_sirt_ind_rw ---
sampleBeta_ind <- function(kappa,mu,w,ids,betaParams, N, T){
  kappa_star <- matrix(NA, T, N)
  W <- matrix(NA, T, N)
  beta <- matrix(NA, T, N)
  for (i in 1:N) {
    for (t in 1:T) {
      w_sum <- sum(w[[i]][[t]])
      kappa_sum <- sum(kappa[[i]][[t]] - w[[i]][[t]] * mu[[t]] + w[[i]][[t]] * ids[[i]][[t]])
      
      kappa_star[t, i] <- kappa_sum / w_sum
      W[t, i] <- w_sum
    }
    beta[,i] <- sampleTheta(kappa_star[,i],
                            1/W[,i],
                            evol_sigma_t2 = c(betaParams$sigma_in[i]^2,
                                              rep(betaParams$sigma_ev[i]^2,T-1)),
                            T,
                            D = 1)
  }
  return(beta)
}
