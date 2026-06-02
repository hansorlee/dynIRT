# Top-level model-fitting entry points for the dynIRT model.
#   fit_sirt_group     : group model, static beta variance
#   fit_sirt_group_rw  : group model, random-walk beta (the active variant)
#   fit_sirt_ind_rw    : individual-only random-walk model (no shared mu)

#######################################################################################################################
## Individual level model
## y_{t,i,j} ~ Bernoulli(pi(\theta_{t,i} - d_{j}) )
## \theta_{t,i,j} ~ some process (Random Walk, Global Local Random Walk, Naive, AR1)
## evol_error = "RW", "HS" 
## beta_dynamic == TRUE -> \theta_{i,t} = \mu_t + \beta_{i}
## beta_dynamic == FALSE -> \theta_{i,t} = \mu_t + \beta_{i,t}
fit_sirt_group <- function(y,ids,beta_dynamic = TRUE,nsave = 1000,nburn = 1000, nskip = 4, verbose = TRUE){
  N = length(y) # number of students
  Ts = as.numeric(lapply(y,length)) # number of Tests
  T = Ts[[1]]
  stopifnot(all(Ts == T))
  P_list = lapply(y,function(x) lapply(x,length)) # number of questions for each individual i at for test t.
  
  #intializing parameters
  # first we transform the observed data for parameter PG parameter expansion
  kappa = lapply(y,function(x) lapply(x,function(y) y- 1/2))
  # auxiliary variable w is introduced for each y
  w = init_w_g(kappa,N,T,P_list)
  
  # initializing beta
  betaParams <- initBetaparams(N)
  # note that beta for beta_dynamic is T by N NOT N by T
  beta <- sampleBeta(kappa,rep(0,T),w,ids,beta_dynamic,betaParams,N,T)
  
  # initializing theta parameter
  muParams <- initMuparams(T,D = 1,evol_error = "NIG")
  mu <- sampleMu(kappa,beta,w,ids,beta_dynamic,muParams,N,T,P_list,D = 1)
  
  
  mcmc_output = list()
  post_mu = array(NA,c(nsave,T))
  post_s_evol_sigma_t2 = array(NA, c(nsave, T)) 
  if(beta_dynamic) post_theta = array(NA, c(nsave, N, T)) else post_theta = array(NA, c(nsave, T))
  if(beta_dynamic) post_beta = array(NA, c(nsave, N, T)) else post_beta = array(NA, c(nsave, T))
  
  nstot = nburn + (nskip + 1) * (nsave)
  skipcount = 0
  isave = 0
  if (verbose) {
    pb <- progress::progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]", 
                                     total = nstot, complete = "=", incomplete = "-", 
                                     current = ">", clear = FALSE, width = 100)
  }
  for (nsi in 1:nstot) {
    if ((nsi == 10) & verbose) {
      pb$tick(10)
    }
    else if (((nsi%%1000) == 0) & verbose) {
      pb$tick(1000)
    }
    # auxiliary variable w is introduced for each y
    w = sample_w_g(beta,mu,ids,w,beta_dynamic,N,T,P_list)
    
    # sampling beta 
    betaParams = sampleBetaParams(beta,beta_dynamic,N,T)
    beta <- sampleBeta(kappa,mu,w,ids,beta_dynamic,betaParams,N,T)
    
    # sampling mu
    muParams = sampleMuParams(mu,muParams,D = 1,evol_error = "NIG")
    mu <- sampleMu(kappa,beta,w,ids,beta_dynamic,muParams,N,T,P_list,D = 1)
    if (nsi > nburn) {
      skipcount = skipcount + 1
      if (skipcount > nskip) {
        isave = isave + 1
        
        post_mu[isave,] = mu
        post_s_evol_sigma_t2[isave,] = c(muParams$params0$sigma_w0^2,muParams$params$sigma_wt^2)
        if(beta_dynamic) post_beta[isave,,] = t(beta) else post_beta[isave,] = beta
        if(beta_dynamic) post_theta[isave,,] = t(apply(beta,2, function(x) x + mu)) else post_theta[isave,] = beta + mu
        
        skipcount = 0
      }
    }
  }
  mcmc_output$theta = post_theta
  mcmc_output$beta = post_beta
  mcmc_output$mu = post_mu
  mcmc_output$evol_sigma_t2 = post_s_evol_sigma_t2
  return(mcmc_output)
}


fit_sirt_group_rw <- function(y,ids,beta_dynamic = TRUE,nsave = 1000,nburn = 1000, nskip = 4, verbose = TRUE, a=0, b=0){
  N = length(y) # number of students
  Ts = as.numeric(lapply(y,length)) # number of Tests
  T = Ts[[1]]
  stopifnot(all(Ts == T))
  P_list = lapply(y,function(x) lapply(x,length)) # number of questions for each individual i at for test t.
  
  #intializing parameters
  # first we transform the observed data for parameter PG parameter expansion
  kappa = lapply(y,function(x) lapply(x,function(y) y- 1/2))
  # auxiliary variable w is introduced for each y
  w = init_w_g(kappa,N,T,P_list)
  
  # initializing beta
  betaParams <- initBetaparams_rw(N)
  # note that beta for beta_dynamic is T by N NOT N by T
  beta <- sampleBeta_rw(kappa,rep(0,T),w,ids,betaParams,N,T)
  
  # initializing theta parameter
  muParams <- initMuparams(T,D = 1,evol_error = "NIG")
  mu <- sampleMu(kappa,beta,w,ids,beta_dynamic,muParams,N,T,P_list,D = 1)
  
  
  mcmc_output = list()
  post_mu = array(NA,c(nsave,T))
  post_s_evol_sigma_t2 = array(NA, c(nsave, 2)) 
  if(beta_dynamic) post_theta = array(NA, c(nsave, N, T)) else post_theta = array(NA, c(nsave, T))
  if(beta_dynamic) post_beta = array(NA, c(nsave, N, T)) else post_beta = array(NA, c(nsave, T))
  post_beta_sigma_02 = array(NA,c(nsave,N))
  post_beta_sigma_t2 = array(NA,c(nsave,N))
  
  nstot = nburn + (nskip + 1) * (nsave)
  skipcount = 0
  isave = 0
  if (verbose) {
    pb <- progress::progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]", 
                                     total = nstot, complete = "=", incomplete = "-", 
                                     current = ">", clear = FALSE, width = 100)
  }
  for (nsi in 1:nstot) {
    if ((nsi == 10) & verbose) {
      pb$tick(10)
    }
    else if (((nsi%%1000) == 0) & verbose) {
      pb$tick(1000)
    }
    # auxiliary variable w is introduced for each y
    w = sample_w_g(beta,mu,ids,w,beta_dynamic,N,T,P_list)
    
    # sampling beta 
    betaParams = samplebetaParams_rw(beta,N,T, a, b)
    beta <- sampleBeta_rw(kappa,mu,w,ids,betaParams,N,T)
    
    # sampling mu
    muParams = sampleMuParams(mu,muParams,D = 1,evol_error = "NIG")
    mu <- sampleMu(kappa,beta,w,ids,beta_dynamic,muParams,N,T,P_list,D = 1)
    
    if (nsi > nburn) {
      skipcount = skipcount + 1
      if (skipcount > nskip) {
        isave = isave + 1
        
        post_mu[isave,] = mu
        post_s_evol_sigma_t2[isave,] = c(muParams$params0$sigma_w0^2,muParams$params$sigma_wt[1]^2)
        if(beta_dynamic) post_beta[isave,,] = t(beta) else post_beta[isave,] = beta
        if(beta_dynamic) post_theta[isave,,] = t(apply(beta,2, function(x) x + mu)) else post_theta[isave,] = beta + mu
        post_beta_sigma_02[isave,] = betaParams$sigma_in^2
        post_beta_sigma_t2[isave,] = betaParams$sigma_ev^2
        skipcount = 0
      }
    }
  }
  mcmc_output$theta = post_theta
  mcmc_output$beta = post_beta
  mcmc_output$mu = post_mu
  mcmc_output$mu_evol_sigma_t2 = post_s_evol_sigma_t2
  mcmc_output$beta_evol_sigma_02 = post_beta_sigma_02
  mcmc_output$beta_evol_sigma_t2 = post_beta_sigma_t2
  
  return(mcmc_output)
}


fit_sirt_ind_rw <- function(y,ids,beta_dynamic = TRUE,nsave = 1000,nburn = 1000, nskip = 4, verbose = TRUE, a=0, b=0){
  N = length(y) # number of students
  Ts = as.numeric(lapply(y,length)) # number of Tests
  T = Ts[[1]]
  stopifnot(all(Ts == T))
  P_list = lapply(y,function(x) lapply(x,length)) # number of questions for each individual i at for test t.
  #intializing parameters
  # first we transform the observed data for parameter PG parameter expansion
  kappa = lapply(y,function(x) lapply(x,function(y) y- 1/2))
  # auxiliary variable w is introduced for each y
  w = init_w_g(kappa,N,T,P_list)
  
  # initializing beta
  betaParams <- initBetaparams_rw(N)
  # note that beta for beta_dynamic is T by N NOT N by T
  beta <- sampleBeta_rw(kappa,rep(0,T),w,ids,betaParams,N,T)
  mu <- rep(0,T)
  mcmc_output = list()
  if(beta_dynamic) post_theta = array(NA, c(nsave, N, T)) else post_theta = array(NA, c(nsave, T))
  post_beta_sigma_02 = array(NA,c(nsave,N))
  post_beta_sigma_t2 = array(NA,c(nsave,N))
  
  nstot = nburn + (nskip + 1) * (nsave)
  skipcount = 0
  isave = 0
  if (verbose) {
    pb <- progress::progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]", 
                                     total = nstot, complete = "=", incomplete = "-", 
                                     current = ">", clear = FALSE, width = 100)
  }
  for (nsi in 1:nstot) {
    if (verbose) {
      if (nsi < 10) {
        pb$tick()
      }
      else if (((nsi%%100) == 0)) {
        pb$tick(100)
      }
    }
    # auxiliary variable w is introduced for each y
    w = sample_w_g(beta,mu,ids,w,beta_dynamic,N,T,P_list)
    
    # sampling beta 
    betaParams = samplebetaParams_rw(beta,N,T, a, b)
    beta <- sampleBeta_ind(kappa,mu,w,ids,betaParams,N,T)
    beta
    
    if (nsi > nburn) {
      skipcount = skipcount + 1
      if (skipcount > nskip) {
        isave = isave + 1
        
        if(beta_dynamic) post_theta[isave,,] = t(beta)
        post_beta_sigma_02[isave,] = betaParams$sigma_in^2
        post_beta_sigma_t2[isave,] = betaParams$sigma_ev^2
        skipcount = 0
      }
    }
  }
  mcmc_output$theta = post_theta
  mcmc_output$beta_evol_sigma_02 = post_beta_sigma_02
  mcmc_output$beta_evol_sigma_t2 = post_beta_sigma_t2
  
  return(mcmc_output)
}
