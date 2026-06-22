library(nimble)
library(coda)
library(nimbleSCR)
library(parallel)
source('NimbleDists.R') #warning message expected

#extract M, k, and J value from slurm job array:
args <- commandArgs(trailingOnly = TRUE)
k <- as.numeric(sub("k=", "", args[grep("^k=", args)]))
M <- as.numeric(sub("M=", "", args[grep("^M=", args)]))
J <- as.numeric(sub("J=", "", args[grep("^M=", args)]))
print(k)
print(M)
print(J)

if(M == 1){
#bSMR model
  
  #### Stage 1 ####
  stage1 <- nimbleCode({
    # SCR model
    # Uses NimbleSCR built in functions for speed
    sigma ~ dexp(1) 
    logsigma <- log(sigma)
    lam0 ~ dbeta(1,1) 
    loglam0 <- log(lam0)
    
    #For movement model:
    rho ~ dexp(1)
    B ~ dbeta(1,1)
    
    ## Habitat intensity for each habitat window is the same - homogeneous landscape
    habIntensity[1:numHabWindows] <- 1
    sumHabIntensity <- sum(habIntensity[1:numHabWindows])
    logHabIntensity[1:numHabWindows] <- log(habIntensity[1:numHabWindows])
    logSumHabIntensity <- log(sumHabIntensity)
    
    for(i in 1:nind) { # loop over all transmitter animals
      u[i,1,1] ~ dnorm(s[i,1], sd= rho) # x coord, using Normal(mean, sd)
      u[i,1,2] ~ dnorm(s[i,2], sd =rho) # y coord, using Normal(mean, sd)
      for(k in 2:nTrans){ #transmitter data
        mu[i,k,1] <- u[i,k-1,1] + B*(s[i,1]-u[i,k-1,1])
        mu[i,k,2] <- u[i,k-1,2] + B*(s[i,2]-u[i,k-1,2])
        u[i,k,1] ~ dnorm(mu[i,k,1], sd= rho)
        u[i,k,2] ~ dnorm(mu[i,k,2], sd= rho)
      } #end k
      s[i,1:2] ~ dbernppAC( #located proportional to intensity surface, which is currently homogeneous
        lowerCoords = habLoCoords[1:numHabWindows,1:2],
        upperCoords = habUpCoords[1:numHabWindows,1:2],
        logIntensities = logHabIntensity[1:numHabWindows],
        logSumIntensity = logSumHabIntensity,
        habitatGrid = habitatGrid[1:y.max,1:x.max],
        numGridRows = y.max,
        numGridCols = x.max)
      
      ## Using a modified form of dbinomLocal_normal from the nimbleSCR package to get detection probability using a binary detection formulation. Code for this function is inside the "NimbleDists.R" script
      y[i,1:y_dim,1] ~ dbinomLocal_normal_p(detNums = detNums[i,1],
                                            size = trials[1:n.traps],
                                            p0 = lam0,
                                            detIndices = detIndices[i,,1],
                                            s = s[i,1:2],
                                            sigma = sigma,
                                            trapCoords = trapCoords[1:n.traps,1:2],
                                            localTrapsIndices = trapIndex[1:n.cells,1:maxNBDets],
                                            localTrapsNum = nTraps[1:n.cells],
                                            resizeFactor = resizeFactor,
                                            habitatGrid = habitatIDDet[1:y.maxDet,1:x.maxDet],
                                            indicator = 1,
                                            lengthYCombined = lengthYCombined)
    } #end i
  })
  
  
 allsims <- readRDS('sim_bait_May6.rds')
 mysim <- allsims[[k]]  
 consts <- mysim$nimconst
 dat <- mysim$nimdat
 inits <- mysim$niminits
 inits$sigma <- 2
 inits$lam0 <- .6
 inits$rho <- .4
 inits$B <- 0.35
  
  ## Nimble SCR will get cranky if y's column dimension is only 1. 
  #If so, add in a dummy column to y and det_indices:
  if(consts$y_dim == 1){
    tempy <- array(-1, c(dim(dat$y)[1], 2, dim(dat$y)[3]))
    tempy[,1,1] <- dat$y
    dat$y <- tempy
    #same with detindices
    tempy2 <- array(-1, c(dim(dat$detIndices)[1],2,1))
    tempy2[,1,1] <- dat$detIndices
    dat$detIndices <- tempy2
    consts$y_dim <- 2
  }
  
  params <- c("sigma", "lam0", 'logsigma', 'loglam0', 'rho', 'B')
  
  #Test fewer tagged animals:
  if(J == 2){
    consts$nind <- 20
  }
  if(J == 3){
    consts$nind <- 10
  }
  
  cl <- makeCluster(3)
  clusterExport(cl = cl, varlist = c("dat", "consts", "inits", "params", "stage1", 'dbinomLocal_normal_p', 'rbinomLocal_normal_p'))
  system.time(
    nim.out <- clusterEvalQ(cl = cl,{
      library(nimble)
      library(coda)
      library(nimbleSCR)
      prepnim <- nimbleModel(code = stage1, constants = consts,
                             data = dat, inits = inits, calculate = T)
      prepnim$calculate()
      mcmcnim <- configureMCMC(prepnim, monitors = params, print = T)
      nimMCMC <- buildMCMC(mcmcnim) #actually build the code for those samplers; gives some warnings because of nimbleSCR
      Cmodel <- compileNimble(prepnim) #compiling the model itself in C++;
      Compnim <- compileNimble(nimMCMC, project = prepnim) # compile the samplers next
      Compnim$run(niter = 10000, nburnin = 2000, thin = 1)
      return(as.mcmc(as.matrix(Compnim$mvSamples)))
    }) #this will take awhile and not produce any noticeable output.
  )
  nim.out <- as.mcmc.list(nim.out)
  #saveRDS(nim.out, 'stage1_res.rds')
  #MCMCtrace(nim.out, pdf = F, params = c('lam0', 'sigma', 'rho','B'))
  #View(MCMCsummary(nim.out))
  stopCluster(cl)
  
  # Stage 2 --------------------------------------------------------
  ## Assuming stage 1 gives you an object called stage1.res:
  ## Grab logsigma, loglam0 parameters to make priors for the smaller models
  # 
  prior_means <- array(NA, c(2)) #2 variables
  prior_vcov <- array(NA, c(2,2))
  samps_m1 <- as.matrix(nim.out[,c(paste0("logsigma"), paste0("loglam0"))])
  xbar_m1 <- colMeans(samps_m1)
  xvar_m1 <- var(samps_m1)
  prior_means <- xbar_m1
  prior_vcov <- xvar_m1
  
  ### This will unfortunately go fairly slowly:
  stage2 <- nimbleCode({
    
    #homogenous landscape
    habIntensity[1:numHabWindows] <- 1
    sumHabIntensity <- sum(habIntensity[1:numHabWindows])
    logHabIntensity[1:numHabWindows] <- log(habIntensity[1:numHabWindows])
    logSumHabIntensity <- log(sumHabIntensity)
    
    # Use the posterior estimates from the marked population as informative priors for the unmarked population
    # Multivariate normal distribution
    meanlog_sig_lam0[1:2] ~ dmnorm(prior_means[1:2], cov=prior_vcov[1:2,1:2])
    sigma <- exp(meanlog_sig_lam0[1])
    lam0 <- exp(meanlog_sig_lam0[2])
    
    psi ~ dunif(0, 1) #proportion real 
    
    for(i in 1:M) { # loop over all individuals
      z[i] ~ dbern(psi) #real/not real status
      
      #get an activity center regardless if real/fake:
      s[i,1:2] ~ dbernppAC( #proportional to intensity surface
        lowerCoords = habLoCoords[1:numHabWindows,1:2],
        upperCoords = habUpCoords[1:numHabWindows,1:2],
        logIntensities = logHabIntensity[1:numHabWindows],
        logSumIntensity = logSumHabIntensity,
        habitatGrid = habitatGrid[1:y.max,1:x.max],
        numGridRows = y.max,
        numGridCols = x.max)
    } #end i
    
    p[1:n.traps] <- get_p( #get p(at least one det) summed across all individuals
      s = s[1:M, 1:2],
      M = M,
      lam0 = lam0,
      sigma = sigma,
      trapCoords = trapCoords[1:n.traps,1:2],
      ntraps = n.traps,
      z = z[1:M])
    
    for(m in 1:n.traps) {
      nsum[m] ~ dbin(p[m], 14) # 14 days per treatment
    } #end m
    
    N <- sum(z[1:M]) #total estimated abundance
    Dens <- N/400 #density 
  }) #end model
  
  consts$prior_vcov <- prior_vcov
  consts$prior_means <- prior_means
  params2 <- c('N', 'psi', 'sigma', 'lam0', 'Dens')
  inits$meanlog_sig_lam0 <- prior_means
  
  
  cl <- makeCluster(3)
  clusterExport(cl = cl, varlist = c("dat", "consts", "inits", "params2", "stage2", 'get_p'))
  system.time(
    nim.out2 <- clusterEvalQ(cl = cl,{
      library(nimble)
      library(coda)
      library(nimbleSCR)
      prepnim <- nimbleModel(code = stage2, constants = consts,
                             data = dat, inits = inits, calculate = T)
      prepnim$calculate()
      mcmcnim <- configureMCMC(prepnim, monitors = params2, print = T)
      nimMCMC <- buildMCMC(mcmcnim) #actually build the code for those samplers; gives some warnings because of nimbleSCR
      Cmodel <- compileNimble(prepnim) #compiling the model itself in C++;
      Compnim <- compileNimble(nimMCMC, project = prepnim) # compile the samplers next
      Compnim$run(niter = 8000, nburnin = 5000, thin = 2)
      return(as.mcmc(as.matrix(Compnim$mvSamples)))
      
    }) #this will take awhile and not produce any noticeable output.
  )
  
  stage2.res <- mcmc.list(nim.out2)
  saveRDS(stage2.res, paste0('SMR_', k+(3500*(J-1)), '.rds'))

  
  stopCluster(cl)
  print(summary(stage2.res))
  print(k)
} 

if(M == 2){
#regular two stage SMR  
  #### Stage 1 ####
  stage1 <- nimbleCode({
    # SCR model
    # Uses NimbleSCR built in functions for speed
    sigma ~ dexp(1) 
    logsigma <- log(sigma)
    lam0 ~ dbeta(1,1) 
    loglam0 <- log(lam0)
    
    ## Habitat intensity for each habitat window is the same - homogeneous landscape
    habIntensity[1:numHabWindows] <- 1
    sumHabIntensity <- sum(habIntensity[1:numHabWindows])
    logHabIntensity[1:numHabWindows] <- log(habIntensity[1:numHabWindows])
    logSumHabIntensity <- log(sumHabIntensity)
    
    for(i in 1:nind) { # loop over all transmitter animals
      for(k in 1:nTrans){ #transmitter data
      u[i,k,1] ~ dnorm(s[i,1], sd= sigma) # x coord, using Normal(mean, sd)
      u[i,k,2] ~ dnorm(s[i,2], sd =sigma) # y coord, using Normal(mean, sd)
      } #end k
      
      s[i,1:2] ~ dbernppAC( #located proportional to intensity surface, which is currently homogeneous
        lowerCoords = habLoCoords[1:numHabWindows,1:2],
        upperCoords = habUpCoords[1:numHabWindows,1:2],
        logIntensities = logHabIntensity[1:numHabWindows],
        logSumIntensity = logSumHabIntensity,
        habitatGrid = habitatGrid[1:y.max,1:x.max],
        numGridRows = y.max,
        numGridCols = x.max)
      
      ## Using a modified form of dbinomLocal_normal from the nimbleSCR package to get detection probability using a binary detection formulation. Code for this function is inside the "NimbleDists.R" script
      y[i,1:y_dim,1] ~ dbinomLocal_normal_p(detNums = detNums[i,1],
                                            size = trials[1:n.traps],
                                            p0 = lam0,
                                            detIndices = detIndices[i,,1],
                                            s = s[i,1:2],
                                            sigma = sigma,
                                            trapCoords = trapCoords[1:n.traps,1:2],
                                            localTrapsIndices = trapIndex[1:n.cells,1:maxNBDets],
                                            localTrapsNum = nTraps[1:n.cells],
                                            resizeFactor = resizeFactor,
                                            habitatGrid = habitatIDDet[1:y.maxDet,1:x.maxDet],
                                            indicator = 1,
                                            lengthYCombined = lengthYCombined)
    } #end i
  })
  
  allsims <- readRDS('sim_bait_May6.rds')
  mysim <- allsims[[k]]  
  consts <- mysim$nimconst
  dat <- mysim$nimdat
  inits <- mysim$niminits
  inits$sigma <- 2
  inits$lam0 <- .6
  
  ## Nimble SCR will get cranky if y's column dimension is only 1. 
  #If so, add in a dummy column to y and det_indices:
  if(consts$y_dim == 1){
    tempy <- array(-1, c(dim(dat$y)[1], 2, dim(dat$y)[3]))
    tempy[,1,1] <- dat$y
    dat$y <- tempy
    #same with detindices
    tempy2 <- array(-1, c(dim(dat$detIndices)[1],2,1))
    tempy2[,1,1] <- dat$detIndices
    dat$detIndices <- tempy2
    consts$y_dim <- 2
  }
  
  params <- c("sigma", "lam0", 'logsigma', 'loglam0')
  
  #Test fewer tagged animals:
  if(J == 2){
  consts$nind <- 20
  }
  if(J == 3){
    consts$nind <- 10
  }
  
  cl <- makeCluster(3)
  clusterExport(cl = cl, varlist = c("dat", "consts", "inits", "params", "stage1", 'dbinomLocal_normal_p', 'rbinomLocal_normal_p'))
  system.time(
    nim.out <- clusterEvalQ(cl = cl,{
      library(nimble)
      library(coda)
      library(nimbleSCR)
      prepnim <- nimbleModel(code = stage1, constants = consts,
                             data = dat, inits = inits, calculate = T)
      prepnim$calculate()
      mcmcnim <- configureMCMC(prepnim, monitors = params, print = T)
      nimMCMC <- buildMCMC(mcmcnim) #actually build the code for those samplers; gives some warnings because of nimbleSCR
      Cmodel <- compileNimble(prepnim) #compiling the model itself in C++;
      Compnim <- compileNimble(nimMCMC, project = prepnim) # compile the samplers next
      Compnim$run(niter = 10000, nburnin = 2000, thin = 1)
      return(as.mcmc(as.matrix(Compnim$mvSamples)))
    }) #this will take awhile and not produce any noticeable output.
  )
  nim.out <- as.mcmc.list(nim.out)
  #saveRDS(nim.out, 'stage1_res.rds')
  #View(MCMCsummary(nim.out))
  stopCluster(cl)
  
  # Stage 2 --------------------------------------------------------
  ## Assuming stage 1 gives you an object called stage1.res:
  ## Grab logsigma, loglam0 parameters to make priors for the smaller models
  # 
  prior_means <- array(NA, c(2)) #2 variables
  prior_vcov <- array(NA, c(2,2))
  samps_m1 <- as.matrix(nim.out[,c(paste0("logsigma"), paste0("loglam0"))])
  xbar_m1 <- colMeans(samps_m1)
  xvar_m1 <- var(samps_m1)
  prior_means <- xbar_m1
  prior_vcov <- xvar_m1
  
  ### This will unfortunately go fairly slowly:
  stage2 <- nimbleCode({
    
    #homogenous landscape
    habIntensity[1:numHabWindows] <- 1
    sumHabIntensity <- sum(habIntensity[1:numHabWindows])
    logHabIntensity[1:numHabWindows] <- log(habIntensity[1:numHabWindows])
    logSumHabIntensity <- log(sumHabIntensity)
    
    # Use the posterior estimates from the marked population as informative priors for the unmarked population
    # Multivariate normal distribution
    meanlog_sig_lam0[1:2] ~ dmnorm(prior_means[1:2], cov=prior_vcov[1:2,1:2])
    sigma <- exp(meanlog_sig_lam0[1])
    lam0 <- exp(meanlog_sig_lam0[2])
    
    psi ~ dunif(0, 1) #proportion real 
    
    for(i in 1:M) { # loop over all individuals
      z[i] ~ dbern(psi) #real/not real status
      
      #get an activity center regardless if real/fake:
      s[i,1:2] ~ dbernppAC( #proportional to intensity surface
        lowerCoords = habLoCoords[1:numHabWindows,1:2],
        upperCoords = habUpCoords[1:numHabWindows,1:2],
        logIntensities = logHabIntensity[1:numHabWindows],
        logSumIntensity = logSumHabIntensity,
        habitatGrid = habitatGrid[1:y.max,1:x.max],
        numGridRows = y.max,
        numGridCols = x.max)
    } #end i
    
    p[1:n.traps] <- get_p( #get p(at least one det) summed across all individuals
      s = s[1:M, 1:2],
      M = M,
      lam0 = lam0,
      sigma = sigma,
      trapCoords = trapCoords[1:n.traps,1:2],
      ntraps = n.traps,
      z = z[1:M])
    
    for(m in 1:n.traps) {
      nsum[m] ~ dbin(p[m], 14) # 14 days per treatment
    } #end m
    
    N <- sum(z[1:M]) #total estimated abundance
    Dens <- N/400 #density 
  }) #end model
  
  consts$prior_vcov <- prior_vcov
  consts$prior_means <- prior_means
  params2 <- c('N', 'psi', 'sigma', 'lam0', 'Dens')
  inits$meanlog_sig_lam0 <- prior_means
  
  
  cl <- makeCluster(3)
  clusterExport(cl = cl, varlist = c("dat", "consts", "inits", "params2", "stage2", 'get_p'))
  system.time(
    nim.out2 <- clusterEvalQ(cl = cl,{
      library(nimble)
      library(coda)
      library(nimbleSCR)
      prepnim <- nimbleModel(code = stage2, constants = consts,
                             data = dat, inits = inits, calculate = T)
      prepnim$calculate()
      mcmcnim <- configureMCMC(prepnim, monitors = params2, print = T)
      nimMCMC <- buildMCMC(mcmcnim) #actually build the code for those samplers; gives some warnings because of nimbleSCR
      Cmodel <- compileNimble(prepnim) #compiling the model itself in C++;
      Compnim <- compileNimble(nimMCMC, project = prepnim) # compile the samplers next
      Compnim$run(niter = 8000, nburnin = 5000, thin = 2)
      return(as.mcmc(as.matrix(Compnim$mvSamples)))
      
    }) #this will take awhile and not produce any noticeable output.
  )
  
  stage2.res <- mcmc.list(nim.out2)
  saveRDS(stage2.res, paste0('./SimBait_Fix/Std_SMR_', k+(3500*(J-1)), '.rds'))
  
  stopCluster(cl)
  print(summary(stage2.res))
  print(k)
} 


if(M == 3){
## SCR-type 
  SMR_sim <- nimbleCode({
    ### Process model - series of closed population models ####
    
    habIntensity[1:numHabWindows] <- 1 #homogeneous state space
    sumHabIntensity <- sum(habIntensity[1:numHabWindows]) #expected abundance in state space
    logHabIntensity[1:numHabWindows] <- log(habIntensity[1:numHabWindows])
    logSumHabIntensity <- log(sumHabIntensity) #log expected abundance
    
    sigma ~ dgamma(1,1)  #sig param for detection
    lam0 ~ dbeta(1, 1) #intercept for half normal detection 
    
    ##### Detection Process
    psi ~ dbeta(1,1)
    for(i in 1:M){ #all individuals, marked or not
      z[i] ~ dbern(psi)
      s[i,1:2] ~ dbernppAC( #all activity centers, stage 2
        lowerCoords = habLoCoords[1:numHabWindows,1:2],
        upperCoords = habUpCoords[1:numHabWindows,1:2],
        logIntensities = logHabIntensity[1:numHabWindows],
        logSumIntensity = logSumHabIntensity,
        habitatGrid = habitatGrid[1:y.max,1:x.max],
        numGridRows = y.max,
        numGridCols = x.max) 
    } #end M
    
    #### all the unmarked ones
    p.all[1:n.traps] <- get_p( #get p(at least one det) summed across all individuals
      s = s[1:M, 1:2],
      M = M,
      lam0 = lam0,
      sigma = sigma,
      trapCoords = trapCoords[1:n.traps,1:2],
      ntraps = n.traps,
      z = z[1:M])
    
    #detection of any individual, treating all as unmarked
    for(j in 1:n.traps) {
      nsum[j] ~ dbin(p.all[j], 14)
    } #end j
    
    N <- sum(z[1:M]) #total abundance estimated from unmarked 
    Dens <- N/400 #density for population
    
    #just the marked guys:
    for(i in 1:nind){ 
      #detection of tagged individuals
      y[i,1:y_dim,1] ~ dbinomLocal_normal_p(detNums = detNums[i,1],
                                            size = trials[1:n.traps],
                                            p0 = lam0,
                                            detIndices = detIndices[i,,1],
                                            s = s[i,1:2],
                                            sigma = sigma,
                                            trapCoords = trapCoords[1:n.traps,1:2],
                                            localTrapsIndices = trapIndex[1:n.cells,1:maxNBDets],
                                            localTrapsNum = nTraps[1:n.cells],
                                            resizeFactor = resizeFactor,
                                            habitatGrid = habitatIDDet[1:y.maxDet,1:x.maxDet],
                                            indicator = 1,
                                            lengthYCombined = lengthYCombined)
    } #end i
    
  })
  
  allsims <- readRDS('sim_bait_May6.rds')
  mysim <- allsims[[k]]  
  consts <- mysim$nimconst
  dat <- mysim$nimdat
  inits <- mysim$niminits
  inits$sigma <- c(1)
  inits$lam0 <- c(.25)
  
  #Test fewer tagged animals:
  if(J == 2){
    consts$nind <- 20
  }
  if(J == 3){
    consts$nind <- 10
  }
  params2 <- c('N', 'psi', 'sigma', 'lam0', 'Dens')
  
  ## Nimble SCR will get cranky if y's column dimension is only 1. 
  #If so, add in a dummy column to y and det_indices:
  if(consts$y_dim == 1){
    tempy <- array(-1, c(dim(dat$y)[1], 2, dim(dat$y)[3]))
    tempy[,1,1] <- dat$y
    dat$y <- tempy
    #same with detindices
    tempy2 <- array(-1, c(dim(dat$detIndices)[1],2,dim(dat$detIndices)[3]))
    tempy2[,1,1] <- dat$detIndices
    dat$detIndices <- tempy2
    consts$y_dim <- 2
  }
  
  
  cl <- makeCluster(3)
  clusterExport(cl = cl, varlist = c("dat", "consts", "inits", "params2", "SMR_sim", 'get_p'))
  system.time(
    nim.out2 <- clusterEvalQ(cl = cl,{
      library(nimble)
      library(coda)
      library(nimbleSCR)
      source('NimbleDists.R') #warning message expected
      prepnim <- nimbleModel(code = SMR_sim, constants = consts,
                             data = dat, inits = inits, calculate = T)
      prepnim$calculate()
      mcmcnim <- configureMCMC(prepnim, monitors = params2, print = T)
      nimMCMC <- buildMCMC(mcmcnim) #actually build the code for those samplers; gives some warnings because of nimbleSCR
      Cmodel <- compileNimble(prepnim) #compiling the model itself in C++;
      Compnim <- compileNimble(nimMCMC, project = prepnim) # compile the samplers next
      Compnim$run(niter = 5000, nburnin = 2000, thin = 1)
      return(as.mcmc(as.matrix(Compnim$mvSamples)))
      
    }) #this will take awhile and not produce any noticeable output.
  )
  stopCluster(cl)
  stage2.res <- mcmc.list(nim.out2)
  saveRDS(stage2.res, paste0('SCR_', k+(3500*(J-1)), '.rds'))
}