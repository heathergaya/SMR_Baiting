library(nimble)
library(coda)
library(parallel)
library(lubridate)
library(ggplot2)
library(terra)

### Get GA model stuff ####
nimstuff <- readRDS('./RawData/bait_inputs.rds')
nimdat <- nimstuff$nimdat
niminits <- nimstuff$niminits
nimconsts <- nimstuff$nimconsts
nimconsts$res_adjust <- 25
params <- c("sigma", "omega",'B')

# ### Model ####
Corr_biased <- nimbleCode({
  
  for(m in 1:nStage){ #4 stages, non -nester (1), nester (2), poults (3), male (4)
    sigma[m,1] ~ dgamma(shape = 8, rate = .1) # average noise in the movement, has to >= 0
    sigma[m,2] ~ dgamma(shape = 8, rate = .1) #unbaited, but during the bait phase
    sigma[m,3] ~ dgamma(shape = 8, rate = .1) # average noise in the movement, has to >= 0
    sigma[m,4] ~ dgamma(shape = 8, rate = .1) # average noise in the movement, has to >= 0
    
    omega[m,1] ~ dnorm(0, sd = 2) #speed of gradient movement
    omega[m,2] ~ dnorm(0, sd = 2)  #speed of gradient movement unbaited but during bait phase
    omega[m,3] ~ dnorm(0, sd = 2) #speed of gradient movement during bait
    omega[m,4] ~ dnorm(0, sd = 2) #speed of gradient movement post bait
    
    B[m,1] ~dbeta(1,1) #attraction to home range center
    B[m,2] ~dbeta(1,1)
    B[m,3] ~dbeta(1,1) #attraction to home range center
    B[m,4] ~dbeta(1,1) #attraction to home range center
  }
  
  for(i in 1:nind){ #for each individual
      s[i,1] ~ dunif(xmin, xmax) #x coord
      s[i,2] ~ dunif(ymin, ymax) #y coord
    #observations:
    for(k in 2:nTelemLocs[i]){
      #calculate my stage:
      mu[i,k,1] <- u[i,k-1,1] + omega[stage[i,k], isbaited[i,k]]*east[i,k-1]*res_adjust + 
        B[stage[i,k], isbaited[i,k]]*(s[i,1]-u[i,k-1,1])
      mu[i,k,2] <- u[i,k-1,2] + omega[stage[i,k], isbaited[i,k]]*north[i,k-1]*res_adjust + 
        B[stage[i,k], isbaited[i,k]]*(s[i,2]-u[i,k-1,2])
      
      #observed locations
      u[i,k,1] ~ dnorm(mu[i,k,1], sd = sigma[stage[i,k], isbaited[i,k]]) # x coord
      u[i,k,2] ~ dnorm(mu[i,k,2], sd = sigma[stage[i,k], isbaited[i,k]]) # y coord
    } #end k
  } #end i
  
})

### Run Model ####
cl <- makeCluster(3)
clusterExport(cl = cl, varlist = c("nimdatalt", "nimconstsalt", "niminitsalt", "params", "Corr_biased"))
system.time(
  nim.out <- clusterEvalQ(cl = cl,{
    library(nimble)
    library(coda)
    library(nimbleSCR)
    prepnim <- nimbleModel(code = Corr_biased, constants = nimconstsalt,
                           data = nimdatalt, inits = niminitsalt, calculate = T)
    prepnim$calculate()
    
    mcmcnim <- configureMCMC(prepnim, monitors = params, print = T)
    nimMCMC <- buildMCMC(mcmcnim) #actually build the code for those samplers
    Cmodel <- compileNimble(prepnim) #compiling the model itself in C++;
    Compnim <- compileNimble(nimMCMC, project = prepnim) # compile the samplers next
    Compnim$run(niter = 10000, nburnin = 5000, thin =1)
    return(as.mcmc(as.matrix(Compnim$mvSamples)))
  }) #this will take awhile and not produce any noticeable output.
)

nim.out <- as.mcmc.list(nim.out)
#saveRDS(nim.out, 'BaitMod_res_May25.rds')
#MCMCtrace(nim.out, pdf = F)
stopCluster(cl)
MCMCsummary(nim.out)


### Run Control Model #####
nimstuff <- readRDS('./RawData/bait_inputs_SRS.rds')
nimdat <- nimstuff$nimdat
niminits <- nimstuff$niminits
nimconsts <- nimstuff$nimconsts

params <- c("sigma", 'B')

# ### Model ####
Corr_biased <- nimbleCode({
  
  for(m in 1:nStage){ #4 stages, non -nester (1), nester (2), poults (3), male (4)
    sigma[m,1] ~ dgamma(shape = 8, rate = .1) # average noise in the movement, has to >= 0
    sigma[m,2] ~ dgamma(shape = 8, rate = .1) # average noise in the movement, has to >= 0
    sigma[m,3] ~ dgamma(shape = 8, rate = .1) # average noise in the movement, has to >= 0
    
    B[m,1] ~dbeta(1,1) #attraction to home range center
    B[m,2] ~dbeta(1,1) #attraction to home range center
    B[m,3] ~dbeta(1,1) #attraction to home range center
  }
  
  for(i in 1:nind){ #for each individual
    s[i,1] ~ dunif(xmin, xmax) #pre
    s[i,2] ~ dunif(ymin, ymax) #pre
    #observations:
    for(k in 2:nTelemLocs[i]){
      #calculate my stage:
      mu[i,k,1] <- u[i,k-1,1] + B[stage[i,k],bait[i,k]]*(s[i,1]-u[i,k-1,1])
      mu[i,k,2] <- u[i,k-1,2] + B[stage[i,k],bait[i,k]]*(s[i,2]-u[i,k-1,2])
      
      #observed locations
      u[i,k,1] ~ dnorm(mu[i,k,1], sd = sigma[stage[i,k], bait[i,k]]) # x coord
      u[i,k,2] ~ dnorm(mu[i,k,2], sd = sigma[stage[i,k], bait[i,k]]) # y coord
    } #end k
  } #end i
  
})

str(niminits)
niminits$s <- niminits$s[,1:2,1,1]
niminits$B <- array(niminits$B, c(4,3))
cl <- makeCluster(3)
clusterExport(cl = cl, varlist = c("nimdat", "nimconsts", "niminits", "params", "Corr_biased"))
system.time(
  nim.out <- clusterEvalQ(cl = cl,{
    library(nimble)
    library(coda)
    library(nimbleSCR)
    prepnim <- nimbleModel(code = Corr_biased, constants = nimconsts,
                           data = nimdat, inits = niminits, calculate = T)
    prepnim$calculate()
    mcmcnim <- configureMCMC(prepnim, monitors = params, print = T)
    nimMCMC <- buildMCMC(mcmcnim) #actually build the code for those samplers
    Cmodel <- compileNimble(prepnim) #compiling the model itself in C++;
    Compnim <- compileNimble(nimMCMC, project = prepnim) # compile the samplers next
    Compnim$run(niter = 10000, nburnin = 5000, thin =1)
    return(as.mcmc(as.matrix(Compnim$mvSamples)))
  }) #this will take awhile and not produce any noticeable output.
)

nim.out <- as.mcmc.list(nim.out)
saveRDS(nim.out, 'BaitMod_res_SRS.rds')
stopCluster(cl)