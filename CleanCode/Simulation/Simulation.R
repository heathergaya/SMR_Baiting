### SMR w/ Bait #####
library(coda)
library(nimbleSCR)
library(terra)
library(truncnorm)
library(FNN)
#source('NimbleDists.R') #warning message expected

### Simulation ####
#function with things that don't need to be re-run each time we simulate
pre_sim <- function(){
  camtraps <- expand.grid(seq(-4, 4, by = 1),seq(-4, 4, by = 1)) #camera traps
  ndays <- 14
  nocc <- 1 
  ntraps <- nrow(camtraps)
  
  r <- rast(ext(-10,10, -10, 10)) #make state space
  res(r) <- c(1,1)
  r[] <- 1
  
  #make sure all pixels are square so nimble SCR is happy
  coordsHabitatGridCenter <- crds(r)
  colnames(coordsHabitatGridCenter) <- c("x","y")
  #trapping grid 
  coordsObsCenter <- camtraps
  colnames(coordsObsCenter) <- c("x","y")
  
  ## Plot check
  #plot(r,legend=F)
  #points(coordsHabitatGridCenter[,"y"] ~ coordsHabitatGridCenter[,"x"],
  #       pch = 16, cex = .4) 
  #points(coordsObsCenter[,"y"] ~ coordsObsCenter[,"x"], col="red", pch=16 ) 
  habitatMask <- as.matrix(r, wide=TRUE)
  scaledObjects <- scaleCoordsToHabitatGrid(
    coordsData = coordsObsCenter,
    coordsHabitatGridCenter = coordsHabitatGridCenter)
  
  ## Get lower and upper cell coordinates (flips raster but that's normal)
  lowerAndUpperCoords <- getWindowCoords(
    scaledHabGridCenter = scaledObjects$coordsHabitatGridCenterScaled,
    scaledObsGridCenter = scaledObjects$coordsDataScaled,
    plot.check = T)
  
  names(camtraps) <- c('x', 'y')
  baits <- vect(camtraps, geom = c('x', 'y'))
  ext1 <- as.vector(ext(r))
  ext2 <- c(ext1[1]-10, ext1[2] + 10, ext1[3]-10, ext1[4]+ 10)
  r1 <- rast(ext(ext2), resolution = .1, crs = crs(baits)) 
  #Note that the resolution is HOW MANY UNITS DOES AN OMEGA OF 1 MOVE THE ANIMAL
  r_pts <- rasterize(baits, r1, field = 1, background = NA)
  dist_raster <- distance(r_pts)
  # plot(dist_rast)
  dist_raster[dist_raster > .5] <- .5 #outside of this range, no effect on movement
  dist_rast <- scale(dist_raster)
  
  dist_proj <- dist_raster
  crs(dist_proj) <- "EPSG:4326"
  asp <- terrain(dist_proj, v="aspect", unit="radians", neighbors=8)
  easty <- sin(asp)
  northy <- cos(asp)
  easty[dist_proj == .5] <- 0
  #plot(easty, xlim = c(-7,7), ylim = c(-7,7))
  plot(easty)
  ## Plot check
  # plot(r,legend=F)
  # points(coordsHabitatGridCenter[,"y"] ~ coordsHabitatGridCenter[,"x"],
  #        pch = 16, cex = .4)
  # points(coordsObsCenter[,"y"] ~ coordsObsCenter[,"x"], col="red", pch=16 )
  # habitatMask <- as.matrix(r, wide=TRUE)
  scaledObjects <- scaleCoordsToHabitatGrid(
    coordsData = coordsObsCenter,
    coordsHabitatGridCenter = coordsHabitatGridCenter)
  
  ## Get lower and upper cell coordinates (flips raster but that's normal)
  lowerAndUpperCoords <- getWindowCoords(
    scaledHabGridCenter = scaledObjects$coordsHabitatGridCenterScaled,
    scaledObsGridCenter = scaledObjects$coordsDataScaled,
    plot.check = F)
  
  dmax = 15 #how far from a trap can we detect an individual (smaller = faster computation)
  trapLocal <- getLocalObjects(habitatMask = habitatMask,
                               coords = scaledObjects$coordsDataScaled,
                               dmax = dmax,
                               resizeFactor = 1,
                               plot.check = F)
  
  return(list(
    camtraps = camtraps,
    ndays = ndays,
    nocc = nocc,
    ntraps = ntraps,
    r = r,
    coordsHabitatGridCenter = coordsHabitatGridCenter,
    coordsObsCenter = coordsObsCenter,
    habitatMask = habitatMask,
    scaledObjects = scaledObjects,
    lowerAndUpperCoords = lowerAndUpperCoords,
    baits = baits,
    dist_raster = dist_raster,
    dist_rast = dist_rast,
    asp = asp,
    easty = easty,
    northy = northy,
    trapLocal = trapLocal,
    Deriv_res =  res(r1)[1]
  ))
} 

#Actual simulation function:
simpop <- function(sig = c(.4, .4), omega = c(0, 0), B = c(.35, .35), camsig = .2,  ntagged = 75){
  list2env(prep, envir = environment()) #get all the objects out of prep and into the simulation function's environment
  
  totZ <- 200 #max pop
  g0 <- .3 #detection is sorta poor
  
  tagged <- c(rep(1, ntagged), rep(0, totZ-ntagged))
  ## initial capture, not modeled:
  
  
  s <- array(NA, c(totZ, 2))
  y <- array(NA, c(totZ, ntraps))
  nsum <- array(NA, c(ntraps,ndays))
  lamunknown <- lamknown <- d2 <- array(NA, c(totZ, ntraps, ndays))
  Lamunknown <- array(NA, c(ntraps, ndays))
  p.all <- array(NA, c(ntraps, ndays))
  
  for(i in 1:totZ){
    s[i,] <- runif(2, -10, 10)
  }
  N <- totZ #total individuals
  
  ## Movement and such ###
  u <- mu <- array(NA, c(totZ, (8*ndays), 2))
  east <- north <- array(NA, c(totZ, (8*ndays)))
  
  
  u[,1,1] <- s[,1 ] #i, k, x/y
  u[,1,2] <- s[,2] 
  
  baiteffect <- array(0, c(totZ, 8*ndays))
  for(k in 2:(8*ndays)){
    trapnear <- get.knnx(camtraps, u[,k-1,], k = 1)$nn.dist
    
    east[,k-1] <- c(terra::extract(easty, u[,k-1,]))$aspect
    north[,k-1] <-  c(terra::extract(northy, u[,k-1,]))$aspect
    #calculate my next avg. location:
    mu[,k,1] <- u[,k-1,1] + omega[2]*east[,k-1]*Deriv_res + B[2]*(s[,1]-u[,k-1,1])
    mu[,k,2] <- u[,k-1,2] + omega[2]*north[,k-1]*Deriv_res + B[2]*(s[,2]-u[,k-1,2])
    #Note that technically omega should be 0 if far from trap, but the product of omega*east (or north) will already be 0 for those areas so it doesn't matter. 
    
    #actual locations
    for(i in 1:totZ){
      if(trapnear[i] < .5){
        u[i,k,1] <- rtruncnorm(1,a = -10, b = 10, mu[i,k,1], sd = sig[2])
        u[i,k,2] <- rtruncnorm(1,a = -10, b = 10, mu[i,k,2], sd = sig[2])
        baiteffect[i,k:(8*ndays)] <- 1 #monitor if they got close to the bait
      } else { 
        u[i,k,1] <- rtruncnorm(1,a = -10, b = 10, mu[i,k,1], sd = sig[1])
        u[i,k,2] <- rtruncnorm(1,a = -10, b = 10, mu[i,k,2], sd = sig[1])
      }
    }
  } #end k
  
  
  
  plot(u[10,,1],u[10,,2], type = 'b',  cex = .2, ylim = c(-8, 8), xlim = c(-8,8))
  points(camtraps[,1], camtraps[,2], cex = .5, col = 'green', pch = 2)
  points(u[5,,1],u[5,,2], type = 'b', cex = .2, col ='blue')
  points(u[15,,1],u[15,,2], type = 'b', cex = .2, col ='purple')
  
  
  ## secondary capture, uses distance to cameras:
  lamknown <- array(NA, c(ndays, 8)) #8 locations per day
  y <- array(0, c(totZ, ntraps))
  y4_adjust <- array(0, c(totZ, ntraps, ndays))
  lamunknown <- array(NA, c(totZ, ntraps, ndays, 8)) #8 locations per day
  nsum <- array(NA, c(ntraps)) 
  nday <- array(0, c(totZ, ntraps, ndays))
  nsum_mj <- array(0, c(ntraps, ndays))
  
  for(j in 1:ntraps){
    for(m in 1:ndays){
      hour_idx <- ((m - 1) * 8 + 1):(m * 8)
      for(i in 1:totZ){
        dx <- camtraps[j,1] - u[i, hour_idx, 1]
        dy <- camtraps[j,2] - u[i, hour_idx, 2]
        d2 <- dx^2 + dy^2
        lamunknown[i,j,m,] <- g0*exp(-d2/(2*camsig*camsig)) #each individual for this trap
        nday[i,j,m] <- rbinom(1, 1, p = 1-exp(-sum(lamunknown[i,j,m,]))) #was I seen at least once today?
      } #end i
      nsum_mj[j,m] <- sum(nday[,j,m]) >0 #was at least one individual seen today?
    } #end m
    for(ii in 1:ntagged){
      y4_adjust[ii,j,] <- nday[ii,j,]
      y[ii,j] <- sum(nday[ii,j,])#total times seen this occasion (max = ndays)
      #can only see the tagged ones
    }
    nsum[j] <- sum(nsum_mj[j,]) #total of days at least one individual seen
  } #end j
  
  s_tagged <- s[1:ntagged,]
  u_tagged <- u[1:ntagged,,] #i, k (day),  x/y
  y <- y[1:ntagged,]
  y4_adjust <- y4_adjust[1:ntagged,,]
  colnames(s) <- c('x', 'y')
  
  scaled_s <- scaleCoordsToHabitatGrid( #scale s to be on the nimbleSCR scale
    coordsData = s[,c('x', 'y')],
    coordsHabitatGridCenter = coordsHabitatGridCenter)$coordsDataScaled
  
  dimnames(u_tagged)[[3]]<- c('x', 'y')
  scaled_u <- scaleCoordsToHabitatGrid( #scale s to be on the nimbleSCR scale
    coordsData = u_tagged[,,c('x', 'y')],
    coordsHabitatGridCenter = coordsHabitatGridCenter)$coordsDataScaled
  
  nind <- ntagged #total number tagged at some point
  M1 <- 600 #save computation time, keep M smallish...
  
  if(sig[2] < sig[1]){M1 <- 800}
  
  ## data augmentation, as we would with real data
  y2 <- array(0, c(M1, ntraps))
  y2[1:nind,] <- y
  
  z.init <- array(0, c(M1)) 
  z.init[1:totZ] <- 1 #start with the truth
  s.init <- array(10, c(M1, 2)) #starting a lot of guys at the center
  s.init[1:totZ,1] <- scaled_s[,1]
  s.init[1:totZ,2] <- scaled_s[,2]
  
  # plot(scaledObjects$coordsHabitatGridCenterScaled, col = NA)
  # points(scaledObjects$coordsDataScaled)
  # points(s.init, cex = .5, pch = 19)
  
  ### Prep nimble objects 
  og.ydim <- dim(getSparseY(y2)$y)[2] #just want to get a sense of the difference in average trap detection 
  y.full <- getSparseY(y2)
  detindices <- y.full$detIndices
  detNums <- y.full$detNums
  y.full.adjust <- getSparseY(y4_adjust)
  detindices.adjust <- y.full.adjust$detIndices
  detNums.adjust <- y.full.adjust$detNums
  trials <- array(14, c(ntraps))
  trapcoords <- scaledObjects$coordsDataScaled
  attr(trapcoords, 'out.attrs') <- NULL
  nimdat <- list(trapCoords = trapcoords,
                 trials = trials,
                 y = y.full$y,
                 detNums=detNums,
                 detIndices=detindices,
                 y.adjust = y.full.adjust$y,
                 detNums.adjust=detNums.adjust,
                 detIndices.adjust=detindices.adjust,
                 habLoCoords = lowerAndUpperCoords$lowerHabCoords,
                 habUpCoords = lowerAndUpperCoords$upperHabCoords,
                 habitatGrid = lowerAndUpperCoords$habitatGrid,
                 nsum = nsum,
                 u = scaled_u
  ) 
  
  nimconst <- list(
    n.traps = ntraps,
    y.max = dim(habitatMask)[1],
    x.max = dim(habitatMask)[2],
    y.maxDet = dim(trapLocal$habitatGrid)[1], 
    x.maxDet = dim(trapLocal$habitatGrid)[2], 
    resizeFactor = trapLocal$resizeFactor, 
    n.cells = dim(trapLocal$localIndices)[1], 
    maxNBDets = trapLocal$numLocalIndicesMax, 
    trapIndex = trapLocal$localIndices, 
    nTraps = trapLocal$numLocalIndices, 
    habitatIDDet = trapLocal$habitatGrid,
    lengthYCombined = y.full$lengthYCombined,
    lengthYCombined.adjust = y.full.adjust$lengthYCombined,
    numHabWindows = dim(lowerAndUpperCoords$lowerHabCoords)[1],
    nind = nind,
    res_r = res(r)[1],
    y_dim = dim(y.full$y)[2],
    y_dim.adjust = dim(y.full.adjust$y)[2],
    M = M1,
    nTrans = 8*ndays,
    baited = baiteffect,
    og.ydim = og.ydim #not needed for model just for monitoring
  )
  
  niminits <- list(s = s.init,
                   z = z.init,
                   lam0 = c(.2, .2),
                   sigma = c(2, 2),
                   psi = .5
  )
  
  print(paste0('Done with simulation!'))
  return(list(nimconst = nimconst,
              niminits = niminits,
              nimdat = nimdat,
              N = N,
              sig = sig,
              B = B,
              omega = omega,
              u = u,
              nsum_mj = nsum_mj))
}

prep <- pre_sim()

mysim <- simpop(sig = c(.4, .1), omega = c(0, 0), B = c(.3, .3), camsig = .15)
#sig from .8 to .2, by .2 (.8, .6, .4, .2)
#omega from 0 to 1, by .2 (0, .2, .4, .6, .8)
#sim1 <- simpop()
set.seed(650)
sig_vals   <- c(0.1,0.2,0.3,0.4,0.5,.6, 0.7) #these values are the sigma for the movement model NOT the SCR sigma 
omega_vals  <- c( .5, 1,0, -.5, -1)
sim_list <- list()

k <- 1
for (om in omega_vals) {
  for (sg in sig_vals) {
    sim_list[[k]] <- replicate(
      100,
      simpop(sig = c(.4, sg), omega = c(0, om), B = c(.35, .35), camsig = .15, ntagged = 75),
      simplify = FALSE
    )
    print(k)
    k <- k + 1
  }
}
sim_list2 <- sim_list
sim_list2 <- unlist(sim_list2, recursive = FALSE)

saveRDS(sim_list2, 'sim_bait_May6.rds')