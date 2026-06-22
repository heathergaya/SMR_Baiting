### Prepare data for NIMBLE ####
library(nimble)
library(coda)
library(parallel)
library(lubridate)
library(ggplot2)
library(terra)
library(truncnorm)
library(FNN)

## Start with GA birds ####
mybirds <- read.csv('./RawData/GA_birds.csv')
## CSV has 12 variables:
# X = trash variable from csv creation
# Lat 
# Lon
# LMT_Date
# ID (bird #)
# Year
# Month (numeric)
# Status (0 = no current nest, 1 = nesting, 2 = poults; All males = 0)
# Sex (1 = male, 0 = female)
# IDYr (to address transmitters that switched birds)
# x (UTM EPSG:26917)
# y (UTM EPSG:26917)

PoultLocs <- read.csv('./RawData/Poult_Survey_GPSLocations.csv') #where bait was placed
#CameraID, Lat and Lon 

nid <- length(unique(mybirds$IDYr))
mybirds$IDYr <- as.factor(mybirds$IDYr)

#Create empty objects for Nimble information
nTelemLocs <- sex <- array(NA, nind)
Maxtelem <- max(table(mybirds$IDYr))
east <- north <- array(NA, c(nind, Maxtelem))
u <- array(NA, c(nind, Maxtelem, 2))
bait_i <- array(NA, c(nind, Maxtelem))
isbaited <- array(NA, c(nind, Maxtelem))

## rasters for partial derivative surface ####
baits <- vect(PoultLocs, geom = c('Longitude', 'Latitude'))
crs(baits) <- "EPSG:4326"
baits_utm <- project(baits, "EPSG:26917")
WMAs <- rast('./RawData/Georgia_TurkeyArea.tif')
ext1 <- as.vector(ext(WMAs))
ext2 <- c(ext1[1]-100000, ext1[2] + 100000, ext1[3]-100000, ext1[4]+ 100000) #buffer area
r1 <- rast(ext(ext2), resolution = 25, crs = crs(baits_utm))
r_pts <- rasterize(baits_utm, r1, field = 1, background = NA)
dist_raster <- distance(r_pts)
dist_raster[dist_raster > 500] <- 500 # no effect beyond 500 m
asp <- terrain(dist_raster, v="aspect", unit="radians", neighbors=8)
#partial derivates (sin and cos for east and north)
easty <- sin(asp) 
easty[dist_raster == 500] <- 0
northy <- cos(asp)
plot(easty, xlim = c(250000, 280000), ylim = c(3660000, 3710000))
plot(northy, xlim = c(250000, 280000), ylim = c(3660000, 3710000))

mybirds$Day <- day(mybirds$LMT_Date)
s.init <- array(NA, c(nind, 2))
stage <- array(NA, c(nind, Maxtelem))
yr <- array(NA, nind)

for(k in 1:nind){
  me <- mybirds[mybirds$IDYr == levels(mybirds$IDYr)[k],]
  sex[k] <- me$Sex[1]
  nTelemLocs[k] <- nrow(me)
  u[k, 1:nTelemLocs[k],1] <- me$x
  u[k, 1:nTelemLocs[k],2] <- me$y
  bait_i[k, 1:nTelemLocs[k]] <- (me$Month > 5)*1 + 1 + (me$Month > 6)*1  #should give us 1, 2, or 3
  isbaited[k,1:nTelemLocs[k]] <-  bait_i[k, 1:nTelemLocs[k]] 
  isbaited[k,1:nTelemLocs[k]] <- ifelse(isbaited[k,1:nTelemLocs[k]] == 3, 4, isbaited[k,1:nTelemLocs[k]] ) #need to have 1 (pre), 2 (non-baited), 3 (baited) or 4 (post-baited)
  for(p in 2:nTelemLocs[k]){
    if(isbaited[k,p] == 2){
      if(isbaited[k,p-1] == 3){
        isbaited[k,p] <- 3 #stay baited
      } else{
        trapnear <- get.knnx(crds(baits_utm), matrix(u[k,p,], ncol = 2), k = 1)$nn.dist
        if(trapnear < 250){
          isbaited[k, p] <- 3
        }
      }
    } #end is baited == 2
  } #end p
  
  stage[k,1:nTelemLocs[k]] <- me$Status + 1 + sex[k]*3
  yr[k] <- me$Year[1]-2019 #first year of data is 2020
  
  e <- as.vector(t(as.matrix(terra::extract(easty, cbind(me$x, me$y)))))
  east[k,1:nTelemLocs[k]] <- e
  n <- as.vector(t(as.matrix(terra::extract(northy, cbind(me$x, me$y)))))
  north[k,1:nTelemLocs[k]]  <- n
  s.init[k,1] <-  mean(u[k, 1:nTelemLocs[k],1])
  s.init[k,2] <-  mean(u[k, 1:nTelemLocs[k],2])
}



## Nimble stuff ####
nimdat <- list(u = u)
nimconsts <- list(east = east,
                  north = north,
                  nTelemLocs = nTelemLocs,
                  nStage = 4, #
                  nind = nind,
                  isbaited  = isbaited,
                  xmin = ext2[1],
                  xmax = ext2[2],
                  ymin = ext2[3],
                  ymax = ext2[4],
                  stage = stage
)
niminits <- list(omega = array(rnorm(12), c(4,4)),
                 sigma = array(rgamma(12, shape = 8, rate  = .1), c(4,4)),
                 s = s.init,
                 B = array(runif(4), c(4,4)))

nimstuff <- list(nimdat = nimdat,
                 nimconsts = nimconsts,
                 niminits = niminits)
saveRDS(nimstuff, 'bait_inputs.rds')

### Control site (SRS) ####

mybirds_SC <- read.csv('./RawData/SC_birds.csv')
## CSV has 12 variables:
# X = trash variable from csv creation
# location.lat (Latitude)
# location.long (Longitude)
# DateTime  (LMT_Date)
# tag.local.identifier (ID)
# Year
# Month (numeric)
# Status (0 = no current nest, 1 = nesting, 2 = poults; All males = 0)
# Sex (1 = male, 0 = female)
# IDYr (to address transmitters that switched birds)
# x (UTM EPSG:26917)
# y (UTM EPSG:26917)

nind <- length(unique(mybirds_SC$IDYr))
mybirds_SC$IDYr <- as.factor(mybirds_SC$IDYr)

nTelemLocs <- sex <- array(NA, nind)
Maxtelem <- max(table(mybirds_SC$IDYr))
#east <- north <- array(NA, c(nind, Maxtelem)) #no bait at SRS
u <- array(NA, c(nind, Maxtelem, 2))
bait_i <- array(NA, c(nind, Maxtelem))

s.init <- array(NA, c(nind, 2, 3, 4)) #4 stages
stage <- array(NA, c(nind, Maxtelem))
yr <- array(NA, nind)
mybirds_SC$Day <- day(mybirds_SC$DateTime)
for(k in 1:nind){
  me <- mybirds_SC[mybirds_SC$IDYr == levels(mybirds_SC$IDYr)[k],]
  sex[k] <- me$Sex[1]
  nTelemLocs[k] <- nrow(me)
  u[k, 1:nTelemLocs[k],1] <- me$x
  u[k, 1:nTelemLocs[k],2] <- me$y
  bait_i[k, 1:nTelemLocs[k]] <- (me$Month > 5)*1 +1 + (me$Month > 6)*1
  stage[k,1:nTelemLocs[k]] <- me$Status + 1 + sex[k]*3
  yr[k] <- me$Year[1]-2021 #first year of data is 2022

  s.init[k, 1,,1] <- s.init[k, 1,,2] <- s.init[k, 1,,3] <-s.init[k, 1,,4] <- mean(u[k, 1:nTelemLocs[k],1])
  s.init[k, 2,,1] <- s.init[k, 2,,2] <- s.init[k, 2,,3] <- s.init[k, 2,,4] <- mean(u[k, 1:nTelemLocs[k],2])
}



## Nimble stuff ####
nimdat <- list(u = u)
nimconsts <- list(nTelemLocs = nTelemLocs,
                  nStage = 4, #
                  nind = nind,
                  bait  = bait_i,
                  xmin = ext(birds_utm)[1],
                  xmax = ext(birds_utm)[2],
                  ymin = ext(birds_utm)[3],
                  ymax = ext(birds_utm)[4],
                  stage = stage
                  )

niminits <- list(sigma = array(rgamma(12, shape = 8, rate  = .1), c(4,3)),
                 s = s.init,
                 B = runif(4))

nimstuff <- list(nimdat = nimdat,
                 nimconsts = nimconsts,
                 niminits = niminits)
saveRDS(nimstuff, 'bait_inputs_SRS.rds')



