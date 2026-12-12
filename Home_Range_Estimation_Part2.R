# Load required packages
library(move)
library(adehabitatHR)
library(ctmm)
library(terra)
library(sf)
library(dplyr)
library(lubridate)
library(ggplot2)
library(mapview)
library(leaflet)
library(plyr)
library(viridis)

## ENST689Q-0101: Spatial Ecology Class, ENST, University of Maryland, 2025
## Instructor: Zehidul Hussain

#### ~~~~~~~~~~~~~~dynamic Brownian Bridge Movement Model ~~~~~~~~~~~~~~~~~~~~~~~~~####

# dynamic Brownian Bridge Movement Models are some of the most accurate 
# models that can be used for animal movement deera. The models incorporate 
# both spatial and temporal deera and create movement paths and UD 
# estimates based on those paths in time while KDE only expands 
# probabiliy of usage based on independant points without temporal 
# autocorrelation being accounted for. 
# https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/j.1365-2656.2012.01955.x

# Load deer data
setwd("C:/Users/student/Desktop/working folder/UMD/Teaching/Home Range Analysis")
deer <- read.csv("Movement characteristics_Deer.csv")


## Filter required coloumn
deer <- deer %>%
  mutate(datetime = as.POSIXct(mdy(date_local) + hms(study_local_timestamp))) %>%
  select(utm_easting, utm_northing, datetime, individual_local_identifier) %>%
  filter(!is.na(datetime))


# add the CRS projection to the deer data and create a spatial object
sp.UTM <- SpatialPoints(cbind(deer$utm_easting, deer$utm_northing), #x = utm_easting; y=utm_northing
                        proj4string = CRS("EPSG:32618")) # UTM zone

# Reproject the spatial object to latlong
sp.latlong <- spTransform(sp.UTM,
                          CRS("EPSG:4326")) #WGS 84 Lat/Lon 


mapview(sp.latlong ,
        col.regions = "red",
        cex = 4,
        map.type = "OpenStreetMap",
        popup = TRUE)


# we assign by an column ID "deer"
deer$ID <- "deer"

# dBBMM also use GPS accuracy to increase the confidence output of GPS deer 
set_loc.error <- 15

# Remove duplicate rows based on datetime while keeping all columns
deer <- deer %>% distinct(datetime, .keep_all = TRUE)


# Filter the individual required for home range estimation 
deer.31 <- deer %>%
  filter(individual_local_identifier == "31")


# Define projection
deer31.UTM <- SpatialPoints(cbind(deer.31$utm_easting, deer.31$utm_northing), 
                            proj4string = CRS("EPSG:32618")) 

# Reproject the spatial object to latlong
deer31.latlong <- spTransform(deer31.UTM,
                              CRS("EPSG:4326")) 

mapview(deer31.latlong,
        col.regions = "red",
        cex = 4,
        map.type = "OpenStreetMap",
        popup = TRUE)


###calculate collar time interval
# Check time intervals
dT <- list()
for(i in 2:nrow(deer.31)) {
  dT[[i]] <- difftime(deer.31$datetime[i], deer.31$datetime[i-1], units = "hours")
}

deer.31$dT <- c(round_any(unlist(dT), 0.5), NA)

# What are time intervals?
sort(unique(deer.31$dT))

##calculte timedifference summary
summary(deer.31$dT)


# convert data into a move object  for dBBMM calculation using Move package
# make sure you add in the correct CRS data, we will be using
# UTM data for dBBMM not lat/long data
move.obj <- move(x = deer.31$utm_easting, y = deer.31$utm_northing, proj = CRS("EPSG:32618"), 
                 time = as.POSIXct(deer.31$datetime))

# review the move object
move.obj

#set time step according to collar intervals
#first check the minimum time interval of the track, and if it is less than the collar time interval than 
#divide collar time interval by 15. (Default is null)
min(timeLag(x=move.obj,units="mins"))


#collar interval was 1 hr, so 60 min/15 = 4
time.step <- 4


# set the window and margin size (both should be odd)
ws <- 11 # minimum number of data points that makes the behavior relevant
mrg <- 3 #minimum number of data points necessary to ensure a behavioral state change

# Set the grid that the Utilisation Distribution will be calculated accross (dont use if you specify raster size)
# similar to what we had to do in the kernelUD function
#set_grid.ext <- 1.2
#set_dimsize <- 800

# Calculating the dBBMM 
dbbmm <- brownian.bridge.dyn(object = move.obj, # move object
                             location.error = set_loc.error, # locations error
                             margin = mrg, window.size = ws,  # window and margin
                             #ext = set_grid.ext, 
                             #dimSize = set_dimsize,  
                             raster = 40, 
                             time.step = time.step, 
                             verbose = F) 


##Calculates the dynamic brownian motion variance
VarDat <- data.frame(var=getMotionVariance(dbbmm), 
                     hour=hour(deer.31$datetime)) # important to use local time for interpretation


# Remove NA 
VarDat_clean <- na.omit(VarDat)

# Define function to remove outliers
remove_outliers <- function(x) {
  Q1 <- quantile(x, 0.25, na.rm = TRUE)  # First quartile
  Q3 <- quantile(x, 0.75, na.rm = TRUE)  # Third quartile
  IQR_value <- Q3 - Q1                   # Interquartile range
  x[x >= (Q1 - 1.5 * IQR_value) & x <= (Q3 + 1.5 * IQR_value)]  
}


# Apply outlier removal to 'var' column
VarDat_clean <- VarDat_clean %>%
  group_by(hour) %>%
  mutate(var = ifelse(var %in% remove_outliers(var), var, NA)) %>%
  ungroup() %>%
  na.omit()  # Remove new NAs after outlier filtering


# Create boxplot without NA and outliers
boxplot(VarDat_clean$var ~ VarDat_clean$hour, 
        xlab = "Hour of the day", 
        ylab = "Mean Brownian variance", 
        pch = "*", 
        col = "lightblue", 
        main = "Variance in Movement by Hour")


##Check the dBBMM raster
raster(dbbmm)
raster2contour(dbbmm)


# The dBBMM object is created as a raster, we will have to run the next few lines 
# of code to turn it into a UD object
dbbmm.sp <- as(dbbmm, "SpatialPixelsDataFrame")
dbbmm.sp.ud <- new("estUD", dbbmm.sp)
dbbmm.sp.ud@vol = FALSE
dbbmm.sp.ud@h$meth = "dBBMM"
dbbmm.ud <- getvolumeUD(dbbmm.sp.ud, standardize = TRUE) 
plot(dbbmm.ud)


# Create isopleth contours at 50%, 95% and 99% 
dBBMM.050 <- getverticeshr(dbbmm.ud, percent = 50, unin = "m", unout = "km2")
dBBMM.095 <- getverticeshr(dbbmm.ud, percent = 95, unin = "m", unout = "km2")
dBBMM.099 <- getverticeshr(dbbmm.ud, percent = 99, unin = "m", unout = "km2")


# Generate areas for each isopleth contour 
dBBMM.areas <- kernel.area(dbbmm.ud, percent = c(50,95,99),
                           unin = "m", unout = "km2")
dBBMM.areas


# Now we can map the ispopleths to see what the dBBMM created
mapview(dBBMM.099, col.regions = "light grey", map.type = "OpenStreetMap") + 
  mapview(dBBMM.095, col.regions = "grey") + 
  mapview(dBBMM.050, col.regions = "red") +
  mapview(deer31.latlong, alpha = 0.1, cex = 0.5)


#Export the dbbmm raster file
writeRaster(dbbmm, 'dbbmm_raster.tif')

#Export the contours to shape files
# First convert to sf objects
dBBMM.050_sf <- st_as_sf(dBBMM.050)
dBBMM.095_sf <- st_as_sf(dBBMM.095)
dBBMM.099_sf <- st_as_sf(dBBMM.099)

# Export as shapefiles
st_write(dBBMM.050_sf, "dbbmm_50.shp", delete_dsn = TRUE)
st_write(dBBMM.095_sf, "dbbmm_95.shp", delete_dsn = TRUE)
st_write(dBBMM.099_sf, "dbbmm_99.shp", delete_dsn = TRUE)


#### ~~~~~~~~~~~~~~~~~~~~~ AKDE ~~~~~~~~~~~~~~~~~~~~~~~####
## We will be using CTMM package 
deer <- read.csv("Movement characteristics_Deer.csv")


# Check the column names
colnames(deer)


# parse date and time and create time stamps
deer$datetime <- as.POSIXct(lubridate::mdy(deer$date_local) +
                              lubridate::hms(deer$study_local_timestamp))


## Create a numeric timestamp column
deer$t <- as.numeric(deer$datetime)


# select the required columns
deer <- deer[, c(23,6,7,16,17,24,14)] #timestamp,lon,lat,x,y,t,id


# creating a list
deer_list <- split(deer, f = deer$individual_local_identifier)

# converting the multiple animal data into telemetry format 
deer <- lapply(1:length(deer_list), function(x) ctmm:::as.telemetry(deer_list[[x]], 
        info=list(identity=names(deer_list)[x])))


# if single animal dataframe
#telemetry_obj <- as.telemetry(deer)

# Plot the telemetry object
# plot(telemetry_obj, col = "blue", pch = 16, main = "Animal GPS Locations")


####convert list of individual animal to data frame and variogram 
deer.31 <- deer[[1]]

####
class(deer.31)## should be telemetry class

##Visualize through the ctmm package 
plot(deer.31)
# ctmm treats movement data as a time-series spatial dataset rather than a 
# strict GIS format. Internally, ctmm does not change the actual coordinate system

# color by time
COL <- color(deer.31, by = 'time')
plot(deer.31, col=COL) ##use for dispersal/migration

# Plot the telemetry object using ggplot2 (Longitude as X, Latitude as Y)
ggplot(deer.31, aes(x = longitude, y = latitude)) +
  geom_path(aes(color = timestamp), size = 0.2) +  # Color movement path based on time
  geom_point(aes(color = timestamp), size = 0.2, alpha = 0.8) +  # Color points based on time
  scale_color_viridis(option = "plasma", direction = -1) +  # Use plasma color scale for contrast
  theme_minimal() + 
  ggtitle("Actual Deer Movement") +
  labs(color = "Timestamp")  


# Range residency assumption
level <- 0.95 # we want to display 95% confidence intervals
xlim <- c(0,1 %#% "day") # to create a window of one day

# Checking for the range residency assumption:
SVF <- variogram(deer.31)
par(mfrow = c(1,2))
plot(SVF, fraction = 0.5, level = level)
abline(v = 1, col = "red", lty = 2) # adding a line at 1 month
plot(SVF, xlim = xlim, level = level)
par(mfrow = c(1,1))

# things to look for
# * the asymptote (if any)
# * how long does it take to asymptote
# * initial curvature or initial linear? 

## Semivariofram plot for irregular animal data
#dt <- c(2,4,5,6,7) %#% "hour" # irregular hour sampling intervals
#deer.31_svf <- variogram(deer.31,dt=dt)
#plot(deer.31_svf,fraction=0.99,level=level)
#plot(deer.31_svf,level=level,xlim=xlim)
#title("Regular Time Intervals (1-hour)")


# Calculate an automated model guesstimate:
GUESS1 <- ctmm.guess(deer.31, interactive = FALSE)
summary(GUESS1)

# Model selection for ctmm (interactive mode)
ctmm.guess(deer.31)

# Run model (using both ML and REML)
model_ML <- ctmm.select(deer.31,GUESS1, trace=TRUE,cores=4, 
                        method = "ML", verbose = TRUE) #  method = "ML", "pHREML"
summary(model_ML)

##plot
plot(SVF, CTMM = model_ML[[1]],
     units = TRUE, fraction = 0.5, level = c(0.95, 0.50), 
     col = "black", col.CTMM = "red")


model_REML <- ctmm.select(deer.31, GUESS1, trace=TRUE,cores=4,
                           method = "REML", verbose = TRUE) 
summary(model_REML)


# best-fit model 
summary(model_ML[[1]]) 
summary(model_REML[[1]])


# Run AKDE model
AKDE_ML <- akde(deer.31, model_ML[[1]], debias = TRUE)
AKDE_pHREML <- akde(deer.31, model_REML[[1]], debias = TRUE)

summary(AKDE_ML, level.UD = 0.95)$CI # 95% home range area
summary(AKDE_pHREML, level.UD = 0.95)$CI

# Check for overestimation/underestimation
( 1 - summary(AKDE_ML)$CI[1,2] / summary(AKDE_pHREML)$CI[1,2] ) * 100 # ML underestimated by ~ 1%



## Piping a more simplistic way of akde model fitting
model_AKDE <- ctmm.select(deer.31,GUESS1,trace=TRUE,cores=4, 
                          verbose = TRUE)  #it will default to REML if no method is specified
summary(model_AKDE)

# Home range estimator (AKDE)
# Feeding a movement model into the home range estimator
akde_UD <- akde(deer.31, model_AKDE)

#AKDE estimate
summary(akde_UD)

# Plot AKDE result
plot(deer.31, UD = akde_UD)


# Conventional kde
m.iid <- ctmm.fit(deer.31) # IID
KDE <- akde(deer.31, m.iid)
summary(KDE)

# Creating an extent that includes both UDs at the 95% CI level:
newEXT <- extent(list(AKDE_pHREML, KDE))

# Plotting KDE and AKDE side-by-side:
par(mfrow = c(1,2))
plot(deer.31, UD = KDE, ext = newEXT)
title(expression("KDE"))
plot(deer.31, UD = AKDE_pHREML, ext = newEXT)
title(expression("AKDE"))
par(mfrow = c(1,1))

#### ~~~~~~~~~~~~~~~~  End  ~~~~~~~~~~~~~~~~~~~~####
