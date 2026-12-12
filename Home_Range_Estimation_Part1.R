# Load required packages
library(adehabitatHR)
library(move)
library(ctmm)
library(terra)
library(sf)
library(sp)
library(dplyr)
library(lubridate)
library(ggplot2)
library(mapview)
library(leaflet)
library(plyr)
library(tidyr)

## ENST689Q-0101: Spatial Ecology Class, ENST, University of Maryland, 2025
## Instructor: Zehidul Hussain

#Load deer data
setwd("C:/Users/student/Desktop/working folder/UMD/Teaching/Home Range Analysis")
deer <- read.csv("Movement characteristics_Deer.csv")

head(deer)

deer <- deer %>%
  mutate(datetime = as.POSIXct(mdy(date_local) + hms(study_local_timestamp))) %>%
  select(utm_easting, utm_northing, datetime, individual_local_identifier) %>%
  filter(!is.na(datetime))


# add the CRS projection to the deer data and create a spatial object
sp.UTM <- SpatialPoints(cbind(deer$utm_easting, deer$utm_northing), #x = utm_easting; y=utm_northing
                        proj4string = CRS("EPSG:32618")) # UTM zone

# Reproject the spatial object to latlong to view in mapview
sp.latlong <- spTransform(sp.UTM,
                          CRS("EPSG:4326")) #WGS 84 Lat/Lon 


## if coordinates are in Latitude and Longitude
#sp.latlong <- SpatialPointsDataFrame(
# coords = deer[, c("Longitude", "Latitude")],
# data = deer,
# proj4string = CRS("+init=epsg:4326")) # WGS 84


# Reproject the coordinates to a UTM projection 
#sp.UTM <- spTransform(sp.latlong, CRS("EPSG:32618"))


mapview(sp.latlong ,
        col.regions = "red",
        cex = 2,
        map.type = "OpenStreetMap",
        popup = TRUE)


############################### Home Range Estimation #########################

# Filter the individual required for home range estimation 
deer.31 <- deer %>%
  filter(individual_local_identifier == "31")


deer31.UTM <- SpatialPoints(cbind(deer.31$utm_easting, deer.31$utm_northing), 
                        proj4string = CRS("EPSG:32618")) 

# Reproject the spatial object to latlong
deer31.latlong <- spTransform(deer31.UTM,
                          CRS("EPSG:4326")) 

mapview(deer31.latlong,
        col.regions = "red",
        cex = 3,
        map.type = "OpenStreetMap",
        popup = TRUE)

#### ~~~~~~~~~~~~~~~~~~~ Minimum Convex Polygon (MCP) ~~~~~~~~~~~~~~~~~~~~~####

# Usually when representing the general home range of a species, 
# weather it be for land conservation or species monitoring purposes, 
# we use Minimum Convex Polygons (MCP) for our movement deer

# using the adehabitatHR package, we will make an MCP for our animal
# and make the total homerange area output in km squared for the units
mcp50 <- mcp(deer31.UTM , percent = 50, unin = "m", unout = "km2") # 50% isopleth contour represents the "core area" 
mcp95 <- mcp(deer31.UTM , percent = 95, unin = "m", unout = "km2") # 95% isopleth contour represents the "home range"
mcp99 <- mcp(deer31.UTM , percent = 99, unin = "m", unout = "km2") # 99% isopleth contour represents the "total range"
?mcp

##Save the contours into shape file in a single code
st_write(st_as_sf(mcp50), "deer31_mcp50.shp", delete_dsn = TRUE)
st_write(st_as_sf(mcp95), "deer31_mcp95.shp", delete_dsn = TRUE)
st_write(st_as_sf(mcp99), "deer31_mcp99.shp", delete_dsn = TRUE)#Area


# Check the area calculated
mcp50
mcp95
mcp99


# Visualize MCPs (50%, 95%, 99%) together with the location points
mapview(mcp99, col.regions = "grey", alpha.region = 0.2, map.type = "OpenStreetMap") + 
  mapview(mcp95, col.regions = "blue", alpha.region = 0.3) + 
  mapview(mcp50, col.regions = "red", alpha.region = 0.4) + 
  mapview(deer31.latlong, col.regions = "black", cex = 0.5, alpha = 0.5)



#### ~~~~~~~~~~~~~~~~~  MCP for Multiple Animals ~~~~~~~~~~~~~~~~~~~~~~~ ####

# Split the data by individual
deer_split <- split(deer, deer$individual_local_identifier)

# Create an empty list to store MCP results
mcp_results <- list()

# Loop through each individual
for (id in names(deer_split)) {
  
  deer_individual <- deer_split[[id]]
  
  # Create spatial object
  deer_UTM <- SpatialPointsDataFrame(coords = cbind(deer_individual$utm_easting, deer_individual$utm_northing),
                                     data = deer_individual,
                                     proj4string = CRS("+init=epsg:32618"))
  
  # Calculate MCP for different percentages
  mcp_50 <- mcp(deer_UTM, percent = 50, unin = "m", unout = "km2")
  mcp_95 <- mcp(deer_UTM, percent = 95, unin = "m", unout = "km2")
  mcp_99 <- mcp(deer_UTM, percent = 99, unin = "m", unout = "km2")
  
  # Store the MCPs
  mcp_results[[id]] <- list(
    mcp_50 = mcp_50,
    mcp_95 = mcp_95,
    mcp_99 = mcp_99
  )
}


# Results for a specific individual MCP 95% 
mcp_results[["31"]]$mcp_95


# Save MCP 95% for all individuals as shape files
for (id in names(mcp_results)) {
  mcp_sf <- st_as_sf(mcp_results[[id]]$mcp_95)
  st_write(mcp_sf, paste0("mcp_", id, "_95.shp")) #change to _50.shp to save for mcp 50%
}

# Create MCP summary table
mcp_summary <- do.call(rbind, lapply(names(mcp_results), function(id) {
  mcp_50_area <- mcp_results[[id]]$mcp_50@data$area
  mcp_95_area <- mcp_results[[id]]$mcp_95@data$area
  mcp_99_area <- mcp_results[[id]]$mcp_99@data$area
  
  data.frame(
    id = id,
    mcp_50 = mcp_50_area,
    mcp_95 = mcp_95_area,
    mcp_99 = mcp_99_area
  )
}))



# Print the summary table
print(mcp_summary)


####~~~~~~~~~~~~~~~~~~~~~~~ Kernel Density Estimation (KDE)  ~~~~~~~~~~~~~~~~~~~~~~~~~####

# There are several options available for KDE called "smoothing factors", 
# however the most commonly used are href, Least Squared Cross Valideerion (LSCV), 
# and manual plugin for the smoothing value. 

# First we will create KDE with smoothing factor href at 99%, 95%, 
# and 50% isopleth contours using kernelUD() and getverticeshr()
Khref <- kernelUD(deer31.UTM, h = 'href', grid = 800, extent = 2.2)


#Generate contours
Khref50 <- getverticeshr(Khref, 50, unin = "m", unout = "km2")
Khref95 <- getverticeshr(Khref, 95, unin = "m", unout = "km2")
Khref99 <- getverticeshr(Khref, 99, unin = "m", unout = "km2")

# Areas of each contours
kernelareashref <- kernel.area(Khref, percent = c(50,95,99), 
                               unin = "m", unout = "km2")

#Check the area estimate
kernelareashref

# Visualize the kernel map
mapview(Khref99) + mapview(Khref95) + mapview(Khref50) + 
  mapview(deer31.latlong, col.regions = "black", cex = 0.5, alpha = 0.5)

# Now we will create KDE with smoothing factor LSCV 
# This estimator is typically meant for VHF telemetry data and not for
# GPS telemetry data
KLSCV <- kernelUD(deer31.UTM, h = 'LSCV', grid = 800, extent = 2.2)

#Generate contours
KLSCV50 <- getverticeshr(KLSCV, 50, unin = "m", unout = "km2")
KLSCV95 <- getverticeshr(KLSCV, 95, unin = "m", unout = "km2")
KLSCV99 <- getverticeshr(KLSCV, 99, unin = "m", unout = "km2")

# Get the areas of each
kernel.areasLSCV <- kernel.area(KLSCV, percent = c(50,95,99), 
                                unin = "m", unout = "km2")

#Check the area estimate
kernel.areasLSCV

# Next, KDE with a manual smoothing factor of 100 at 99%, 95%, and 50% 
# isopleth contours using kernelUD() and getverticeshr()
Kh100 <- kernelUD(deer31.UTM, h = 100, grid = 800, extent =2.2)
Kh10050 <- getverticeshr(Kh100, 50, unin = "m", unout = "km2")
Kh10095 <- getverticeshr(Kh100, 95, unin = "m", unout = "km2")
Kh10099 <- getverticeshr(Kh100, 99, unin = "m", unout = "km2")

# get the areas of each contour
kernel.areash100 <- kernel.area(Kh100, percent = c(50,95,99), 
                                unin = "m", unout = "km2")

#Check the area estimate
kernel.areash100

# lets map each of our isopleth contours, and see how much of a difference
# there is between their Utilization Distribution estimates.

# check Khref - wide expansion 
mapview(Khref99, col.regions = "light grey", map.type = "OpenStreetMap") + 
  mapview(Khref95, col.regions = "grey") + 
  mapview(Khref50, col.regions = "red") +
  mapview(deer31.latlong, alpha = 0.1, cex = 0.5)

# check KLSCV - tight constrained range of point probability
mapview(KLSCV99, col.regions = "light grey", map.type = "OpenStreetMap") + 
  mapview(KLSCV95, col.regions = "grey") + 
  mapview(KLSCV50, col.regions = "red") +
  mapview(deer31.latlong, alpha = 0.1, cex = 0.5)

# check Kh100 - Slighly more representative
mapview(Kh10099, col.regions = "light grey", map.type = "OpenStreetMap") + 
  mapview(Kh10095, col.regions = "grey") + 
  mapview(Kh10050, col.regions = "red") +
  mapview(deer31.latlong, alpha = 0.1, cex = 0.5)


#Save your best kernel UD
# Convert kernelUD object to raster
kh100_raster <- raster(Kh100)
plot(kh100_raster)

# Save raster as GeoTIFF
writeRaster(kh100_raster, filename = "kde_href_ud.tif", overwrite = TRUE)

#Export the KDE contours (isopleths) as shapefiles
#Convert to sf objects
Kh10050_sf <- st_as_sf(Kh10050)
Kh10095_sf <- st_as_sf(Kh10095)
Kh10099_sf <- st_as_sf(Kh10099)

# Export as shapefiles
st_write(Kh10050_sf, "kde_kh100_50.shp", delete_dsn = TRUE)
st_write(Kh10095_sf, "kde_kh100_95.shp", delete_dsn = TRUE)
st_write(Kh10099_sf, "kde_kh100_99.shp", delete_dsn = TRUE)



###~~~~~~~~~~~~~~~~~~~~~~~~~~   KDE for Multiple Animals   ~~~~~~~~~~~~~~~~~~~~~~~~~~ ####

# Create empty list
kde_results <- list()  

# Looping for multiple individuals
for (id in names(deer_split)) {
  
  deer_individual <- deer_split[[id]]
  
  # Skip if too few points
  if (nrow(deer_individual) < 5) {
    warning(paste("Skipping", id, "due to too few points"))
    next
  }
  
  # Create spatial object
  deer_UTM <- SpatialPointsDataFrame(coords = cbind(deer_individual$utm_easting, deer_individual$utm_northing),
                                     data = deer_individual,
                                     proj4string = CRS("+init=epsg:32618"))
  
  # Kernel Density Estimation
  kde <- kernelUD(deer_UTM, h = 100, grid = 800, extent = 2.2) # methods href, LSCV, manual smoothing factor
  
  # Extract contours
  kde_50 <- getverticeshr(kde, 50, unin = "m", unout = "km2")
  kde_95 <- getverticeshr(kde, 95, unin = "m", unout = "km2")
  kde_99 <- getverticeshr(kde, 99, unin = "m", unout = "km2")
  
  # Estimate areas
  kernel_areas <- kernel.area(kde, percent = c(50, 95, 99), unin = "m", unout = "km2")
  
  # Store in list
  kde_results[[id]] <- list(
    kde_obj = kde,
    kde_50 = kde_50,
    kde_95 = kde_95,
    kde_99 = kde_99,
    areas = kernel_areas
  )
}


# Check KDE  
kde_results[["31"]]$areas

# Plot KDE utilization distribution
# Create custom color ramp where the first color is white
my_colors <- colorRampPalette(c("white", "yellow", "orange", "red", "darkred"))
plot(kde_results[["31"]]$kde_obj,
     col = my_colors(100),
     axes = FALSE, 
     box = FALSE)

# Add the 95% contour on top
plot(kde_results[["31"]]$kde_95, add = TRUE, border = "black", lwd = 2)


# All KDE areas in a summary table
kde_summary <- do.call(rbind, lapply(names(kde_results), function(id) {
  areas <- kde_results[[id]]$areas
  data.frame(
    id = id,
    area_50 = areas[1],
    area_95 = areas[2],
    area_99 = areas[3]
  )
}))

print(kde_summary)


###Compare the home range estimated visually of multiple animal

# Reformat mcp areas
mcp_table <- mcp_summary %>%
  pivot_longer(cols = starts_with("mcp_"), names_to = "method", values_to = "area_km2") %>%
  mutate(method = gsub("mcp_", "MCP ", method))  # Rename for clarity

# Reformat kde areas
kde_table <- kde_summary %>%
  pivot_longer(cols = starts_with("area_"), names_to = "method", values_to = "area_km2") %>%
  mutate(method = gsub("area_", "KDE ", method))  # Rename for clarity

# Combine MCP and KDE summaries
homerange_table <- bind_rows(mcp_table, kde_table)


#Plot 
ggplot(homerange_table, aes(x = id, y = area_km2, fill = method)) +
  geom_bar(stat = "identity", position = "dodge") +  # Side-by-side bars
  scale_fill_manual(values = c("MCP 50" = "black", "MCP 95" = "steelblue",
                               "MCP 99" = "lightblue", "KDE 50" = "red",
                               "KDE 95" = "lightgray", "KDE 99" = "salmon")) +
  labs(title = "Comparison of MCP and KDE Home Ranges",
       x = "Individual ID",
       y = "Home Range Area (km²)",
       fill = "Method") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



#####~~~~~~~~~~~~~~~~~~~~ Local Convex Hull (LoCoH) ~~~~~~~~~~~~~~~~~~~~~#####

## Load the data (from AdehabitatHR)
data(puechabonsp) 

## The relocations:
locs <- puechabonsp$relocs
locsdf <- as.data.frame(locs)
head(locsdf)

## Shows the relocations
plot(locs, col=as.numeric(locsdf[,1]))

## Examine the changes in home-range size for various values of k
ar <- LoCoH.k.area(locs[,1], k=c(8:13)) ## k= 12 seems to be a good choice (rough asymptote for all animals)


## the k-LoCoH method:
nn <- LoCoH.k(locs[,1], k=12)

## Plotting the results
plot(nn, border=NA)

## the object nn is a list of objects of class
## SpatialPolygonsDataFrame
length(nn)
names(nn)
class(nn[[1]])

## shows the content of the object for the first animal
as.data.frame(nn[[1]])
## The 95% home range is the smallest area for which the
## proportion of relocations included is larger or equal
## to 95% In this case, it is the 22th row of the
## SpatialPolygonsDataFrame.
## The area covered by the home range is for this first animal
## equal to 22.87 ha.

# Calculate area (in square meters) for the 95% home range
area_95 <- as.numeric(nn[[1]]@polygons[[22]]@area)  # 95% area for the first animal
area_95 # area in square meters

# Convert square meters to square km
area_95_km2 <- area_95 / 1000000  

#####~~~~~~~~~~~~~~~~~~~~~~~~END~~~~~~~~~~~~~~~~~~~~~~~#####





