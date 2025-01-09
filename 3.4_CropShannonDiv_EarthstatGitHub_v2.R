###################################################################################################################
####Calculate crop diversity (Shannon diversity metric) and area fractions for the focal crops  ################### 
###################################################################################################################

#This script calculates Shannon diversity based on the EarthStat crop data
#This script also calculates area fractions out of total farmland for our focal crops to weight data points in the statistical models
#We use EarthStat crop data as MapSPAM has data for a lower number of crops. 
rm(list = ls())
gc()

dataDir <- "0_data/EarthStat/"

outDir <- "3_EarthStatModels/3.4_CropsShannonDiversity/"
#I add the EarthStat outDir here to save the area fraction files
outDir_EarthStat <- "3_EarthStatModels/3.1_EarthStat/"

if(!dir.exists(outDir)) dir.create(outDir)

library(raster)
library(rgdal)
library(scales)


sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)


#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#list the EarthStat directories. Each crop has its own folder with all the data
dirs <- list.dirs(dataDir, full.names = TRUE, recursive = FALSE)
#create names of the crops in the dataset to be applied to the lists create below
f.names <- unname(sapply(dirs, function(X) {substr(X, start = 19, stop = nchar(X))}))

#create a list of area files
area.files <- vector("list", length= length(dirs))

for(i in 1:length(dirs)){
  myFiles<-list.files(dirs[i], full.names = TRUE)
  area.f <- raster(myFiles[grep("_HarvestedAreaHectares.tif$", myFiles)])
  area.files[[i]] <- projectRaster(area.f, crs = MyCRS)
}


#create a list of area data quality files

data.quality.files <- vector("list", length= length(dirs))

for(i in 1:length(dirs)){
  myFiles<-list.files(dirs[i], full.names = TRUE)
  data.qual.f <- raster(myFiles[grep("_DataQuality_HarvestedArea.tif$", myFiles)])
  data.quality.files[[i]] <- projectRaster(data.qual.f, crs = MyCRS)
}


#We keep from the data on crop areas only those pixels for which we have a confidence of 0.75 or 1 (highest two levels of confidence)
qual.controlled.areas<-vector("list", length= length(dirs)) 

for(i in 1:length(area.files)){
  qual.controlled.areas[[i]]<-overlay(area.files[[i]], data.quality.files[[i]], 
                         fun = function(x, y) ifelse(y>0.5, x, NA))
  print(i)
}
names(qual.controlled.areas) <- f.names
#we remove the larger objects to make space for the next operations
rm(area.files, data.quality.files)
gc()

#we transform the data in a stack to be able to apply stackApply functions
qual.controlled.areas <- stack(qual.controlled.areas)
#we calculate the sum of all crop areas for each pixels. This is needed to divide crop areas by the sum such that crop areas add up to 1 in each pixel
areas_sum <- stackApply(x = qual.controlled.areas, na.rm = TRUE, indices = rep(1, nlayers(qual.controlled.areas)), fun = sum)
#We scale crop areas to add up to 1 in each pixel. 
crop_areas_scaled<-overlay(x = qual.controlled.areas, y = areas_sum, fun = function(x, y) {x/y})
names(crop_areas_scaled) <- f.names

############################
############################
############################
#we save the scaled crop areas/area fractions (fractions of cropland out of total agricultural land for all crops) for our focal crops to weigh data points within models
crops<-c("maize", "soybean", "wheat", "rice")
sapply(crops, FUN = function(x) writeRaster(crop_areas_scaled[[grep(paste0("^", x, "$"), names(crop_areas_scaled))]], filename = paste0(outDir_EarthStat, x, "_AreaFractions.tif"), format="GTiff", overwrite = TRUE))
############################
############################
############################

#We create a layer that allows us to make sure that areas without any crop production are NA in the final output
test<-overlay(x = crop_areas_scaled, fun = function(x) ifelse(all(is.na(x)), NA, 0))

#We calculate the first step for Shannon diversity metric
#crop_areasH <- stackApply(x = crop_areas_scaled, na.rm = TRUE, indices = 1:nlayers(crop_areas_scaled), fun = function(x, na.rm = na.rm) {x * log(x)})
#the stackApply implementation is taking a very long time. I implement this step with the data transformed into a list, which for some reason, is quicker.  

crop_areasH<-vector("list", length= nlayers(crop_areas_scaled))
for(i in 1: nlayers(crop_areas_scaled)){
  crop_areasH[[i]]<-calc(crop_areas_scaled[[i]], na.rm = TRUE, fun = function(x, na.rm = na.rm) {x * log(x)})
  print(names(crop_areas_scaled[[i]]))
}

#Second step of Shannon - sum the products. 
crop_areasH<-stack(crop_areasH)
crop_divH <- stackApply(x = crop_areasH, na.rm = TRUE, indices = rep(1, nlayers(crop_areasH)), fun = sum)
crop_divH <- crop_divH * (-1)

#Apply the test to ensure that areas without any crop production are NA in the final output
crop_divH <- overlay(x = crop_divH, y = test, fun = function(x,y) {ifelse(is.na(y), NA, x)})

#write the final output
writeRaster(crop_divH, filename = paste0(outDir, "CropShannon.tif"), overwrite=TRUE)


t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
