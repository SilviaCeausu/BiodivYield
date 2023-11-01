##########################################################
####Prepare EarthStat data for analysis  ################### 
##########################################################

#This script prepares the EarthStat data for analysis

dataDir <- "0_data/EarthStat"

outDir_MapSPAMModels <- "4_MapSPAMModels/"
outDir <- "4_MapSPAMModels/4.8_Earthstat/"


if(!dir.exists(outDir_EarthStatModels)) dir.create(outDir_EarthStatModels)
if(!dir.exists(outDir)) dir.create(outDir)

#Load libraries
library(raster)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)


#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#create weighted matrix to calculate average yield and natural vegetation around the focal pixel
filter3x3<-matrix(c(1/8, 1/8, 1/8, 1/8, 0, 1/8, 1/8, 1/8, 1/8), nrow = 3)

#################################
#################################
#################################
#EARTHSTAT
#first, calculate the total agricultural area in each pixel based on high-quality information

#list the EarthStat directories. Each crop has its own folder with all the data
dirs <- list.dirs(dataDir, full.names = TRUE, recursive = FALSE)

#create a list of area files
area.files <- vector("list", length= length(dirs))

for(i in 1:length(dirs)){
  myFiles<-list.files(dirs[i], full.names = TRUE)
  area.f <- raster(myFiles[grep("_HarvestedAreaHectares.tif$", myFiles)])
  area.reproj <- projectRaster(area.f, crs = MyCRS)
  area.files[i] <- resample(x = area.reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear")
}

#create a list of area data quality files
# 
# data.quality.files <- vector("list", length= length(dirs))
# 
# for(i in 1:length(dirs)){
#   myFiles<-list.files(dirs[i], full.names = TRUE)
#   data.qual.f <- raster(myFiles[grep("_DataQuality_HarvestedArea.tif$", myFiles)])
#   data.quality.files[i] <- projectRaster(data.qual.f, crs = MyCRS)
# }
# 
# 
# #We keep from the data on crop areas only those pixels for which we have a confidence of 0.75 or 1 (highest two levels of confidence)
# qual.controlled.areas<-vector("list", length= length(dirs)) 
# 
# for(i in 1:length(area.files)){
#   qual.controlled.areas[i]<-overlay(area.files[[i]], data.quality.files[[i]], 
#                                     fun = function(x, y) ifelse(y>0.5, x, NA))
#   print(i)
# }

#we transform the data in a stack to be able to apply stackApply functions
#qual.controlled.areas <- stack(qual.controlled.areas)
areas <- stack(area.files)
#we calculate the sum of all crop areas for each pixels. This is needed to divide crop areas by the sum such that crop areas add up to 1 in each pixel
#areas_sum <- stackApply(x = qual.controlled.areas, na.rm = TRUE, indices = rep(1, nlayers(qual.controlled.areas)), fun = sum)
areas_sum <- stackApply(x = areas, na.rm = TRUE, indices = rep(1, nlayers(areas)), fun = sum)
writeRaster(areas_sum, filename = paste0(outDir, "/", "TotalAgriculturalAreasHa.tif"), overwrite = TRUE)

############################################
############################################
############################################
#Now we prepare the files for the four crops

crops<-c("maize", "soybean", "wheat", "rice")

for (crop in crops){
  print(crop)
  #list the directories in the EarthStat data directory
  dirs <- list.dirs(dataDir, full.names = TRUE, recursive = FALSE)
  #list the files in the directory associated with the crop of interest
  files <- list.files(dirs[grep(paste0("/", crop, "$"), dirs)], full.names = TRUE)
  #YIELD
  #identify the yield file name
  yield_path <-files[grep(paste0(crop, "_YieldPerHectare.tif$"), files)]
  #create the yield file, reproject, scale and log it
  yield <- raster(yield_path)
  yield[is.nan(yield) | yield == 0 | yield < 0] <- NA #I am transforming in NA all potential values that would be problematic in the analysis
  yield_reproj <- projectRaster(yield, crs = MyCRS)
  out_file <- paste0(outDir, "/", crop, "_YieldPerHectare.tif")
  yield_resampled <- resample(x = yield_reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  #HARVESTED AREA HECTARES
  #identify the respective file name
  area_ha_path <-files[grep(paste0(crop, "_HarvestedAreaHectares.tif$"), files)]
  #create the respective file, reproject it
  area_ha <- raster(area_ha_path)
  area_ha_reproj <- projectRaster(area_ha, crs = MyCRS)
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaHectares.tif")
  area_ha_resampled <- resample(x = area_ha_reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite = TRUE)
  #calculate the area fraction of each crop out of total agricultural area
  fractions_relative <- area_ha_resampled/areas_sum
  writeRaster(fractions_relative, filename = paste0(outDir, "/", crop, "_relativeFractions.tif"), overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  #HARVESTED AREA FRACTION
  #identify the respective file name
  area_frac_path <-files[grep(paste0(crop, "_HarvestedAreaFraction.tif$"), files)]
  #create the respective file, reproject it
  area_frac <- raster(area_frac_path)
  area_frac_reproj <- projectRaster(area_frac, crs = MyCRS)
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaFraction.tif")
  area_frac_resampled <- resample(x = area_frac_reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  #DATA QUALITY YIELD
  #identify the respective file name
  data_qual_path <-files[grep(paste0(crop, "_DataQuality_Yield.tif$"), files)]
  #create the respective file, reproject it
  data_qual <- raster(data_qual_path)
  data_qual_reproj <- projectRaster(data_qual, crs = MyCRS)
  out_file <- paste0(outDir, "/", crop, "_DataQuality_Yield.tif")
  data_qual_resampled <- resample(x = data_qual_reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "ngb", filename = out_file, overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  #DATA QUALITY AREAS - not needed
  #identify the respective file name
  #data_qualArea_path <-files[grep(paste0(crop, "_DataQuality_HarvestedArea.tif$"), files)]
  #create the respective file, reproject it
  #data_qualArea <- raster(data_qualArea_path)
  #out_file <- paste0(outDir, "/", crop, "_DataQuality_HarvestedArea.tif")
  #data_qualArea_reproj <- projectRaster(data_qualArea, crs = MyCRS, filename = out_file)
  ##################################
  ##################################
  ##################################
  ##YIELD BUFFER
  #extract the average yield in the buffer
  yield_buffer3x3<-focal(yield_resampled, w = filter3x3, na.rm = TRUE)
  #calculate the difference between the buffer and the focal cell
  yield_buffer3x3_diff<-yield_buffer3x3 - yield_reproj
  out_file <- paste0(outDir, "/", crop, "_yield_buffer3x3_diff.tif")
  writeRaster(yield_buffer3x3_diff, filename = out_file, overwrite=TRUE)
} 




t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
