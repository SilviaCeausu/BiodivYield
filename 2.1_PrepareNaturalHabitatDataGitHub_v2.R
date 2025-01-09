##########################################################
####Prepare natural habitat data for analysis  ################### 
##########################################################

#This script prepares the percentage natural habitat data for analysis

dataDir <- "0_data/"


outDir_NonCropModels <- "2_NonCropModels/"
outDir <- "2_NonCropModels/2.1_NaturalHabitat/"

if(!dir.exists(outDir_NonCropModels)) dir.create(outDir_NonCropModels)
if(!dir.exists(outDir)) dir.create(outDir)


#Load libraries
library(raster)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)


#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"


#################################
#################################
#################################
#NATURAL HABITAT
#NATURAL HABITAT
primVeg_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_pri/PRI_2005/PRI_1km_2005_0ice.bil")
primVeg_per <- raster(primVeg_per_path)
secVeg_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_sec/SEC_2005/SEC_1km_2005_0ice.bil")
secVeg_per <- raster(secVeg_per_path)

#reproject
primVeg_per_reproj <- projectRaster(primVeg_per, crs = MyCRS)
secVeg_per_reproj <- projectRaster(secVeg_per, crs = MyCRS)


#percentage natural vegetation
per_nat <- primVeg_per_reproj + secVeg_per_reproj
writeRaster(per_nat, filename = paste0(outDir, "per_nat.tif"), overwrite=TRUE)

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
