###################################################################################################################
####Calculate crop diversity (Shannon diversity metric) and area fractions for the focal crops  ################### 
###################################################################################################################

#This script tales the Shannon diversity based on the EarthStat crop data and resamples it to the MapSPAM data and prepares it for use in the MapSPAM models

dataDir <- "3_EarthStatModels/3.4_CropsShannonDiversity/"

outDir <- "4_MapSPAMModels/4.5_CropsShannonDiversity/"


if(!dir.exists(outDir)) dir.create(outDir)

library(raster)
library(rgdal)
library(scales)


sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)


#load the Shannon diversity data from the Earthstat directory
crop_divH <- raster(paste0(dataDir, "CropShannon.tif"))
#resample for the MapSPAM data
crop_divH_resampled<-resample(x = crop_divH, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear", filename = paste0(outDir, "CropShannon.tif"), overwrite=TRUE)


t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
