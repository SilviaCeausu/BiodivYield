##########################################################
####    BIOME LAYER FOR PROJECTIONS    ################### 
##########################################################

#This script creates the data frames that will be used for the projections of the statistical models based on the EarthStat and MapSPAM data

dataDir <- "0_data/"

outDir <- "4_MapSPAMModels/4.9_biome2groups/"

if(!dir.exists(outDir)) dir.create(outDir)


library(raster)
library(sp)
library(rgdal)
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)

#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

modelR <- extent(raster(paste0(dataDir, "MapSPAM/2000/dataverse_files/Yield in GeoTIFF format/spam2000v3.0.7_global_yield.geotiff/spam2000V3r107_global_Y_MAIZ_A.tif")))

biomeR <- raster(modelR, vals = 1)

biomeDF <- as.data.frame(biomeR, na.rm = TRUE, xy = TRUE)
biomeDF$layer <- as.factor(ifelse(abs(biomeDF$y) <= 23.5, 1, 2)) # 1- tropical, 2- non-tropical

biomeRcorrected <- rasterFromXYZ(xyz = data.frame(x = biomeDF$x, y = biomeDF$y, z = biomeDF$layer),
                                 crs = "+proj=longlat +datum=WGS84 +no_defs")

biomeRcorrectedReproj <- projectRaster(biomeRcorrected, crs = MyCRS, method = "ngb")

biomeRcorrectedReprojResampled <-resample(x = biomeRcorrectedReproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "ngb", filename = paste0(outDir, "biome2groups.tif"), overwrite=TRUE)




