##########################################################
####Calculate MapSPAM agricultural areas  ################### 
##########################################################

#This script calculates MapSPAM total agricultural areas


dataDir2000 <- "0_data/MapSPAM/2000/dataverse_files/Physical area in GeoTIFF format/"
dataDir2005 <- "0_data/MapSPAM/2005/dataverse_files/Physical area in GeoTIFF format/"
dataDir2010 <- "0_data/MapSPAM/2010/dataverse_files/Physical area in GeoTIFF format/"

outDir_MapSPAMModels <- "4_MapSPAMModels/"
outDir <- "4_MapSPAMModels/4.1_MapSPAMareas/"

if(!dir.exists(outDir_MapSPAMModels)) dir.create(outDir_MapSPAMModels)
if(!dir.exists(outDir)) dir.create(outDir)

#Load libraries
library(raster)
library(sp)
library(rgdal)

#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

area2000_files <- list.files(dataDir2000, pattern = ".tif$", full.names = TRUE)
f2000 <- area2000_files[grep("_A.tif$", area2000_files)]
r2000 <- sapply(f2000, raster)
r2000_reproj <- brick(lapply(X = r2000, FUN = function(X) projectRaster(X,  crs = MyCRS, method = "bilinear")))
total_agr_areas2000<-calc(r2000_reproj, sum)
writeRaster(total_agr_areas2000, filename = paste0(outDir, "total_agr_areas2000.tif"), format = "GTiff", overwrite = TRUE)

area2005_files <- list.files(dataDir2005, pattern = ".tif$", full.names = TRUE)
f2005 <- area2005_files[grep("_A.tif$", area2005_files)]
r2005 <- sapply(f2005, raster)
r2005 <- lapply(X = r2005, FUN = function(X) resample(X, r2000[[1]], method = "bilinear")) #I need to do this operation because the extent of 2005 files is weird and leads to warnings
r2005_reproj <- brick(lapply(X = r2005, FUN = function(X) projectRaster(X,  crs = MyCRS, method = "bilinear")))
total_agr_areas2005<-calc(r2005_reproj, sum)
writeRaster(total_agr_areas2005, filename = paste0(outDir, "total_agr_areas2005.tif"), format = "GTiff", overwrite = TRUE)


area2010_files <- list.files(dataDir2010, pattern = ".tif$", full.names = TRUE)
f2010 <- area2010_files[grep("_A.tif$", area2010_files)]
r2010 <- sapply(f2010, raster)
r2010_reproj <- brick(lapply(X = r2010, FUN = function(X) projectRaster(X,  crs = MyCRS, method = "bilinear")))
total_agr_areas2010<-calc(r2010_reproj, sum)
writeRaster(total_agr_areas2010, filename = paste0(outDir, "total_agr_areas2010.tif"), format = "GTiff", overwrite = TRUE)

