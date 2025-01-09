##################################################################
####Prepare natural habitat data for analysis  ################### 
##################################################################

#This script prepares the percentage natural habitat data for analysis

dataDir <- "0_data/"

outDir <- "4_MapSPAMModels/4.3_PerNat/"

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
#CROPLAND
cropland_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_crop/CRP_2005/CRP_1km_2005_0ice.bil")
cropland_per <- raster(cropland_per_path)
#NATURAL HABITAT
primVeg_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_pri/PRI_2005/PRI_1km_2005_0ice.bil")
primVeg_per <- raster(primVeg_per_path)
secVeg_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_sec/SEC_2005/SEC_1km_2005_0ice.bil")
secVeg_per <- raster(secVeg_per_path)

#reproject
cropland_per_reproj <- projectRaster(cropland_per, crs = MyCRS)
primVeg_per_reproj <- projectRaster(primVeg_per, crs = MyCRS)
secVeg_per_reproj <- projectRaster(secVeg_per, crs = MyCRS)


#resample to EarthStat

cropland_per_resampled<-resample(x = cropland_per_reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear")
area_cropland <- 8.040*10.600*100*cropland_per_resampled
writeRaster(area_cropland, filename = paste0(outDir, "/area_cropland.tif"), overwrite=TRUE)
#out_file <- paste0(outDir, "/primVeg_per_resampled.tif")
primVeg_per_resampled<-resample(x = primVeg_per_reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear")
#out_file <- paste0(outDir, "/secVeg_per_resampled.tif")
secVeg_per_resampled<-resample(x = secVeg_per_reproj, y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear")

#percentage natural vegetation
per_nat_resampled <- primVeg_per_resampled + secVeg_per_resampled
writeRaster(per_nat_resampled, filename = paste0(outDir, "per_nat_resampled.tif"), overwrite=TRUE)
#calculate average natural habitat in buffer
per_nat3x3<-focal(per_nat_resampled, w = filter3x3, na.rm = TRUE)
#calculate difference betwen buffer and the focal cell
per_nat3x3_diff<-per_nat3x3 - per_nat_resampled
#save the buffer difference file
writeRaster(per_nat3x3_diff, filename = paste0(outDir, "/per_nat3x3_diff.tif"), overwrite=TRUE)

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
