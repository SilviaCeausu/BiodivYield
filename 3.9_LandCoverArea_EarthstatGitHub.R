##########################################################
####Prepare cropland area for analysis  ################### 
##########################################################

#This script prepares the human occupation data for analysis

dataDir <- "0_data/"

outDir_EarthStatModels <- "3_EarthStatModels/"
outDir <- "3_EarthStatModels/3.9_CroplandArea/"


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
#CROPLAND PERCENTAGE BASED ON HOSKINS
cropland_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_crop/CRP_2005/CRP_1km_2005_0ice.bil")
cropland_per <- raster(cropland_per_path)
primVeg_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_pri/PRI_2005/PRI_1km_2005_0ice.bil")
primVeg_per <- raster(primVeg_per_path)
#reproject
cropland_per_reproj <- projectRaster(cropland_per, crs = MyCRS)
primVeg_per_reproj <- projectRaster(primVeg_per, crs = MyCRS)
#resample to EarthStat
out_file <- paste0(outDir, "/cropland_per_resampled.tif")
cropland_per_resampled<-resample(x = cropland_per_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
out_file <- paste0(outDir, "/primVeg_per_resampled.tif")
primVeg_per_resampled<-resample(x = primVeg_per_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
#calculate the cropland area in each pixel by multiplying the size of the pixel (8040x10600 in metres) with the percentage raster and with 100 to transform the area in hectares
area_cropland <- 8.040*10.600*100*cropland_per_resampled
writeRaster(area_cropland, filename = paste0(outDir, "/area_cropland.tif"), overwrite=TRUE)
area_primVeg <- 8.040*10.600*100*primVeg_per_resampled
writeRaster(area_primVeg, filename = paste0(outDir, "/area_primVeg.tif"), overwrite=TRUE)
       

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()                            
                            