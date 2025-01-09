
##############################################################
####Prepare the climate data for analysis  ################### 
##############################################################

#This script prepares the climate data for analysis


dataDir <- "0_data/climate/"

outDir_EarthStatModels <- "3_EarthStatModels/"
outDir <- "3_EarthStatModels/3.6_Climate/"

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
#CLIMATE DATA
#ANNUAL MEAN TEMPERATURE
annual_mean_temp_path <- paste0(dataDir, "wc2.1_30s_bio_1.tif")
annual_mean_temp <- raster(annual_mean_temp_path)
#assign WGS84 as the correct coordinate system
crs(annual_mean_temp) <- "+proj=longlat +datum=WGS84 +no_defs"
annual_mean_temp_reproj <- projectRaster(annual_mean_temp, crs = MyCRS)
#resample to EarthStat (using the maize yield file as a proxy for the Earthstat raster attributes) 
out_file <- paste0(outDir, "/annual_mean_temp_resampled.tif")
annual_mean_temp_resampled<-resample(x =annual_mean_temp_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)

#################################
#################################
#################################
#ANNUAL MEAN TEMPERATURE
annual_precip_path <- paste0(dataDir, "wc2.1_30s_bio_12.tif")
annual_precip <- raster(annual_precip_path)
#assign WGS84 as the correct coordinate system
crs(annual_precip) <- "+proj=longlat +datum=WGS84 +no_defs"
annual_precip_reproj <- projectRaster(annual_precip, crs = MyCRS)
#resample to EarthStat (using the maize yield file as a proxy for the Earthstat raster attributes) 
out_file <- paste0(outDir, "/annual_precip_resampled.tif")
annual_precip_resampled<-resample(x =annual_precip_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)


t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
