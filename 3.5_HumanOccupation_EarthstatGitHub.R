#######################################################################
####Prepare the human occupation data for analysis  ################### 
#######################################################################

#This script prepares the human occupation data for analysis

dataDir <- "0_data/"

outDir_EarthStatModels <- "3_EarthStatModels/"
outDir <- "3_EarthStatModels/3.5_HumanOccupation/"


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
#HUMAN OCCUPATION
hum_occ_path <- paste0(dataDir, "yocPS15002005_1_0.3.asc")
hum_occ <- raster(hum_occ_path)
#assign WGS84 as the correct coordinate system
crs(hum_occ) <- "+proj=longlat +datum=WGS84 +no_defs"
hum_occ_reproj <- projectRaster(hum_occ, crs = MyCRS)
#resample to EarthStat
out_file <- paste0(outDir, "/hum_occ_resampled.tif")
hum_occ_resampled<-resample(x = hum_occ_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)


t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
