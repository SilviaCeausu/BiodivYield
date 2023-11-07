##########################################################
####Prepare natural habitat data for analysis  ################### 
##########################################################

#This script prepares the percentage natural habitat data for analysis

dataDir <- "0_data/per_nat/"

outDir <- "3_EarthStatModels/3.2_PerNat/"

if(!dir.exists(outDir)) dir.create(outDir)

#Load libraries
library(raster)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

#create path for % natural habitat data
per_nat.dir <- paste0(dataDir, "/per_nat")

#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#create weighted matrix to calculate average yield and natural vegetation around the focal pixel
filter3x3<-matrix(c(1/8, 1/8, 1/8, 1/8, 0, 1/8, 1/8, 1/8, 1/8), nrow = 3)

#################################
#################################
#################################
#NATURAL HABITAT
per_nat_path <- paste0(dataDir, "PercentNatural.tif")
per_nat <- raster(per_nat_path)
per_nat_reproj <- projectRaster(per_nat, crs = MyCRS)
#resample to have the same buffers for per_nat and yield
out_file <- paste0(outDir, "/per_nat_resampled.tif")
per_nat_resampled<-resample(x = per_nat_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
#calculate average natural habitat in buffer
per_nat3x3<-focal(per_nat_resampled, w = filter3x3, na.rm = TRUE)
#calculate difference betwen buffer and the focal cell
per_nat3x3_diff<-per_nat3x3 - per_nat_resampled
#save the buffer difference file
writeRaster(per_nat3x3_diff, filename = paste0(outDir, "/per_nat3x3_diff.tif"), overwrite=TRUE)

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
