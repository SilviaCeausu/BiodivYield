##########################################################
####Prepare natural habitat data for analysis  ################### 
##########################################################

#This script prepares the percentage natural habitat data for analysis

dataDir <- "0_data/per_nat/"


outDir_NonCropModels <- "2_NonCropModels/"
outDir <- "2_NonCropModels/2.1_NaturalHabitat/"

if(!dir.exists(outDir_NonCropModels)) dir.create(outDir_NonCropModels)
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


#################################
#################################
#################################
#NATURAL HABITAT
per_nat_path <- paste0(dataDir, "PercentNatural.tif")
per_nat <- raster(per_nat_path)
per_nat_reproj <- projectRaster(per_nat, crs = MyCRS)
#the code leads to a warning as the file is already in the required CRS
#save the file to the output directory
out_file <- paste0(outDir, "/per_nat.tif")
writeRaster(per_nat_reproj, filename = paste0(outDir, "/per_nat.tif"), overwrite=TRUE)
#calculate average natural habitat in buffer

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
