##########################################################
####Prepare EarthStat data for analysis  ################### 
##########################################################

#This script prepares the EarthStat data for analysis

dataDir <- "0_data/yield_gaps"

outDir_EarthStatModels <- "3_EarthStatModels/"
outDir <- "3_EarthStatModels/3.8_MaxYieldPotential/"

if(!dir.exists(outDir_EarthStatModels)) dir.create(outDir_EarthStatModels)
if(!dir.exists(outDir)) dir.create(outDir)

#Load libraries
library(raster)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)


#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"


############################################
############################################
############################################
#We prepare the files for the four crops

crops<-c("maize", "soybean", "wheat", "rice")
dirs <- list.dirs(dataDir, full.names = TRUE, recursive = FALSE)

for (crop in crops){
  print(crop)
  #list the directories in the EarthStat data directory
  #crop.dir <- dirs[grep(crop, dirs)]
  #list the files in the directory associated with the crop of interest
  files <- list.files(dirs[grep(crop, dirs)], full.names = TRUE)
  #MAX YIELD
  #identify the yield file name
  max_yield_path <-files[grep(paste0(crop, "_yieldpotential.tif$"), files)]
  #create the yield file, and reproject
  max_yield <- raster(max_yield_path)
  out_file <- paste0(outDir, "/", crop, "_yieldpotential.tif")
  max_yield_reproj <- projectRaster(max_yield, crs = MyCRS, filename = out_file, overwrite=TRUE)
  #create the yield gap file, and reproject
  yield_gap_path <-files[grep(paste0(crop, "_yieldgap.tif$"), files)]
  yield_gap <- raster(yield_gap_path)
  out_file <- paste0(outDir, "/", crop, "_yieldgap.tif")
  yield_gap_reproj <- projectRaster(yield_gap, crs = MyCRS, filename = out_file, overwrite=TRUE)
} 




t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()