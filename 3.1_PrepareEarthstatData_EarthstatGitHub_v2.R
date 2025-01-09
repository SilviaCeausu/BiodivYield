##########################################################
####Prepare EarthStat data for analysis  ################### 
##########################################################

#This script prepares the EarthStat data for analysis

dataDir <- "0_data/EarthStat"
yieldGapDir <-  "0_data/yield_gaps"

outDir_EarthStatModels <- "3_EarthStatModels/"
outDir <- "3_EarthStatModels/3.1_EarthStat/"

if(!dir.exists(outDir_EarthStatModels)) dir.create(outDir_EarthStatModels)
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
#EARTHSTAT
#first, calculate the total agricultural area in each pixel based on high-quality information

#list the EarthStat directories. Each crop has its own folder with all the data
dirs <- list.dirs(dataDir, full.names = TRUE, recursive = FALSE)

#create a list of area files
area.files <- vector("list", length= length(dirs))

for(i in 1:length(dirs)){
  myFiles<-list.files(dirs[i], full.names = TRUE)
  area.f <- raster(myFiles[grep("_HarvestedAreaHectares.tif$", myFiles)])
  area.files[[i]] <- projectRaster(area.f, crs = MyCRS)
}


# #we transform the data in a stack to be able to apply stackApply functions
areas <- stack(area.files)
# #we calculate the sum of all crop areas for each pixels. This is needed to divide crop areas by the sum such that crop areas add up to 1 in each pixel
areas_sum <- stackApply(x = areas, na.rm = TRUE, indices = rep(1, nlayers(areas)), fun = sum)
writeRaster(areas_sum, filename = paste0(outDir, "/", "TotalAgriculturalAreasHa.tif"), overwrite = TRUE)

############################################
############################################
############################################
#Now we prepare the files for the four crops

crops<-c("maize", "soybean", "wheat", "rice")
#list the directories in the EarthStat data directory
dirs <- list.dirs(dataDir, full.names = TRUE, recursive = FALSE)
#YIELD GAP data - list the directories in the EarthStat data directory
yieldGapDirs <- list.dirs(yieldGapDir, full.names = TRUE, recursive = FALSE)

for (crop in crops){
  print(crop)
  #list the files in the directory associated with the crop of interest
  files <- list.files(dirs[grep(paste0("/", crop, "$"), dirs)], full.names = TRUE)
  #YIELD GAP data - list the files in the directory associated with the crop of interest
  yieldGapfiles <- list.files(yieldGapDirs[grep(paste0("/", crop), yieldGapDirs)], full.names = TRUE)
  #YIELD
  #identify the yield file name
  yield_path <-files[grep(paste0(crop, "_YieldPerHectare.tif$"), files)]
  #create the yield file, reproject, scale and log it
  yield <- raster(yield_path)
  yield[is.nan(yield) | yield == 0 | yield < 0] <- NA #I am transforming in NA all potential values that would be problematic in the analysis
  out_file <- paste0(outDir, "/", crop, "_YieldPerHectare.tif")
  yield_reproj <- projectRaster(yield, crs = MyCRS, filename = out_file, overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  #HARVESTED AREA HECTARES
  #identify the respective file name
  area_ha_path <-files[grep(paste0(crop, "_HarvestedAreaHectares.tif$"), files)]
  #create the respective file, reproject it
  area_ha <- raster(area_ha_path)
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaHectares.tif")
  area_ha_reproj <- projectRaster(area_ha, crs = MyCRS, filename = out_file, overwrite = TRUE)
  #calculate the area fraction of each crop out of total agricultural area
  fractions_relative <- area_ha_reproj/areas_sum
  writeRaster(fractions_relative, filename = paste0(outDir, "/", crop, "_relativeFractions.tif"), overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  #HARVESTED AREA FRACTION
  #identify the respective file name
  area_frac_path <-files[grep(paste0(crop, "_HarvestedAreaFraction.tif$"), files)]
  #create the respective file, reproject it
  area_frac <- raster(area_frac_path)
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaFraction.tif")
  area_frac_reproj <- projectRaster(area_frac, crs = MyCRS, filename = out_file, overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  print("data quality")
  #DATA QUALITY YIELD
  #identify the respective file name
  data_qual_path <-files[grep(paste0(crop, "_DataQuality_Yield.tif$"), files)]
  #create the respective file, reproject it
  data_qual <- raster(data_qual_path)
  out_file <- paste0(outDir, "/", crop, "_DataQuality_Yield.tif")
  data_qual_reproj <- projectRaster(data_qual, crs = MyCRS, filename = out_file, overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  print("max_yield")
  #MAX YIELD
  #identify the yield file name
  max_yield_path <- yieldGapfiles[grep(paste0(crop, "_yieldpotential.tif$"), yieldGapfiles)]
  #create the yield file, and reproject
  max_yield <- raster(max_yield_path)
  out_file <- paste0(outDir, "/", crop, "_yieldpotential.tif")
  max_yield_reproj <- projectRaster(max_yield, crs = MyCRS, filename = out_file, overwrite=TRUE)
  #create the yield gap file, and reproject
  yield_gap_path <-yieldGapfiles[grep(paste0(crop, "_yieldgap.tif$"), yieldGapfiles)]
  yield_gap <- raster(yield_gap_path)
  out_file <- paste0(outDir, "/", crop, "_yieldgap.tif")
  yield_gap_reproj <- projectRaster(yield_gap, crs = MyCRS, filename = out_file, overwrite=TRUE)
  ##################################
  ##################################
  ##################################
  ##YIELDS FOR PROJECTIONS
  #fully gap closing
  out_file <- paste0(outDir, "/", crop, "_YieldPerHectare_gapClosing.tif")
  yield_reproj_gapClosing <- yield_reproj + yield_gap_reproj
  writeRaster(yield_reproj_gapClosing, filename = out_file, overwrite=TRUE)
  #yield increase by 1%
  out_file <- paste0(outDir, "/", crop, "_YieldPerHectare_1perIncrease.tif")
  yield_reproj_1perIncrease <- yield_reproj*1.01
  writeRaster(yield_reproj_1perIncrease, filename = out_file, overwrite=TRUE)
  #yield increase by 10%
  out_file <- paste0(outDir, "/", crop, "_YieldPerHectare_10perIncrease.tif")
  yield_reproj_10perIncrease <- yield_reproj*1.1
  writeRaster(yield_reproj_10perIncrease, filename = out_file, overwrite=TRUE)
  #yield increase by 2% - for the different intensification patterns
  out_file <- paste0(outDir, "/", crop, "_YieldPerHectare_2perIncrease.tif")
  yield_reproj_2perIncrease <- yield_reproj*1.02
  writeRaster(yield_reproj_2perIncrease, filename = out_file, overwrite=TRUE)
  #yield increase by 1% of the yield gap
  out_file <- paste0(outDir, "/", crop, "_YieldPerHectare_1perGapIncrease.tif")
  yield_reproj_1perGapIncrease <- yield_reproj + (0.01*yield_gap_reproj)
  writeRaster(yield_reproj_1perGapIncrease, filename = out_file, overwrite=TRUE)
  ##################################
  ##################################
  ##################################
  #HARVESTED AREA HECTARES FOR PROJECTIONS
  ##################################
  #1 percent production increase
  #area added by expansion
  out_file <- paste0(outDir, "/", crop, "_AddedAreaHectares_1perIncrease.tif")
  added_area_ha_reproj_1perIncrease <- area_ha_reproj*0.01
  writeRaster(added_area_ha_reproj_1perIncrease, filename = out_file, overwrite=TRUE)
  #crop-specific cropland
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaHectares_1perIncrease.tif")
  area_ha_reproj_1perIncrease <- area_ha_reproj + added_area_ha_reproj_1perIncrease
  writeRaster(area_ha_reproj_1perIncrease, filename = out_file, overwrite=TRUE)
  #calculate the area fraction of each crop out of total agricultural area
  fractions_relative_1perIncrease <- area_ha_reproj_1perIncrease/(areas_sum + added_area_ha_reproj_1perIncrease)
  writeRaster(fractions_relative_1perIncrease, filename = paste0(outDir, "/", crop, "_relativeFractions_1perIncrease.tif"), overwrite = TRUE)
  ##################################
  #10 percent production increase
  #area added by expansion
  out_file <- paste0(outDir, "/", crop, "_AddedAreaHectares_10perIncrease.tif")
  added_area_ha_reproj_10perIncrease <- area_ha_reproj*0.1
  writeRaster(added_area_ha_reproj_10perIncrease, filename = out_file, overwrite=TRUE)
  #crop-specific cropland
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaHectares_10perIncrease.tif")
  area_ha_reproj_10perIncrease <- area_ha_reproj + added_area_ha_reproj_10perIncrease
  writeRaster(area_ha_reproj_10perIncrease, filename = out_file, overwrite=TRUE)
  #calculate the area fraction of each crop out of total agricultural area
  fractions_relative_10perIncrease <- area_ha_reproj_10perIncrease/(areas_sum + added_area_ha_reproj_10perIncrease)
  writeRaster(fractions_relative_10perIncrease, filename = paste0(outDir, "/", crop, "_relativeFractions_10perIncrease.tif"), overwrite = TRUE)
  ##################################
  #1 percent production increase with restoration
  #area subtracted by contraction
  out_file <- paste0(outDir, "/", crop, "_SubtractedAreaHectares_8perReduction.tif")
  subtr_area_ha_reproj_8perReduction <- area_ha_reproj*(1-0.91818)
  writeRaster(subtr_area_ha_reproj_8perReduction, filename = out_file, overwrite=TRUE)
  #crop-specific cropland
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaHectares_8perReduction.tif")
  area_ha_reproj_8perReduction <- area_ha_reproj - subtr_area_ha_reproj_8perReduction
  writeRaster(area_ha_reproj_8perReduction, filename = out_file, overwrite=TRUE)
  #calculate the area fraction of each crop out of total agricultural area
  fractions_relative_8perReduction <- area_ha_reproj_8perReduction/(areas_sum - subtr_area_ha_reproj_8perReduction)
  writeRaster(fractions_relative_8perReduction, filename = paste0(outDir, "/", crop, "_relativeFractions_8perReduction.tif"), overwrite = TRUE)
  ##################################
  #1 percent of yieled gap production increase
  #area added by expansion
  out_file <- paste0(outDir, "/", crop, "_AddedAreaHectares_1perGapIncrease.tif")
  added_area_ha_reproj_1perGapIncrease <- area_ha_reproj * ((0.01*yield_gap_reproj)/yield_reproj)
  writeRaster(added_area_ha_reproj_1perGapIncrease, filename = out_file, overwrite=TRUE)
  #crop-specific cropland
  out_file <- paste0(outDir, "/", crop, "_HarvestedAreaHectares_1perGapIncrease.tif")
  area_ha_reproj_1perGapIncrease <- area_ha_reproj + added_area_ha_reproj_1perGapIncrease
  writeRaster(area_ha_reproj_1perGapIncrease, filename = out_file, overwrite=TRUE)
  #calculate the area fraction of each crop out of total agricultural area
  fractions_relative_1perGapIncrease <- area_ha_reproj_1perGapIncrease/(areas_sum + added_area_ha_reproj_1perGapIncrease)
  writeRaster(fractions_relative_1perGapIncrease, filename = paste0(outDir, "/", crop, "_relativeFractions_1perGapIncrease.tif"), overwrite = TRUE)
  ##################################
  ##################################
  ##################################
  ##YIELD BUFFER
  #extract the average yield in the buffer
  yield_buffer3x3<-focal(yield_reproj, w = filter3x3, na.rm = TRUE)
  #calculate the difference between the buffer and the focal cell
  yield_buffer3x3_diff<-yield_buffer3x3 - yield_reproj
  out_file <- paste0(outDir, "/", crop, "_yield_buffer3x3_diff.tif")
  writeRaster(yield_buffer3x3_diff, filename = out_file, overwrite=TRUE)
  ##################################
  ##################################
  ##################################
  ##YIELD BUFFER FOR PROJECTIONS
  ##################################
  #extract the average yield in the buffer - yield gap closing
  yield_buffer3x3_gapClosing<-focal(yield_reproj_gapClosing, w = filter3x3, na.rm = TRUE)
  #calculate the difference between the buffer and the focal cell
  yield_buffer3x3_diff_gapClosing<-yield_buffer3x3_gapClosing - yield_reproj_gapClosing
  out_file <- paste0(outDir, "/", crop, "_yield_buffer3x3_diff_gapClosing.tif")
  writeRaster(yield_buffer3x3_diff_gapClosing, filename = out_file, overwrite=TRUE)
  ##################################
  #extract the average yield in the buffer - 1% increase
  yield_buffer3x3_1perIncrease<-focal(yield_reproj_1perIncrease, w = filter3x3, na.rm = TRUE)
  #calculate the difference between the buffer and the focal cell
  yield_buffer3x3_diff_1perIncrease<-yield_buffer3x3_1perIncrease - yield_reproj_1perIncrease
  out_file <- paste0(outDir, "/", crop, "_yield_buffer3x3_diff_1perIncrease.tif")
  writeRaster(yield_buffer3x3_diff_1perIncrease, filename = out_file, overwrite=TRUE)
  ##################################
  #extract the average yield in the buffer - 10% increase
  yield_buffer3x3_10perIncrease<-focal(yield_reproj_10perIncrease, w = filter3x3, na.rm = TRUE)
  #calculate the difference between the buffer and the focal cell
  yield_buffer3x3_diff_10perIncrease<-yield_buffer3x3_10perIncrease - yield_reproj_10perIncrease
  out_file <- paste0(outDir, "/", crop, "_yield_buffer3x3_diff_10perIncrease.tif")
  writeRaster(yield_buffer3x3_diff_10perIncrease, filename = out_file, overwrite=TRUE)
  ##################################
  #extract the average yield in the buffer - 2% increase
  yield_buffer3x3_2perIncrease<-focal(yield_reproj_2perIncrease, w = filter3x3, na.rm = TRUE)
  #calculate the difference between the buffer and the focal cell
  yield_buffer3x3_diff_2perIncrease<-yield_buffer3x3_2perIncrease - yield_reproj_2perIncrease
  out_file <- paste0(outDir, "/", crop, "_yield_buffer3x3_diff_2perIncrease.tif")
  writeRaster(yield_buffer3x3_diff_2perIncrease, filename = out_file, overwrite=TRUE)
  ##################################
  #extract the average yield in the buffer - 1% of the yield gap increase
  yield_buffer3x3_1perGapIncrease<-focal(yield_reproj_1perGapIncrease, w = filter3x3, na.rm = TRUE)
  #calculate the difference between the buffer and the focal cell
  yield_buffer3x3_diff_1perGapIncrease<-yield_buffer3x3_1perGapIncrease - yield_reproj_1perGapIncrease
  out_file <- paste0(outDir, "/", crop, "_yield_buffer3x3_diff_1perGapIncrease.tif")
  writeRaster(yield_buffer3x3_diff_1perGapIncrease, filename = out_file, overwrite=TRUE)
} 




t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
