##########################################################
####Organise MapSPAM data for analysis  ################### 
##########################################################

#This script prepares MapSPAM data for analysis

dataDir <- "0_data/MapSPAM/"

outDir_EarthStatModels <- "3_EarthStatModels/"
outDir <- "3_EarthStatModels/3.7_MapSPAMData/"

if(!dir.exists(outDir_EarthStatModels)) dir.create(outDir_EarthStatModels)
if(!dir.exists(outDir)) dir.create(outDir)

#Load libraries
library(raster)
library(sp)
library(rgdal)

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
#Calculate total agricultural areas based on MESPOM data

dataDir2000 <- paste0(dataDir, "2000/dataverse_files/Physical area in GeoTIFF format/")
dataDir2005 <- paste0(dataDir, "2005/dataverse_files/Physical area in GeoTIFF format/")
dataDir2010 <- paste0(dataDir, "2010/dataverse_files/Physical area in GeoTIFF format/")


area2000_files <- list.files(dataDir2000, pattern = ".tif$", full.names = TRUE)
f2000 <- area2000_files[grep("_A.tif$", area2000_files)]
r2000 <- sapply(f2000, raster)
r2000_reproj <- lapply(X = r2000, FUN = function(X) projectRaster(X,  crs = MyCRS, method = "bilinear"))
r2000_resample <- brick(lapply(X = r2000_reproj, FUN = function(X) resample(X, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear")))
out_file <- paste0(outDir, "MapSPAM_total_agr_areas2000.tif")
total_agr_areas2000<-calc(r2000_resample, sum, na.rm = TRUE, filename = out_file, overwrite=TRUE)

#total_agr_areas2000_resampled <- resample(x = total_agr_areas2000, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)

area2005_files <- list.files(dataDir2005, pattern = ".tif$", full.names = TRUE)
f2005 <- area2005_files[grep("_A.tif$", area2005_files)]
r2005 <- sapply(f2005, raster)
#I am doing this next step due to a weird warning I am getting for the 2005 files if I project without resampling (prob. due to different extents of 2005 compared to 2000 and 2010 files) "PROJ: cea: Invalid latitude (GDAL error 1)"
r2005_resample_1 <- lapply(X = r2005, FUN = function(X) resample(X, y = r2000[[1]], method = "bilinear"))
r2005_reproj <- lapply(X = r2005_resample_1, FUN = function(X) projectRaster(X,  crs = MyCRS, method = "bilinear"))
r2005_resample_2 <- brick(lapply(X = r2005_reproj, FUN = function(X) resample(X, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear")))
out_file <- paste0(outDir, "MapSPAM_total_agr_areas2005.tif")
total_agr_areas2005<-calc(r2005_resample_2, sum, na.rm = TRUE, filename = out_file, overwrite=TRUE)

#total_agr_areas2005_resampled <- resample(x = total_agr_areas2005, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)


area2010_files <- list.files(dataDir2010, pattern = ".tif$", full.names = TRUE)
f2010 <- area2010_files[grep("_A.tif$", area2010_files)]
r2010 <- sapply(f2010, raster)
r2010_reproj <- lapply(X = r2010, FUN = function(X) projectRaster(X,  crs = MyCRS, method = "bilinear"))
r2010_resample <- brick(lapply(X = r2010_reproj, FUN = function(X) resample(X, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear")))
out_file <- paste0(outDir, "MapSPAM_total_agr_areas2010.tif")
total_agr_areas2010<-calc(r2010_resample, sum, na.rm = TRUE, filename = out_file, overwrite=TRUE)

#total_agr_areas2010_resampled <- resample(x = total_agr_areas2010, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)

#################################
#################################
#################################
#MAPSPAM

mapspam.id<-c("WHEA", "RICE", "MAIZ", "SOYB")
years<-c(2000, 2005, 2010)
crops <- c("wheat", "rice", "maize", "soybean")
areaFiles<- list(total_agr_areas2000, total_agr_areas2005, total_agr_areas2010)

counter <- 1
dirs<-list.dirs(dataDir)
for (year in years){
    print(year)
    subdir <- dirs[grep(year, dirs)]
    yield.dir <- subdir[grep("Yield", subdir)]
    area.dir <- subdir[grep("Physical area", subdir)]
    crop.files <- list.files(yield.dir, recursive = FALSE, full.names = TRUE)
    area.files <- list.files(area.dir, recursive = FALSE, full.names = TRUE)
    areas_sum <- areaFiles[[counter]]
    # out_file <- paste0(outDir, "/", "total_agr_areas", year, ".tif$")
    # areas_sum_resampled <- resample(x = areas_sum, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
    for (id in mapspam.id){
      #YIELD
      cropName<-crops[which(mapspam.id==id)]
      print(crop.files[grep(paste0(id, "_A.tif$"), crop.files)])
      yield <- raster(crop.files[grep(paste0(id, "_A.tif$"), crop.files)])
      yield[is.nan(yield) | yield == 0 | yield < 0] <- NA #I am transforming in NA all potential values that would be problematic in the analysis
      #print(here1)
      #I am doing this next step due to a weird warning I am getting for the 2005 files if I project without resampling (prob. due to different extents of 2005 compared to 2000 and 2010 files) "PROJ: cea: Invalid latitude (GDAL error 1)"
      if(year == 2005) yield <- resample(yield, y = r2000[[1]], method = "bilinear") 
      yield_reproj <- projectRaster(yield, crs = MyCRS)
      out_file <- paste0(outDir, "/MapSPAM_", cropName, year, "_YieldPerHectare.tif")
      yield_resampled<-resample(x = yield_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
      ##################################
      ##################################
      ##################################
      #SUBSISTENCE YIELD
      subs_yield <- raster(crop.files[grep(paste0(id, "_S.tif$"), crop.files)])
      subs_yield[is.nan(subs_yield) | subs_yield < 0] <- NA #I am transforming in NA all potential values that would be problematic in the analysis
      #print(here2)
      #I am doing this next step due to a weird warning I am getting for the 2005 files if I project without resampling (prob. due to different extents of 2005 compared to 2000 and 2010 files) "PROJ: cea: Invalid latitude (GDAL error 1)"
      if(year == 2005) subs_yield <- resample(subs_yield, y = r2000[[1]], method = "bilinear") 
      subs_yield_reproj <- projectRaster(subs_yield, crs = MyCRS)
      out_file <- paste0(outDir, "/MapSPAM_", cropName, year, "_SubsYieldPerHectare.tif")
      subs_yield_resampled<-resample(x = subs_yield_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
      ##################################
      ##################################
      ##################################
      #HARVESTED AREA HECTARES
      #identify the respective file name
      print(area.files[grep(paste0(id, "_A.tif$"), area.files)])
      area_ha <- raster(area.files[grep(paste0(id, "_A.tif$"), area.files)])
      #I am doing this next step due to a weird warning I am getting for the 2005 files if I project without resampling (prob. due to different extents of 2005 compared to 2000 and 2010 files) "PROJ: cea: Invalid latitude (GDAL error 1)"
      if(year == 2005) area_ha <- resample(area_ha, y = r2000[[1]], method = "bilinear") 
      area_ha_reproj <- projectRaster(area_ha, crs = MyCRS)
      out_file <- paste0(outDir, "/MapSPAM_", cropName, year, "_HarvestedAreaHectares.tif")
      area_ha_resampled<-resample(x = area_ha_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
      #calculate the area fraction of each crop out of total agricultural area
      print(counter)
      fractions_relative <- area_ha_resampled/areas_sum   
      writeRaster(fractions_relative, filename = paste0(outDir, "/MapSPAM_", cropName, year, "_relativeFractions.tif"), overwrite = TRUE)
      ##################################
      ##################################
      ##################################
      ##YIELD BUFFER
      #extract the average yield in the buffer
      yield_buffer3x3<-focal(yield_resampled, w = filter3x3, na.rm = TRUE)
      #calculate the difference between the buffer and the focal cell
      yield_buffer3x3_diff<-yield_buffer3x3 - yield_resampled
      out_file <- paste0(outDir, "/MapSPAM_", cropName, year, "_yield_buffer3x3_diff.tif")
      writeRaster(yield_buffer3x3_diff, filename = out_file, overwrite=TRUE)
    } 
    counter <- counter + 1
    }


t.end <- Sys.time()
print(round(t.end - t.start, 0))


sink()


