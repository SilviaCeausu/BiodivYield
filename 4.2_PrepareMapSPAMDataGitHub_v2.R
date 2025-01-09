###########################################################
####Organise MapSPAM data for analysis  ################### 
###########################################################

#This script prepares MapSPAM data for analysis

dataDir <- "0_data/MapSPAM"
areasDir <- "4_MapSPAMModels/4.1_MapSPAMareas/"

outDir_MapSPAMModels <- "4_MapSPAMModels/"
outDir <- "4_MapSPAMModels/4.2_MapSPAMdata/"

if(!dir.exists(outDir_MapSPAMModels)) dir.create(outDir_MapSPAMModels)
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
#MAPSPAM

mapspam.id<-c("WHEA", "RICE", "MAIZ", "SOYB")
years<-c(2000, 2005, 2010)
crops <- c("wheat", "rice", "maize", "soybean")
areaFiles<- list.files(areasDir, full.names = TRUE)

dirs<-list.dirs(dataDir)
for (year in years){
    print(year)
    subdir <- dirs[grep(year, dirs)]
    yield.dir <- subdir[grep("Yield", subdir)]
    area.dir <- subdir[grep("Physical area", subdir)]
    crop.files <- list.files(yield.dir, recursive = FALSE, full.names = TRUE)
    area.files <- list.files(area.dir, recursive = FALSE, full.names = TRUE)
    areas_sum <- raster(areaFiles[grep(paste0("total_agr_areas", year, ".tif$"), areaFiles)])
    for (id in mapspam.id){
      #YIELD
      cropName<-crops[which(mapspam.id==id)]
      print(crop.files[grep(paste0(id, "_A.tif$"), crop.files)])
      yield <- raster(crop.files[grep(paste0(id, "_A.tif$"), crop.files)])
      yield[is.nan(yield) | yield == 0 | yield < 0] <- NA #I am transforming in NA all potential values that would be problematic in the analysis
      #print(here1)
      if(year == 2005) yield <- resample(yield, y = raster("0_data/MapSPAM/2000/dataverse_files/Yield in GeoTIFF format/spam2000v3.0.7_global_yield.geotiff/spam2000V3r107_global_Y_WHEA_A.tif"), method = "bilinear") #I need to do this operation because the extent of 2005 files is weird and leads to warnings
      out_file <- paste0(outDir, "/", cropName, year, "_YieldPerHectare.tif")
      yield_reproj <- projectRaster(yield, crs = MyCRS, filename = out_file, overwrite = TRUE)
      ##################################
      ##################################
      ##################################
      #SUBSISTENCE YIELD
      subs_yield <- raster(crop.files[grep(paste0(id, "_S.tif$"), crop.files)])
      subs_yield[is.nan(subs_yield) | subs_yield < 0] <- NA #I am transforming in NA all potential values that would be problematic in the analysis
      #print(here2)
      if(year == 2005) subs_yield <- resample(subs_yield, y = raster("0_data/MapSPAM/2000/dataverse_files/Yield in GeoTIFF format/spam2000v3.0.7_global_yield.geotiff/spam2000V3r107_global_Y_WHEA_A.tif"), method = "bilinear") #I need to do this operation because the extent of 2005 files is weird and leads to warnings
      out_file <- paste0(outDir, "/", cropName, year, "_SubsYieldPerHectare.tif")
      subs_yield_reproj <- projectRaster(subs_yield, crs = MyCRS, filename = out_file, overwrite = TRUE)
      ##################################
      ##################################
      ##################################
      #HARVESTED AREA HECTARES
      #identify the respective file name
      print(area.files[grep(paste0(id, "_A.tif$"), area.files)])
      area_ha <- raster(area.files[grep(paste0(id, "_A.tif$"), area.files)])
      if(year == 2005) area_ha <- resample(area_ha, y = raster("0_data/MapSPAM/2000/dataverse_files/Yield in GeoTIFF format/spam2000v3.0.7_global_yield.geotiff/spam2000V3r107_global_Y_WHEA_A.tif"), method = "bilinear") #I need to do this operation because the extent of 2005 files is weird and leads to warnings
      out_file <- paste0(outDir, "/", cropName, year, "_HarvestedAreaHectares.tif")
      area_ha_reproj <- projectRaster(area_ha, to = areas_sum, filename = out_file, overwrite = TRUE)
      #calculate the area fraction of each crop out of total agricultural area
      fractions_relative <- area_ha_reproj/areas_sum
      writeRaster(fractions_relative, filename = paste0(outDir, "/", cropName, year, "_relativeFractions.tif"), overwrite = TRUE)
      ##################################
      ##################################
      ##################################
      ##YIELD BUFFER
      #extract the average yield in the buffer
      yield_buffer3x3<-focal(yield_reproj, w = filter3x3, na.rm = TRUE)
      #calculate the difference between the buffer and the focal cell
      yield_buffer3x3_diff<-yield_buffer3x3 - yield_reproj
      out_file <- paste0(outDir, "/", cropName, year, "_yield_buffer3x3_diff.tif")
      writeRaster(yield_buffer3x3_diff, filename = out_file, overwrite=TRUE)
    } 
    }

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()


