##########################################################
####Prepare cropland area for analysis  ################### 
##########################################################

#This script prepares the human occupation data for analysis

dataDir <- "0_data/"

#outDir_EarthStatModels <- "3_EarthStatModels/"
outDir <- "3_EarthStatModels/3.2a_LUAreas/"
outDirProjections <- "3_EarthStatModels/3.2b_LUAreasProjections/"

if(!dir.exists(outDir)) dir.create(outDir)
if(!dir.exists(outDirProjections)) dir.create(outDirProjections)

#create paths to read projected cropland areas 
crops<-c("maize", "soybean", "wheat", "rice")
fileEndings <- c("_AddedAreaHectares_1perIncrease.tif", "_AddedAreaHectares_10perIncrease.tif", "_SubtractedAreaHectares_8perReduction.tif", "_AddedAreaHectares_1perGapIncrease.tif")
#names of rasters to be read and added to cropland areas
CroplandAreasPerCropProjections <- sapply(X = crops, FUN = function(X) paste0("3_EarthStatModels/3.1_EarthStat/", paste0(X, fileEndings)))

#Output names
#croplandOutfileEndings <- c("_cropland_resampled_1perIncrease.tif", "_cropland_resampled_10perIncrease.tif", "_cropland_resampled_8perReduction.tif")
croplandPerOutfileEndings <- c("_croplandPer_resampled_1perIncrease.tif", "_croplandPer_resampled_10perIncrease.tif", "_croplandPer_resampled_8perReduction.tif", "_croplandPer_resampled_1perGapIncrease.tif")

#the 8 percent increase scenario would actually result in secondary vegetation but that does not work with our models. This is why I count this restored cropland as primary vegetation. 
#This 8 percent increase scenario was asked by a reviewer but it raises problems and therefore, it is not included in the published material
#VegOutfileEndings <- c("_primVeg_resampeld_1perReduction.tif", "_primVeg_resampeld_10perReduction.tif", "_primVeg_resampeld_8perIncrease.tif")
primVegPerOutfileEndings <- c("_primVegPer_resampeld_1perReduction.tif", "_primVegPer_resampeld_10perReduction.tif", "_primVegPer_resampeld_8perIncrease.tif", "_primVegPer_resampeld_1perGapReduction.tif")

#Natural vegetation
perNatOutfileEndings <- c("_per_nat_resampled_1perReduction.tif", "_per_nat_resampled_10perReduction.tif", "_per_nat_resampled_8perIncrease.tif", "_per_nat_resampled_1perGapReduction.tif")
bufferDiffOutfileEndings <- c("_per_nat3x3_diff_1perReduction.tif", "_per_nat3x3_diff_10perReduction.tif", "_per_nat3x3_diff_8perIncrease.tif", "_per_nat3x3_diff_1perGapReduction.tif")



croplandPerOutfiles <- sapply(X = crops, FUN = function(X) paste0(outDirProjections, paste0(X, croplandPerOutfileEndings)))
#VegOutfiles <- sapply(X = crops, FUN = function(X) paste0(outDirProjections, paste0(X, VegOutfileEndings)))
primVegPerOutfiles <- sapply(X = crops, FUN = function(X) paste0(outDirProjections, paste0(X, primVegPerOutfileEndings)))
perNatOutfiles <- sapply(X = crops, FUN = function(X) paste0(outDirProjections, paste0(X, perNatOutfileEndings)))
bufferDiffOutfiles <- sapply(X = crops, FUN = function(X) paste0(outDirProjections, paste0(X, bufferDiffOutfileEndings)))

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
#CROPLAND PERCENTAGE BASED ON HOSKINS
cropland_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_crop/CRP_2005/CRP_1km_2005_0ice.bil")
cropland_per <- raster(cropland_per_path)
primVeg_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_pri/PRI_2005/PRI_1km_2005_0ice.bil")
primVeg_per <- raster(primVeg_per_path)
secVeg_per_path <- paste0(dataDir, "Global_30s_resolution_land_use_for_2005_sec/SEC_2005/SEC_1km_2005_0ice.bil")
secVeg_per <- raster(secVeg_per_path)

#reproject
cropland_per_reproj <- projectRaster(cropland_per, crs = MyCRS)
primVeg_per_reproj <- projectRaster(primVeg_per, crs = MyCRS)
secVeg_per_reproj <- projectRaster(secVeg_per, crs = MyCRS)

#resample to EarthStat
out_file <- paste0(outDir, "/cropland_per_resampled.tif")
cropland_per_resampled<-resample(x = cropland_per_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
out_file <- paste0(outDir, "/primVeg_per_resampled.tif")
primVeg_per_resampled<-resample(x = primVeg_per_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)
out_file <- paste0(outDir, "/secVeg_per_resampled.tif")
secVeg_per_resampled<-resample(x = secVeg_per_reproj, y = raster("3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif"), method = "bilinear", filename = out_file, overwrite=TRUE)

#percentage natural vegetation
per_nat_resampled <- primVeg_per_resampled + secVeg_per_resampled
writeRaster(per_nat_resampled, filename = paste0(outDir, "/per_nat_resampled.tif"), overwrite=TRUE)
#calculate average natural habitat in buffer
per_nat3x3<-focal(per_nat_resampled, w = filter3x3, na.rm = TRUE)
#calculate difference betwen buffer and the focal cell
per_nat3x3_diff<-per_nat3x3 - per_nat_resampled
#save the buffer difference file
writeRaster(per_nat3x3_diff, filename = paste0(outDir, "/per_nat3x3_diff.tif"), overwrite=TRUE)

#calculate the area in each pixel by multiplying the size of the pixel (8040x10600 in metres) with the percentage raster and with 100 to transform the area in hectares
area_cropland <- 8.040*10.600*100*cropland_per_resampled
writeRaster(area_cropland, filename = paste0(outDir, "/area_cropland.tif"), overwrite=TRUE)
area_primVeg <- 8.040*10.600*100*primVeg_per_resampled
writeRaster(area_primVeg, filename = paste0(outDir, "/area_primVeg.tif"), overwrite=TRUE)
area_secVeg <- 8.040*10.600*100*secVeg_per_resampled
writeRaster(area_secVeg, filename = paste0(outDir, "/area_secVeg.tif"), overwrite=TRUE)

for(i in 1:length(CroplandAreasPerCropProjections)){
  print(i)
  if(grepl("Increase", CroplandAreasPerCropProjections[i])){
    Cropland <- area_cropland + raster(CroplandAreasPerCropProjections[i])
    #writeRaster(Cropland, filename = croplandOutfiles[i], overwrite=TRUE)
    CroplandPer <- Cropland/(8.040*10.600*100)
    writeRaster(CroplandPer, filename = croplandPerOutfiles[i], overwrite=TRUE)
    
    primVeg <- area_primVeg - raster(CroplandAreasPerCropProjections[i])
    #writeRaster(primVeg, filename = VegOutfiles[i], overwrite=TRUE)
    primVegPer <- primVeg/(8.040*10.600*100)
    writeRaster(primVegPer, filename = primVegPerOutfiles[i], overwrite=TRUE)
    
    per_nat_proj <- primVegPer + secVeg_per_resampled
    writeRaster(per_nat_proj, filename = perNatOutfiles[i], overwrite=TRUE)
    per_nat3x3_proj<-focal(per_nat_proj, w = filter3x3, na.rm = TRUE)
    #calculate difference betwen buffer and the focal cell
    per_nat3x3_diff_proj<-per_nat3x3_proj - per_nat_proj
    #save the buffer difference file
    writeRaster(per_nat3x3_diff_proj, filename = bufferDiffOutfiles[i], overwrite=TRUE)
    #ProjectedPrimVegPer <- ProjectedPrimVeg/(8.040*10.600*100)
    #writeRaster(ProjectedPrimVegPer, filename = primVegPerOutfiles[i], overwrite=TRUE)
  }else{
    ProjectedCropland <- area_cropland - raster(CroplandAreasPerCropProjections[i])
    CroplandPer <- Cropland/(8.040*10.600*100)
    writeRaster(CroplandPer, filename = croplandPerOutfiles[i], overwrite=TRUE)
    
    primVeg <- area_primVeg + raster(CroplandAreasPerCropProjections[i])
    primVegPer <- primVeg/(8.040*10.600*100)
    writeRaster(primVegPer, filename = primVegPerOutfiles[i], overwrite=TRUE)
    per_nat_proj <- primVegPer + secVeg_per_resampled
    writeRaster(per_nat_proj, filename = perNatOutfiles[i], overwrite=TRUE)
    per_nat3x3_proj<-focal(per_nat_proj, w = filter3x3, na.rm = TRUE)
    #calculate difference betwen buffer and the focal cell
    per_nat3x3_diff_proj<-per_nat3x3_proj - per_nat_proj
    #save the buffer difference file
    writeRaster(per_nat3x3_diff_proj, filename = bufferDiffOutfiles[i], overwrite=TRUE)
  }
}
       

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()                            
                            