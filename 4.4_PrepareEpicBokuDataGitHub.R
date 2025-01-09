##########################################################################################
####Prepare Epic-BOKU (modeled subsistence famring) data for analysis  ################### 
##########################################################################################

#This script prepares the Epic_BOKU data for analysis

dataDir <- "0_data/EPIC_BOKU_ISIMIP2a/"

outDir <- "4_MapSPAMModels/4.4_Epic_BOKU/"

if(!dir.exists(outDir)) dir.create(outDir)

#Load libraries
library(raster)
library(sp)
library(rgdal)
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#read the subsistence agriculture data
ss_corn<-read.delim(file = paste0(dataDir, "crp_corn_ss_acy.prn"), sep = "", row.names = NULL)
ss_rice<-read.delim(file = paste0(dataDir, "crp_rice_ss_acy.prn"), sep = "", row.names = NULL)
ss_soyb<-read.delim(file = paste0(dataDir, "crp_soyb_ss_acy.prn"), sep = "", row.names = NULL)
ss_wheat<-read.delim(file = paste0(dataDir, "crp_wwht_ss_acy.prn"), sep = "", row.names = NULL)

#split the information in the first column that includes coordinates, country, management type, crop an year
split_info<- function(x){
  for (i in 1:length(x)){
    x[[i]]$coord_raw <- sapply(X = x[[i]][,1], FUN = function(X){unname(strsplit(X, split = "[.]")[[1]][1])})
    x[[i]]$country <- sapply(X = x[[i]][,1], FUN = function(X){unname(strsplit(X, split = "[.]")[[1]][3])})
    x[[i]]$management <- sapply(X = x[[i]][,1], FUN = function(X){unname(strsplit(X, split = "[.]")[[1]][4])})
    x[[i]]$crop <- sapply(X = x[[i]][,1], FUN = function(X){unname(strsplit(X, split = "[.]")[[1]][5])})
    x[[i]]$year <- sapply(X = x[[i]][,1], FUN = function(X){unname(strsplit(X, split = "[.]")[[1]][6])})
  }
  return(x)
}

BOKUcrops<-split_info(list(ss_corn, ss_rice, ss_soyb, ss_wheat))

#split the coordinates information
xy_split<-function(x){
  for (i in 1:length(x)){
    x[[i]]$X<-substr(x[[i]]$coord_raw, 3, 5)
    x[[i]]$Y<-substr(x[[i]]$coord_raw, 6, 8)
  }
  return(x)
}

BOKUcrops<-xy_split(BOKUcrops)

#GEOGRAPHICAL COORDINATES
# The mapping between the 'CRXXXYYY' field and half-degree grid lat-lon coordinates is the following:
#   lon = (as.numeric(XXX) - 1)*0.5 - 179.75
#   lat = 89.75 + 0.5*(1 - as.numeric(YYY))
#   
#calculate the half-degree grid lat-lon coordinates

longlat_calc<-function(x){
  for (i in 1:length(x)){
    x[[i]]$lon<-(as.numeric(x[[i]]$X) - 1)*0.5 - 179.75
    x[[i]]$lat<- 89.75 + 0.5*(1 - as.numeric(x[[i]]$Y))
  }
  return(x)
}

BOKUcrops<-longlat_calc(BOKUcrops)

#OTHER NOTES
# The column YLDG is the variable you want (harvested yield in ton of dry matter per ha) and the first string ("CRXXXYYY") 
#of the first field is a unique gridcell identifier of a global half-degree grid (I'll give you the key); 
#there might be more than 1 record per CR (you need to average them).
# 
# There is 1 file per crop (incl the four crops you are after), crop management (ss, an, ai), climate model (5), 
#climate scenario (historical and 4 RCPs), CO2 option (constant to historical or dynamic), 
#time period (1980-2010 for historical, 2005-2035, 2035-2055 & 2069-2099 for RCPs; 
#these are all independent time periods - i.e., not a continuous run -; first year of each file must be discarded; 
#as erosion is activated, there is downward  trend in yield in each time series as soil because less fertile over time, 
#so best to take average of time period). Each file is about 340 MB, and there are more than 15 scenarios in total 
#(partial set of climate model, climate scenario, CO2 scenario) for each crop x crop management option, 
#so this is a large dataset. 

#function averaging data across a period of time
averageBoku<-function(x, years){
  ds<-vector("list", length= length(x))
  for (i in 1:length(x)){
    ds[[i]]<-x[[i]][!duplicated(x[[i]][,c("coord_raw", "management", "crop", "X", "Y", "lon", "lat")]),c("coord_raw", "management", "crop", "X", "Y", "lon", "lat")]
    new.col <- paste0("ss_yield", head(years, 1), "_", tail(years, 1))
    ds[[i]][,new.col]<-0
    cell.id<-unique(ds[[i]]$coord_raw)
    print(length(cell.id))
    for (j in 1:length(cell.id)){
      print(paste(i, j))
      ds[[i]][ds[[i]]$coord_raw == cell.id[j],new.col] <- mean(x[[i]][x[[i]]$coord_raw == cell.id[j] & x[[i]]$year %in% years,"YLDG"])
      }
  }
  return(ds)
}



BOKUcrops_9703<-averageBoku(BOKUcrops, years = 1997:2003)

#transform the data into spatial data and project it
BOKUcrops_9703spatial<-list()

for (i in 1:length(BOKUcrops_9703)){    
  names(BOKUcrops_9703[[i]]) <- c("coord_raw", "management", "crop", "Xraw", "Yraw", "x", "y", "z")
  BOKUcrops_9703spatial[[i]]<-rasterFromXYZ(BOKUcrops_9703[[i]][,6:8], crs = "+proj=longlat +datum=WGS84", res = c(0.5, 0.5))
  BOKUcrops_9703spatial[[i]]<-projectRaster(BOKUcrops_9703spatial[[i]], crs = MyCRS)
      }

names(BOKUcrops_9703spatial)<-c("maize", "rice", "soybean", "wheat")
saveRDS(BOKUcrops_9703spatial, paste0(outDir, "BOKUcrops_9703spatial.rds"))


crops<-c("maize", "soybean", "wheat", "rice")
#I am resampling the files to the resolution of the MapSPAM data. 
for(i in 1:4){
  BOKUcrops_9703spatial[[i]][is.na(BOKUcrops_9703spatial[[i]]) | is.nan(BOKUcrops_9703spatial[[i]]) | BOKUcrops_9703spatial[[i]] < 0] <- 0 #considering that the files do not have 0s, I assume that NaN and NAs are 0s. I also assume that any existing negative values are errors and should actually be 0.  
  f.resampled <- resample(x = BOKUcrops_9703spatial[[i]],y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2000_YieldPerHectare.tif"), method = "bilinear", filename = paste0(outDir, "BOKUsubsistence_2000", crops[i], ".tif"), overwrite=TRUE)
}

################################################
BOKUcrops_0208<-averageBoku(BOKUcrops, years = 2002:2008)

#transform the data into spatial data and project it
BOKUcrops_0208spatial<-list()

for (i in 1:length(BOKUcrops_0208)){    
  names(BOKUcrops_0208[[i]]) <- c("coord_raw", "management", "crop", "Xraw", "Yraw", "x", "y", "z")
  BOKUcrops_0208spatial[[i]]<-rasterFromXYZ(BOKUcrops_0208[[i]][,6:8], crs = "+proj=longlat +datum=WGS84", res = c(0.5, 0.5))
  BOKUcrops_0208spatial[[i]]<-projectRaster(BOKUcrops_0208spatial[[i]], crs = MyCRS)
}

names(BOKUcrops_0208spatial)<-c("maize", "rice", "soybean", "wheat")
saveRDS(BOKUcrops_0208spatial, paste0(outDir, "BOKUcrops_0208spatial.rds"))


crops<-c("maize", "soybean", "wheat", "rice")
#I am resampling the files to the resolution of the MapSPAM data. 
for(i in 1:4){
  BOKUcrops_0208spatial[[i]][is.na(BOKUcrops_0208spatial[[i]]) | is.nan(BOKUcrops_0208spatial[[i]]) | BOKUcrops_0208spatial[[i]] < 0] <- 0 #considering that the files do not have 0s, I assume that NaN and NAs are 0s. I also assume that any existing negative values are errors and should actually be 0.  
  f.resampled <- resample(x = BOKUcrops_0208spatial[[i]],y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2005_YieldPerHectare.tif"), method = "bilinear", filename = paste0(outDir, "BOKUsubsistence_2005", crops[i], ".tif"), overwrite=TRUE)
}

##################################################
BOKUcrops_0713<-averageBoku(BOKUcrops, years = 2007:2013)

#transform the data into spatial data and project it
BOKUcrops_0713spatial<-list()

for (i in 1:length(BOKUcrops_0713)){    
  names(BOKUcrops_0713[[i]]) <- c("coord_raw", "management", "crop", "Xraw", "Yraw", "x", "y", "z")
  BOKUcrops_0713spatial[[i]]<-rasterFromXYZ(BOKUcrops_0713[[i]][,6:8], crs = "+proj=longlat +datum=WGS84", res = c(0.5, 0.5))
  BOKUcrops_0713spatial[[i]]<-projectRaster(BOKUcrops_0713spatial[[i]], crs = MyCRS)
}

names(BOKUcrops_0713spatial)<-c("maize", "rice", "soybean", "wheat")
saveRDS(BOKUcrops_0713spatial, paste0(outDir, "BOKUcrops_0713spatial.rds"))


crops<-c("maize", "soybean", "wheat", "rice")
#I am resampling the files to the resolution of the MapSPAM data. 
for(i in 1:4){
  BOKUcrops_0713spatial[[i]][is.na(BOKUcrops_0713spatial[[i]]) | is.nan(BOKUcrops_0713spatial[[i]]) | BOKUcrops_0713spatial[[i]] < 0] <- 0 #considering that the files do not have 0s, I assume that NaN and NAs are 0s. I also assume that any existing negative values are errors and should actually be 0.  
  f.resampled <- resample(x = BOKUcrops_0713spatial[[i]],y = raster("4_MapSPAMModels/4.2_MapSPAMdata/maize2010_YieldPerHectare.tif"), method = "bilinear", filename = paste0(outDir, "BOKUsubsistence_2010", crops[i], ".tif"), overwrite=TRUE)
}





t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()

