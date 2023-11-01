##########################################################
####    MODEL DATA FRAMES    ################### 
##########################################################


#This script creates the data frames that will be used for the statistical models based on the EarthStat and MapSPAM data

dataDir_NonCrop <- "2_NonCropModels/"
dataDir_Earthstat <- "3_EarthStatModels/"
dataDir_MapSPAM <- "4_MapSPAMModels/"

outDir <- "5_ModelDataframes/"

if(!dir.exists(outDir)) dir.create(outDir)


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

#This function creates data frames for statistical modelling
create_model_df<-function(crop_model, #TRUE/FALSE 
                          crop_name, #crop name for EarthStat 
                          mapspam.id, #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                          predicts.location, #location of prepared predicts data with the data point locations where we will extract the information from the other files
                          output.location = outDir, #location with the RCAR data
                          variables.location,
                          MyCRS = "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"
                          ){
  dirs <- list.dirs(variables.location, full.names = TRUE, recursive = FALSE) #we list all the directories with relevant data
  file.ls <-c() #create a vector for all the links to relevant data
  counter <- 1 #this counter is used to keep track of the number of relevant datasets
  if(length(dirs) > 0){
    for (i in dirs){
      if (any(grepl("3.1_EarthStat", i), 
              grepl("3.3_Epic_BOKU", i), 
              grepl("3.7_MapSPAMData", i), 
              grepl("3.8_MaxYieldPotential", i), 
              grepl("3.3_Epic_BOKU", i),
              grepl("4.2_MapSPAM", i),
              grepl("4.3_Epic_BOKU", i),
              grepl("4.8_Earthstat", i))){ #if it's EarthStat, Boku or MapSPAM data, we use the crop name to identify the relevant files in these directories
        files <- list.files(i , full.names = TRUE, pattern = ".tif$")
        file.ls <- c(file.ls, files[grep(crop_name, files)])
        file.ls <- c(file.ls, files[grep("MapSPAM_total_agr_areas", files)])
        counter <- counter + length(grep(crop_name, files))
      } #else {
        # if (grepl("2.1_MapSPAM", i)){ #if it is MapSPAM data, we use the mapspam.id to identify the relevant files
        #   files <- list.files(i , full.names = TRUE, pattern = ".tif$")
        #   file.ls <- c(file.ls, files[grep(mapspam.id, files)])
        #   counter <- counter + length(grep(crop, files))
       else{
          files <- list.files(i , full.names = TRUE, pattern = ".tif$")
          file.ls <- c(file.ls, files)
          counter <- counter + length(files)
       }
    }
    } else {
    counter <- 1 #this counter is used to keep track of the number of relevant datasets
    file.ls <- list.files(variables.location, full.names = TRUE, pattern = ".tif$")
    counter <- counter + length(file.ls)
  }
  if(crop_model){
    data.ls <- sapply(file.ls, FUN = function(x) raster(x))
    pre_data.names <- unname(sapply(file.ls, FUN = function(x) tail(unlist(strsplit(x, split = "/", fixed = TRUE)), 1))) #create a vector of data names
    data.names <- unname(sapply(pre_data.names, FUN = function(x) substr(x, start = 1, stop = nchar(x) - 4))) #remove the .tif from the end of the data names
  } else{
    #this part of the function is for the non-crop models data frames
    print(file.ls)
    data.ls_unproj <- sapply(file.ls, FUN = function(x) raster(x))
    data.ls <- lapply(data.ls_unproj, FUN = function(x) projectRaster(x, crs = MyCRS))
    pre_data.names <- sapply(file.ls, FUN = function(x) tail(unlist(strsplit(x, split = "/", fixed = TRUE)), 1)) #create a vector of data names
    data.names <- sapply(pre_data.names, FUN = function(x) substr(x, start = 1, stop = nchar(x) - 4)) #remove the .tif from the end of the data names 
  }
###########################################
###########################################
###########################################
  predicts.ds <- read.csv(predicts.location, sep = ",", header = TRUE)
  predicts.ds$Longitude_WGS84 <- predicts.ds$Longitude
  predicts.ds$Latitude_WGS84 <- predicts.ds$Latitude
  coordinates(predicts.ds)= ~ Longitude + Latitude
  proj4string(predicts.ds)<- CRS("+proj=longlat +datum=WGS84")
  predicts_reproj<-spTransform(predicts.ds, CRSobj = MyCRS)
  print(length(data.ls))
  for (i in 1:length(data.ls)){
    predicts_reproj$new<-raster::extract(data.ls[[i]], predicts_reproj)
    names(predicts_reproj)[match("new", names(predicts_reproj))]<-data.names[i]
  }
  model.df <- data.frame(predicts_reproj)
  return(model.df)
}

#Create the data frame from the non-crop predicts models
#Create the data frames for EarthStat data modelling
NonCropModelDF<-create_model_df(crop_model = FALSE,
                            crop = "noncrop", #crop name for EarthStat 
                            mapspam.id = "noncrop", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                            predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                            output.location = outDir, 
                            variables.location = dataDir_NonCrop
)

write.csv(NonCropModelDF, paste0(outDir, "NonCropModelDF.csv"))

#Create the data frames for EarthStat data modelling
SoyModelDF_Earthstat<-create_model_df(crop_model = TRUE,
                            crop = "soybean", #crop name for EarthStat 
                            mapspam.id = "SOYB", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                            predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                            output.location = outDir, 
                            variables.location = dataDir_Earthstat
)

write.csv(SoyModelDF_Earthstat, paste0(outDir, "SoyModelDF_Earthstat.csv"))

MaizeModelDF_Earthstat<-create_model_df(crop_model = TRUE,
                            crop = "maize", #crop name for EarthStat 
                            mapspam.id = "MAIZ", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                            predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                            output.location = outDir, 
                            variables.location = dataDir_Earthstat
)
write.csv(MaizeModelDF_Earthstat, paste0(outDir, "MaizeModelDF_Earthstat.csv"))

WheatModelDF_Earthstat<-create_model_df(crop_model = TRUE,
                              crop = "wheat", #crop name for EarthStat 
                              mapspam.id = "WHEA", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                              predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                              output.location = outDir, 
                              variables.location = dataDir_Earthstat
)
write.csv(WheatModelDF_Earthstat, paste0(outDir, "WheatModelDF_Earthstat.csv"))

RiceModelDF_Earthstat<-create_model_df(crop_model = TRUE,
                             crop = "rice", #crop name for EarthStat 
                              mapspam.id = "RICE", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                              predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                              output.location = outDir, 
                              variables.location = dataDir_Earthstat
)
write.csv(RiceModelDF_Earthstat, paste0(outDir, "RiceModelDF_Earthstat.csv"))

#Create the data frames for MapSPAM data modelling
SoyModelDF_MapSPAM<-create_model_df(crop_model = TRUE,
                            crop = "soybean", #crop name for EarthStat 
                            mapspam.id = "SOYB", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                            predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                            output.location = outDir, 
                            variables.location = dataDir_MapSPAM
)

write.csv(SoyModelDF_MapSPAM, paste0(outDir, "SoyModelDF_MapSPAM.csv"))

MaizeModelDF_MapSPAM<-create_model_df(crop_model = TRUE,
                              crop = "maize", #crop name for EarthStat 
                              mapspam.id = "MAIZ", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                              predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                              output.location = outDir, 
                              variables.location = dataDir_MapSPAM
)
write.csv(MaizeModelDF_MapSPAM, paste0(outDir, "MaizeModelDF_MapSPAM.csv"))

WheatModelDF_MapSPAM<-create_model_df(crop_model = TRUE,
                              crop = "wheat", #crop name for EarthStat 
                              mapspam.id = "WHEA", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                              predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                              output.location = outDir, 
                              variables.location = dataDir_MapSPAM
)
write.csv(WheatModelDF_MapSPAM, paste0(outDir, "WheatModelDF_MapSPAM.csv"))

RiceModelDF_MapSPAM<-create_model_df(crop_model = TRUE,
                             crop = "rice", #crop name for EarthStat 
                             mapspam.id = "RICE", #crop ID for MapSPAM, one of the MAIZ, WHEA, RICE, SOYB 
                             predicts.location = "1_PreparePREDICTS/sites_BdYield.csv", #location of prepared predicts data with the data point locations where we will extract the information from the other files
                             output.location = outDir, 
                             variables.location = dataDir_MapSPAM
)
write.csv(RiceModelDF_MapSPAM, paste0(outDir, "RiceModelDF_MapSPAM.csv"))


t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()



