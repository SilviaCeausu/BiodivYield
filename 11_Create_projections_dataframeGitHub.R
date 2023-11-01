##########################################################
####    PROJECTION DATA FRAMES    ################### 
##########################################################


#This script creates the data frames that will be used for the projections of the statistical models based on the EarthStat and MapSPAM data

dataDir_Earthstat <- "3_EarthStatModels/"
dataDir_MapSPAM <- "4_MapSPAMModels/"

outDir <- "11_ProjectionsDataframes/"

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
create_proj_df<-function(crop_name, #crop name for EarthStat 
                          output.location = outDir, 
                          variables.location,
                         biomeDataLocation = "0_data/6kcchn7e3u_official_teow/official", 
                         modelRasterLocation = "3_EarthStatModels/3.1_EarthStat/maize_YieldPerHectare.tif" 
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
    data.ls <- sapply(file.ls, FUN = function(x) readAll(raster(x)))
    pre_data.names <- unname(sapply(file.ls, FUN = function(x) tail(unlist(strsplit(x, split = "/", fixed = TRUE)), 1))) #create a vector of data names
    data.names <- unname(sapply(pre_data.names, FUN = function(x) substr(x, start = 1, stop = nchar(x) - 4))) #remove the .tif from the end of the data names
    names(data.ls)<-data.names
    ###########################################
    ###########################################
    ###########################################    
    data<-raster::stack(data.ls)
    data.new <- raster::as.data.frame(data, na.rm = TRUE, xy = TRUE)
    data.new$SS <- NA
    data.new$SSB <- NA
    data.new$SSBS <- NA
    data.new$Earthstat_area_fraction_scaled <- 1
    data.new$MapSPAM_area_fraction_scaled <- 1
    data.new$biome2groups <- ifelse(abs(data.new$y) <= 23.5, "tropical", "non-tropical")
    #Recalculate the logs used in the models for each crop
    saveRDS(data.new, paste0(outDir, crop_name, "_", "ProjDF.rds"))
    return(data.new)
}
    



#Create the data frames for EarthStat projections
SoyProjDF_Earthstat<-create_proj_df(crop_name = "soybean", #crop name for EarthStat 
                            output.location = outDir, 
                            variables.location = dataDir_Earthstat
)


MaizeProjDF_Earthstat<-create_proj_df(crop_name = "maize", #crop name for EarthStat 
                            output.location = outDir, 
                            variables.location = dataDir_Earthstat
)


WheatProjDF_Earthstat<-create_proj_df(crop_name = "wheat", #crop name for EarthStat 
                              output.location = outDir, 
                              variables.location = dataDir_Earthstat
)

RiceProjDF_Earthstat<-create_proj_df(crop_name = "rice", #crop name for EarthStat 
                              output.location = outDir, 
                              variables.location = dataDir_Earthstat
)



t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()



