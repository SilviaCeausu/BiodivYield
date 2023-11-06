##########################################################
####    SPECIES RICHNESS PROJECTIONs  ################### 
##########################################################

library(raster)
library(sp)
library(rgdal)
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)
library(rgeos)
library(influence.ME)
library(glmmTMB)
library(car)
library(stats)
library(maps)
library(ggplot2)
library(cowplot)
library(patchwork)

source("00a_Functions14092023.R")
source("00d_GLMERSelect_weights15062021.R")
source("00e_PlotDataGLMER_TMB11072023.R")
source("00g_GlmmTMB_predict_edit.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))


dataDir <- "12_ProjectionsDataframes/"
SRmodelDir <- "7_SpeciesRichnessModelOutputs/"

outDir <- "7_SpeciesRichnessModelOutputs/Projections/"
MainFigsDir <- "10_MainTextFigures/"
SuppTabsFigsDir <- "11_Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)
if(!dir.exists(MainFigsDir)) dir.create(MainFigsDir)
if(!dir.exists(SuppTabsFigsDir)) dir.create(SuppTabsFigsDir)

#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#Read projection data
MaizeProjDF_Earthstat <- readRDS(paste0(dataDir, "maize_ProjDF.rds"))
SoyProjDF_Earthstat <- readRDS(paste0(dataDir, "soybean_ProjDF.rds"))
WheatProjDF_Earthstat <- readRDS(paste0(dataDir, "wheat_ProjDF.rds"))
RiceProjDF_Earthstat <- readRDS(paste0(dataDir, "rice_ProjDF.rds"))

#Read model and model data
MaizeEstimates_SR <- readRDS(paste0(SRmodelDir, "MaizeEstimates_SR.rds"))
SoyEstimates_SR <- readRDS(paste0(SRmodelDir, "SoyEstimates_SR.rds"))
WheatEstimates_SR <- readRDS(paste0(SRmodelDir, "WheatEstimates_SR.rds"))
RiceEstimates_SR <- readRDS(paste0(SRmodelDir, "RiceEstimates_SR.rds"))


####  create data for projections ####
####  Wheat ####
WheatModelDF_df_current_pv <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_SR[[6]][[1]]),
                                             OrigData = WheatEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "present")

WheatModelDF_df_future_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_SR[[6]][[1]]),
                                          OrigData = WheatEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_rs", WheatEstimates_SR[[6]][[1]]),
                                         OrigData = WheatEstimates_SR[[2]][[1]],
                                         data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                         time = "future",
                                         gapClosing = TRUE)

WheatModelDF_df_current_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_SR[[6]][[1]]),
                                           OrigData = WheatEstimates_SR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           time = "present")

WheatModelDF_df_future_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_SR[[6]][[1]]),
                                          OrigData = WheatEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_SR[[6]][[1]]),
                                             OrigData = WheatEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

####  Rice ####
RiceModelDF_df_current_pv <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                             OrigData = RiceEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                             time = "present")

RiceModelDF_df_future_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                          OrigData = RiceEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          time = "future")

RiceModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                             OrigData = RiceEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

RiceModelDF_df_current_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                           OrigData = RiceEstimates_SR[[2]][[1]],
                                           data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                           time = "present")

RiceModelDF_df_future_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                          OrigData = RiceEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          time = "future")

RiceModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                             OrigData = RiceEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

####  Soy ####
SoyModelDF_df_current_pv <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                             OrigData = SoyEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             time = "present")

SoyModelDF_df_future_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                          OrigData = SoyEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                          time = "future")

SoyModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                             OrigData = SoyEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

SoyModelDF_df_current_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                           OrigData = SoyEstimates_SR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "present")

SoyModelDF_df_future_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                          OrigData = SoyEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                          time = "future")

SoyModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                             OrigData = SoyEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

####  Maize ####
MaizeModelDF_df_current_pv <- proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_SR[[6]][[1]]),
                                             OrigData = MaizeEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "present")

MaizeModelDF_df_future_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_SR[[6]][[1]]),
                                          OrigData = MaizeEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_SR[[6]][[1]]),
                                             OrigData = MaizeEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

MaizeModelDF_df_current_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_SR[[6]][[1]]),
                                           OrigData = MaizeEstimates_SR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           time = "present")

MaizeModelDF_df_future_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_SR[[6]][[1]]),
                                          OrigData = MaizeEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_SR[[6]][[1]]),
                                             OrigData = MaizeEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

#Maize
#Primary vegetation
#current biodiversity levels

MaizePred_current_pv<-predict(MaizeEstimates_SR[[1]][[1]], newdata = MaizeModelDF_df_current_pv, re.form = ~ 0, type = "response")
MaizePred_current_pv_df <- data.frame(x = MaizeModelDF_df_current_pv$x, 
                                      y = MaizeModelDF_df_current_pv$y, 
                                      #PerPrimVeg = MaizeModelDF_df_current_pv$primVeg_per_resampled, 
                                      #PerCropland = MaizeModelDF_df_current_pv$cropland_per_resampled, 
                                      MaizeHa = MaizeModelDF_df_current_pv$maize_HarvestedAreaHectares,
                                      MaizeRelFractions = MaizeModelDF_df_current_pv$maize_relativeFractions, 
                                      MaizeGap = MaizeModelDF_df_current_pv$maize_yieldgap,
                                      MaizeSRCurrentPV = MaizePred_current_pv)

#future biodiversity when increasing yield
MaizePred_future_pv<-predict(MaizeEstimates_SR[[1]][[1]], newdata = MaizeModelDF_df_future_pv, re.form = ~ 0, type = "response")
MaizePred_future_pv_df <- data.frame(x = MaizeModelDF_df_future_pv$x, y = MaizeModelDF_df_future_pv$y, MaizeSRFuturePV = MaizePred_future_pv)

SRPred <- merge(MaizePred_current_pv_df, MaizePred_future_pv_df, by = c("x", "y"), all = TRUE)
SRPred$MaizeSRchangePV <- ((SRPred$MaizeSRFuturePV - SRPred$MaizeSRCurrentPV)/SRPred$MaizeSRCurrentPV)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_pv<-predict(MaizeEstimates_SR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_pv_df <- data.frame(x = MaizeModelDF_df_Gapfuture_pv$x, y = MaizeModelDF_df_Gapfuture_pv$y, MaizeSRFuturePV_Gap = MaizePred_Gapfuture_pv)

SRPred <- merge(SRPred, MaizePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
SRPred$MaizeSRchangePV_Gap <- ((SRPred$MaizeSRFuturePV_Gap - SRPred$MaizeSRCurrentPV)/SRPred$MaizeSRCurrentPV)*100 


############################################
#Cropland#
#Current yields

MaizePred_current_cl<-predict(MaizeEstimates_SR[[1]][[1]], newdata = MaizeModelDF_df_current_cl, re.form = ~ 0, type = "response")
MaizePred_current_cl_df <- data.frame(x = MaizeModelDF_df_current_cl$x, y = MaizeModelDF_df_current_cl$y, MaizeSRCurrentCL = MaizePred_current_cl)

SRPred <- merge(SRPred, MaizePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
MaizePred_future_cl<-predict(MaizeEstimates_SR[[1]][[1]], newdata = MaizeModelDF_df_future_cl, re.form = ~ 0, type = "response")
MaizePred_future_cl_df <- data.frame(x = MaizeModelDF_df_future_cl$x, y = MaizeModelDF_df_future_cl$y, MaizeSRFutureCL = MaizePred_future_cl)

SRPred <- merge(SRPred, MaizePred_future_cl_df, by = c("x", "y"), all = TRUE)
SRPred$MaizeSRchangeCL <- ((SRPred$MaizeSRFutureCL - SRPred$MaizeSRCurrentCL)/SRPred$MaizeSRCurrentCL)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_cl<-predict(MaizeEstimates_SR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_cl_df <- data.frame(x = MaizeModelDF_df_Gapfuture_cl$x, y = MaizeModelDF_df_Gapfuture_cl$y, MaizeSRFutureCL_Gap = MaizePred_Gapfuture_cl)

SRPred <- merge(SRPred, MaizePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
SRPred$MaizeSRchangeCL_Gap <- ((SRPred$MaizeSRFutureCL_Gap - SRPred$MaizeSRCurrentCL)/SRPred$MaizeSRCurrentCL)*100 


##############################
#############################
###############################

#Soy
#Primary vegetation
#current biodiversity levels

SoyPred_current_pv<-predict(SoyEstimates_SR[[1]][[1]], newdata = SoyModelDF_df_current_pv, re.form = ~ 0, type = "response")
SoyPred_current_pv_df <- data.frame(x = SoyModelDF_df_current_pv$x, 
                                      y = SoyModelDF_df_current_pv$y, 
                                    SoyHa = SoyModelDF_df_current_pv$soybean_HarvestedAreaHectares,
                                      SoyRelFractions = SoyModelDF_df_current_pv$soybean_relativeFractions, 
                                    SoyGap = SoyModelDF_df_current_pv$soybean_yieldgap,
                                    SoySRCurrentPV = SoyPred_current_pv)

SRPred <- merge(SRPred, SoyPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_pv<-predict(SoyEstimates_SR[[1]][[1]], newdata = SoyModelDF_df_future_pv, re.form = ~ 0, type = "response")
SoyPred_future_pv_df <- data.frame(x = SoyModelDF_df_future_pv$x, y = SoyModelDF_df_future_pv$y, SoySRFuturePV = SoyPred_future_pv)

SRPred <- merge(SRPred, SoyPred_future_pv_df, by = c("x", "y"), all = TRUE)
SRPred$SoySRchangePV <- ((SRPred$SoySRFuturePV - SRPred$SoySRCurrentPV)/SRPred$SoySRCurrentPV)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_pv<-predict(SoyEstimates_SR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_pv_df <- data.frame(x = SoyModelDF_df_Gapfuture_pv$x, y = SoyModelDF_df_Gapfuture_pv$y, SoySRFuturePV_Gap = SoyPred_Gapfuture_pv)

SRPred <- merge(SRPred, SoyPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
SRPred$SoySRchangePV_Gap <- ((SRPred$SoySRFuturePV_Gap - SRPred$SoySRCurrentPV)/SRPred$SoySRCurrentPV)*100 


############################################
#Cropland#
#Current yields

SoyPred_current_cl<-predict(SoyEstimates_SR[[1]][[1]], newdata = SoyModelDF_df_current_cl, re.form = ~ 0, type = "response")
SoyPred_current_cl_df <- data.frame(x = SoyModelDF_df_current_cl$x, y = SoyModelDF_df_current_cl$y, SoySRCurrentCL = SoyPred_current_cl)

SRPred <- merge(SRPred, SoyPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_cl<-predict(SoyEstimates_SR[[1]][[1]], newdata = SoyModelDF_df_future_cl, re.form = ~ 0, type = "response")
SoyPred_future_cl_df <- data.frame(x = SoyModelDF_df_future_cl$x, y = SoyModelDF_df_future_cl$y, SoySRFutureCL = SoyPred_future_cl)

SRPred <- merge(SRPred, SoyPred_future_cl_df, by = c("x", "y"), all = TRUE)
SRPred$SoySRchangeCL <- ((SRPred$SoySRFutureCL - SRPred$SoySRCurrentCL)/SRPred$SoySRCurrentCL)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_cl<-predict(SoyEstimates_SR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_cl_df <- data.frame(x = SoyModelDF_df_Gapfuture_cl$x, y = SoyModelDF_df_Gapfuture_cl$y, SoySRFutureCL_Gap = SoyPred_Gapfuture_cl)

SRPred <- merge(SRPred, SoyPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
SRPred$SoySRchangeCL_Gap <- ((SRPred$SoySRFutureCL_Gap - SRPred$SoySRCurrentCL)/SRPred$SoySRCurrentCL)*100 


##############################
#############################
###############################

##############################
#############################
###############################

#Wheat
#Primary vegetation
#current biodiversity levels

WheatPred_current_pv<-predict(WheatEstimates_SR[[1]][[1]], newdata = WheatModelDF_df_current_pv, re.form = ~ 0, type = "response")
WheatPred_current_pv_df <- data.frame(x = WheatModelDF_df_current_pv$x, 
                                    y = WheatModelDF_df_current_pv$y, 
                                    WheatHa = WheatModelDF_df_current_pv$wheat_HarvestedAreaHectares,
                                    WheatRelFractions = WheatModelDF_df_current_pv$wheat_relativeFractions, 
                                    WheatGap = WheatModelDF_df_current_pv$wheat_yieldgap,
                                    WheatSRCurrentPV = WheatPred_current_pv)

SRPred <- merge(SRPred, WheatPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_pv<-predict(WheatEstimates_SR[[1]][[1]], newdata = WheatModelDF_df_future_pv, re.form = ~ 0, type = "response")
WheatPred_future_pv_df <- data.frame(x = WheatModelDF_df_future_pv$x, y = WheatModelDF_df_future_pv$y, WheatSRFuturePV = WheatPred_future_pv)

SRPred <- merge(SRPred, WheatPred_future_pv_df, by = c("x", "y"), all = TRUE)
SRPred$WheatSRchangePV <- ((SRPred$WheatSRFuturePV - SRPred$WheatSRCurrentPV)/SRPred$WheatSRCurrentPV)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_pv<-predict(WheatEstimates_SR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_pv_df <- data.frame(x = WheatModelDF_df_Gapfuture_pv$x, y = WheatModelDF_df_Gapfuture_pv$y, WheatSRFuturePV_Gap = WheatPred_Gapfuture_pv)

SRPred <- merge(SRPred, WheatPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
SRPred$WheatSRchangePV_Gap <- ((SRPred$WheatSRFuturePV_Gap - SRPred$WheatSRCurrentPV)/SRPred$WheatSRCurrentPV)*100 


############################################
#Cropland#
#Current yields

WheatPred_current_cl<-predict(WheatEstimates_SR[[1]][[1]], newdata = WheatModelDF_df_current_cl, re.form = ~ 0, type = "response")
WheatPred_current_cl_df <- data.frame(x = WheatModelDF_df_current_cl$x, y = WheatModelDF_df_current_cl$y, WheatSRCurrentCL = WheatPred_current_cl)

SRPred <- merge(SRPred, WheatPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_cl<-predict(WheatEstimates_SR[[1]][[1]], newdata = WheatModelDF_df_future_cl, re.form = ~ 0, type = "response")
WheatPred_future_cl_df <- data.frame(x = WheatModelDF_df_future_cl$x, y = WheatModelDF_df_future_cl$y, WheatSRFutureCL = WheatPred_future_cl)

SRPred <- merge(SRPred, WheatPred_future_cl_df, by = c("x", "y"), all = TRUE)
SRPred$WheatSRchangeCL <- ((SRPred$WheatSRFutureCL - SRPred$WheatSRCurrentCL)/SRPred$WheatSRCurrentCL)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_cl<-predict(WheatEstimates_SR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_cl_df <- data.frame(x = WheatModelDF_df_Gapfuture_cl$x, y = WheatModelDF_df_Gapfuture_cl$y, WheatSRFutureCL_Gap = WheatPred_Gapfuture_cl)

SRPred <- merge(SRPred, WheatPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
SRPred$WheatSRchangeCL_Gap <- ((SRPred$WheatSRFutureCL_Gap - SRPred$WheatSRCurrentCL)/SRPred$WheatSRCurrentCL)*100 

##############################
#############################
###############################
##############################
#############################
###############################

#Rice
#Primary vegetation
#current biodiversity levels

RicePred_current_pv<-predict(RiceEstimates_SR[[1]][[1]], newdata = RiceModelDF_df_current_pv, re.form = ~ 0, type = "response")
RicePred_current_pv_df <- data.frame(x = RiceModelDF_df_current_pv$x, 
                                    y = RiceModelDF_df_current_pv$y, 
                                    RiceHa = RiceModelDF_df_current_pv$rice_HarvestedAreaHectares,
                                    RiceRelFractions = RiceModelDF_df_current_pv$rice_relativeFractions, 
                                    RiceGap = RiceModelDF_df_current_pv$rice_yieldgap,
                                    RiceSRCurrentPV = RicePred_current_pv)

SRPred <- merge(SRPred, RicePred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_pv<-predict(RiceEstimates_SR[[1]][[1]], newdata = RiceModelDF_df_future_pv, re.form = ~ 0, type = "response")
RicePred_future_pv_df <- data.frame(x = RiceModelDF_df_future_pv$x, y = RiceModelDF_df_future_pv$y, RiceSRFuturePV = RicePred_future_pv)

SRPred <- merge(SRPred, RicePred_future_pv_df, by = c("x", "y"), all = TRUE)
SRPred$RiceSRchangePV <- ((SRPred$RiceSRFuturePV - SRPred$RiceSRCurrentPV)/SRPred$RiceSRCurrentPV)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_pv<-predict(RiceEstimates_SR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
RicePred_Gapfuture_pv_df <- data.frame(x = RiceModelDF_df_Gapfuture_pv$x, y = RiceModelDF_df_Gapfuture_pv$y, RiceSRFuturePV_Gap = RicePred_Gapfuture_pv)

SRPred <- merge(SRPred, RicePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
SRPred$RiceSRchangePV_Gap <- ((SRPred$RiceSRFuturePV_Gap - SRPred$RiceSRCurrentPV)/SRPred$RiceSRCurrentPV)*100 


############################################
#Cropland#
#Current yields

RicePred_current_cl<-predict(RiceEstimates_SR[[1]][[1]], newdata = RiceModelDF_df_current_cl, re.form = ~ 0, type = "response")
RicePred_current_cl_df <- data.frame(x = RiceModelDF_df_current_cl$x, y = RiceModelDF_df_current_cl$y, RiceSRCurrentCL = RicePred_current_cl)

SRPred <- merge(SRPred, RicePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_cl<-predict(RiceEstimates_SR[[1]][[1]], newdata = RiceModelDF_df_future_cl, re.form = ~ 0, type = "response")
RicePred_future_cl_df <- data.frame(x = RiceModelDF_df_future_cl$x, y = RiceModelDF_df_future_cl$y, RiceSRFutureCL = RicePred_future_cl)

SRPred <- merge(SRPred, RicePred_future_cl_df, by = c("x", "y"), all = TRUE)
SRPred$RiceSRchangeCL <- ((SRPred$RiceSRFutureCL - SRPred$RiceSRCurrentCL)/SRPred$RiceSRCurrentCL)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_cl<-predict(RiceEstimates_SR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
RicePred_Gapfuture_cl_df <- data.frame(x = RiceModelDF_df_Gapfuture_cl$x, y = RiceModelDF_df_Gapfuture_cl$y, RiceSRFutureCL_Gap = RicePred_Gapfuture_cl)

SRPred <- merge(SRPred, RicePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
SRPred$RiceSRchangeCL_Gap <- ((SRPred$RiceSRFutureCL_Gap - SRPred$RiceSRCurrentCL)/SRPred$RiceSRCurrentCL)*100 

SRPred[is.na(SRPred)] <- 0

####
####  Land use data ####
####
####

MaizeLU <- cbind(x = MaizeModelDF_df_current_pv$x, 
                  y = MaizeModelDF_df_current_pv$y, 
                  PerPrimVeg = MaizeModelDF_df_current_pv$primVeg_per_resampled, 
                  PerCropland = MaizeModelDF_df_current_pv$cropland_per_resampled)

SoyLU <- cbind(x = SoyModelDF_df_current_pv$x, 
                 y = SoyModelDF_df_current_pv$y, 
                 PerPrimVeg = SoyModelDF_df_current_pv$primVeg_per_resampled, 
                 PerCropland = SoyModelDF_df_current_pv$cropland_per_resampled)

WheatLU <- cbind(x = WheatModelDF_df_current_pv$x, 
                 y = WheatModelDF_df_current_pv$y, 
                 PerPrimVeg = WheatModelDF_df_current_pv$primVeg_per_resampled, 
                 PerCropland = WheatModelDF_df_current_pv$cropland_per_resampled)

RiceLU <- cbind(x = RiceModelDF_df_current_pv$x, 
                 y = RiceModelDF_df_current_pv$y, 
                 PerPrimVeg = RiceModelDF_df_current_pv$primVeg_per_resampled, 
                 PerCropland = RiceModelDF_df_current_pv$cropland_per_resampled)

LUdata <- rbind(MaizeLU, SoyLU, WheatLU, RiceLU)
LUdata <- as.data.frame(LUdata[!(duplicated(LUdata)),])

SRPred <- merge(SRPred, LUdata, by = c("x", "y"), all = TRUE)

####
####
####
SRPred$MaizeCumulativeSRchange <- (SRPred$MaizeSRchangeCL*SRPred$MaizeRelFractions) * SRPred$PerCropland +
  (SRPred$MaizeSRchangePV*SRPred$MaizeRelFractions) * SRPred$PerPrimVeg

SRPred$SoyCumulativeSRchange <- (SRPred$SoySRchangeCL*SRPred$SoyRelFractions) * SRPred$PerCropland +
  (SRPred$SoySRchangePV*SRPred$SoyRelFractions) * SRPred$PerPrimVeg

SRPred$WheatCumulativeSRchange <- (SRPred$WheatSRchangeCL*SRPred$WheatRelFractions) * SRPred$PerCropland +
  (SRPred$WheatSRchangePV*SRPred$WheatRelFractions) * SRPred$PerPrimVeg

SRPred$RiceCumulativeSRchange <- (SRPred$RiceSRchangeCL*SRPred$RiceRelFractions) * SRPred$PerCropland +
  (SRPred$RiceSRchangePV*SRPred$RiceRelFractions) * SRPred$PerPrimVeg

SRPred$CumulativeSRchange <- (SRPred$MaizeSRchangeCL*SRPred$MaizeRelFractions + 
  SRPred$SoySRchangeCL*SRPred$SoyRelFractions + 
  SRPred$WheatSRchangeCL*SRPred$WheatRelFractions +
  SRPred$RiceSRchangeCL*SRPred$RiceRelFractions) * SRPred$PerCropland +
  (SRPred$MaizeSRchangePV*SRPred$MaizeRelFractions + 
     SRPred$SoySRchangePV*SRPred$SoyRelFractions + 
     SRPred$WheatSRchangePV*SRPred$WheatRelFractions +
     SRPred$RiceSRchangePV*SRPred$RiceRelFractions) * SRPred$PerPrimVeg

#percentage cells with decrease in SR
table(SRPred$CumulativeSRchange < 0)/nrow(SRPred)

# FALSE      TRUE 
# 0.1772442 0.8227558 

mean(SRPred$CumulativeSRchange)
# -0.7272757

median(SRPred$CumulativeSRchange)
#-0.562197

SRPred$CumulativeSRchange_Gap <- (SRPred$MaizeSRchangeCL_Gap*SRPred$MaizeRelFractions + 
                                SRPred$SoySRchangeCL_Gap*SRPred$SoyRelFractions + 
                                SRPred$WheatSRchangeCL_Gap*SRPred$WheatRelFractions +
                                SRPred$RiceSRchangeCL_Gap*SRPred$RiceRelFractions) * SRPred$PerCropland +
  (SRPred$MaizeSRchangePV_Gap*SRPred$MaizeRelFractions + 
     SRPred$SoySRchangePV_Gap*SRPred$SoyRelFractions + 
     SRPred$WheatSRchangePV_Gap*SRPred$WheatRelFractions +
     SRPred$RiceSRchangePV_Gap*SRPred$RiceRelFractions) * SRPred$PerPrimVeg

#percentage cells with decrease in SR
table(SRPred$CumulativeSRchange_Gap < 0)/nrow(SRPred)

# FALSE      TRUE 
# 0.2050659 0.7949341 

mean(SRPred$CumulativeSRchange_Gap)
# -1.553686

median(SRPred$CumulativeSRchange_Gap)
#-0.9116957

saveRDS(SRPred, file = paste0(outDir, "SRPred.rds"))

####  Plotting  ####
####  One tonne increase in yield ####
#SRPred_plottingDF <- data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$CumulativeSRchange)
#SRPred <- readRDS(paste0(outDir, "SRPred.rds"))
SRPred_plotting <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$CumulativeSRchange), 
                                 crs = MyCRS)
#change the gcs for plotting
SRPred_plotting <- projectRaster(SRPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SRPred_plottingDF <- as.data.frame(SRPred_plotting, na.rm = TRUE, xy = TRUE)
SRPred_plottingDF$mapping <- NA 
SRPred_plottingDF$mapping[SRPred_plottingDF$z <= -50] <- 1
SRPred_plottingDF$mapping[SRPred_plottingDF$z <= -25 & SRPred_plottingDF$z > -50] <- 2
SRPred_plottingDF$mapping[SRPred_plottingDF$z <= -10 & SRPred_plottingDF$z > -25] <- 3
SRPred_plottingDF$mapping[SRPred_plottingDF$z < 0 & SRPred_plottingDF$z > -10] <- 4
SRPred_plottingDF$mapping[SRPred_plottingDF$z == 0] <- 5
SRPred_plottingDF$mapping[SRPred_plottingDF$z < 10 & SRPred_plottingDF$z > 0] <- 6
SRPred_plottingDF$mapping[SRPred_plottingDF$z < 25 & SRPred_plottingDF$z >= 10] <- 7
SRPred_plottingDF$mapping[SRPred_plottingDF$z < 50 & SRPred_plottingDF$z >= 25] <- 8
SRPred_plottingDF$mapping[SRPred_plottingDF$z >= 50] <- 9
SRPred_plottingDF$mapping[which.min(SRPred_plottingDF$mapping)] <- 0



####  Closing yield gaps ####
#SRPred_plottingDF <- data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$CumulativeSRchange)
SRGapPred_plotting <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$CumulativeSRchange_Gap), 
                                 crs = MyCRS)
#change the gcs for pltotting
SRGapPred_plotting <- projectRaster(SRGapPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
SRGapPred_plottingDF <- as.data.frame(SRGapPred_plotting, na.rm = TRUE, xy = TRUE)
SRGapPred_plottingDF$mapping <- NA 
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z <= -50] <- 1
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z <= -25 & SRGapPred_plottingDF$z > -50] <- 2
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z <= -10 & SRGapPred_plottingDF$z > -25] <- 3
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z < 0 & SRGapPred_plottingDF$z > -10] <- 4
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z == 0] <- 5
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z < 10 & SRGapPred_plottingDF$z > 0] <- 6
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z < 25 & SRGapPred_plottingDF$z >= 10] <- 7 
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z < 50 & SRGapPred_plottingDF$z >= 25] <- 8
SRGapPred_plottingDF$mapping[SRGapPred_plottingDF$z >= 50] <- 9
SRGapPred_plottingDF$mapping[which.min(SRGapPred_plottingDF$mapping)] <- 0

# get worldmap for outline – this is in the ggplot package
world_map <- map_data("world")

# create plots
#### Main text  ####

SR_p <- ggplot(SRPred_plottingDF[!is.na(SRPred_plottingDF$mapping),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "","10%", "25%", "50%", "")) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "A") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


SRGap_p <- ggplot(SRGapPred_plottingDF[!is.na(SRGapPred_plottingDF$mapping),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "","10%", "25%", "50%", "")) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "B") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MyPlot <- SR_p + SRGap_p & theme(legend.position = "bottom")
MyPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(MainFigsDir, "SRProjCumulative.tiff"), 
        width = 25,
        height = 10,
        units = "cm")

####  Supporting material ####
####  Cultivated hectares ####
####  Maize ####

MaizeHa <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$MaizeHa), 
                                       crs = MyCRS)
#change the gcs for plotting
MaizeHa <- projectRaster(MaizeHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeHaDF <- as.data.frame(MaizeHa, na.rm = TRUE, xy = TRUE)

MaizeHa_p <- ggplot(MaizeHaDF[MaizeHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  #scale_colour_gradient(low = "steelblue", high = "yellow") + 
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(MaizeHaDF$z[MaizeHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(MaizeHaDF$z[MaizeHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(MaizeHaDF$z)), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "A") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Soy ####

SoyHa <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$SoyHa), 
                         crs = MyCRS)
#change the gcs for plotting
SoyHa <- projectRaster(SoyHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyHaDF <- as.data.frame(SoyHa, na.rm = TRUE, xy = TRUE)

SoyHa_p <- ggplot(SoyHaDF[SoyHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(SoyHaDF$z[SoyHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(SoyHaDF$z[SoyHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(SoyHaDF$z)), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "B") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Wheat ####

WheatHa <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$WheatHa), 
                         crs = MyCRS)
#change the gcs for plotting
WheatHa <- projectRaster(WheatHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
WheatHaDF <- as.data.frame(WheatHa, na.rm = TRUE, xy = TRUE)

WheatHa_p <- ggplot(WheatHaDF[WheatHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(WheatHaDF$z[WheatHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(WheatHaDF$z[WheatHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(WheatHaDF$z)), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "C") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Rice ####

RiceHa <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$RiceHa), 
                         crs = MyCRS)
#change the gcs for plotting
RiceHa <- projectRaster(RiceHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
RiceHaDF <- as.data.frame(RiceHa, na.rm = TRUE, xy = TRUE)

RiceHa_p <- ggplot(RiceHaDF[RiceHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(RiceHaDF$z[RiceHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(RiceHaDF$z[RiceHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(RiceHaDF$z)), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "D") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MaizeHa_p + SoyHa_p + WheatHa_p + RiceHa_p

ggsave2(filename = paste0(SuppTabsFigsDir, "CultivatedHaAllCRops.tiff"), 
        width = 25,
        height = 15,
        units = "cm")

######################
####  Yield gaps ####
####    Maize    ####
######################

MaizeGap <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$MaizeGap), 
                         crs = MyCRS)
#change the gcs for plotting
MaizeGap <- projectRaster(MaizeGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeGapDF <- as.data.frame(MaizeGap, na.rm = TRUE, xy = TRUE)

MaizeGap_p <- ggplot(MaizeGapDF[MaizeHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_gradient(low = "steelblue", high = "yellow") + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "A") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Soy ####

SoyGap <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$SoyGap), 
                       crs = MyCRS)
#change the gcs for plotting
SoyGap <- projectRaster(SoyGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyGapDF <- as.data.frame(SoyGap, na.rm = TRUE, xy = TRUE)

SoyGap_p <- ggplot(SoyGapDF[SoyHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_gradient(low = "steelblue", high = "yellow") + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "B") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Wheat ####

WheatGap <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$WheatGap), 
                         crs = MyCRS)
#change the gcs for plotting
WheatGap <- projectRaster(WheatGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
WheatGapDF <- as.data.frame(WheatGap, na.rm = TRUE, xy = TRUE)

WheatGap_p <- ggplot(WheatGapDF[WheatHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_gradient(low = "steelblue", high = "yellow") + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "C") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Rice ####

RiceGap <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$RiceGap), 
                        crs = MyCRS)
#change the gcs for plotting
RiceGap <- projectRaster(RiceGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
RiceGapDF <- as.data.frame(RiceGap, na.rm = TRUE, xy = TRUE)

RiceGap_p <- ggplot(RiceGapDF[RiceHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_gradient(low = "steelblue", high = "yellow") + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "D") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MaizeGap_p + SoyGap_p + WheatGap_p + RiceGap_p

ggsave2(filename = paste0(SuppTabsFigsDir, "YieldGapAllCRops.tiff"), 
        width = 25,
        height = 15,
        units = "cm")

############################
#### SR change per crop ####
####        Maize       ####
############################

MaizeSRChange <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$MaizeCumulativeSRchange), 
                         crs = MyCRS)
#change the gcs for plotting
MaizeSRChange <- projectRaster(MaizeSRChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeSRChangeDF <- as.data.frame(MaizeSRChange, na.rm = TRUE, xy = TRUE)

MaizeSRChange_p <- ggplot(MaizeSRChangeDF[MaizeHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  #scale_colour_gradient(low = "steelblue", high = "yellow") + 
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(MaizeSRChangeDF$z[MaizeHaDF$z != 0]), -7, -6, -5, -4, -3, -2, -1, -0.5, -0.25, -0.1, -0.05), labels = c("", "-7%", "-6%", "-5%", "-4%", "-3%", "-2%", "-1%", "-0.5%", "-0.25%", "-0.1%", "-0.05%"), values = rescale(c(min(MaizeSRChangeDF$z[MaizeHaDF$z != 0]), -7, -6, -5, -4, -3, -2, -1, -0.5, -0.25, -0.1, max(MaizeSRChangeDF$z[MaizeHaDF$z != 0])), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "A") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.7,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Soy ####

SoySRChange <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$SoyCumulativeSRchange), 
                       crs = MyCRS)
#change the gcs for plotting
SoySRChange <- projectRaster(SoySRChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoySRChangeDF <- as.data.frame(SoySRChange, na.rm = TRUE, xy = TRUE)

SoySRChange_p <- ggplot(SoySRChangeDF[SoyHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_gradient(low = "#ffffbf", high = "#ffffbf") + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "B") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.7,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Wheat ####

WheatSRChange <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$WheatCumulativeSRchange), 
                         crs = MyCRS)
#change the gcs for plotting
WheatSRChange <- projectRaster(WheatSRChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
WheatSRChangeDF <- as.data.frame(WheatSRChange, na.rm = TRUE, xy = TRUE)

WheatSRChange_p <- ggplot(WheatSRChangeDF[WheatHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(WheatSRChangeDF$z[WheatHaDF$z != 0]), -5, -2.5, -2, -1, -0.5, 0, 0.5, 1), labels = c("", "-5%", "-2.5%", "-2%", "-1%", "-0.5%", "0%", "0.5%", "1%"), values = rescale(c(min(WheatSRChangeDF$z[WheatHaDF$z != 0]), -5, -2.5, -2, -1, -0.5, 0, 0.5, max(WheatSRChangeDF$z[WheatHaDF$z != 0])), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "C") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.7,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Rice ####

RiceSRChange <- rasterFromXYZ(xyz = data.frame(x = SRPred$x, y = SRPred$y, z = SRPred$RiceCumulativeSRchange), 
                        crs = MyCRS)
#change the gcs for plotting
RiceSRChange <- projectRaster(RiceSRChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
RiceSRChangeDF <- as.data.frame(RiceSRChange, na.rm = TRUE, xy = TRUE)

RiceSRChange_p <- ggplot(RiceSRChangeDF[RiceHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(RiceSRChangeDF$z[WheatHaDF$z != 0]), -4, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 5, 10), labels = c("", "-4%", "-2%", "-1%", "-0.5%", "-0.25%", "0%", "0.25%", "0.5%", "1%", "2%", "5%", "10%"), values = rescale(c(min(RiceSRChangeDF$z[RiceHaDF$z != 0]), -4, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 5, 10, max(RiceSRChangeDF$z[RiceHaDF$z != 0])), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "D") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.7,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MaizeSRChange_p + SoySRChange_p + WheatSRChange_p + RiceSRChange_p

ggsave2(filename = paste0(SuppTabsFigsDir, "CumulativeSRChangeAllCRops.tiff"), 
        width = 25,
        height = 15,
        units = "cm")
