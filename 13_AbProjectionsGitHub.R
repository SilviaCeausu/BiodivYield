##########################################################
####    ABUNDANCE PROJECTIONs  ################### 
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
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
source("00g_GlmmTMB_predict_edit.R")

dataDir <- "12_ProjectionsDataframes/"
AbmodelDir <- "8_AbundanceModelOutputs/"

outDir <- "8_AbundanceModelOutputs/Projections/"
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
MaizeEstimates_Ab <- readRDS(paste0(AbmodelDir, "MaizeEstimates_Ab.rds"))
SoyEstimates_Ab <- readRDS(paste0(AbmodelDir, "SoyEstimates_Ab.rds"))
WheatEstimates_Ab <- readRDS(paste0(AbmodelDir, "WheatEstimates_Ab.rds"))
RiceEstimates_Ab <- readRDS(paste0(AbmodelDir, "RiceEstimates_Ab.rds"))


####  create data for projections ####
####  Wheat ####
WheatModelDF_df_current_pv <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                             OrigData = WheatEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "present")

WheatModelDF_df_future_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                          OrigData = WheatEstimates_Ab[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                             OrigData = WheatEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

WheatModelDF_df_current_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                           OrigData = WheatEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           time = "present")

WheatModelDF_df_future_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                          OrigData = WheatEstimates_Ab[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                             OrigData = WheatEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

####  Rice ####
RiceModelDF_df_current_pv <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_Ab[[6]][[1]]),
                                            OrigData = RiceEstimates_Ab[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "present")

RiceModelDF_df_future_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_Ab[[6]][[1]]),
                                         OrigData = RiceEstimates_Ab[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_Ab[[6]][[1]]),
                                            OrigData = RiceEstimates_Ab[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

RiceModelDF_df_current_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_Ab[[6]][[1]]),
                                          OrigData = RiceEstimates_Ab[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          time = "present")

RiceModelDF_df_future_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_Ab[[6]][[1]]),
                                         OrigData = RiceEstimates_Ab[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Cropland",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_Ab[[6]][[1]]),
                                            OrigData = RiceEstimates_Ab[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

####  Soy ####
SoyModelDF_df_current_pv <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                           OrigData = SoyEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "present")

SoyModelDF_df_future_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Primary vegetation",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                        OrigData = SoyEstimates_Ab[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                           OrigData = SoyEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

SoyModelDF_df_current_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                         OrigData = SoyEstimates_Ab[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         time = "present")

SoyModelDF_df_future_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Cropland",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                        OrigData = SoyEstimates_Ab[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                           OrigData = SoyEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

####  Maize ####
MaizeModelDF_df_current_pv <- proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_Ab[[6]][[1]]),
                                             OrigData = MaizeEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "present")

MaizeModelDF_df_future_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_Ab[[6]][[1]]),
                                          OrigData = MaizeEstimates_Ab[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_Ab[[6]][[1]]),
                                             OrigData = MaizeEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

MaizeModelDF_df_current_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_Ab[[6]][[1]]),
                                           OrigData = MaizeEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           time = "present")

MaizeModelDF_df_future_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_Ab[[6]][[1]]),
                                          OrigData = MaizeEstimates_Ab[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_Ab[[6]][[1]]),
                                             OrigData = MaizeEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

#Maize
#Primary vegetation
#current biodiversity levels

MaizePred_current_pv<-exp(predict(MaizeEstimates_Ab[[1]][[1]], newdata = MaizeModelDF_df_current_pv, re.form = ~ 0, type = "response"))
MaizePred_current_pv_df <- data.frame(x = MaizeModelDF_df_current_pv$x, 
                                      y = MaizeModelDF_df_current_pv$y, 
                                      #PerPrimVeg = MaizeModelDF_df_current_pv$primVeg_per_resampled, 
                                      #PerCropland = MaizeModelDF_df_current_pv$cropland_per_resampled, 
                                      MaizeHa = MaizeModelDF_df_current_pv$maize_HarvestedAreaHectares,
                                      MaizeRelFractions = MaizeModelDF_df_current_pv$maize_relativeFractions, 
                                      MaizeAbCurrentPV = MaizePred_current_pv)

#future biodiversity when increasing yield
MaizePred_future_pv<-exp(predict(MaizeEstimates_Ab[[1]][[1]], newdata = MaizeModelDF_df_future_pv, re.form = ~ 0, type = "response"))
MaizePred_future_pv_df <- data.frame(x = MaizeModelDF_df_future_pv$x, y = MaizeModelDF_df_future_pv$y, MaizeAbFuturePV = MaizePred_future_pv)

AbPred <- merge(MaizePred_current_pv_df, MaizePred_future_pv_df, by = c("x", "y"), all = TRUE)
AbPred$MaizeAbchangePV <- ((AbPred$MaizeAbFuturePV - AbPred$MaizeAbCurrentPV)/AbPred$MaizeAbCurrentPV)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_pv<-exp(predict(MaizeEstimates_Ab[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response"))
MaizePred_Gapfuture_pv_df <- data.frame(x = MaizeModelDF_df_Gapfuture_pv$x, y = MaizeModelDF_df_Gapfuture_pv$y, MaizeAbFuturePV_Gap = MaizePred_Gapfuture_pv)

AbPred <- merge(AbPred, MaizePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
AbPred$MaizeAbchangePV_Gap <- ((AbPred$MaizeAbFuturePV_Gap - AbPred$MaizeAbCurrentPV)/AbPred$MaizeAbCurrentPV)*100 


############################################
#Cropland#
#Current yields

MaizePred_current_cl<-exp(predict(MaizeEstimates_Ab[[1]][[1]], newdata = MaizeModelDF_df_current_cl, re.form = ~ 0, type = "response"))
MaizePred_current_cl_df <- data.frame(x = MaizeModelDF_df_current_cl$x, y = MaizeModelDF_df_current_cl$y, MaizeAbCurrentCL = MaizePred_current_cl)

AbPred <- merge(AbPred, MaizePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
MaizePred_future_cl<-exp(predict(MaizeEstimates_Ab[[1]][[1]], newdata = MaizeModelDF_df_future_cl, re.form = ~ 0, type = "response"))
MaizePred_future_cl_df <- data.frame(x = MaizeModelDF_df_future_cl$x, y = MaizeModelDF_df_future_cl$y, MaizeAbFutureCL = MaizePred_future_cl)

AbPred <- merge(AbPred, MaizePred_future_cl_df, by = c("x", "y"), all = TRUE)
AbPred$MaizeAbchangeCL <- ((AbPred$MaizeAbFutureCL - AbPred$MaizeAbCurrentCL)/AbPred$MaizeAbCurrentCL)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_cl<-exp(predict(MaizeEstimates_Ab[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response"))
MaizePred_Gapfuture_cl_df <- data.frame(x = MaizeModelDF_df_Gapfuture_cl$x, y = MaizeModelDF_df_Gapfuture_cl$y, MaizeAbFutureCL_Gap = MaizePred_Gapfuture_cl)

AbPred <- merge(AbPred, MaizePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
AbPred$MaizeAbchangeCL_Gap <- ((AbPred$MaizeAbFutureCL_Gap - AbPred$MaizeAbCurrentCL)/AbPred$MaizeAbCurrentCL)*100 


##############################
#############################
###############################

#Soy
#Primary vegetation
#current biodiversity levels

SoyPred_current_pv<-exp(predict(SoyEstimates_Ab[[1]][[1]], newdata = SoyModelDF_df_current_pv, re.form = ~ 0, type = "response"))
SoyPred_current_pv_df <- data.frame(x = SoyModelDF_df_current_pv$x, 
                                    y = SoyModelDF_df_current_pv$y, 
                                    SoyHa = SoyModelDF_df_current_pv$soybean_HarvestedAreaHectares,
                                    SoyRelFractions = SoyModelDF_df_current_pv$soybean_relativeFractions, 
                                    SoyAbCurrentPV = SoyPred_current_pv)

AbPred <- merge(AbPred, SoyPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_pv<-exp(predict(SoyEstimates_Ab[[1]][[1]], newdata = SoyModelDF_df_future_pv, re.form = ~ 0, type = "response"))
SoyPred_future_pv_df <- data.frame(x = SoyModelDF_df_future_pv$x, y = SoyModelDF_df_future_pv$y, SoyAbFuturePV = SoyPred_future_pv)

AbPred <- merge(AbPred, SoyPred_future_pv_df, by = c("x", "y"), all = TRUE)
AbPred$SoyAbchangePV <- ((AbPred$SoyAbFuturePV - AbPred$SoyAbCurrentPV)/AbPred$SoyAbCurrentPV)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_pv<-exp(predict(SoyEstimates_Ab[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response"))
SoyPred_Gapfuture_pv_df <- data.frame(x = SoyModelDF_df_Gapfuture_pv$x, y = SoyModelDF_df_Gapfuture_pv$y, SoyAbFuturePV_Gap = SoyPred_Gapfuture_pv)

AbPred <- merge(AbPred, SoyPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
AbPred$SoyAbchangePV_Gap <- ((AbPred$SoyAbFuturePV_Gap - AbPred$SoyAbCurrentPV)/AbPred$SoyAbCurrentPV)*100 


############################################
#Cropland#
#Current yields

SoyPred_current_cl<-exp(predict(SoyEstimates_Ab[[1]][[1]], newdata = SoyModelDF_df_current_cl, re.form = ~ 0, type = "response"))
SoyPred_current_cl_df <- data.frame(x = SoyModelDF_df_current_cl$x, y = SoyModelDF_df_current_cl$y, SoyAbCurrentCL = SoyPred_current_cl)

AbPred <- merge(AbPred, SoyPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_cl<-exp(predict(SoyEstimates_Ab[[1]][[1]], newdata = SoyModelDF_df_future_cl, re.form = ~ 0, type = "response"))
SoyPred_future_cl_df <- data.frame(x = SoyModelDF_df_future_cl$x, y = SoyModelDF_df_future_cl$y, SoyAbFutureCL = SoyPred_future_cl)

AbPred <- merge(AbPred, SoyPred_future_cl_df, by = c("x", "y"), all = TRUE)
AbPred$SoyAbchangeCL <- ((AbPred$SoyAbFutureCL - AbPred$SoyAbCurrentCL)/AbPred$SoyAbCurrentCL)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_cl<-exp(predict(SoyEstimates_Ab[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response"))
SoyPred_Gapfuture_cl_df <- data.frame(x = SoyModelDF_df_Gapfuture_cl$x, y = SoyModelDF_df_Gapfuture_cl$y, SoyAbFutureCL_Gap = SoyPred_Gapfuture_cl)

AbPred <- merge(AbPred, SoyPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
AbPred$SoyAbchangeCL_Gap <- ((AbPred$SoyAbFutureCL_Gap - AbPred$SoyAbCurrentCL)/AbPred$SoyAbCurrentCL)*100 


##############################
#############################
###############################

##############################
#############################
###############################

#Wheat
#Primary vegetation
#current biodiversity levels

WheatPred_current_pv<-exp(predict(WheatEstimates_Ab[[1]][[1]], newdata = WheatModelDF_df_current_pv, re.form = ~ 0, type = "response"))
WheatPred_current_pv_df <- data.frame(x = WheatModelDF_df_current_pv$x, 
                                      y = WheatModelDF_df_current_pv$y, 
                                      WheatHa = WheatModelDF_df_current_pv$wheat_HarvestedAreaHectares,
                                      WheatRelFractions = WheatModelDF_df_current_pv$wheat_relativeFractions, 
                                      WheatAbCurrentPV = WheatPred_current_pv)

AbPred <- merge(AbPred, WheatPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_pv<-exp(predict(WheatEstimates_Ab[[1]][[1]], newdata = WheatModelDF_df_future_pv, re.form = ~ 0, type = "response"))
WheatPred_future_pv_df <- data.frame(x = WheatModelDF_df_future_pv$x, y = WheatModelDF_df_future_pv$y, WheatAbFuturePV = WheatPred_future_pv)

AbPred <- merge(AbPred, WheatPred_future_pv_df, by = c("x", "y"), all = TRUE)
AbPred$WheatAbchangePV <- ((AbPred$WheatAbFuturePV - AbPred$WheatAbCurrentPV)/AbPred$WheatAbCurrentPV)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_pv<-exp(predict(WheatEstimates_Ab[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response"))
WheatPred_Gapfuture_pv_df <- data.frame(x = WheatModelDF_df_Gapfuture_pv$x, y = WheatModelDF_df_Gapfuture_pv$y, WheatAbFuturePV_Gap = WheatPred_Gapfuture_pv)

AbPred <- merge(AbPred, WheatPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
AbPred$WheatAbchangePV_Gap <- ((AbPred$WheatAbFuturePV_Gap - AbPred$WheatAbCurrentPV)/AbPred$WheatAbCurrentPV)*100 


############################################
#Cropland#
#Current yields

WheatPred_current_cl<-exp(predict(WheatEstimates_Ab[[1]][[1]], newdata = WheatModelDF_df_current_cl, re.form = ~ 0, type = "response"))
WheatPred_current_cl_df <- data.frame(x = WheatModelDF_df_current_cl$x, y = WheatModelDF_df_current_cl$y, WheatAbCurrentCL = WheatPred_current_cl)

AbPred <- merge(AbPred, WheatPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_cl<-exp(predict(WheatEstimates_Ab[[1]][[1]], newdata = WheatModelDF_df_future_cl, re.form = ~ 0, type = "response"))
WheatPred_future_cl_df <- data.frame(x = WheatModelDF_df_future_cl$x, y = WheatModelDF_df_future_cl$y, WheatAbFutureCL = WheatPred_future_cl)

AbPred <- merge(AbPred, WheatPred_future_cl_df, by = c("x", "y"), all = TRUE)
AbPred$WheatAbchangeCL <- ((AbPred$WheatAbFutureCL - AbPred$WheatAbCurrentCL)/AbPred$WheatAbCurrentCL)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_cl<-exp(predict(WheatEstimates_Ab[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response"))
WheatPred_Gapfuture_cl_df <- data.frame(x = WheatModelDF_df_Gapfuture_cl$x, y = WheatModelDF_df_Gapfuture_cl$y, WheatAbFutureCL_Gap = WheatPred_Gapfuture_cl)

AbPred <- merge(AbPred, WheatPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
AbPred$WheatAbchangeCL_Gap <- ((AbPred$WheatAbFutureCL_Gap - AbPred$WheatAbCurrentCL)/AbPred$WheatAbCurrentCL)*100 

##############################
#############################
###############################
##############################
#############################
###############################

#Rice
#Primary vegetation
#current biodiversity levels

RicePred_current_pv<-exp(predict(RiceEstimates_Ab[[1]][[1]], newdata = RiceModelDF_df_current_pv, re.form = ~ 0, type = "response"))
RicePred_current_pv_df <- data.frame(x = RiceModelDF_df_current_pv$x, 
                                     y = RiceModelDF_df_current_pv$y, 
                                     RiceHa = RiceModelDF_df_current_pv$rice_HarvestedAreaHectares,
                                     RiceRelFractions = RiceModelDF_df_current_pv$rice_relativeFractions, 
                                     RiceAbCurrentPV = RicePred_current_pv)

AbPred <- merge(AbPred, RicePred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_pv<-exp(predict(RiceEstimates_Ab[[1]][[1]], newdata = RiceModelDF_df_future_pv, re.form = ~ 0, type = "response"))
RicePred_future_pv_df <- data.frame(x = RiceModelDF_df_future_pv$x, y = RiceModelDF_df_future_pv$y, RiceAbFuturePV = RicePred_future_pv)

AbPred <- merge(AbPred, RicePred_future_pv_df, by = c("x", "y"), all = TRUE)
AbPred$RiceAbchangePV <- ((AbPred$RiceAbFuturePV - AbPred$RiceAbCurrentPV)/AbPred$RiceAbCurrentPV)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_pv<-exp(predict(RiceEstimates_Ab[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response"))
RicePred_Gapfuture_pv_df <- data.frame(x = RiceModelDF_df_Gapfuture_pv$x, y = RiceModelDF_df_Gapfuture_pv$y, RiceAbFuturePV_Gap = RicePred_Gapfuture_pv)

AbPred <- merge(AbPred, RicePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
AbPred$RiceAbchangePV_Gap <- ((AbPred$RiceAbFuturePV_Gap - AbPred$RiceAbCurrentPV)/AbPred$RiceAbCurrentPV)*100 


############################################
#Cropland#
#Current yields

RicePred_current_cl<-exp(predict(RiceEstimates_Ab[[1]][[1]], newdata = RiceModelDF_df_current_cl, re.form = ~ 0, type = "response"))
RicePred_current_cl_df <- data.frame(x = RiceModelDF_df_current_cl$x, y = RiceModelDF_df_current_cl$y, RiceAbCurrentCL = RicePred_current_cl)

AbPred <- merge(AbPred, RicePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_cl<-exp(predict(RiceEstimates_Ab[[1]][[1]], newdata = RiceModelDF_df_future_cl, re.form = ~ 0, type = "response"))
RicePred_future_cl_df <- data.frame(x = RiceModelDF_df_future_cl$x, y = RiceModelDF_df_future_cl$y, RiceAbFutureCL = RicePred_future_cl)

AbPred <- merge(AbPred, RicePred_future_cl_df, by = c("x", "y"), all = TRUE)
AbPred$RiceAbchangeCL <- ((AbPred$RiceAbFutureCL - AbPred$RiceAbCurrentCL)/AbPred$RiceAbCurrentCL)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_cl<-exp(predict(RiceEstimates_Ab[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response"))
RicePred_Gapfuture_cl_df <- data.frame(x = RiceModelDF_df_Gapfuture_cl$x, y = RiceModelDF_df_Gapfuture_cl$y, RiceAbFutureCL_Gap = RicePred_Gapfuture_cl)

AbPred <- merge(AbPred, RicePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
AbPred$RiceAbchangeCL_Gap <- ((AbPred$RiceAbFutureCL_Gap - AbPred$RiceAbCurrentCL)/AbPred$RiceAbCurrentCL)*100 

AbPred[is.na(AbPred)] <- 0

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

AbPred <- merge(AbPred, LUdata, by = c("x", "y"), all = TRUE)



####
####
####
AbPred$MaizeCumulativeAbchange <- (AbPred$MaizeAbchangeCL*AbPred$MaizeRelFractions) * AbPred$PerCropland +
  (AbPred$MaizeAbchangePV*AbPred$MaizeRelFractions) * AbPred$PerPrimVeg

AbPred$SoyCumulativeAbchange <- (AbPred$SoyAbchangeCL*AbPred$SoyRelFractions) * AbPred$PerCropland +
  (AbPred$SoyAbchangePV*AbPred$SoyRelFractions) * AbPred$PerPrimVeg

AbPred$WheatCumulativeAbchange <- (AbPred$WheatAbchangeCL*AbPred$WheatRelFractions) * AbPred$PerCropland +
  (AbPred$WheatAbchangePV*AbPred$WheatRelFractions) * AbPred$PerPrimVeg

AbPred$RiceCumulativeAbchange <- (AbPred$RiceAbchangeCL*AbPred$RiceRelFractions) * AbPred$PerCropland +
  (AbPred$RiceAbchangePV*AbPred$RiceRelFractions) * AbPred$PerPrimVeg

AbPred$CumulativeAbchange <- (AbPred$MaizeAbchangeCL*AbPred$MaizeRelFractions + 
                                AbPred$SoyAbchangeCL*AbPred$SoyRelFractions + 
                                AbPred$WheatAbchangeCL*AbPred$WheatRelFractions +
                                AbPred$RiceAbchangeCL*AbPred$RiceRelFractions) * AbPred$PerCropland +
  (AbPred$MaizeAbchangePV*AbPred$MaizeRelFractions + 
     AbPred$SoyAbchangePV*AbPred$SoyRelFractions + 
     AbPred$WheatAbchangePV*AbPred$WheatRelFractions +
     AbPred$RiceAbchangePV*AbPred$RiceRelFractions) * AbPred$PerPrimVeg

#percentage cells with decrease in abundance
table(AbPred$CumulativeAbchange < 0)/nrow(AbPred)

# FALSE     TRUE 
# 0.192617 0.807383 

mean(AbPred$CumulativeAbchange)
# -2.339022

median(AbPred$CumulativeAbchange)
#-1.182983

AbPred$CumulativeAbchange_Gap <- (AbPred$MaizeAbchangeCL_Gap*AbPred$MaizeRelFractions + 
                                    AbPred$SoyAbchangeCL_Gap*AbPred$SoyRelFractions + 
                                    AbPred$WheatAbchangeCL_Gap*AbPred$WheatRelFractions +
                                    AbPred$RiceAbchangeCL_Gap*AbPred$RiceRelFractions) * AbPred$PerCropland +
  (AbPred$MaizeAbchangePV_Gap*AbPred$MaizeRelFractions + 
     AbPred$SoyAbchangePV_Gap*AbPred$SoyRelFractions + 
     AbPred$WheatAbchangePV_Gap*AbPred$WheatRelFractions +
     AbPred$RiceAbchangePV_Gap*AbPred$RiceRelFractions) * AbPred$PerPrimVeg

#percentage cells with decrease in Ab
table(AbPred$CumulativeAbchange_Gap < 0)/nrow(AbPred)

# FALSE      TRUE 
# 0.2169354 0.7830646 

mean(AbPred$CumulativeAbchange_Gap)
#  -3.1541

median(AbPred$CumulativeAbchange_Gap)
# -1.751363

saveRDS(AbPred, file = paste0(outDir, "AbPred.rds"))


####  Plotting  ####
####  One tonne increase in yield ####
#AbPred_plottingDF <- data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$CumulativeAbchange)
#AbPred <- readRDS(paste0(outDir, "AbPred.rds"))
AbPred_plotting <- rasterFromXYZ(xyz = data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$CumulativeAbchange), 
                                 crs = MyCRS)
#change the gcs for pltotting
AbPred_plotting <- projectRaster(AbPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
AbPred_plottingDF <- as.data.frame(AbPred_plotting, na.rm = TRUE, xy = TRUE)
AbPred_plottingDF$mapping <- NA 
AbPred_plottingDF$mapping[AbPred_plottingDF$z <= -50] <- 1
AbPred_plottingDF$mapping[AbPred_plottingDF$z <= -25 & AbPred_plottingDF$z > -50] <- 2
AbPred_plottingDF$mapping[AbPred_plottingDF$z <= -10 & AbPred_plottingDF$z > -25] <- 3
AbPred_plottingDF$mapping[AbPred_plottingDF$z < 0 & AbPred_plottingDF$z > -10] <- 4
AbPred_plottingDF$mapping[AbPred_plottingDF$z == 0] <- 5
AbPred_plottingDF$mapping[AbPred_plottingDF$z < 10 & AbPred_plottingDF$z > 0] <- 6
AbPred_plottingDF$mapping[AbPred_plottingDF$z < 25 & AbPred_plottingDF$z >= 10] <- 7
AbPred_plottingDF$mapping[AbPred_plottingDF$z < 50 & AbPred_plottingDF$z >= 25] <- 8
AbPred_plottingDF$mapping[AbPred_plottingDF$z >= 50] <- 9
AbPred_plottingDF$mapping[which.min(AbPred_plottingDF$mapping)] <- 0




####  Closing yield gaps ####
#AbPred_plottingDF <- data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$CumulativeAbchange)
AbGapPred_plotting <- rasterFromXYZ(xyz = data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$CumulativeAbchange_Gap), 
                                    crs = MyCRS)
#change the gcs for pltotting
AbGapPred_plotting <- projectRaster(AbGapPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
AbGapPred_plottingDF <- as.data.frame(AbGapPred_plotting, na.rm = TRUE, xy = TRUE)
AbGapPred_plottingDF$mapping <- NA 
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z <= -50] <- 1
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z <= -25 & AbGapPred_plottingDF$z > -50] <- 2
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z <= -10 & AbGapPred_plottingDF$z > -25] <- 3
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z < 0 & AbGapPred_plottingDF$z > -10] <- 4
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z == 0] <- 5
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z < 10 & AbGapPred_plottingDF$z > 0] <- 6
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z < 25 & AbGapPred_plottingDF$z >= 10] <- 7
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z < 50 & AbGapPred_plottingDF$z >= 25] <- 8
AbGapPred_plottingDF$mapping[AbGapPred_plottingDF$z >= 50] <- 9
AbGapPred_plottingDF$mapping[which.min(AbGapPred_plottingDF$mapping)] <- 0

# get worldmap for outline – this is in the ggplot package
world_map <- map_data("world")


# create plots
#### Main text  ####

Ab_p <- ggplot(AbPred_plottingDF[!is.na(AbPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey","palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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


AbGap_p <- ggplot(AbGapPred_plottingDF[!is.na(AbGapPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey","palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MyPlot <- Ab_p + AbGap_p & theme(legend.position = "bottom")
MyPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(MainFigsDir, "AbProjCumulative.tiff"), 
        width = 25,
        height = 10,
        units = "cm")

####  Supporting material ####
#### Ab change per crop ####
####  Maize ####

MaizeAbChange <- rasterFromXYZ(xyz = data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$MaizeCumulativeAbchange, MaizeHa = AbPred$MaizeHa), 
                               crs = MyCRS)
#change the gcs for plotting
MaizeAbChange <- projectRaster(MaizeAbChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeAbChangeDF <- as.data.frame(MaizeAbChange, na.rm = TRUE, xy = TRUE)

MaizeAbChange_p <- ggplot(MaizeAbChangeDF[MaizeAbChangeDF$MaizeHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(MaizeAbChangeDF$z[MaizeAbChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, -0.5, -0.25, -0.1, -0.05), labels = c("", "-5%", "-4%", "-3%", "-2%", "-1%", "-0.5%", "-0.25%", "-0.1%", "-0.05%"), values = rescale(c(min(MaizeAbChangeDF$z[MaizeAbChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, -0.5, -0.25, -0.1, max(MaizeAbChangeDF$z[MaizeAbChangeDF$MaizeHa != 0])), to = c(0,1))) + 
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

SoyAbChange <- rasterFromXYZ(xyz = data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$SoyCumulativeAbchange, SoyHa = AbPred$SoyHa), 
                             crs = MyCRS)
#change the gcs for plotting
SoyAbChange <- projectRaster(SoyAbChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyAbChangeDF <- as.data.frame(SoyAbChange, na.rm = TRUE, xy = TRUE)

SoyAbChange_p <- ggplot(SoyAbChangeDF[SoyAbChangeDF$SoyHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(SoyAbChangeDF$z[SoyAbChangeDF$SoyHa != 0]), -20, -10, -5, -2.5, -1, -0.5, -0.25, -0.1, -0.05, 0, 1, 2.5, 5), labels = c("", "-20%", "-10%", "-5%", "-2.5%", "-1%", "-0.5%", "-0.25%", "-0.1%", "-0.05%", "0%", "1%", "2.5%", "5%"), values = rescale(c(min(SoyAbChangeDF$z[SoyAbChangeDF$SoyHa != 0]), -20, -10, -5, -2.5, -1, -0.5, -0.25, -0.1, -0.05, 0, 1, 2.5, max(SoyAbChangeDF$z[SoyAbChangeDF$SoyHa != 0])), to = c(0,1))) + 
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

WheatAbChange <- rasterFromXYZ(xyz = data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$WheatCumulativeAbchange, WheatHa = AbPred$WheatHa), 
                               crs = MyCRS)
#change the gcs for plotting
WheatAbChange <- projectRaster(WheatAbChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
WheatAbChangeDF <- as.data.frame(WheatAbChange, na.rm = TRUE, xy = TRUE)

WheatAbChange_p <- ggplot(WheatAbChangeDF[WheatAbChangeDF$WheatHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(WheatAbChangeDF$z[WheatAbChangeDF$WheatHa != 0]), -5, -4, -3, -2, -1, -0.5, -0.25, -0.1, -0.05), labels = c("", "-5%", "-4%", "-3%", "-2%", "-1%", "-0.5%", "-0.25%", "-0.1%", "-0.05%"), values = rescale(c(min(WheatAbChangeDF$z[WheatAbChangeDF$WheatHa != 0]), -5, -4, -3, -2, -1, -0.5, -0.25, -0.1, max(WheatAbChangeDF$z[WheatAbChangeDF$WheatHa != 0])), to = c(0,1))) + 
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

RiceAbChange <- rasterFromXYZ(xyz = data.frame(x = AbPred$x, y = AbPred$y, z = AbPred$RiceCumulativeAbchange, RiceHa = AbPred$RiceHa), 
                              crs = MyCRS)
#change the gcs for plotting
RiceAbChange <- projectRaster(RiceAbChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
RiceAbChangeDF <- as.data.frame(RiceAbChange, na.rm = TRUE, xy = TRUE)

RiceAbChange_p <- ggplot(RiceAbChangeDF[RiceAbChangeDF$RiceHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(RiceAbChangeDF$z[RiceAbChangeDF$RiceHa != 0]), 0, 0, 0.5, 1, 2.5, 5), labels = c("-2%", "", "\n0%", "0.5%", "1%", "2.5%", "5%"), values = rescale(c(min(RiceAbChangeDF$z[RiceAbChangeDF$RiceHa != 0]), 0, 0.5, 1, 2.5, max(RiceAbChangeDF$z[RiceAbChangeDF$RiceHa != 0])), to = c(0,1))) + 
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

MaizeAbChange_p + SoyAbChange_p + WheatAbChange_p + RiceAbChange_p

ggsave2(filename = paste0(SuppTabsFigsDir, "CumulativeAbChangeAllCRops.tiff"), 
        width = 25,
        height = 15,
        units = "cm")




