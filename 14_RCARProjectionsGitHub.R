##########################################################
####    RCAR PROJECTIONs  ################### 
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
RCARmodelDir <- "9_RCARModelOutputs/"

outDir <- "9_RCARModelOutputs/Projections/"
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
MaizeEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "MaizeEstimates_RCAR.rds"))
SoyEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "SoyEstimates_RCAR.rds"))
WheatEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "WheatEstimates_RCAR.rds"))
RiceEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "RiceEstimates_RCAR.rds"))


####  create data for projections ####
####  Wheat ####
WheatModelDF_df_current_pv <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "present")

WheatModelDF_df_future_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                          OrigData = WheatEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

WheatModelDF_df_current_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                           OrigData = WheatEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           time = "present")

WheatModelDF_df_future_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                          OrigData = WheatEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

####  Rice ####
RiceModelDF_df_current_pv <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "present")

RiceModelDF_df_future_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                         OrigData = RiceEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

RiceModelDF_df_current_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                          OrigData = RiceEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          time = "present")

RiceModelDF_df_future_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                         OrigData = RiceEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Cropland",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

####  Soy ####
SoyModelDF_df_current_pv <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "present")

SoyModelDF_df_future_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Primary vegetation",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                        OrigData = SoyEstimates_RCAR[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

SoyModelDF_df_current_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                         OrigData = SoyEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         time = "present")

SoyModelDF_df_future_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Cropland",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                        OrigData = SoyEstimates_RCAR[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

####  Maize ####
MaizeModelDF_df_current_pv <- proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "present")

MaizeModelDF_df_future_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                          OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

MaizeModelDF_df_current_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                           OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           time = "present")

MaizeModelDF_df_future_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                          OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

#Maize
#Primary vegetation
#current biodiversity levels

MaizePred_current_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_current_pv, re.form = ~ 0, type = "response")
MaizePred_current_pv_df <- data.frame(x = MaizeModelDF_df_current_pv$x, 
                                      y = MaizeModelDF_df_current_pv$y, 
                                      #PerPrimVeg = MaizeModelDF_df_current_pv$primVeg_per_resampled, 
                                      #PerCropland = MaizeModelDF_df_current_pv$cropland_per_resampled, 
                                      MaizeHa = MaizeModelDF_df_current_pv$maize_HarvestedAreaHectares,
                                      MaizeRelFractions = MaizeModelDF_df_current_pv$maize_relativeFractions, 
                                      MaizeRCARCurrentPV = MaizePred_current_pv)

#future biodiversity when increasing yield
MaizePred_future_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_future_pv, re.form = ~ 0, type = "response")
MaizePred_future_pv_df <- data.frame(x = MaizeModelDF_df_future_pv$x, y = MaizeModelDF_df_future_pv$y, MaizeRCARFuturePV = MaizePred_future_pv)

RCARPred <- merge(MaizePred_current_pv_df, MaizePred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangePV <- ((RCARPred$MaizeRCARFuturePV - RCARPred$MaizeRCARCurrentPV)/RCARPred$MaizeRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_pv_df <- data.frame(x = MaizeModelDF_df_Gapfuture_pv$x, y = MaizeModelDF_df_Gapfuture_pv$y, MaizeRCARFuturePV_Gap = MaizePred_Gapfuture_pv)

RCARPred <- merge(RCARPred, MaizePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangePV_Gap <- ((RCARPred$MaizeRCARFuturePV_Gap - RCARPred$MaizeRCARCurrentPV)/RCARPred$MaizeRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

MaizePred_current_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_current_cl, re.form = ~ 0, type = "response")
MaizePred_current_cl_df <- data.frame(x = MaizeModelDF_df_current_cl$x, y = MaizeModelDF_df_current_cl$y, MaizeRCARCurrentCL = MaizePred_current_cl)

RCARPred <- merge(RCARPred, MaizePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
MaizePred_future_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_future_cl, re.form = ~ 0, type = "response")
MaizePred_future_cl_df <- data.frame(x = MaizeModelDF_df_future_cl$x, y = MaizeModelDF_df_future_cl$y, MaizeRCARFutureCL = MaizePred_future_cl)

RCARPred <- merge(RCARPred, MaizePred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangeCL <- ((RCARPred$MaizeRCARFutureCL - RCARPred$MaizeRCARCurrentCL)/RCARPred$MaizeRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_cl_df <- data.frame(x = MaizeModelDF_df_Gapfuture_cl$x, y = MaizeModelDF_df_Gapfuture_cl$y, MaizeRCARFutureCL_Gap = MaizePred_Gapfuture_cl)

RCARPred <- merge(RCARPred, MaizePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangeCL_Gap <- ((RCARPred$MaizeRCARFutureCL_Gap - RCARPred$MaizeRCARCurrentCL)/RCARPred$MaizeRCARCurrentCL)*100 


##############################
#############################
###############################

#Soy
#Primary vegetation
#current biodiversity levels

SoyPred_current_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_current_pv, re.form = ~ 0, type = "response")
SoyPred_current_pv_df <- data.frame(x = SoyModelDF_df_current_pv$x, 
                                    y = SoyModelDF_df_current_pv$y, 
                                    SoyHa = SoyModelDF_df_current_pv$soybean_HarvestedAreaHectares,
                                    SoyRelFractions = SoyModelDF_df_current_pv$soybean_relativeFractions, 
                                    SoyRCARCurrentPV = SoyPred_current_pv)

RCARPred <- merge(RCARPred, SoyPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_future_pv, re.form = ~ 0, type = "response")
SoyPred_future_pv_df <- data.frame(x = SoyModelDF_df_future_pv$x, y = SoyModelDF_df_future_pv$y, SoyRCARFuturePV = SoyPred_future_pv)

RCARPred <- merge(RCARPred, SoyPred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangePV <- ((RCARPred$SoyRCARFuturePV - RCARPred$SoyRCARCurrentPV)/RCARPred$SoyRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_pv_df <- data.frame(x = SoyModelDF_df_Gapfuture_pv$x, y = SoyModelDF_df_Gapfuture_pv$y, SoyRCARFuturePV_Gap = SoyPred_Gapfuture_pv)

RCARPred <- merge(RCARPred, SoyPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangePV_Gap <- ((RCARPred$SoyRCARFuturePV_Gap - RCARPred$SoyRCARCurrentPV)/RCARPred$SoyRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

SoyPred_current_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_current_cl, re.form = ~ 0, type = "response")
SoyPred_current_cl_df <- data.frame(x = SoyModelDF_df_current_cl$x, y = SoyModelDF_df_current_cl$y, SoyRCARCurrentCL = SoyPred_current_cl)

RCARPred <- merge(RCARPred, SoyPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_future_cl, re.form = ~ 0, type = "response")
SoyPred_future_cl_df <- data.frame(x = SoyModelDF_df_future_cl$x, y = SoyModelDF_df_future_cl$y, SoyRCARFutureCL = SoyPred_future_cl)

RCARPred <- merge(RCARPred, SoyPred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangeCL <- ((RCARPred$SoyRCARFutureCL - RCARPred$SoyRCARCurrentCL)/RCARPred$SoyRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_cl_df <- data.frame(x = SoyModelDF_df_Gapfuture_cl$x, y = SoyModelDF_df_Gapfuture_cl$y, SoyRCARFutureCL_Gap = SoyPred_Gapfuture_cl)

RCARPred <- merge(RCARPred, SoyPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangeCL_Gap <- ((RCARPred$SoyRCARFutureCL_Gap - RCARPred$SoyRCARCurrentCL)/RCARPred$SoyRCARCurrentCL)*100 


##############################
#############################
###############################

##############################
#############################
###############################

#Wheat
#Primary vegetation
#current biodiversity levels

WheatPred_current_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_current_pv, re.form = ~ 0, type = "response")
WheatPred_current_pv_df <- data.frame(x = WheatModelDF_df_current_pv$x, 
                                      y = WheatModelDF_df_current_pv$y, 
                                      WheatHa = WheatModelDF_df_current_pv$wheat_HarvestedAreaHectares,
                                      WheatRelFractions = WheatModelDF_df_current_pv$wheat_relativeFractions, 
                                      WheatRCARCurrentPV = WheatPred_current_pv)

RCARPred <- merge(RCARPred, WheatPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_future_pv, re.form = ~ 0, type = "response")
WheatPred_future_pv_df <- data.frame(x = WheatModelDF_df_future_pv$x, y = WheatModelDF_df_future_pv$y, WheatRCARFuturePV = WheatPred_future_pv)

RCARPred <- merge(RCARPred, WheatPred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangePV <- ((RCARPred$WheatRCARFuturePV - RCARPred$WheatRCARCurrentPV)/RCARPred$WheatRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_pv_df <- data.frame(x = WheatModelDF_df_Gapfuture_pv$x, y = WheatModelDF_df_Gapfuture_pv$y, WheatRCARFuturePV_Gap = WheatPred_Gapfuture_pv)

RCARPred <- merge(RCARPred, WheatPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangePV_Gap <- ((RCARPred$WheatRCARFuturePV_Gap - RCARPred$WheatRCARCurrentPV)/RCARPred$WheatRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

WheatPred_current_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_current_cl, re.form = ~ 0, type = "response")
WheatPred_current_cl_df <- data.frame(x = WheatModelDF_df_current_cl$x, y = WheatModelDF_df_current_cl$y, WheatRCARCurrentCL = WheatPred_current_cl)

RCARPred <- merge(RCARPred, WheatPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_future_cl, re.form = ~ 0, type = "response")
WheatPred_future_cl_df <- data.frame(x = WheatModelDF_df_future_cl$x, y = WheatModelDF_df_future_cl$y, WheatRCARFutureCL = WheatPred_future_cl)

RCARPred <- merge(RCARPred, WheatPred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangeCL <- ((RCARPred$WheatRCARFutureCL - RCARPred$WheatRCARCurrentCL)/RCARPred$WheatRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_cl_df <- data.frame(x = WheatModelDF_df_Gapfuture_cl$x, y = WheatModelDF_df_Gapfuture_cl$y, WheatRCARFutureCL_Gap = WheatPred_Gapfuture_cl)

RCARPred <- merge(RCARPred, WheatPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangeCL_Gap <- ((RCARPred$WheatRCARFutureCL_Gap - RCARPred$WheatRCARCurrentCL)/RCARPred$WheatRCARCurrentCL)*100 

##############################
#############################
###############################
##############################
#############################
###############################

#Rice
#Primary vegetation
#current biodiversity levels

RicePred_current_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_current_pv, re.form = ~ 0, type = "response")
RicePred_current_pv_df <- data.frame(x = RiceModelDF_df_current_pv$x, 
                                     y = RiceModelDF_df_current_pv$y, 
                                     RiceHa = RiceModelDF_df_current_pv$rice_HarvestedAreaHectares,
                                     RiceRelFractions = RiceModelDF_df_current_pv$rice_relativeFractions, 
                                     RiceRCARCurrentPV = RicePred_current_pv)

RCARPred <- merge(RCARPred, RicePred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_future_pv, re.form = ~ 0, type = "response")
RicePred_future_pv_df <- data.frame(x = RiceModelDF_df_future_pv$x, y = RiceModelDF_df_future_pv$y, RiceRCARFuturePV = RicePred_future_pv)

RCARPred <- merge(RCARPred, RicePred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangePV <- ((RCARPred$RiceRCARFuturePV - RCARPred$RiceRCARCurrentPV)/RCARPred$RiceRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
RicePred_Gapfuture_pv_df <- data.frame(x = RiceModelDF_df_Gapfuture_pv$x, y = RiceModelDF_df_Gapfuture_pv$y, RiceRCARFuturePV_Gap = RicePred_Gapfuture_pv)

RCARPred <- merge(RCARPred, RicePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangePV_Gap <- ((RCARPred$RiceRCARFuturePV_Gap - RCARPred$RiceRCARCurrentPV)/RCARPred$RiceRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

RicePred_current_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_current_cl, re.form = ~ 0, type = "response")
RicePred_current_cl_df <- data.frame(x = RiceModelDF_df_current_cl$x, y = RiceModelDF_df_current_cl$y, RiceRCARCurrentCL = RicePred_current_cl)

RCARPred <- merge(RCARPred, RicePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_future_cl, re.form = ~ 0, type = "response")
RicePred_future_cl_df <- data.frame(x = RiceModelDF_df_future_cl$x, y = RiceModelDF_df_future_cl$y, RiceRCARFutureCL = RicePred_future_cl)

RCARPred <- merge(RCARPred, RicePred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangeCL <- ((RCARPred$RiceRCARFutureCL - RCARPred$RiceRCARCurrentCL)/RCARPred$RiceRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
RicePred_Gapfuture_cl_df <- data.frame(x = RiceModelDF_df_Gapfuture_cl$x, y = RiceModelDF_df_Gapfuture_cl$y, RiceRCARFutureCL_Gap = RicePred_Gapfuture_cl)

RCARPred <- merge(RCARPred, RicePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangeCL_Gap <- ((RCARPred$RiceRCARFutureCL_Gap - RCARPred$RiceRCARCurrentCL)/RCARPred$RiceRCARCurrentCL)*100 

RCARPred[is.na(RCARPred)] <- 0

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

RCARPred <- merge(RCARPred, LUdata, by = c("x", "y"), all = TRUE)



####
####
####
RCARPred$MaizeCumulativeRCARchange <- (RCARPred$MaizeRCARchangeCL*RCARPred$MaizeRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV*RCARPred$MaizeRelFractions) * RCARPred$PerPrimVeg

RCARPred$SoyCumulativeRCARchange <- (RCARPred$SoyRCARchangeCL*RCARPred$SoyRelFractions) * RCARPred$PerCropland +
  (RCARPred$SoyRCARchangePV*RCARPred$SoyRelFractions) * RCARPred$PerPrimVeg

RCARPred$WheatCumulativeRCARchange <- (RCARPred$WheatRCARchangeCL*RCARPred$WheatRelFractions) * RCARPred$PerCropland +
  (RCARPred$WheatRCARchangePV*RCARPred$WheatRelFractions) * RCARPred$PerPrimVeg

RCARPred$RiceCumulativeRCARchange <- (RCARPred$RiceRCARchangeCL*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$RiceRCARchangePV*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

RCARPred$CumulativeRCARchange <- (RCARPred$MaizeRCARchangeCL*RCARPred$MaizeRelFractions + 
                                RCARPred$SoyRCARchangeCL*RCARPred$SoyRelFractions + 
                                RCARPred$WheatRCARchangeCL*RCARPred$WheatRelFractions +
                                RCARPred$RiceRCARchangeCL*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV*RCARPred$MaizeRelFractions + 
     RCARPred$SoyRCARchangePV*RCARPred$SoyRelFractions + 
     RCARPred$WheatRCARchangePV*RCARPred$WheatRelFractions +
     RCARPred$RiceRCARchangePV*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

#percentage cells with decrease in RCAR
table(RCARPred$CumulativeRCARchange > 0)/nrow(RCARPred)

# FALSE      TRUE 
# 0.7201148 0.2798852 

mean(RCARPred$CumulativeRCARchange)
# -0.5546113

median(RCARPred$CumulativeRCARchange)
# -0.02699181

RCARPred$CumulativeRCARchange_Gap <- (RCARPred$MaizeRCARchangeCL_Gap*RCARPred$MaizeRelFractions + 
                                    RCARPred$SoyRCARchangeCL_Gap*RCARPred$SoyRelFractions + 
                                    RCARPred$WheatRCARchangeCL_Gap*RCARPred$WheatRelFractions +
                                    RCARPred$RiceRCARchangeCL_Gap*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV_Gap*RCARPred$MaizeRelFractions + 
     RCARPred$SoyRCARchangePV_Gap*RCARPred$SoyRelFractions + 
     RCARPred$WheatRCARchangePV_Gap*RCARPred$WheatRelFractions +
     RCARPred$RiceRCARchangePV_Gap*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

#percentage cells with decrease in RCAR
table(RCARPred$CumulativeRCARchange_Gap > 0)/nrow(RCARPred)

# FALSE      TRUE 
# 0.2050659 0.7949341 

mean(RCARPred$CumulativeRCARchange_Gap)
# 19.51101

median(RCARPred$CumulativeRCARchange_Gap)
# -0.01219581

saveRDS(RCARPred, file = paste0(outDir, "RCARPred.rds"))

####  Plotting  ####
####  One tonne increase in yield ####
#RCARPred_plottingDF <- data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange)
#RCARPred <- readRDS(paste0(outDir, "RCARPred.rds"))
RCARPred_plotting <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange), 
                                 crs = MyCRS)
#change the gcs for pltotting
RCARPred_plotting <- projectRaster(RCARPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
RCARPred_plottingDF <- as.data.frame(RCARPred_plotting, na.rm = TRUE, xy = TRUE)
RCARPred_plottingDF$mapping <- NA 
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -50] <- 1
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -25 & RCARPred_plottingDF$z > -50] <- 2
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -10 & RCARPred_plottingDF$z > -25] <- 3
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 0 & RCARPred_plottingDF$z > -10] <- 4
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z == 0] <- 5
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 10 & RCARPred_plottingDF$z > 0] <- 6
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 25 & RCARPred_plottingDF$z >= 10] <- 7
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 50 & RCARPred_plottingDF$z >= 25] <- 8
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z >= 50] <- 9
RCARPred_plottingDF$mapping[which.min(RCARPred_plottingDF$mapping)] <- 0


####  Closing yield gaps ####
#RCARPred_plottingDF <- data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange)
RCARGapPred_plotting <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange_Gap), 
                                    crs = MyCRS)
#change the gcs for pltotting
RCARGapPred_plotting <- projectRaster(RCARGapPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
RCARGapPred_plottingDF <- as.data.frame(RCARGapPred_plotting, na.rm = TRUE, xy = TRUE)
RCARGapPred_plottingDF$mapping <- NA 
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -50] <- 1
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -25 & RCARGapPred_plottingDF$z > -50] <- 2
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -10 & RCARGapPred_plottingDF$z > -25] <- 3
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 0 & RCARGapPred_plottingDF$z > -10] <- 4
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z == 0] <- 5
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 10 & RCARGapPred_plottingDF$z > 0] <- 6
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 25 & RCARGapPred_plottingDF$z >= 10] <- 7
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 50 & RCARGapPred_plottingDF$z >= 25] <- 8
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z >= 50] <- 9
RCARGapPred_plottingDF$mapping[which.min(RCARGapPred_plottingDF$mapping)] <- 0

# get worldmap for outline – this is in the ggplot package
world_map <- map_data("world")


# create plots
#### Main text  ####

RCAR_p <- ggplot(RCARPred_plottingDF[!is.na(RCARPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#172869FF", "#088BBEFF", "#1BB6AFFF", "palegreen", "lightgrey", "lightgoldenrod1", "#CA9E67FF", "firebrick2","firebrick4"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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


RCARGap_p <- ggplot(RCARGapPred_plottingDF[!is.na(RCARGapPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#172869FF", "#088BBEFF", "#1BB6AFFF", "palegreen", "lightgrey", "lightgoldenrod1", "#CA9E67FF", "firebrick2","firebrick4"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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

MyPlot <- RCAR_p + RCARGap_p & theme(legend.position = "bottom")
MyPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(MainFigsDir, "RCARProjCumulative.tiff"), 
        width = 25,
        height = 10,
        units = "cm")

####  Supporting material ####
#### RCAR change per crop ####
####  Maize ####

MaizeRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$MaizeCumulativeRCARchange, MaizeHa = RCARPred$MaizeHa), 
                               crs = MyCRS)
#change the gcs for plotting
MaizeRCARChange <- projectRaster(MaizeRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeRCARChangeDF <- as.data.frame(MaizeRCARChange, na.rm = TRUE, xy = TRUE)

MaizeRCARChange_p <- ggplot(MaizeRCARChangeDF[MaizeRCARChangeDF$MaizeHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5), labels = c("", "-5%", "-4%", "-3%", "-2%", "-1%", "0%", "1%", "2%", "3%", "4%", "5%"), values = rescale(c(min(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, max(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0])), to = c(0,1))) + 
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

SoyRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$SoyCumulativeRCARchange, SoyHa = RCARPred$SoyHa), 
                             crs = MyCRS)
#change the gcs for plotting
SoyRCARChange <- projectRaster(SoyRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyRCARChangeDF <- as.data.frame(SoyRCARChange, na.rm = TRUE, xy = TRUE)

SoyRCARChange_p <- ggplot(SoyRCARChangeDF[SoyRCARChangeDF$SoyHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
##########################################################
####    RCAR PROJECTIONs  ################### 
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
source("glmmTMB_predict_edit.R")

dataDir <- "12_ProjectionsDataframes/"
RCARmodelDir <- "9_RCARModelOutputs/"

outDir <- "9_RCARModelOutputs/Projections/"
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
MaizeEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "MaizeEstimates_RCAR.rds"))
SoyEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "SoyEstimates_RCAR.rds"))
WheatEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "WheatEstimates_RCAR.rds"))
RiceEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "RiceEstimates_RCAR.rds"))


####  create data for projections ####
####  Wheat ####
WheatModelDF_df_current_pv <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "present")

WheatModelDF_df_future_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                          OrigData = WheatEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

WheatModelDF_df_current_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                           OrigData = WheatEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           time = "present")

WheatModelDF_df_future_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                          OrigData = WheatEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

####  Rice ####
RiceModelDF_df_current_pv <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "present")

RiceModelDF_df_future_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                         OrigData = RiceEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

RiceModelDF_df_current_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                          OrigData = RiceEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          time = "present")

RiceModelDF_df_future_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                         OrigData = RiceEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Cropland",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

####  Soy ####
SoyModelDF_df_current_pv <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "present")

SoyModelDF_df_future_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Primary vegetation",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                        OrigData = SoyEstimates_RCAR[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

SoyModelDF_df_current_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                         OrigData = SoyEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         time = "present")

SoyModelDF_df_future_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Cropland",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                        OrigData = SoyEstimates_RCAR[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

####  Maize ####
MaizeModelDF_df_current_pv <- proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "present")

MaizeModelDF_df_future_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                          OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

MaizeModelDF_df_current_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                           OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           time = "present")

MaizeModelDF_df_future_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                          OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

#Maize
#Primary vegetation
#current biodiversity levels

MaizePred_current_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_current_pv, re.form = ~ 0, type = "response")
MaizePred_current_pv_df <- data.frame(x = MaizeModelDF_df_current_pv$x, 
                                      y = MaizeModelDF_df_current_pv$y, 
                                      #PerPrimVeg = MaizeModelDF_df_current_pv$primVeg_per_resampled, 
                                      #PerCropland = MaizeModelDF_df_current_pv$cropland_per_resampled, 
                                      MaizeHa = MaizeModelDF_df_current_pv$maize_HarvestedAreaHectares,
                                      MaizeRelFractions = MaizeModelDF_df_current_pv$maize_relativeFractions, 
                                      MaizeRCARCurrentPV = MaizePred_current_pv)

#future biodiversity when increasing yield
MaizePred_future_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_future_pv, re.form = ~ 0, type = "response")
MaizePred_future_pv_df <- data.frame(x = MaizeModelDF_df_future_pv$x, y = MaizeModelDF_df_future_pv$y, MaizeRCARFuturePV = MaizePred_future_pv)

RCARPred <- merge(MaizePred_current_pv_df, MaizePred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangePV <- ((RCARPred$MaizeRCARFuturePV - RCARPred$MaizeRCARCurrentPV)/RCARPred$MaizeRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_pv_df <- data.frame(x = MaizeModelDF_df_Gapfuture_pv$x, y = MaizeModelDF_df_Gapfuture_pv$y, MaizeRCARFuturePV_Gap = MaizePred_Gapfuture_pv)

RCARPred <- merge(RCARPred, MaizePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangePV_Gap <- ((RCARPred$MaizeRCARFuturePV_Gap - RCARPred$MaizeRCARCurrentPV)/RCARPred$MaizeRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

MaizePred_current_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_current_cl, re.form = ~ 0, type = "response")
MaizePred_current_cl_df <- data.frame(x = MaizeModelDF_df_current_cl$x, y = MaizeModelDF_df_current_cl$y, MaizeRCARCurrentCL = MaizePred_current_cl)

RCARPred <- merge(RCARPred, MaizePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
MaizePred_future_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_future_cl, re.form = ~ 0, type = "response")
MaizePred_future_cl_df <- data.frame(x = MaizeModelDF_df_future_cl$x, y = MaizeModelDF_df_future_cl$y, MaizeRCARFutureCL = MaizePred_future_cl)

RCARPred <- merge(RCARPred, MaizePred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangeCL <- ((RCARPred$MaizeRCARFutureCL - RCARPred$MaizeRCARCurrentCL)/RCARPred$MaizeRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_cl_df <- data.frame(x = MaizeModelDF_df_Gapfuture_cl$x, y = MaizeModelDF_df_Gapfuture_cl$y, MaizeRCARFutureCL_Gap = MaizePred_Gapfuture_cl)

RCARPred <- merge(RCARPred, MaizePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangeCL_Gap <- ((RCARPred$MaizeRCARFutureCL_Gap - RCARPred$MaizeRCARCurrentCL)/RCARPred$MaizeRCARCurrentCL)*100 


##############################
#############################
###############################

#Soy
#Primary vegetation
#current biodiversity levels

SoyPred_current_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_current_pv, re.form = ~ 0, type = "response")
SoyPred_current_pv_df <- data.frame(x = SoyModelDF_df_current_pv$x, 
                                    y = SoyModelDF_df_current_pv$y, 
                                    SoyHa = SoyModelDF_df_current_pv$soybean_HarvestedAreaHectares,
                                    SoyRelFractions = SoyModelDF_df_current_pv$soybean_relativeFractions, 
                                    SoyRCARCurrentPV = SoyPred_current_pv)

RCARPred <- merge(RCARPred, SoyPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_future_pv, re.form = ~ 0, type = "response")
SoyPred_future_pv_df <- data.frame(x = SoyModelDF_df_future_pv$x, y = SoyModelDF_df_future_pv$y, SoyRCARFuturePV = SoyPred_future_pv)

RCARPred <- merge(RCARPred, SoyPred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangePV <- ((RCARPred$SoyRCARFuturePV - RCARPred$SoyRCARCurrentPV)/RCARPred$SoyRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_pv_df <- data.frame(x = SoyModelDF_df_Gapfuture_pv$x, y = SoyModelDF_df_Gapfuture_pv$y, SoyRCARFuturePV_Gap = SoyPred_Gapfuture_pv)

RCARPred <- merge(RCARPred, SoyPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangePV_Gap <- ((RCARPred$SoyRCARFuturePV_Gap - RCARPred$SoyRCARCurrentPV)/RCARPred$SoyRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

SoyPred_current_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_current_cl, re.form = ~ 0, type = "response")
SoyPred_current_cl_df <- data.frame(x = SoyModelDF_df_current_cl$x, y = SoyModelDF_df_current_cl$y, SoyRCARCurrentCL = SoyPred_current_cl)

RCARPred <- merge(RCARPred, SoyPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_future_cl, re.form = ~ 0, type = "response")
SoyPred_future_cl_df <- data.frame(x = SoyModelDF_df_future_cl$x, y = SoyModelDF_df_future_cl$y, SoyRCARFutureCL = SoyPred_future_cl)

RCARPred <- merge(RCARPred, SoyPred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangeCL <- ((RCARPred$SoyRCARFutureCL - RCARPred$SoyRCARCurrentCL)/RCARPred$SoyRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_cl_df <- data.frame(x = SoyModelDF_df_Gapfuture_cl$x, y = SoyModelDF_df_Gapfuture_cl$y, SoyRCARFutureCL_Gap = SoyPred_Gapfuture_cl)

RCARPred <- merge(RCARPred, SoyPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangeCL_Gap <- ((RCARPred$SoyRCARFutureCL_Gap - RCARPred$SoyRCARCurrentCL)/RCARPred$SoyRCARCurrentCL)*100 


##############################
#############################
###############################

##############################
#############################
###############################

#Wheat
#Primary vegetation
#current biodiversity levels

WheatPred_current_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_current_pv, re.form = ~ 0, type = "response")
WheatPred_current_pv_df <- data.frame(x = WheatModelDF_df_current_pv$x, 
                                      y = WheatModelDF_df_current_pv$y, 
                                      WheatHa = WheatModelDF_df_current_pv$wheat_HarvestedAreaHectares,
                                      WheatRelFractions = WheatModelDF_df_current_pv$wheat_relativeFractions, 
                                      WheatRCARCurrentPV = WheatPred_current_pv)

RCARPred <- merge(RCARPred, WheatPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_future_pv, re.form = ~ 0, type = "response")
WheatPred_future_pv_df <- data.frame(x = WheatModelDF_df_future_pv$x, y = WheatModelDF_df_future_pv$y, WheatRCARFuturePV = WheatPred_future_pv)

RCARPred <- merge(RCARPred, WheatPred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangePV <- ((RCARPred$WheatRCARFuturePV - RCARPred$WheatRCARCurrentPV)/RCARPred$WheatRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_pv_df <- data.frame(x = WheatModelDF_df_Gapfuture_pv$x, y = WheatModelDF_df_Gapfuture_pv$y, WheatRCARFuturePV_Gap = WheatPred_Gapfuture_pv)

RCARPred <- merge(RCARPred, WheatPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangePV_Gap <- ((RCARPred$WheatRCARFuturePV_Gap - RCARPred$WheatRCARCurrentPV)/RCARPred$WheatRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

WheatPred_current_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_current_cl, re.form = ~ 0, type = "response")
WheatPred_current_cl_df <- data.frame(x = WheatModelDF_df_current_cl$x, y = WheatModelDF_df_current_cl$y, WheatRCARCurrentCL = WheatPred_current_cl)

RCARPred <- merge(RCARPred, WheatPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_future_cl, re.form = ~ 0, type = "response")
WheatPred_future_cl_df <- data.frame(x = WheatModelDF_df_future_cl$x, y = WheatModelDF_df_future_cl$y, WheatRCARFutureCL = WheatPred_future_cl)

RCARPred <- merge(RCARPred, WheatPred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangeCL <- ((RCARPred$WheatRCARFutureCL - RCARPred$WheatRCARCurrentCL)/RCARPred$WheatRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_cl_df <- data.frame(x = WheatModelDF_df_Gapfuture_cl$x, y = WheatModelDF_df_Gapfuture_cl$y, WheatRCARFutureCL_Gap = WheatPred_Gapfuture_cl)

RCARPred <- merge(RCARPred, WheatPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangeCL_Gap <- ((RCARPred$WheatRCARFutureCL_Gap - RCARPred$WheatRCARCurrentCL)/RCARPred$WheatRCARCurrentCL)*100 

##############################
#############################
###############################
##############################
#############################
###############################

#Rice
#Primary vegetation
#current biodiversity levels

RicePred_current_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_current_pv, re.form = ~ 0, type = "response")
RicePred_current_pv_df <- data.frame(x = RiceModelDF_df_current_pv$x, 
                                     y = RiceModelDF_df_current_pv$y, 
                                     RiceHa = RiceModelDF_df_current_pv$rice_HarvestedAreaHectares,
                                     RiceRelFractions = RiceModelDF_df_current_pv$rice_relativeFractions, 
                                     RiceRCARCurrentPV = RicePred_current_pv)

RCARPred <- merge(RCARPred, RicePred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_future_pv, re.form = ~ 0, type = "response")
RicePred_future_pv_df <- data.frame(x = RiceModelDF_df_future_pv$x, y = RiceModelDF_df_future_pv$y, RiceRCARFuturePV = RicePred_future_pv)

RCARPred <- merge(RCARPred, RicePred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangePV <- ((RCARPred$RiceRCARFuturePV - RCARPred$RiceRCARCurrentPV)/RCARPred$RiceRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
RicePred_Gapfuture_pv_df <- data.frame(x = RiceModelDF_df_Gapfuture_pv$x, y = RiceModelDF_df_Gapfuture_pv$y, RiceRCARFuturePV_Gap = RicePred_Gapfuture_pv)

RCARPred <- merge(RCARPred, RicePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangePV_Gap <- ((RCARPred$RiceRCARFuturePV_Gap - RCARPred$RiceRCARCurrentPV)/RCARPred$RiceRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

RicePred_current_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_current_cl, re.form = ~ 0, type = "response")
RicePred_current_cl_df <- data.frame(x = RiceModelDF_df_current_cl$x, y = RiceModelDF_df_current_cl$y, RiceRCARCurrentCL = RicePred_current_cl)

RCARPred <- merge(RCARPred, RicePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_future_cl, re.form = ~ 0, type = "response")
RicePred_future_cl_df <- data.frame(x = RiceModelDF_df_future_cl$x, y = RiceModelDF_df_future_cl$y, RiceRCARFutureCL = RicePred_future_cl)

RCARPred <- merge(RCARPred, RicePred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangeCL <- ((RCARPred$RiceRCARFutureCL - RCARPred$RiceRCARCurrentCL)/RCARPred$RiceRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
RicePred_Gapfuture_cl_df <- data.frame(x = RiceModelDF_df_Gapfuture_cl$x, y = RiceModelDF_df_Gapfuture_cl$y, RiceRCARFutureCL_Gap = RicePred_Gapfuture_cl)

RCARPred <- merge(RCARPred, RicePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangeCL_Gap <- ((RCARPred$RiceRCARFutureCL_Gap - RCARPred$RiceRCARCurrentCL)/RCARPred$RiceRCARCurrentCL)*100 

RCARPred[is.na(RCARPred)] <- 0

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

RCARPred <- merge(RCARPred, LUdata, by = c("x", "y"), all = TRUE)



####
####
####
RCARPred$MaizeCumulativeRCARchange <- (RCARPred$MaizeRCARchangeCL*RCARPred$MaizeRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV*RCARPred$MaizeRelFractions) * RCARPred$PerPrimVeg

RCARPred$SoyCumulativeRCARchange <- (RCARPred$SoyRCARchangeCL*RCARPred$SoyRelFractions) * RCARPred$PerCropland +
  (RCARPred$SoyRCARchangePV*RCARPred$SoyRelFractions) * RCARPred$PerPrimVeg

RCARPred$WheatCumulativeRCARchange <- (RCARPred$WheatRCARchangeCL*RCARPred$WheatRelFractions) * RCARPred$PerCropland +
  (RCARPred$WheatRCARchangePV*RCARPred$WheatRelFractions) * RCARPred$PerPrimVeg

RCARPred$RiceCumulativeRCARchange <- (RCARPred$RiceRCARchangeCL*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$RiceRCARchangePV*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

RCARPred$CumulativeRCARchange <- (RCARPred$MaizeRCARchangeCL*RCARPred$MaizeRelFractions + 
                                RCARPred$SoyRCARchangeCL*RCARPred$SoyRelFractions + 
                                RCARPred$WheatRCARchangeCL*RCARPred$WheatRelFractions +
                                RCARPred$RiceRCARchangeCL*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV*RCARPred$MaizeRelFractions + 
     RCARPred$SoyRCARchangePV*RCARPred$SoyRelFractions + 
     RCARPred$WheatRCARchangePV*RCARPred$WheatRelFractions +
     RCARPred$RiceRCARchangePV*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

#percentage cells with decrease in RCAR
table(RCARPred$CumulativeRCARchange > 0)/nrow(RCARPred)

# FALSE      TRUE 
# 0.7201148 0.2798852 

mean(RCARPred$CumulativeRCARchange)
# -0.5546113

median(RCARPred$CumulativeRCARchange)
# -0.02699181

RCARPred$CumulativeRCARchange_Gap <- (RCARPred$MaizeRCARchangeCL_Gap*RCARPred$MaizeRelFractions + 
                                    RCARPred$SoyRCARchangeCL_Gap*RCARPred$SoyRelFractions + 
                                    RCARPred$WheatRCARchangeCL_Gap*RCARPred$WheatRelFractions +
                                    RCARPred$RiceRCARchangeCL_Gap*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV_Gap*RCARPred$MaizeRelFractions + 
     RCARPred$SoyRCARchangePV_Gap*RCARPred$SoyRelFractions + 
     RCARPred$WheatRCARchangePV_Gap*RCARPred$WheatRelFractions +
     RCARPred$RiceRCARchangePV_Gap*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

#percentage cells with decrease in RCAR
table(RCARPred$CumulativeRCARchange_Gap > 0)/nrow(RCARPred)

# FALSE      TRUE 
# 0.2050659 0.7949341 

mean(RCARPred$CumulativeRCARchange_Gap)
# 19.51101

median(RCARPred$CumulativeRCARchange_Gap)
# -0.01219581

saveRDS(RCARPred, file = paste0(outDir, "RCARPred.rds"))

####  Plotting  ####
####  One tonne increase in yield ####
#RCARPred_plottingDF <- data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange)
#RCARPred <- readRDS(paste0(outDir, "RCARPred.rds"))
RCARPred_plotting <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange), 
                                 crs = MyCRS)
#change the gcs for pltotting
RCARPred_plotting <- projectRaster(RCARPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
RCARPred_plottingDF <- as.data.frame(RCARPred_plotting, na.rm = TRUE, xy = TRUE)
RCARPred_plottingDF$mapping <- NA 
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -50] <- 1
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -25 & RCARPred_plottingDF$z > -50] <- 2
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -10 & RCARPred_plottingDF$z > -25] <- 3
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 0 & RCARPred_plottingDF$z > -10] <- 4
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z == 0] <- 5
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 10 & RCARPred_plottingDF$z > 0] <- 6
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 25 & RCARPred_plottingDF$z >= 10] <- 7
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 50 & RCARPred_plottingDF$z >= 25] <- 8
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z >= 50] <- 9
RCARPred_plottingDF$mapping[which.min(RCARPred_plottingDF$mapping)] <- 0


####  Closing yield gaps ####
#RCARPred_plottingDF <- data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange)
RCARGapPred_plotting <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange_Gap), 
                                    crs = MyCRS)
#change the gcs for pltotting
RCARGapPred_plotting <- projectRaster(RCARGapPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
RCARGapPred_plottingDF <- as.data.frame(RCARGapPred_plotting, na.rm = TRUE, xy = TRUE)
RCARGapPred_plottingDF$mapping <- NA 
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -50] <- 1
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -25 & RCARGapPred_plottingDF$z > -50] <- 2
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -10 & RCARGapPred_plottingDF$z > -25] <- 3
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 0 & RCARGapPred_plottingDF$z > -10] <- 4
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z == 0] <- 5
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 10 & RCARGapPred_plottingDF$z > 0] <- 6
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 25 & RCARGapPred_plottingDF$z >= 10] <- 7
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 50 & RCARGapPred_plottingDF$z >= 25] <- 8
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z >= 50] <- 9
RCARGapPred_plottingDF$mapping[which.min(RCARGapPred_plottingDF$mapping)] <- 0

# get worldmap for outline – this is in the ggplot package
world_map <- map_data("world")


# create plots
#### Main text  ####

RCAR_p <- ggplot(RCARPred_plottingDF[!is.na(RCARPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#172869FF", "#088BBEFF", "#1BB6AFFF", "palegreen", "lightgrey", "lightgoldenrod1", "#CA9E67FF", "firebrick2","firebrick4"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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


RCARGap_p <- ggplot(RCARGapPred_plottingDF[!is.na(RCARGapPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#172869FF", "#088BBEFF", "#1BB6AFFF", "palegreen", "lightgrey", "lightgoldenrod1", "#CA9E67FF", "firebrick2","firebrick4"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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

MyPlot <- RCAR_p + RCARGap_p & theme(legend.position = "bottom")
MyPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(MainFigsDir, "RCARProjCumulative.tiff"), 
        width = 25,
        height = 10,
        units = "cm")

####  Supporting material ####
#### RCAR change per crop ####
####  Maize ####

MaizeRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$MaizeCumulativeRCARchange, MaizeHa = RCARPred$MaizeHa), 
                               crs = MyCRS)
#change the gcs for plotting
MaizeRCARChange <- projectRaster(MaizeRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeRCARChangeDF <- as.data.frame(MaizeRCARChange, na.rm = TRUE, xy = TRUE)

MaizeRCARChange_p <- ggplot(MaizeRCARChangeDF[MaizeRCARChangeDF$MaizeHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#8c510a","#bf812d", "#dfc27d", "#f6e8c3", "#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5), labels = c("", "-5%", "-4%", "-3%", "-2%", "-1%", "0%", "1%", "2%", "3%", "4%", "5%"), values = rescale(c(min(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, max(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0])), to = c(0,1))) + 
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

SoyRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$SoyCumulativeRCARchange, SoyHa = RCARPred$SoyHa), 
                             crs = MyCRS)
#change the gcs for plotting
SoyRCARChange <- projectRaster(SoyRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyRCARChangeDF <- as.data.frame(SoyRCARChange, na.rm = TRUE, xy = TRUE)

SoyRCARChange_p <- ggplot(SoyRCARChangeDF[SoyRCARChangeDF$SoyHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
##########################################################
####    RCAR PROJECTIONs  ################### 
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
source("glmmTMB_predict_edit.R")

dataDir <- "12_ProjectionsDataframes/"
RCARmodelDir <- "9_RCARModelOutputs/"

outDir <- "9_RCARModelOutputs/Projections/"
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
MaizeEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "MaizeEstimates_RCAR.rds"))
SoyEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "SoyEstimates_RCAR.rds"))
WheatEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "WheatEstimates_RCAR.rds"))
RiceEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "RiceEstimates_RCAR.rds"))


####  create data for projections ####
####  Wheat ####
WheatModelDF_df_current_pv <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "present")

WheatModelDF_df_future_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                          OrigData = WheatEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

WheatModelDF_df_current_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                           OrigData = WheatEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           time = "present")

WheatModelDF_df_future_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                          OrigData = WheatEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                          time = "future")

WheatModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                             OrigData = WheatEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

####  Rice ####
RiceModelDF_df_current_pv <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "present")

RiceModelDF_df_future_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                         OrigData = RiceEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

RiceModelDF_df_current_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                          OrigData = RiceEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          time = "present")

RiceModelDF_df_future_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                         OrigData = RiceEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                         time = "future")

RiceModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                            LandUse = "Cropland",
                                            ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                            OrigData = RiceEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                            time = "future",
                                            gapClosing = TRUE)

####  Soy ####
SoyModelDF_df_current_pv <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "present")

SoyModelDF_df_future_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Primary vegetation",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                        OrigData = SoyEstimates_RCAR[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

SoyModelDF_df_current_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                         OrigData = SoyEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         time = "present")

SoyModelDF_df_future_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                        LandUse = "Cropland",
                                        ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                        OrigData = SoyEstimates_RCAR[[2]][[1]],
                                        data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                        time = "future")

SoyModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                           OrigData = SoyEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                           time = "future",
                                           gapClosing = TRUE)

####  Maize ####
MaizeModelDF_df_current_pv <- proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "present")

MaizeModelDF_df_future_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                          OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_pv<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

MaizeModelDF_df_current_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                           OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           time = "present")

MaizeModelDF_df_future_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                          OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                          time = "future")

MaizeModelDF_df_Gapfuture_cl<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                             OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                             time = "future",
                                             gapClosing = TRUE)

#Maize
#Primary vegetation
#current biodiversity levels

MaizePred_current_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_current_pv, re.form = ~ 0, type = "response")
MaizePred_current_pv_df <- data.frame(x = MaizeModelDF_df_current_pv$x, 
                                      y = MaizeModelDF_df_current_pv$y, 
                                      #PerPrimVeg = MaizeModelDF_df_current_pv$primVeg_per_resampled, 
                                      #PerCropland = MaizeModelDF_df_current_pv$cropland_per_resampled, 
                                      MaizeHa = MaizeModelDF_df_current_pv$maize_HarvestedAreaHectares,
                                      MaizeRelFractions = MaizeModelDF_df_current_pv$maize_relativeFractions, 
                                      MaizeRCARCurrentPV = MaizePred_current_pv)

#future biodiversity when increasing yield
MaizePred_future_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_future_pv, re.form = ~ 0, type = "response")
MaizePred_future_pv_df <- data.frame(x = MaizeModelDF_df_future_pv$x, y = MaizeModelDF_df_future_pv$y, MaizeRCARFuturePV = MaizePred_future_pv)

RCARPred <- merge(MaizePred_current_pv_df, MaizePred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangePV <- ((RCARPred$MaizeRCARFuturePV - RCARPred$MaizeRCARCurrentPV)/RCARPred$MaizeRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_pv<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_pv_df <- data.frame(x = MaizeModelDF_df_Gapfuture_pv$x, y = MaizeModelDF_df_Gapfuture_pv$y, MaizeRCARFuturePV_Gap = MaizePred_Gapfuture_pv)

RCARPred <- merge(RCARPred, MaizePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangePV_Gap <- ((RCARPred$MaizeRCARFuturePV_Gap - RCARPred$MaizeRCARCurrentPV)/RCARPred$MaizeRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

MaizePred_current_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_current_cl, re.form = ~ 0, type = "response")
MaizePred_current_cl_df <- data.frame(x = MaizeModelDF_df_current_cl$x, y = MaizeModelDF_df_current_cl$y, MaizeRCARCurrentCL = MaizePred_current_cl)

RCARPred <- merge(RCARPred, MaizePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
MaizePred_future_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_future_cl, re.form = ~ 0, type = "response")
MaizePred_future_cl_df <- data.frame(x = MaizeModelDF_df_future_cl$x, y = MaizeModelDF_df_future_cl$y, MaizeRCARFutureCL = MaizePred_future_cl)

RCARPred <- merge(RCARPred, MaizePred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangeCL <- ((RCARPred$MaizeRCARFutureCL - RCARPred$MaizeRCARCurrentCL)/RCARPred$MaizeRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
MaizePred_Gapfuture_cl<-10^predict(MaizeEstimates_RCAR[[1]][[1]], newdata = MaizeModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
MaizePred_Gapfuture_cl_df <- data.frame(x = MaizeModelDF_df_Gapfuture_cl$x, y = MaizeModelDF_df_Gapfuture_cl$y, MaizeRCARFutureCL_Gap = MaizePred_Gapfuture_cl)

RCARPred <- merge(RCARPred, MaizePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$MaizeRCARchangeCL_Gap <- ((RCARPred$MaizeRCARFutureCL_Gap - RCARPred$MaizeRCARCurrentCL)/RCARPred$MaizeRCARCurrentCL)*100 


##############################
#############################
###############################

#Soy
#Primary vegetation
#current biodiversity levels

SoyPred_current_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_current_pv, re.form = ~ 0, type = "response")
SoyPred_current_pv_df <- data.frame(x = SoyModelDF_df_current_pv$x, 
                                    y = SoyModelDF_df_current_pv$y, 
                                    SoyHa = SoyModelDF_df_current_pv$soybean_HarvestedAreaHectares,
                                    SoyRelFractions = SoyModelDF_df_current_pv$soybean_relativeFractions, 
                                    SoyRCARCurrentPV = SoyPred_current_pv)

RCARPred <- merge(RCARPred, SoyPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_future_pv, re.form = ~ 0, type = "response")
SoyPred_future_pv_df <- data.frame(x = SoyModelDF_df_future_pv$x, y = SoyModelDF_df_future_pv$y, SoyRCARFuturePV = SoyPred_future_pv)

RCARPred <- merge(RCARPred, SoyPred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangePV <- ((RCARPred$SoyRCARFuturePV - RCARPred$SoyRCARCurrentPV)/RCARPred$SoyRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_pv<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_pv_df <- data.frame(x = SoyModelDF_df_Gapfuture_pv$x, y = SoyModelDF_df_Gapfuture_pv$y, SoyRCARFuturePV_Gap = SoyPred_Gapfuture_pv)

RCARPred <- merge(RCARPred, SoyPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangePV_Gap <- ((RCARPred$SoyRCARFuturePV_Gap - RCARPred$SoyRCARCurrentPV)/RCARPred$SoyRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

SoyPred_current_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_current_cl, re.form = ~ 0, type = "response")
SoyPred_current_cl_df <- data.frame(x = SoyModelDF_df_current_cl$x, y = SoyModelDF_df_current_cl$y, SoyRCARCurrentCL = SoyPred_current_cl)

RCARPred <- merge(RCARPred, SoyPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
SoyPred_future_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_future_cl, re.form = ~ 0, type = "response")
SoyPred_future_cl_df <- data.frame(x = SoyModelDF_df_future_cl$x, y = SoyModelDF_df_future_cl$y, SoyRCARFutureCL = SoyPred_future_cl)

RCARPred <- merge(RCARPred, SoyPred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangeCL <- ((RCARPred$SoyRCARFutureCL - RCARPred$SoyRCARCurrentCL)/RCARPred$SoyRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
SoyPred_Gapfuture_cl<-10^predict(SoyEstimates_RCAR[[1]][[1]], newdata = SoyModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
SoyPred_Gapfuture_cl_df <- data.frame(x = SoyModelDF_df_Gapfuture_cl$x, y = SoyModelDF_df_Gapfuture_cl$y, SoyRCARFutureCL_Gap = SoyPred_Gapfuture_cl)

RCARPred <- merge(RCARPred, SoyPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$SoyRCARchangeCL_Gap <- ((RCARPred$SoyRCARFutureCL_Gap - RCARPred$SoyRCARCurrentCL)/RCARPred$SoyRCARCurrentCL)*100 


##############################
#############################
###############################

##############################
#############################
###############################

#Wheat
#Primary vegetation
#current biodiversity levels

WheatPred_current_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_current_pv, re.form = ~ 0, type = "response")
WheatPred_current_pv_df <- data.frame(x = WheatModelDF_df_current_pv$x, 
                                      y = WheatModelDF_df_current_pv$y, 
                                      WheatHa = WheatModelDF_df_current_pv$wheat_HarvestedAreaHectares,
                                      WheatRelFractions = WheatModelDF_df_current_pv$wheat_relativeFractions, 
                                      WheatRCARCurrentPV = WheatPred_current_pv)

RCARPred <- merge(RCARPred, WheatPred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_future_pv, re.form = ~ 0, type = "response")
WheatPred_future_pv_df <- data.frame(x = WheatModelDF_df_future_pv$x, y = WheatModelDF_df_future_pv$y, WheatRCARFuturePV = WheatPred_future_pv)

RCARPred <- merge(RCARPred, WheatPred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangePV <- ((RCARPred$WheatRCARFuturePV - RCARPred$WheatRCARCurrentPV)/RCARPred$WheatRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_pv<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_pv_df <- data.frame(x = WheatModelDF_df_Gapfuture_pv$x, y = WheatModelDF_df_Gapfuture_pv$y, WheatRCARFuturePV_Gap = WheatPred_Gapfuture_pv)

RCARPred <- merge(RCARPred, WheatPred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangePV_Gap <- ((RCARPred$WheatRCARFuturePV_Gap - RCARPred$WheatRCARCurrentPV)/RCARPred$WheatRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

WheatPred_current_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_current_cl, re.form = ~ 0, type = "response")
WheatPred_current_cl_df <- data.frame(x = WheatModelDF_df_current_cl$x, y = WheatModelDF_df_current_cl$y, WheatRCARCurrentCL = WheatPred_current_cl)

RCARPred <- merge(RCARPred, WheatPred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
WheatPred_future_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_future_cl, re.form = ~ 0, type = "response")
WheatPred_future_cl_df <- data.frame(x = WheatModelDF_df_future_cl$x, y = WheatModelDF_df_future_cl$y, WheatRCARFutureCL = WheatPred_future_cl)

RCARPred <- merge(RCARPred, WheatPred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangeCL <- ((RCARPred$WheatRCARFutureCL - RCARPred$WheatRCARCurrentCL)/RCARPred$WheatRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
WheatPred_Gapfuture_cl<-10^predict(WheatEstimates_RCAR[[1]][[1]], newdata = WheatModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
WheatPred_Gapfuture_cl_df <- data.frame(x = WheatModelDF_df_Gapfuture_cl$x, y = WheatModelDF_df_Gapfuture_cl$y, WheatRCARFutureCL_Gap = WheatPred_Gapfuture_cl)

RCARPred <- merge(RCARPred, WheatPred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$WheatRCARchangeCL_Gap <- ((RCARPred$WheatRCARFutureCL_Gap - RCARPred$WheatRCARCurrentCL)/RCARPred$WheatRCARCurrentCL)*100 

##############################
#############################
###############################
##############################
#############################
###############################

#Rice
#Primary vegetation
#current biodiversity levels

RicePred_current_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_current_pv, re.form = ~ 0, type = "response")
RicePred_current_pv_df <- data.frame(x = RiceModelDF_df_current_pv$x, 
                                     y = RiceModelDF_df_current_pv$y, 
                                     RiceHa = RiceModelDF_df_current_pv$rice_HarvestedAreaHectares,
                                     RiceRelFractions = RiceModelDF_df_current_pv$rice_relativeFractions, 
                                     RiceRCARCurrentPV = RicePred_current_pv)

RCARPred <- merge(RCARPred, RicePred_current_pv_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_future_pv, re.form = ~ 0, type = "response")
RicePred_future_pv_df <- data.frame(x = RiceModelDF_df_future_pv$x, y = RiceModelDF_df_future_pv$y, RiceRCARFuturePV = RicePred_future_pv)

RCARPred <- merge(RCARPred, RicePred_future_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangePV <- ((RCARPred$RiceRCARFuturePV - RCARPred$RiceRCARCurrentPV)/RCARPred$RiceRCARCurrentPV)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_pv<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_pv, re.form = ~ 0, type = "response")
RicePred_Gapfuture_pv_df <- data.frame(x = RiceModelDF_df_Gapfuture_pv$x, y = RiceModelDF_df_Gapfuture_pv$y, RiceRCARFuturePV_Gap = RicePred_Gapfuture_pv)

RCARPred <- merge(RCARPred, RicePred_Gapfuture_pv_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangePV_Gap <- ((RCARPred$RiceRCARFuturePV_Gap - RCARPred$RiceRCARCurrentPV)/RCARPred$RiceRCARCurrentPV)*100 


############################################
#Cropland#
#Current yields

RicePred_current_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_current_cl, re.form = ~ 0, type = "response")
RicePred_current_cl_df <- data.frame(x = RiceModelDF_df_current_cl$x, y = RiceModelDF_df_current_cl$y, RiceRCARCurrentCL = RicePred_current_cl)

RCARPred <- merge(RCARPred, RicePred_current_cl_df, by = c("x", "y"), all = TRUE)

#future biodiversity when increasing yield
RicePred_future_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_future_cl, re.form = ~ 0, type = "response")
RicePred_future_cl_df <- data.frame(x = RiceModelDF_df_future_cl$x, y = RiceModelDF_df_future_cl$y, RiceRCARFutureCL = RicePred_future_cl)

RCARPred <- merge(RCARPred, RicePred_future_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangeCL <- ((RCARPred$RiceRCARFutureCL - RCARPred$RiceRCARCurrentCL)/RCARPred$RiceRCARCurrentCL)*100 

#future biodiversity when closing yield gaps
RicePred_Gapfuture_cl<-10^predict(RiceEstimates_RCAR[[1]][[1]], newdata = RiceModelDF_df_Gapfuture_cl, re.form = ~ 0, type = "response")
RicePred_Gapfuture_cl_df <- data.frame(x = RiceModelDF_df_Gapfuture_cl$x, y = RiceModelDF_df_Gapfuture_cl$y, RiceRCARFutureCL_Gap = RicePred_Gapfuture_cl)

RCARPred <- merge(RCARPred, RicePred_Gapfuture_cl_df, by = c("x", "y"), all = TRUE)
RCARPred$RiceRCARchangeCL_Gap <- ((RCARPred$RiceRCARFutureCL_Gap - RCARPred$RiceRCARCurrentCL)/RCARPred$RiceRCARCurrentCL)*100 

RCARPred[is.na(RCARPred)] <- 0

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

RCARPred <- merge(RCARPred, LUdata, by = c("x", "y"), all = TRUE)



####
####
####
RCARPred$MaizeCumulativeRCARchange <- (RCARPred$MaizeRCARchangeCL*RCARPred$MaizeRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV*RCARPred$MaizeRelFractions) * RCARPred$PerPrimVeg

RCARPred$SoyCumulativeRCARchange <- (RCARPred$SoyRCARchangeCL*RCARPred$SoyRelFractions) * RCARPred$PerCropland +
  (RCARPred$SoyRCARchangePV*RCARPred$SoyRelFractions) * RCARPred$PerPrimVeg

RCARPred$WheatCumulativeRCARchange <- (RCARPred$WheatRCARchangeCL*RCARPred$WheatRelFractions) * RCARPred$PerCropland +
  (RCARPred$WheatRCARchangePV*RCARPred$WheatRelFractions) * RCARPred$PerPrimVeg

RCARPred$RiceCumulativeRCARchange <- (RCARPred$RiceRCARchangeCL*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$RiceRCARchangePV*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

RCARPred$CumulativeRCARchange <- (RCARPred$MaizeRCARchangeCL*RCARPred$MaizeRelFractions + 
                                RCARPred$SoyRCARchangeCL*RCARPred$SoyRelFractions + 
                                RCARPred$WheatRCARchangeCL*RCARPred$WheatRelFractions +
                                RCARPred$RiceRCARchangeCL*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV*RCARPred$MaizeRelFractions + 
     RCARPred$SoyRCARchangePV*RCARPred$SoyRelFractions + 
     RCARPred$WheatRCARchangePV*RCARPred$WheatRelFractions +
     RCARPred$RiceRCARchangePV*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

#percentage cells with decrease in RCAR
table(RCARPred$CumulativeRCARchange > 0)/nrow(RCARPred)

# FALSE      TRUE 
# 0.7201148 0.2798852 

mean(RCARPred$CumulativeRCARchange)
# -0.5546113

median(RCARPred$CumulativeRCARchange)
# -0.02699181

RCARPred$CumulativeRCARchange_Gap <- (RCARPred$MaizeRCARchangeCL_Gap*RCARPred$MaizeRelFractions + 
                                    RCARPred$SoyRCARchangeCL_Gap*RCARPred$SoyRelFractions + 
                                    RCARPred$WheatRCARchangeCL_Gap*RCARPred$WheatRelFractions +
                                    RCARPred$RiceRCARchangeCL_Gap*RCARPred$RiceRelFractions) * RCARPred$PerCropland +
  (RCARPred$MaizeRCARchangePV_Gap*RCARPred$MaizeRelFractions + 
     RCARPred$SoyRCARchangePV_Gap*RCARPred$SoyRelFractions + 
     RCARPred$WheatRCARchangePV_Gap*RCARPred$WheatRelFractions +
     RCARPred$RiceRCARchangePV_Gap*RCARPred$RiceRelFractions) * RCARPred$PerPrimVeg

#percentage cells with decrease in RCAR
table(RCARPred$CumulativeRCARchange_Gap > 0)/nrow(RCARPred)

# FALSE      TRUE 
# 0.2050659 0.7949341 

mean(RCARPred$CumulativeRCARchange_Gap)
# 19.51101

median(RCARPred$CumulativeRCARchange_Gap)
# -0.01219581

saveRDS(RCARPred, file = paste0(outDir, "RCARPred.rds"))

####  Plotting  ####
####  One tonne increase in yield ####
#RCARPred_plottingDF <- data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange)
#RCARPred <- readRDS(paste0(outDir, "RCARPred.rds"))
RCARPred_plotting <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange), 
                                 crs = MyCRS)
#change the gcs for pltotting
RCARPred_plotting <- projectRaster(RCARPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
RCARPred_plottingDF <- as.data.frame(RCARPred_plotting, na.rm = TRUE, xy = TRUE)
RCARPred_plottingDF$mapping <- NA 
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -50] <- 1
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -25 & RCARPred_plottingDF$z > -50] <- 2
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z <= -10 & RCARPred_plottingDF$z > -25] <- 3
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 0 & RCARPred_plottingDF$z > -10] <- 4
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z == 0] <- 5
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 10 & RCARPred_plottingDF$z > 0] <- 6
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 25 & RCARPred_plottingDF$z >= 10] <- 7
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z < 50 & RCARPred_plottingDF$z >= 25] <- 8
RCARPred_plottingDF$mapping[RCARPred_plottingDF$z >= 50] <- 9
RCARPred_plottingDF$mapping[which.min(RCARPred_plottingDF$mapping)] <- 0


####  Closing yield gaps ####
#RCARPred_plottingDF <- data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange)
RCARGapPred_plotting <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$CumulativeRCARchange_Gap), 
                                    crs = MyCRS)
#change the gcs for pltotting
RCARGapPred_plotting <- projectRaster(RCARGapPred_plotting, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to dataframe again
RCARGapPred_plottingDF <- as.data.frame(RCARGapPred_plotting, na.rm = TRUE, xy = TRUE)
RCARGapPred_plottingDF$mapping <- NA 
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -50] <- 1
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -25 & RCARGapPred_plottingDF$z > -50] <- 2
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z <= -10 & RCARGapPred_plottingDF$z > -25] <- 3
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 0 & RCARGapPred_plottingDF$z > -10] <- 4
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z == 0] <- 5
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 10 & RCARGapPred_plottingDF$z > 0] <- 6
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 25 & RCARGapPred_plottingDF$z >= 10] <- 7
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z < 50 & RCARGapPred_plottingDF$z >= 25] <- 8
RCARGapPred_plottingDF$mapping[RCARGapPred_plottingDF$z >= 50] <- 9
RCARGapPred_plottingDF$mapping[which.min(RCARGapPred_plottingDF$mapping)] <- 0

# get worldmap for outline – this is in the ggplot package
world_map <- map_data("world")


# create plots
#### Main text  ####

RCAR_p <- ggplot(RCARPred_plottingDF[!is.na(RCARPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#172869FF", "#088BBEFF", "#1BB6AFFF", "palegreen", "lightgrey", "lightgoldenrod1", "#CA9E67FF", "firebrick2","firebrick4"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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


RCARGap_p <- ggplot(RCARGapPred_plottingDF[!is.na(RCARGapPred_plottingDF$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = mapping), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#172869FF", "#088BBEFF", "#1BB6AFFF", "palegreen", "lightgrey", "lightgoldenrod1", "#CA9E67FF", "firebrick2","firebrick4"), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), limits=c(0, 9), labels = c("", "-50%", "-25%", "-10%", "            0%", "", "10%", "25%", "50%", "")) + 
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

MyPlot <- RCAR_p + RCARGap_p & theme(legend.position = "bottom")
MyPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(MainFigsDir, "RCARProjCumulative.tiff"), 
        width = 25,
        height = 10,
        units = "cm")

####  Supporting material ####
#### RCAR change per crop ####
####  Maize ####

MaizeRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$MaizeCumulativeRCARchange, MaizeHa = RCARPred$MaizeHa), 
                               crs = MyCRS)
#change the gcs for plotting
MaizeRCARChange <- projectRaster(MaizeRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeRCARChangeDF <- as.data.frame(MaizeRCARChange, na.rm = TRUE, xy = TRUE)

MaizeRCARChange_p <- ggplot(MaizeRCARChangeDF[MaizeRCARChangeDF$MaizeHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#01665e", "#35978f", "#80cdc1", "#c7eae5","#ffffbf","#f6e8c3","#dfc27d","#bf812d","#8c510a"), breaks = c(min(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5), labels = c("", "-5%", "-4%", "-3%", "-2%", "-1%", "0%", "1%", "2%", "3%", "4%", "5%"), values = rescale(c(min(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0]), -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, max(MaizeRCARChangeDF$z[MaizeRCARChangeDF$MaizeHa != 0])), to = c(0,1))) + 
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

SoyRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$SoyCumulativeRCARchange, SoyHa = RCARPred$SoyHa), 
                             crs = MyCRS)
#change the gcs for plotting
SoyRCARChange <- projectRaster(SoyRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyRCARChangeDF <- as.data.frame(SoyRCARChange, na.rm = TRUE, xy = TRUE)

SoyRCARChange_p <- ggplot(SoyRCARChangeDF[SoyRCARChangeDF$SoyHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#01665e", "#35978f", "#80cdc1", "#c7eae5","#ffffbf","#f6e8c3", "#dfc27d","#bf812d","#8c510a"), breaks = c(min(SoyRCARChangeDF$z[SoyRCARChangeDF$SoyHa != 0]),-10, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 10), labels = c("", "-10%", "-5%", "-4%", "-3%", "-2%", "-1%", "0%", "1%", "2%", "3%", "4%", "5%", "10%"), values = rescale(c(min(SoyRCARChangeDF$z[SoyRCARChangeDF$SoyHa != 0]), -10, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, max(SoyRCARChangeDF$z[SoyRCARChangeDF$SoyHa != 0])), to = c(0,1))) + 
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

WheatRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$WheatCumulativeRCARchange, WheatHa = RCARPred$WheatHa), 
                               crs = MyCRS)
#change the gcs for plotting
WheatRCARChange <- projectRaster(WheatRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
WheatRCARChangeDF <- as.data.frame(WheatRCARChange, na.rm = TRUE, xy = TRUE)

WheatRCARChange_p <- ggplot(WheatRCARChangeDF[WheatRCARChangeDF$WheatHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_gradient(low = "#ffffbf", high = "#ffffbf") + 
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

RiceRCARChange <- rasterFromXYZ(xyz = data.frame(x = RCARPred$x, y = RCARPred$y, z = RCARPred$RiceCumulativeRCARchange, RiceHa = RCARPred$RiceHa), 
                              crs = MyCRS)
#change the gcs for plotting
RiceRCARChange <- projectRaster(RiceRCARChange, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
RiceRCARChangeDF <- as.data.frame(RiceRCARChange, na.rm = TRUE, xy = TRUE)

RiceRCARChange_p <- ggplot(RiceRCARChangeDF[RiceRCARChangeDF$RiceHa != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#01665e", "#35978f", "#80cdc1", "#c7eae5","#ffffbf","#f6e8c3","#dfc27d","#bf812d","#8c510a"), breaks = c(min(RiceRCARChangeDF$z[RiceRCARChangeDF$RiceHa != 0]), -10, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 10), labels = c("", "-10%", "-5%", "-4%", "-3%", "-2%", "-1%", "0%", "1%", "2%", "3%", "4%", "5%", "10%"), values = rescale(c(min(RiceRCARChangeDF$z[RiceRCARChangeDF$RiceHa != 0]), -10, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, max(RiceRCARChangeDF$z[RiceRCARChangeDF$RiceHa != 0])), to = c(0,1))) + 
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

MaizeRCARChange_p + SoyRCARChange_p + WheatRCARChange_p + RiceRCARChange_p

ggsave2(filename = paste0(SuppTabsFigsDir, "CumulativeRCARChangeAllCRops.tiff"), 
        width = 25,
        height = 15,
        units = "cm")

  
