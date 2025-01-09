###########################################################
#                                                          #
####            SPECIES RICHNESS PROJECTIONS             ####
#                                                          #
############################################################
#This script calculates the difference in species richness impacts between agricultural expansion and intensification. 
#This script calculates the above difference for the scenario presented in the main text of the paper (1% production increase with homogenuous intensification across all cropland in a raster cell). 
#This script also calculates the above difference for the scenarios of different intensification patterns presented in the supporting figured of the of the paper.  
#These intensification patterns scenarios are: 
#1% overall production increase by intensifying on 50% of cropland in a raster cell by 2% yield increase
#1% overall production increase by intensifying on 10% of cropland in a raster cell by 10% yield increase


library(raster)
library(sp)
library(predictsFunctions)
library(StatisticalModels)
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

source("00a_Functions.R")
#source("GitHub/GitHub2/00d_PlotDataGLMER_TMB.R")
#source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
#source("00e_GlmmTMB_predict_edit.R")

dataDir <- "10_ProjectionsDataframes/"
SRmodelDir <- "7_SpeciesRichnessModelOutputs/"

outDir <- "11_SpeciesRichnessProjections/"

if(!dir.exists(outDir)) dir.create(outDir)

#create the CRS to be used for all the data in the analyses - Behrmann equal-area projection 
MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#Read model and model data
RiceEstimates_SR <- readRDS(paste0(SRmodelDir, "RiceEstimates_SR.rds"))

#rerun the model to be able to use the predict function
RiceSRmodel <- glmmTMB(RiceEstimates_SR[[1]][["EarthstatBoku"]]$call$formula,
                        data = RiceEstimates_SR[[2]][["EarthstatBoku"]],
                        family = "poisson",
                        weights = Earthstat_area_fraction_scaled)


####  create data for projections ####
####  RICE ####
####  PRIMARY VEGETATION  ####
RiceModelDF_pv_noChange <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                          OrigData = RiceEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "no_change")

RiceModelDF_pv_gapClosing<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                          OrigData = RiceEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "gap_closing")

RiceModelDF_pv_1perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Primary vegetation",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                   OrigData = RiceEstimates_SR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "1per",
                                                   intensification = TRUE)

RiceModelDF_pv_1perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                             OrigData = RiceEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                             scenario = "1per",
                                             intensification = FALSE,
                                             restoration = FALSE)

RiceModelDF_pv_1perRestoration<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                               OrigData = RiceEstimates_SR[[2]][[1]],
                                               data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                               scenario = "1per",
                                               intensification = FALSE,
                                               restoration = TRUE)

RiceModelDF_pv_10perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                    OrigData = RiceEstimates_SR[[2]][[1]],
                                                    data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                    scenario = "10per",
                                                    intensification = TRUE)

RiceModelDF_pv_10perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                              OrigData = RiceEstimates_SR[[2]][[1]],
                                              data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                              scenario = "10per",
                                              intensification = FALSE)

RiceModelDF_pv_2perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Primary vegetation",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                   OrigData = RiceEstimates_SR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "2per",
                                                   intensification = TRUE)

RiceModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                      LandUse = "Primary vegetation",
                                                      ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                      OrigData = RiceEstimates_SR[[2]][[1]],
                                                      data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                      scenario = "relative2gap",
                                                      intensification = TRUE)

RiceModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Primary vegetation",
                                                ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                OrigData = RiceEstimates_SR[[2]][[1]],
                                                data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                scenario = "relative2gap",
                                                intensification = FALSE)



####      CROPLAND        ####

RiceModelDF_cl_noChange <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                          OrigData = RiceEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "no_change")

RiceModelDF_cl_gapClosing<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                          OrigData = RiceEstimates_SR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "gap_closing")

RiceModelDF_cl_1perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Cropland",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                   OrigData = RiceEstimates_SR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "1per",
                                                   intensification = TRUE)

RiceModelDF_cl_1perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                             OrigData = RiceEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                             scenario = "1per",
                                             intensification = FALSE,
                                             restoration = FALSE)

RiceModelDF_cl_1perRestoration<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                               OrigData = RiceEstimates_SR[[2]][[1]],
                                               data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                               scenario = "1per",
                                               intensification = FALSE,
                                               restoration = TRUE)

RiceModelDF_cl_10perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                    OrigData = RiceEstimates_SR[[2]][[1]],
                                                    data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                    scenario = "10per",
                                                    intensification = TRUE)

RiceModelDF_cl_10perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                              OrigData = RiceEstimates_SR[[2]][[1]],
                                              data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                              scenario = "10per",
                                              intensification = FALSE)

RiceModelDF_cl_2perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Cropland",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                   OrigData = RiceEstimates_SR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "2per",
                                                   intensification = TRUE)

RiceModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                      LandUse = "Cropland",
                                                      ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                      OrigData = RiceEstimates_SR[[2]][[1]],
                                                      data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                      scenario = "relative2gap",
                                                      intensification = TRUE)

RiceModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Cropland",
                                                ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_SR[[6]][[1]]),
                                                OrigData = RiceEstimates_SR[[2]][[1]],
                                                data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                scenario = "relative2gap",
                                                intensification = FALSE)

#######################################
#######################################
#######################################
####################################### 
RiceSR <- PredictFunc(mod = RiceSRmodel, 
                       dat = list(RiceModelDF_pv_noChange,
                                  RiceModelDF_pv_gapClosing,
                                  RiceModelDF_pv_1perIntensification, 
                                  RiceModelDF_pv_1perExpansion,
                                  RiceModelDF_pv_1perRestoration,
                                  RiceModelDF_pv_1perGapIntensification, 
                                  RiceModelDF_pv_1perGapExpansion,
                                  RiceModelDF_pv_2perIntensification, 
                                  RiceModelDF_pv_10perIntensification, 
                                  RiceModelDF_pv_10perExpansion, 
                                  RiceModelDF_cl_noChange,
                                  RiceModelDF_cl_gapClosing,
                                  RiceModelDF_cl_1perIntensification, 
                                  RiceModelDF_cl_1perExpansion,
                                  RiceModelDF_cl_1perRestoration,
                                  RiceModelDF_cl_1perGapIntensification, 
                                  RiceModelDF_cl_1perGapExpansion,
                                  RiceModelDF_cl_2perIntensification, 
                                  RiceModelDF_cl_10perIntensification, 
                                  RiceModelDF_cl_10perExpansion), 
                       crop_name = "rice",
                       type_pred = c("PV_noChange", 
                                     "PV_gapClosing", 
                                     "PV_1perIntensification", 
                                     "PV_1perExpansion", 
                                     "PV_1perRestoration", 
                                     "PV_1perGapIntensification", 
                                     "PV_1perGapExpansion",
                                     "PV_2perIntensification", 
                                     "PV_10perIntensification", 
                                     "PV_10perExpansion",
                                     "CL_noChange", 
                                     "CL_gapClosing", 
                                     "CL_1perIntensification", 
                                     "CL_1perExpansion", 
                                     "CL_1perRestoration", 
                                     "CL_1perGapIntensification", 
                                     "CL_1perGapExpansion",
                                     "CL_2perIntensification", 
                                     "CL_10perIntensification", 
                                     "CL_10perExpansion")
)

#no change projections
RiceSR$SR_noChange_rice <- (RiceSR$PV_noChange_BiodivPred_rice * RiceSR$PV_noChange_primVegPer_rice) + #biodiversity in PV for no change
                            (RiceSR$CL_noChange_BiodivPred_rice * RiceSR$CL_noChange_CroplandPer_rice)   #biodiversity in CL for no change

#fully gap closing
RiceSR$SR_gapClosing_rice <- (RiceSR$PV_gapClosing_BiodivPred_rice * RiceSR$PV_gapClosing_primVegPer_rice) + #biodiversity in PV for closing yield gaps
                                (RiceSR$CL_gapClosing_BiodivPred_rice * RiceSR$CL_gapClosing_CroplandPer_rice)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
RiceSR$SR_1perIntensification_rice <- RiceSR$PV_1perIntensification_RelFractions_rice * ((RiceSR$PV_1perIntensification_BiodivPred_rice * RiceSR$PV_1perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                   (RiceSR$CL_1perIntensification_BiodivPred_rice * RiceSR$CL_1perIntensification_CroplandPer_rice)) +   #biodiversity in CL 
                                      (1-RiceSR$PV_1perIntensification_RelFractions_rice) * RiceSR$SR_noChange_rice

#production increase by 1% - intensification - old calculation
RiceSR$SR_1perIntensification_rice_old <- (RiceSR$PV_1perIntensification_BiodivPred_rice * RiceSR$PV_1perIntensification_primVegPer_rice) + #biodiversity in PV 
                                          (RiceSR$CL_1perIntensification_BiodivPred_rice * RiceSR$CL_1perIntensification_CroplandPer_rice)   #biodiversity in CL 

#production increase by 1% - expansion
RiceSR$SR_1perExpansion_rice <- (RiceSR$PV_1perExpansion_BiodivPred_rice * RiceSR$PV_1perExpansion_primVegPer_rice) + #biodiversity in PV 
                                (RiceSR$CL_1perExpansion_BiodivPred_rice * RiceSR$CL_1perExpansion_CroplandPer_rice)   #biodiversity in CL 

#production increase by 1% with restoration
RiceSR$SR_1perRestoration_rice <- RiceSR$PV_1perRestoration_RelFractions_rice * ((RiceSR$PV_1perRestoration_BiodivPred_rice * RiceSR$PV_1perRestoration_primVegPer_rice) + #biodiversity in PV 
                                                                           (RiceSR$CL_1perRestoration_BiodivPred_rice * RiceSR$CL_1perRestoration_CroplandPer_rice)) +    #biodiversity in CL 
                                      (1-RiceSR$PV_1perRestoration_RelFractions_rice) * RiceSR$SR_noChange_rice        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification 
RiceSR$SR_1perGapIntensification_rice <- RiceSR$PV_1perGapIntensification_RelFractions_rice * ((RiceSR$PV_1perGapIntensification_BiodivPred_rice * RiceSR$PV_1perGapIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                         (RiceSR$CL_1perGapIntensification_BiodivPred_rice * RiceSR$CL_1perGapIntensification_CroplandPer_rice)) + #biodiversity in CL
                                            (1-RiceSR$PV_1perGapIntensification_RelFractions_rice) * RiceSR$SR_noChange_rice                                                                                                                                   

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
RiceSR$SR_1perGapExpansion_rice <- (RiceSR$PV_1perGapExpansion_BiodivPred_rice * RiceSR$PV_1perGapExpansion_primVegPer_rice) + #biodiversity in PV 
                                    (RiceSR$CL_1perGapExpansion_BiodivPred_rice * RiceSR$CL_1perGapExpansion_CroplandPer_rice)   #biodiversity in CL 

#1% production increase by intensifying 50% of the area for a 2% yield increase
RiceSR$SR_2perIntensification_rice <- 0.5 * RiceSR$PV_2perIntensification_RelFractions_rice * ((RiceSR$PV_2perIntensification_BiodivPred_rice * RiceSR$PV_2perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                         (RiceSR$CL_2perIntensification_BiodivPred_rice * RiceSR$CL_2perIntensification_CroplandPer_rice)) +   #biodiversity in CL 
                                      (1 - 0.5 * RiceSR$PV_2perIntensification_RelFractions_rice) * RiceSR$SR_noChange_rice 

#10% production increase through intensification
RiceSR$SR_10perIntensification_rice <- RiceSR$PV_10perIntensification_RelFractions_rice * ((RiceSR$PV_10perIntensification_BiodivPred_rice * RiceSR$PV_10perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                     (RiceSR$CL_10perIntensification_BiodivPred_rice * RiceSR$CL_10perIntensification_CroplandPer_rice)) +  #biodiversity in CL 
                                      (1-RiceSR$PV_10perIntensification_RelFractions_rice) * RiceSR$SR_noChange_rice

#10% production increase through expansion
RiceSR$SR_10perExpansion_rice <- (RiceSR$PV_10perExpansion_BiodivPred_rice * RiceSR$PV_10perExpansion_primVegPer_rice) + #biodiversity in PV 
                                      (RiceSR$CL_10perExpansion_BiodivPred_rice * RiceSR$CL_10perExpansion_CroplandPer_rice)   #biodiversity in CL 

#1% production increase by intensifying 10% of the area for a 10% yield increase
RiceSR$SR_1perIntensificationPattern_rice <- 0.1 * RiceSR$PV_10perIntensification_RelFractions_rice * ((RiceSR$PV_10perIntensification_BiodivPred_rice * RiceSR$PV_10perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                                 (RiceSR$CL_10perIntensification_BiodivPred_rice * RiceSR$CL_10perIntensification_CroplandPer_rice)) +  #biodiversity in CL 
                                      (1 - 0.1 * RiceSR$PV_10perIntensification_RelFractions_rice) * RiceSR$SR_noChange_rice

#calculate the differences between the different scenarios
#1% increase
RiceSR$SR_1perDiff_rice <- (RiceSR$SR_1perExpansion_rice - RiceSR$SR_1perIntensification_rice)/RiceSR$SR_noChange_rice

#1% increase - old calculation
RiceSR$SR_1perDiff_rice_old <- (RiceSR$SR_1perExpansion_rice - RiceSR$SR_1perIntensification_rice_old)/RiceSR$SR_noChange_rice

#1% production increase by intensifying 50% of the area for a 2% yield increase
RiceSR$SR_1perDiff_50perArea_rice <- (RiceSR$SR_1perExpansion_rice - RiceSR$SR_2perIntensification_rice)/RiceSR$SR_noChange_rice

#1% production increase by intensifying 10% of the area for a 10% yield increase
RiceSR$SR_1perDiff_10perArea_rice <- (RiceSR$SR_1perExpansion_rice - RiceSR$SR_1perIntensificationPattern_rice)/RiceSR$SR_noChange_rice

#production increase by 1% with restoration
RiceSR$SR_1perDiff_restoration_rice <- (RiceSR$SR_1perExpansion_rice - RiceSR$SR_1perRestoration_rice)/RiceSR$SR_noChange_rice

#10% production increase
RiceSR$SR_10perDiff_rice <- (RiceSR$SR_10perExpansion_rice - RiceSR$SR_10perIntensification_rice)/RiceSR$SR_noChange_rice

#production increase by 1% of the yield gap (*cultivated hectares)
RiceSR$SR_1perGapDiff_rice <- (RiceSR$SR_1perGapExpansion_rice - RiceSR$SR_1perGapIntensification_rice)/RiceSR$SR_noChange_rice



#save the data for plotting
saveRDS(RiceSR, file = paste0(outDir, "RiceSRProjections.rds"))
