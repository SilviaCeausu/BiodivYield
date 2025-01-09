###########################################################
#                                                          #
####            TOTAL ABUNDANCE PROJECTIONS             ####
#                                                          #
############################################################
#This script calculates the difference in total abundance impacts between agricultural expansion and intensification. 
#This script calculates the above difference for the scenario presented in the main text of the paper (1% production increase with homogenuous intensification across all cropland in a raster cell). 
#This script also calculates the above difference for the scenarios of different intensification patterns presented in the supporting figured of the of the paper.  
#These intensification patterns scenarios are: 
#1% overall production increase by intensifying on 50% of cropland in a raster cell by 2% yield increase
#1% overall production increase by intensifying on 10% of cropland in a raster cell by 10% yield increase

library(glmmTMB)

source("00a_Functions.R")


dataDir <- "10_ProjectionsDataframes/"
AbmodelDir <- AbmodelDir <- "8_AbundanceModelOutputs/"

outDir <- "12_AbundanceProjections/"

if(!dir.exists(outDir)) dir.create(outDir)

#Read model and model data
SoyEstimates_Ab <- readRDS(paste0(AbmodelDir, "SoyEstimates_Ab.rds"))

SoyAbmodel <- glmmTMB(SoyEstimates_Ab[[1]][[1]]$call$formula,
                        data = SoyEstimates_Ab[[2]][[1]],
                        family = "gaussian",
                        weights = Earthstat_area_fraction_scaled)

####  create data for projections ####
####  SOYBEAN ####
####  PRIMARY VEGETATION  ####
SoyModelDF_pv_noChange <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                         OrigData = SoyEstimates_Ab[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "no_change")

SoyModelDF_pv_gapClosing<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                         OrigData = SoyEstimates_Ab[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "gap_closing")

SoyModelDF_pv_1perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Primary vegetation",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                  OrigData = SoyEstimates_Ab[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "1per",
                                                  intensification = TRUE)

SoyModelDF_pv_1perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                            OrigData = SoyEstimates_Ab[[2]][[1]],
                                            data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                            scenario = "1per",
                                            intensification = FALSE,
                                            restoration = FALSE)

SoyModelDF_pv_1perRestoration<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                              OrigData = SoyEstimates_Ab[[2]][[1]],
                                              data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = TRUE)

SoyModelDF_pv_10perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                   LandUse = "Primary vegetation",
                                                   ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                   OrigData = SoyEstimates_Ab[[2]][[1]],
                                                   data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                   scenario = "10per",
                                                   intensification = TRUE)

SoyModelDF_pv_10perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                             OrigData = SoyEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             scenario = "10per",
                                             intensification = FALSE)

SoyModelDF_pv_2perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Primary vegetation",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                  OrigData = SoyEstimates_Ab[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "2per",
                                                  intensification = TRUE)

SoyModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                     LandUse = "Primary vegetation",
                                                     ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                     OrigData = SoyEstimates_Ab[[2]][[1]],
                                                     data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                     scenario = "relative2gap",
                                                     intensification = TRUE)

SoyModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                               OrigData = SoyEstimates_Ab[[2]][[1]],
                                               data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                               scenario = "relative2gap",
                                               intensification = FALSE)



####      CROPLAND        ####

SoyModelDF_cl_noChange <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                         OrigData = SoyEstimates_Ab[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "no_change")

SoyModelDF_cl_gapClosing<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                         OrigData = SoyEstimates_Ab[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "gap_closing")

SoyModelDF_cl_1perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Cropland",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                  OrigData = SoyEstimates_Ab[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "1per",
                                                  intensification = TRUE)

SoyModelDF_cl_1perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                            LandUse = "Cropland",
                                            ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                            OrigData = SoyEstimates_Ab[[2]][[1]],
                                            data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                            scenario = "1per",
                                            intensification = FALSE,
                                            restoration = FALSE)

SoyModelDF_cl_1perRestoration<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                              OrigData = SoyEstimates_Ab[[2]][[1]],
                                              data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = TRUE)

SoyModelDF_cl_10perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                   LandUse = "Cropland",
                                                   ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                   OrigData = SoyEstimates_Ab[[2]][[1]],
                                                   data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                   scenario = "10per",
                                                   intensification = TRUE)

SoyModelDF_cl_10perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                             OrigData = SoyEstimates_Ab[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             scenario = "10per",
                                             intensification = FALSE)

SoyModelDF_cl_2perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Cropland",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                  OrigData = SoyEstimates_Ab[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "2per",
                                                  intensification = TRUE)

SoyModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                     LandUse = "Cropland",
                                                     ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                                     OrigData = SoyEstimates_Ab[[2]][[1]],
                                                     data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                     scenario = "relative2gap",
                                                     intensification = TRUE)

SoyModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_rs", SoyEstimates_Ab[[6]][[1]]),
                                               OrigData = SoyEstimates_Ab[[2]][[1]],
                                               data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                               scenario = "relative2gap",
                                               intensification = FALSE)


#######################################
#######################################
#######################################
####################################### 
SoyAb <- PredictFunc(mod = SoyAbmodel, 
                     dat = list(SoyModelDF_pv_noChange,
                                SoyModelDF_pv_gapClosing,
                                SoyModelDF_pv_1perIntensification, 
                                SoyModelDF_pv_1perExpansion,
                                SoyModelDF_pv_1perRestoration,
                                SoyModelDF_pv_1perGapIntensification, 
                                SoyModelDF_pv_1perGapExpansion,
                                SoyModelDF_pv_2perIntensification, 
                                SoyModelDF_pv_10perIntensification, 
                                SoyModelDF_pv_10perExpansion, 
                                SoyModelDF_cl_noChange,
                                SoyModelDF_cl_gapClosing,
                                SoyModelDF_cl_1perIntensification, 
                                SoyModelDF_cl_1perExpansion,
                                SoyModelDF_cl_1perRestoration,
                                SoyModelDF_cl_1perGapIntensification, 
                                SoyModelDF_cl_1perGapExpansion,
                                SoyModelDF_cl_2perIntensification, 
                                SoyModelDF_cl_10perIntensification, 
                                SoyModelDF_cl_10perExpansion), 
                     crop_name = "soybean",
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
                                   "CL_10perExpansion"),
                     logLink = "e"
)

#no change projections
SoyAb$Ab_noChange_soybean <- (SoyAb$PV_noChange_BiodivPred_soybean * SoyAb$PV_noChange_primVegPer_soybean) + #biodiversity in PV for no change
                              (SoyAb$CL_noChange_BiodivPred_soybean * SoyAb$CL_noChange_CroplandPer_soybean)   #biodiversity in CL for no change

#fully gap closing
SoyAb$Ab_gapClosing_soybean <- (SoyAb$PV_gapClosing_BiodivPred_soybean * SoyAb$PV_gapClosing_primVegPer_soybean) + #biodiversity in PV for closing yield gaps
                                (SoyAb$CL_gapClosing_BiodivPred_soybean * SoyAb$CL_gapClosing_CroplandPer_soybean)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
SoyAb$Ab_1perIntensification_soybean <- SoyAb$PV_1perIntensification_RelFractions_soybean * ((SoyAb$PV_1perIntensification_BiodivPred_soybean * SoyAb$PV_1perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                               (SoyAb$CL_1perIntensification_BiodivPred_soybean * SoyAb$CL_1perIntensification_CroplandPer_soybean)) +   #biodiversity in CL 
                                        (1-SoyAb$PV_1perIntensification_RelFractions_soybean) * SoyAb$Ab_noChange_soybean

#production increase by 1% - intensification - old calculation
SoyAb$Ab_1perIntensification_soybean_old <- (SoyAb$PV_1perIntensification_BiodivPred_soybean * SoyAb$PV_1perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                            (SoyAb$CL_1perIntensification_BiodivPred_soybean * SoyAb$CL_1perIntensification_CroplandPer_soybean)   #biodiversity in CL 

#production increase by 1% - expansion 
SoyAb$Ab_1perExpansion_soybean <- (SoyAb$PV_1perExpansion_BiodivPred_soybean * SoyAb$PV_1perExpansion_primVegPer_soybean) + #biodiversity in PV 
                                  (SoyAb$CL_1perExpansion_BiodivPred_soybean * SoyAb$CL_1perExpansion_CroplandPer_soybean)   #biodiversity in CL 

#production increase by 1% with restoration
SoyAb$Ab_1perRestoration_soybean <- SoyAb$PV_1perRestoration_RelFractions_soybean * ((SoyAb$PV_1perRestoration_BiodivPred_soybean * SoyAb$PV_1perRestoration_primVegPer_soybean) + #biodiversity in PV 
                                                                                       (SoyAb$CL_1perRestoration_BiodivPred_soybean * SoyAb$CL_1perRestoration_CroplandPer_soybean)) +    #biodiversity in CL 
                                    (1-SoyAb$PV_1perRestoration_RelFractions_soybean) * SoyAb$Ab_noChange_soybean        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification 
SoyAb$Ab_1perGapIntensification_soybean <- SoyAb$PV_1perGapIntensification_RelFractions_soybean * ((SoyAb$PV_1perGapIntensification_BiodivPred_soybean * SoyAb$PV_1perGapIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                     (SoyAb$CL_1perGapIntensification_BiodivPred_soybean * SoyAb$CL_1perGapIntensification_CroplandPer_soybean)) + #biodiversity in CL
                                            (1-SoyAb$PV_1perGapIntensification_RelFractions_soybean) * SoyAb$Ab_noChange_soybean                                                                                                                                   

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
SoyAb$Ab_1perGapExpansion_soybean <- (SoyAb$PV_1perGapExpansion_BiodivPred_soybean * SoyAb$PV_1perGapExpansion_primVegPer_soybean) + #biodiversity in PV 
                                      (SoyAb$CL_1perGapExpansion_BiodivPred_soybean * SoyAb$CL_1perGapExpansion_CroplandPer_soybean)   #biodiversity in CL 

#1% production increase by intensifying 50% of the area for a 2% yield increase
SoyAb$Ab_2perIntensification_soybean <- 0.5 * SoyAb$PV_2perIntensification_RelFractions_soybean * ((SoyAb$PV_2perIntensification_BiodivPred_soybean * SoyAb$PV_2perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                     (SoyAb$CL_2perIntensification_BiodivPred_soybean * SoyAb$CL_2perIntensification_CroplandPer_soybean)) +   #biodiversity in CL 
                                        (1 - 0.5 * SoyAb$PV_2perIntensification_RelFractions_soybean) * SoyAb$Ab_noChange_soybean 

#10% production increase through intensification
SoyAb$Ab_10perIntensification_soybean <- SoyAb$PV_10perIntensification_RelFractions_soybean * ((SoyAb$PV_10perIntensification_BiodivPred_soybean * SoyAb$PV_10perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                 (SoyAb$CL_10perIntensification_BiodivPred_soybean * SoyAb$CL_10perIntensification_CroplandPer_soybean)) +  #biodiversity in CL 
                                          (1-SoyAb$PV_10perIntensification_RelFractions_soybean) * SoyAb$Ab_noChange_soybean

#10% production increase through expansion
SoyAb$Ab_10perExpansion_soybean <- (SoyAb$PV_10perExpansion_BiodivPred_soybean * SoyAb$PV_10perExpansion_primVegPer_soybean) + #biodiversity in PV 
                                    (SoyAb$CL_10perExpansion_BiodivPred_soybean * SoyAb$CL_10perExpansion_CroplandPer_soybean)   #biodiversity in CL 

#1% production increase by intensifying 10% of the area for a 10% yield increase
SoyAb$Ab_1perIntensificationPattern_soybean <- 0.1 * SoyAb$PV_10perIntensification_RelFractions_soybean * ((SoyAb$PV_10perIntensification_BiodivPred_soybean * SoyAb$PV_10perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                             (SoyAb$CL_10perIntensification_BiodivPred_soybean * SoyAb$CL_10perIntensification_CroplandPer_soybean)) +  #biodiversity in CL 
                                              (1 - 0.1 * SoyAb$PV_10perIntensification_RelFractions_soybean) * SoyAb$Ab_noChange_soybean

#calculate the differences between the different scenarios
#1% increase
SoyAb$Ab_1perDiff_soybean <- (SoyAb$Ab_1perExpansion_soybean - SoyAb$Ab_1perIntensification_soybean)/SoyAb$Ab_noChange_soybean

#1% increase - old calculation
SoyAb$Ab_1perDiff_soybean_old <- (SoyAb$Ab_1perExpansion_soybean - SoyAb$Ab_1perIntensification_soybean_old)/SoyAb$Ab_noChange_soybean

#1% production increase by intensifying 50% of the area for a 2% yield increase
SoyAb$Ab_1perDiff_50perArea_soybean <- (SoyAb$Ab_1perExpansion_soybean - SoyAb$Ab_2perIntensification_soybean)/SoyAb$Ab_noChange_soybean

#1% production increase by intensifying 10% of the area for a 10% yield increase
SoyAb$Ab_1perDiff_10perArea_soybean <- (SoyAb$Ab_1perExpansion_soybean - SoyAb$Ab_1perIntensificationPattern_soybean)/SoyAb$Ab_noChange_soybean

#production increase by 1% with restoration
SoyAb$Ab_1perDiff_restoration_soybean <- (SoyAb$Ab_1perExpansion_soybean - SoyAb$Ab_1perRestoration_soybean)/SoyAb$Ab_noChange_soybean

#10% production increase
SoyAb$Ab_10perDiff_soybean <- (SoyAb$Ab_10perExpansion_soybean - SoyAb$Ab_10perIntensification_soybean)/SoyAb$Ab_noChange_soybean

#production increase by 1% of the yield gap (*cultivated hectares)
SoyAb$Ab_1perGapDiff_soybean <- (SoyAb$Ab_1perGapExpansion_soybean - SoyAb$Ab_1perGapIntensification_soybean)/SoyAb$Ab_noChange_soybean


#save the data for plotting
saveRDS(SoyAb, file = paste0(outDir, "SoyAbProjections.rds"))
