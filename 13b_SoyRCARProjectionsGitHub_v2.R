###########################################################
#                                                          #
####                RCAR PROJECTIONS                    ####
#                                                          #
############################################################
#This script calculates the difference in RCAR impacts between agricultural expansion and intensification. 
#This script calculates the above difference for the scenario presented in the main text of the paper (1% production increase with homogenuous intensification across all cropland in a raster cell). 
#This script also calculates the above difference for the scenarios of different intensification patterns presented in the supporting figured of the of the paper.  
#These intensification patterns scenarios are: 
#1% overall production increase by intensifying on 50% of cropland in a raster cell by 2% yield increase
#1% overall production increase by intensifying on 10% of cropland in a raster cell by 10% yield increase


library(glmmTMB)

source("00a_Functions.R")

dataDir <- "10_ProjectionsDataframes/"
RCARmodelDir <- "9_RCARModelOutputs/"

outDir <- "13_RCARProjections/"

if(!dir.exists(outDir)) dir.create(outDir)

#Read model and model data
SoyEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "SoyEstimates_RCAR.rds"))

SoyRCARmodel <- glmmTMB(SoyEstimates_RCAR[[1]][[1]]$call$formula,
                      data = SoyEstimates_RCAR[[2]][[1]],
                      family = "gaussian",
                      weights = Earthstat_area_fraction_scaled)

####  create data for projections ####
####  SOYBEAN ####
####  PRIMARY VEGETATION  ####
SoyModelDF_pv_noChange <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                         OrigData = SoyEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "no_change")

SoyModelDF_pv_gapClosing<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                         OrigData = SoyEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "gap_closing")

SoyModelDF_pv_1perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Primary vegetation",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                  OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "1per",
                                                  intensification = TRUE)

SoyModelDF_pv_1perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                            OrigData = SoyEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                            scenario = "1per",
                                            intensification = FALSE,
                                            restoration = FALSE)

SoyModelDF_pv_1perRestoration<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                              OrigData = SoyEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = TRUE)

SoyModelDF_pv_10perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                   LandUse = "Primary vegetation",
                                                   ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                   OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                   data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                   scenario = "10per",
                                                   intensification = TRUE)

SoyModelDF_pv_10perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                             OrigData = SoyEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             scenario = "10per",
                                             intensification = FALSE)

SoyModelDF_pv_2perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Primary vegetation",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                  OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "2per",
                                                  intensification = TRUE)

SoyModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                     LandUse = "Primary vegetation",
                                                     ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                     OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                     data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                     scenario = "relative2gap",
                                                     intensification = TRUE)

SoyModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                               OrigData = SoyEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                               scenario = "relative2gap",
                                               intensification = FALSE)



####      CROPLAND        ####

SoyModelDF_cl_noChange <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                         OrigData = SoyEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "no_change")

SoyModelDF_cl_gapClosing<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                         OrigData = SoyEstimates_RCAR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "gap_closing")

SoyModelDF_cl_1perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Cropland",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                  OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "1per",
                                                  intensification = TRUE)

SoyModelDF_cl_1perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                            LandUse = "Cropland",
                                            ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                            OrigData = SoyEstimates_RCAR[[2]][[1]],
                                            data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                            scenario = "1per",
                                            intensification = FALSE,
                                            restoration = FALSE)

SoyModelDF_cl_1perRestoration<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                              OrigData = SoyEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = TRUE)

SoyModelDF_cl_10perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                   LandUse = "Cropland",
                                                   ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                   OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                   data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                   scenario = "10per",
                                                   intensification = TRUE)

SoyModelDF_cl_10perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                             OrigData = SoyEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             scenario = "10per",
                                             intensification = FALSE)

SoyModelDF_cl_2perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Cropland",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                  OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "2per",
                                                  intensification = TRUE)

SoyModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                     LandUse = "Cropland",
                                                     ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                                     OrigData = SoyEstimates_RCAR[[2]][[1]],
                                                     data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                     scenario = "relative2gap",
                                                     intensification = TRUE)

SoyModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_rs", SoyEstimates_RCAR[[6]][[1]]),
                                               OrigData = SoyEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                               scenario = "relative2gap",
                                               intensification = FALSE)


#######################################
#######################################
#######################################
####################################### 
SoyRCAR <- PredictFunc(mod = SoyRCARmodel, 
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
                     logLink = "10"
)

#no change projections
SoyRCAR$RCAR_noChange_soybean <- (SoyRCAR$PV_noChange_BiodivPred_soybean * SoyRCAR$PV_noChange_primVegPer_soybean) + #biodiversity in PV for no change
                                  (SoyRCAR$CL_noChange_BiodivPred_soybean * SoyRCAR$CL_noChange_CroplandPer_soybean)   #biodiversity in CL for no change

#fully gap closing
SoyRCAR$RCAR_gapClosing_soybean <- (SoyRCAR$PV_gapClosing_BiodivPred_soybean * SoyRCAR$PV_gapClosing_primVegPer_soybean) + #biodiversity in PV for closing yield gaps
  (SoyRCAR$CL_gapClosing_BiodivPred_soybean * SoyRCAR$CL_gapClosing_CroplandPer_soybean)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
SoyRCAR$RCAR_1perIntensification_soybean <- SoyRCAR$PV_1perIntensification_RelFractions_soybean * ((SoyRCAR$PV_1perIntensification_BiodivPred_soybean * SoyRCAR$PV_1perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                               (SoyRCAR$CL_1perIntensification_BiodivPred_soybean * SoyRCAR$CL_1perIntensification_CroplandPer_soybean)) +   #biodiversity in CL 
                                            (1-SoyRCAR$PV_1perIntensification_RelFractions_soybean) * SoyRCAR$RCAR_noChange_soybean

#production increase by 1% - intensification - old calculation
SoyRCAR$RCAR_1perIntensification_soybean_old <- (SoyRCAR$PV_1perIntensification_BiodivPred_soybean * SoyRCAR$PV_1perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                            (SoyRCAR$CL_1perIntensification_BiodivPred_soybean * SoyRCAR$CL_1perIntensification_CroplandPer_soybean)   #biodiversity in CL 

#production increase by 1% - expansion
SoyRCAR$RCAR_1perExpansion_soybean <- (SoyRCAR$PV_1perExpansion_BiodivPred_soybean * SoyRCAR$PV_1perExpansion_primVegPer_soybean) + #biodiversity in PV 
                                      (SoyRCAR$CL_1perExpansion_BiodivPred_soybean * SoyRCAR$CL_1perExpansion_CroplandPer_soybean)   #biodiversity in CL 

#production increase by 1% with restoration
SoyRCAR$RCAR_1perRestoration_soybean <- SoyRCAR$PV_1perRestoration_RelFractions_soybean * ((SoyRCAR$PV_1perRestoration_BiodivPred_soybean * SoyRCAR$PV_1perRestoration_primVegPer_soybean) + #biodiversity in PV 
                                                                                       (SoyRCAR$CL_1perRestoration_BiodivPred_soybean * SoyRCAR$CL_1perRestoration_CroplandPer_soybean)) +    #biodiversity in CL 
                                        (1-SoyRCAR$PV_1perRestoration_RelFractions_soybean) * SoyRCAR$RCAR_noChange_soybean        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification
SoyRCAR$RCAR_1perGapIntensification_soybean <- SoyRCAR$PV_1perGapIntensification_RelFractions_soybean * ((SoyRCAR$PV_1perGapIntensification_BiodivPred_soybean * SoyRCAR$PV_1perGapIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                     (SoyRCAR$CL_1perGapIntensification_BiodivPred_soybean * SoyRCAR$CL_1perGapIntensification_CroplandPer_soybean)) + #biodiversity in CL
                                                (1-SoyRCAR$PV_1perGapIntensification_RelFractions_soybean) * SoyRCAR$RCAR_noChange_soybean                                                                                                                                   

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
SoyRCAR$RCAR_1perGapExpansion_soybean <- (SoyRCAR$PV_1perGapExpansion_BiodivPred_soybean * SoyRCAR$PV_1perGapExpansion_primVegPer_soybean) + #biodiversity in PV 
                                          (SoyRCAR$CL_1perGapExpansion_BiodivPred_soybean * SoyRCAR$CL_1perGapExpansion_CroplandPer_soybean)   #biodiversity in CL 

#1% production increase by intensifying 50% of the area for a 2% yield increase
SoyRCAR$RCAR_2perIntensification_soybean <- 0.5 * SoyRCAR$PV_2perIntensification_RelFractions_soybean * ((SoyRCAR$PV_2perIntensification_BiodivPred_soybean * SoyRCAR$PV_2perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                     (SoyRCAR$CL_2perIntensification_BiodivPred_soybean * SoyRCAR$CL_2perIntensification_CroplandPer_soybean)) +   #biodiversity in CL 
                                            (1 - 0.5 * SoyRCAR$PV_2perIntensification_RelFractions_soybean) * SoyRCAR$RCAR_noChange_soybean 

#10% production increase through intensification
SoyRCAR$RCAR_10perIntensification_soybean <- SoyRCAR$PV_10perIntensification_RelFractions_soybean * ((SoyRCAR$PV_10perIntensification_BiodivPred_soybean * SoyRCAR$PV_10perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                 (SoyRCAR$CL_10perIntensification_BiodivPred_soybean * SoyRCAR$CL_10perIntensification_CroplandPer_soybean)) +  #biodiversity in CL 
                                            (1-SoyRCAR$PV_10perIntensification_RelFractions_soybean) * SoyRCAR$RCAR_noChange_soybean

#10% production increase through expansion
SoyRCAR$RCAR_10perExpansion_soybean <- (SoyRCAR$PV_10perExpansion_BiodivPred_soybean * SoyRCAR$PV_10perExpansion_primVegPer_soybean) + #biodiversity in PV 
                                        (SoyRCAR$CL_10perExpansion_BiodivPred_soybean * SoyRCAR$CL_10perExpansion_CroplandPer_soybean)   #biodiversity in CL 

#1% production increase by intensifying 10% of the area for a 10% yield increase
SoyRCAR$RCAR_1perIntensificationPattern_soybean <- 0.1 * SoyRCAR$PV_10perIntensification_RelFractions_soybean * ((SoyRCAR$PV_10perIntensification_BiodivPred_soybean * SoyRCAR$PV_10perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                             (SoyRCAR$CL_10perIntensification_BiodivPred_soybean * SoyRCAR$CL_10perIntensification_CroplandPer_soybean)) +  #biodiversity in CL 
                                          (1 - 0.1 * SoyRCAR$PV_10perIntensification_RelFractions_soybean) * SoyRCAR$RCAR_noChange_soybean

#calculate the differences between the different scenarios
#1% increase
SoyRCAR$RCAR_1perDiff_soybean <- (SoyRCAR$RCAR_1perExpansion_soybean - SoyRCAR$RCAR_1perIntensification_soybean)/SoyRCAR$RCAR_noChange_soybean

#1% increase - old calculation
SoyRCAR$RCAR_1perDiff_soybean_old <- (SoyRCAR$RCAR_1perExpansion_soybean - SoyRCAR$RCAR_1perIntensification_soybean_old)/SoyRCAR$RCAR_noChange_soybean

#1% production increase by intensifying 50% of the area for a 2% yield increase
SoyRCAR$RCAR_1perDiff_50perArea_soybean <- (SoyRCAR$RCAR_1perExpansion_soybean - SoyRCAR$RCAR_2perIntensification_soybean)/SoyRCAR$RCAR_noChange_soybean

#1% production increase by intensifying 10% of the area for a 10% yield increase
SoyRCAR$RCAR_1perDiff_10perArea_soybean <- (SoyRCAR$RCAR_1perExpansion_soybean - SoyRCAR$RCAR_1perIntensificationPattern_soybean)/SoyRCAR$RCAR_noChange_soybean

#production increase by 1% with restoration
SoyRCAR$RCAR_1perDiff_restoration_soybean <- (SoyRCAR$RCAR_1perExpansion_soybean - SoyRCAR$RCAR_1perRestoration_soybean)/SoyRCAR$RCAR_noChange_soybean

#10% production increase
SoyRCAR$RCAR_10perDiff_soybean <- (SoyRCAR$RCAR_10perExpansion_soybean - SoyRCAR$RCAR_10perIntensification_soybean)/SoyRCAR$RCAR_noChange_soybean

#production increase by 1% of the yield gap (*cultivated hectares)
SoyRCAR$RCAR_1perGapDiff_soybean <- (SoyRCAR$RCAR_1perGapExpansion_soybean - SoyRCAR$RCAR_1perGapIntensification_soybean)/SoyRCAR$RCAR_noChange_soybean



#save the data for plotting
saveRDS(SoyRCAR, file = paste0(outDir, "SoyRCARProjections.rds"))
