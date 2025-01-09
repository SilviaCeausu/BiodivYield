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
RiceEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "RiceEstimates_RCAR.rds"))

RiceRCARmodel <- glmmTMB(RiceEstimates_RCAR[[1]][[1]]$call$formula,
                       data = RiceEstimates_RCAR[[2]][[1]],
                       family = "gaussian",
                       weights = Earthstat_area_fraction_scaled)

####  create data for projections ####
####  RICE ####
####  PRIMARY VEGETATION  ####
RiceModelDF_pv_noChange <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                          OrigData = RiceEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "no_change")

RiceModelDF_pv_gapClosing<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Primary vegetation",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                          OrigData = RiceEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "gap_closing")

RiceModelDF_pv_1perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Primary vegetation",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                   OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "1per",
                                                   intensification = TRUE)

RiceModelDF_pv_1perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                             OrigData = RiceEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                             scenario = "1per",
                                             intensification = FALSE,
                                             restoration = FALSE)

RiceModelDF_pv_1perRestoration<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                               OrigData = RiceEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                               scenario = "1per",
                                               intensification = FALSE,
                                               restoration = TRUE)

RiceModelDF_pv_10perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                    OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                    scenario = "10per",
                                                    intensification = TRUE)

RiceModelDF_pv_10perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                              OrigData = RiceEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                              scenario = "10per",
                                              intensification = FALSE)

RiceModelDF_pv_2perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Primary vegetation",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                   OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "2per",
                                                   intensification = TRUE)

RiceModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                      LandUse = "Primary vegetation",
                                                      ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                      OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                      data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                      scenario = "relative2gap",
                                                      intensification = TRUE)

RiceModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Primary vegetation",
                                                ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                scenario = "relative2gap",
                                                intensification = FALSE)



####      CROPLAND        ####

RiceModelDF_cl_noChange <- proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                          OrigData = RiceEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "no_change")

RiceModelDF_cl_gapClosing<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                          LandUse = "Cropland",
                                          ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                          OrigData = RiceEstimates_RCAR[[2]][[1]],
                                          data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                          scenario = "gap_closing")

RiceModelDF_cl_1perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Cropland",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                   OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "1per",
                                                   intensification = TRUE)

RiceModelDF_cl_1perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                             OrigData = RiceEstimates_RCAR[[2]][[1]],
                                             data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                             scenario = "1per",
                                             intensification = FALSE,
                                             restoration = FALSE)

RiceModelDF_cl_1perRestoration<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                               OrigData = RiceEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                               scenario = "1per",
                                               intensification = FALSE,
                                               restoration = TRUE)

RiceModelDF_cl_10perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                    OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                    scenario = "10per",
                                                    intensification = TRUE)

RiceModelDF_cl_10perExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                              OrigData = RiceEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                              scenario = "10per",
                                              intensification = FALSE)

RiceModelDF_cl_2perIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                   LandUse = "Cropland",
                                                   ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                   OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                   data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                   scenario = "2per",
                                                   intensification = TRUE)

RiceModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                      LandUse = "Cropland",
                                                      ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                      OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                      data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                      scenario = "relative2gap",
                                                      intensification = TRUE)

RiceModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "rice",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Cropland",
                                                ModTerms = c("Earthstat_yield_log_rs", RiceEstimates_RCAR[[6]][[1]]),
                                                OrigData = RiceEstimates_RCAR[[2]][[1]],
                                                data_location = paste0(dataDir, "rice_ProjDF.rds"),
                                                scenario = "relative2gap",
                                                intensification = FALSE)

#######################################
#######################################
#######################################
####################################### 
RiceRCAR <- PredictFunc(mod = RiceRCARmodel, 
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
                                    "CL_10perExpansion"),
                      logLink = "10"
)

#no change projections
RiceRCAR$RCAR_noChange_rice <- (RiceRCAR$PV_noChange_BiodivPred_rice * RiceRCAR$PV_noChange_primVegPer_rice) + #biodiversity in PV for no change
                              (RiceRCAR$CL_noChange_BiodivPred_rice * RiceRCAR$CL_noChange_CroplandPer_rice)   #biodiversity in CL for no change

#fully gap closing
RiceRCAR$RCAR_gapClosing_rice <- (RiceRCAR$PV_gapClosing_BiodivPred_rice * RiceRCAR$PV_gapClosing_primVegPer_rice) + #biodiversity in PV for closing yield gaps
                                  (RiceRCAR$CL_gapClosing_BiodivPred_rice * RiceRCAR$CL_gapClosing_CroplandPer_rice)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
RiceRCAR$RCAR_1perIntensification_rice <- RiceRCAR$PV_1perIntensification_RelFractions_rice * ((RiceRCAR$PV_1perIntensification_BiodivPred_rice * RiceRCAR$PV_1perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                           (RiceRCAR$CL_1perIntensification_BiodivPred_rice * RiceRCAR$CL_1perIntensification_CroplandPer_rice)) +   #biodiversity in CL 
                                          (1-RiceRCAR$PV_1perIntensification_RelFractions_rice) * RiceRCAR$RCAR_noChange_rice

#production increase by 1% - intensification - old calculation
RiceRCAR$RCAR_1perIntensification_rice_old <- (RiceRCAR$PV_1perIntensification_BiodivPred_rice * RiceRCAR$PV_1perIntensification_primVegPer_rice) + #biodiversity in PV 
                                          (RiceRCAR$CL_1perIntensification_BiodivPred_rice * RiceRCAR$CL_1perIntensification_CroplandPer_rice)   #biodiversity in CL 

#production increase by 1% - expansion
RiceRCAR$RCAR_1perExpansion_rice <- (RiceRCAR$PV_1perExpansion_BiodivPred_rice * RiceRCAR$PV_1perExpansion_primVegPer_rice) + #biodiversity in PV 
                                    (RiceRCAR$CL_1perExpansion_BiodivPred_rice * RiceRCAR$CL_1perExpansion_CroplandPer_rice)   #biodiversity in CL 

#production increase by 1% with restoration
RiceRCAR$RCAR_1perRestoration_rice <- RiceRCAR$PV_1perRestoration_RelFractions_rice * ((RiceRCAR$PV_1perRestoration_BiodivPred_rice * RiceRCAR$PV_1perRestoration_primVegPer_rice) + #biodiversity in PV 
                                                                                   (RiceRCAR$CL_1perRestoration_BiodivPred_rice * RiceRCAR$CL_1perRestoration_CroplandPer_rice)) +    #biodiversity in CL 
                                      (1-RiceRCAR$PV_1perRestoration_RelFractions_rice) * RiceRCAR$RCAR_noChange_rice        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification 
RiceRCAR$RCAR_1perGapIntensification_rice <- RiceRCAR$PV_1perGapIntensification_RelFractions_rice * ((RiceRCAR$PV_1perGapIntensification_BiodivPred_rice * RiceRCAR$PV_1perGapIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                                 (RiceRCAR$CL_1perGapIntensification_BiodivPred_rice * RiceRCAR$CL_1perGapIntensification_CroplandPer_rice)) + #biodiversity in CL
                                              (1-RiceRCAR$PV_1perGapIntensification_RelFractions_rice) * RiceRCAR$RCAR_noChange_rice                                                                                                                                   

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
RiceRCAR$RCAR_1perGapExpansion_rice <- (RiceRCAR$PV_1perGapExpansion_BiodivPred_rice * RiceRCAR$PV_1perGapExpansion_primVegPer_rice) + #biodiversity in PV 
                                        (RiceRCAR$CL_1perGapExpansion_BiodivPred_rice * RiceRCAR$CL_1perGapExpansion_CroplandPer_rice)   #biodiversity in CL 

#1% production increase by intensifying 50% of the area for a 2% yield increase
RiceRCAR$RCAR_2perIntensification_rice <- 0.5 * RiceRCAR$PV_2perIntensification_RelFractions_rice * ((RiceRCAR$PV_2perIntensification_BiodivPred_rice * RiceRCAR$PV_2perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                                 (RiceRCAR$CL_2perIntensification_BiodivPred_rice * RiceRCAR$CL_2perIntensification_CroplandPer_rice)) +   #biodiversity in CL 
                                          (1 - 0.5 * RiceRCAR$PV_2perIntensification_RelFractions_rice) * RiceRCAR$RCAR_noChange_rice 

#10% production increase through intensification
RiceRCAR$RCAR_10perIntensification_rice <- RiceRCAR$PV_10perIntensification_RelFractions_rice * ((RiceRCAR$PV_10perIntensification_BiodivPred_rice * RiceRCAR$PV_10perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                             (RiceRCAR$CL_10perIntensification_BiodivPred_rice * RiceRCAR$CL_10perIntensification_CroplandPer_rice)) +  #biodiversity in CL 
                                          (1-RiceRCAR$PV_10perIntensification_RelFractions_rice) * RiceRCAR$RCAR_noChange_rice

#10% production increase through expansion
RiceRCAR$RCAR_10perExpansion_rice <- (RiceRCAR$PV_10perExpansion_BiodivPred_rice * RiceRCAR$PV_10perExpansion_primVegPer_rice) + #biodiversity in PV 
                                      (RiceRCAR$CL_10perExpansion_BiodivPred_rice * RiceRCAR$CL_10perExpansion_CroplandPer_rice)   #biodiversity in CL 

#1% production increase by intensifying 10% of the area for a 10% yield increase
RiceRCAR$RCAR_1perIntensificationPattern_rice <- 0.1 * RiceRCAR$PV_10perIntensification_RelFractions_rice * ((RiceRCAR$PV_10perIntensification_BiodivPred_rice * RiceRCAR$PV_10perIntensification_primVegPer_rice) + #biodiversity in PV 
                                                                                                         (RiceRCAR$CL_10perIntensification_BiodivPred_rice * RiceRCAR$CL_10perIntensification_CroplandPer_rice)) +  #biodiversity in CL 
                                                  (1 - 0.1 * RiceRCAR$PV_10perIntensification_RelFractions_rice) * RiceRCAR$RCAR_noChange_rice

#calculate the differences between the different scenarios
#1% increase
RiceRCAR$RCAR_1perDiff_rice <- (RiceRCAR$RCAR_1perExpansion_rice - RiceRCAR$RCAR_1perIntensification_rice)/RiceRCAR$RCAR_noChange_rice

#1% increase - old calculation
RiceRCAR$RCAR_1perDiff_rice_old <- (RiceRCAR$RCAR_1perExpansion_rice - RiceRCAR$RCAR_1perIntensification_rice_old)/RiceRCAR$RCAR_noChange_rice

#1% production increase by intensifying 50% of the area for a 2% yield increase
RiceRCAR$RCAR_1perDiff_50perArea_rice <- (RiceRCAR$RCAR_1perExpansion_rice - RiceRCAR$RCAR_2perIntensification_rice)/RiceRCAR$RCAR_noChange_rice

#1% production increase by intensifying 10% of the area for a 10% yield increase
RiceRCAR$RCAR_1perDiff_10perArea_rice <- (RiceRCAR$RCAR_1perExpansion_rice - RiceRCAR$RCAR_1perIntensificationPattern_rice)/RiceRCAR$RCAR_noChange_rice

#production increase by 1% with restoration
RiceRCAR$RCAR_1perDiff_restoration_rice <- (RiceRCAR$RCAR_1perExpansion_rice - RiceRCAR$RCAR_1perRestoration_rice)/RiceRCAR$RCAR_noChange_rice

#10% production increase
RiceRCAR$RCAR_10perDiff_rice <- (RiceRCAR$RCAR_10perExpansion_rice - RiceRCAR$RCAR_10perIntensification_rice)/RiceRCAR$RCAR_noChange_rice

#production increase by 1% of the yield gap (*cultivated hectares)
RiceRCAR$RCAR_1perGapDiff_rice <- (RiceRCAR$RCAR_1perGapExpansion_rice - RiceRCAR$RCAR_1perGapIntensification_rice)/RiceRCAR$RCAR_noChange_rice



#save the data for plotting
saveRDS(RiceRCAR, file = paste0(outDir, "RiceRCARProjections.rds"))
