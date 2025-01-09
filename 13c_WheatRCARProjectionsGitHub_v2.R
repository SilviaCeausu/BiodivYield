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
WheatEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "WheatEstimates_RCAR.rds"))

WheatRCARmodel <- glmmTMB(WheatEstimates_RCAR[[1]][[1]]$call$formula,
                        data = WheatEstimates_RCAR[[2]][[1]],
                        family = "gaussian",
                        weights = Earthstat_area_fraction_scaled)

####  create data for projections ####
####  WHEAT ####
####  PRIMARY VEGETATION  ####
WheatModelDF_pv_noChange <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                           OrigData = WheatEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "no_change")

WheatModelDF_pv_gapClosing<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                           OrigData = WheatEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "gap_closing")

WheatModelDF_pv_1perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                    OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "1per",
                                                    intensification = TRUE)

WheatModelDF_pv_1perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                              OrigData = WheatEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = FALSE)

WheatModelDF_pv_1perRestoration<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Primary vegetation",
                                                ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                scenario = "1per",
                                                intensification = FALSE,
                                                restoration = TRUE)

WheatModelDF_pv_10perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                     LandUse = "Primary vegetation",
                                                     ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                     OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                     data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                     scenario = "10per",
                                                     intensification = TRUE)

WheatModelDF_pv_10perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                               OrigData = WheatEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                               scenario = "10per",
                                               intensification = FALSE)

WheatModelDF_pv_2perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                    OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "2per",
                                                    intensification = TRUE)

WheatModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                       LandUse = "Primary vegetation",
                                                       ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                       OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                       data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                       scenario = "relative2gap",
                                                       intensification = TRUE)

WheatModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                 LandUse = "Primary vegetation",
                                                 ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                 OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                 data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                 scenario = "relative2gap",
                                                 intensification = FALSE)



####      CROPLAND        ####

WheatModelDF_cl_noChange <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                           OrigData = WheatEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "no_change")

WheatModelDF_cl_gapClosing<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                           OrigData = WheatEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "gap_closing")

WheatModelDF_cl_1perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                    OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "1per",
                                                    intensification = TRUE)

WheatModelDF_cl_1perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                              OrigData = WheatEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = FALSE)

WheatModelDF_cl_1perRestoration<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Cropland",
                                                ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                scenario = "1per",
                                                intensification = FALSE,
                                                restoration = TRUE)

WheatModelDF_cl_10perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                     LandUse = "Cropland",
                                                     ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                     OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                     data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                     scenario = "10per",
                                                     intensification = TRUE)

WheatModelDF_cl_10perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                               OrigData = WheatEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                               scenario = "10per",
                                               intensification = FALSE)

WheatModelDF_cl_2perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                    OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "2per",
                                                    intensification = TRUE)

WheatModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                       LandUse = "Cropland",
                                                       ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                       OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                       data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                       scenario = "relative2gap",
                                                       intensification = TRUE)

WheatModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                 LandUse = "Cropland",
                                                 ModTerms = c("Earthstat_yield_rs", WheatEstimates_RCAR[[6]][[1]]),
                                                 OrigData = WheatEstimates_RCAR[[2]][[1]],
                                                 data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                 scenario = "relative2gap",
                                                 intensification = FALSE)

#######################################
#######################################
#######################################
####################################### 
WheatRCAR <- PredictFunc(mod = WheatRCARmodel, 
                       dat = list(WheatModelDF_pv_noChange,
                                  WheatModelDF_pv_gapClosing,
                                  WheatModelDF_pv_1perIntensification, 
                                  WheatModelDF_pv_1perExpansion,
                                  WheatModelDF_pv_1perRestoration,
                                  WheatModelDF_pv_1perGapIntensification, 
                                  WheatModelDF_pv_1perGapExpansion,
                                  WheatModelDF_pv_2perIntensification, 
                                  WheatModelDF_pv_10perIntensification, 
                                  WheatModelDF_pv_10perExpansion, 
                                  WheatModelDF_cl_noChange,
                                  WheatModelDF_cl_gapClosing,
                                  WheatModelDF_cl_1perIntensification, 
                                  WheatModelDF_cl_1perExpansion,
                                  WheatModelDF_cl_1perRestoration,
                                  WheatModelDF_cl_1perGapIntensification, 
                                  WheatModelDF_cl_1perGapExpansion,
                                  WheatModelDF_cl_2perIntensification, 
                                  WheatModelDF_cl_10perIntensification, 
                                  WheatModelDF_cl_10perExpansion), 
                       crop_name = "wheat",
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
WheatRCAR$RCAR_noChange_wheat <- (WheatRCAR$PV_noChange_BiodivPred_wheat * WheatRCAR$PV_noChange_primVegPer_wheat) + #biodiversity in PV for no change
  (WheatRCAR$CL_noChange_BiodivPred_wheat * WheatRCAR$CL_noChange_CroplandPer_wheat)   #biodiversity in CL for no change

#fully gap closing
WheatRCAR$RCAR_gapClosing_wheat <- (WheatRCAR$PV_gapClosing_BiodivPred_wheat * WheatRCAR$PV_gapClosing_primVegPer_wheat) + #biodiversity in PV for closing yield gaps
  (WheatRCAR$CL_gapClosing_BiodivPred_wheat * WheatRCAR$CL_gapClosing_CroplandPer_wheat)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
WheatRCAR$RCAR_1perIntensification_wheat <- WheatRCAR$PV_1perIntensification_RelFractions_wheat * ((WheatRCAR$PV_1perIntensification_BiodivPred_wheat * WheatRCAR$PV_1perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                               (WheatRCAR$CL_1perIntensification_BiodivPred_wheat * WheatRCAR$CL_1perIntensification_CroplandPer_wheat)) +   #biodiversity in CL 
                                            (1-WheatRCAR$PV_1perIntensification_RelFractions_wheat) * WheatRCAR$RCAR_noChange_wheat

#production increase by 1% - intensification - old calculation
WheatRCAR$RCAR_1perIntensification_wheat_old <- (WheatRCAR$PV_1perIntensification_BiodivPred_wheat * WheatRCAR$PV_1perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                            (WheatRCAR$CL_1perIntensification_BiodivPred_wheat * WheatRCAR$CL_1perIntensification_CroplandPer_wheat)   #biodiversity in CL 

#production increase by 1% - expansion 
WheatRCAR$RCAR_1perExpansion_wheat <- (WheatRCAR$PV_1perExpansion_BiodivPred_wheat * WheatRCAR$PV_1perExpansion_primVegPer_wheat) + #biodiversity in PV 
                                      (WheatRCAR$CL_1perExpansion_BiodivPred_wheat * WheatRCAR$CL_1perExpansion_CroplandPer_wheat)   #biodiversity in CL 

#production increase by 1% with restoration
WheatRCAR$RCAR_1perRestoration_wheat <- WheatRCAR$PV_1perRestoration_RelFractions_wheat * ((WheatRCAR$PV_1perRestoration_BiodivPred_wheat * WheatRCAR$PV_1perRestoration_primVegPer_wheat) + #biodiversity in PV 
                                                                                       (WheatRCAR$CL_1perRestoration_BiodivPred_wheat * WheatRCAR$CL_1perRestoration_CroplandPer_wheat)) +    #biodiversity in CL 
                                        (1-WheatRCAR$PV_1perRestoration_RelFractions_wheat) * WheatRCAR$RCAR_noChange_wheat        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification
WheatRCAR$RCAR_1perGapIntensification_wheat <- WheatRCAR$PV_1perGapIntensification_RelFractions_wheat * ((WheatRCAR$PV_1perGapIntensification_BiodivPred_wheat * WheatRCAR$PV_1perGapIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                     (WheatRCAR$CL_1perGapIntensification_BiodivPred_wheat * WheatRCAR$CL_1perGapIntensification_CroplandPer_wheat)) + #biodiversity in CL
                                        (1-WheatRCAR$PV_1perGapIntensification_RelFractions_wheat) * WheatRCAR$RCAR_noChange_wheat                                                                                                                                   

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
WheatRCAR$RCAR_1perGapExpansion_wheat <- (WheatRCAR$PV_1perGapExpansion_BiodivPred_wheat * WheatRCAR$PV_1perGapExpansion_primVegPer_wheat) + #biodiversity in PV 
                                        (WheatRCAR$CL_1perGapExpansion_BiodivPred_wheat * WheatRCAR$CL_1perGapExpansion_CroplandPer_wheat)   #biodiversity in CL 

#1% production increase by intensifying 50% of the area for a 2% yield increase
WheatRCAR$RCAR_2perIntensification_wheat <- 0.5 * WheatRCAR$PV_2perIntensification_RelFractions_wheat * ((WheatRCAR$PV_2perIntensification_BiodivPred_wheat * WheatRCAR$PV_2perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                     (WheatRCAR$CL_2perIntensification_BiodivPred_wheat * WheatRCAR$CL_2perIntensification_CroplandPer_wheat)) +   #biodiversity in CL 
                                              (1 - 0.5 * WheatRCAR$PV_2perIntensification_RelFractions_wheat) * WheatRCAR$RCAR_noChange_wheat 

#10% production increase through intensification
WheatRCAR$RCAR_10perIntensification_wheat <- WheatRCAR$PV_10perIntensification_RelFractions_wheat * ((WheatRCAR$PV_10perIntensification_BiodivPred_wheat * WheatRCAR$PV_10perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                 (WheatRCAR$CL_10perIntensification_BiodivPred_wheat * WheatRCAR$CL_10perIntensification_CroplandPer_wheat)) +  #biodiversity in CL 
                                              (1-WheatRCAR$PV_10perIntensification_RelFractions_wheat) * WheatRCAR$RCAR_noChange_wheat

#10% production increase through expansion
WheatRCAR$RCAR_10perExpansion_wheat <- (WheatRCAR$PV_10perExpansion_BiodivPred_wheat * WheatRCAR$PV_10perExpansion_primVegPer_wheat) + #biodiversity in PV 
                                        (WheatRCAR$CL_10perExpansion_BiodivPred_wheat * WheatRCAR$CL_10perExpansion_CroplandPer_wheat)   #biodiversity in CL 

#1% production increase by intensifying 10% of the area for a 10% yield increase
WheatRCAR$RCAR_1perIntensificationPattern_wheat <- 0.1 * WheatRCAR$PV_10perIntensification_RelFractions_wheat * ((WheatRCAR$PV_10perIntensification_BiodivPred_wheat * WheatRCAR$PV_10perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                             (WheatRCAR$CL_10perIntensification_BiodivPred_wheat * WheatRCAR$CL_10perIntensification_CroplandPer_wheat)) +  #biodiversity in CL 
                                                  (1 - 0.1 * WheatRCAR$PV_10perIntensification_RelFractions_wheat) * WheatRCAR$RCAR_noChange_wheat

#calculate the differences between the different scenarios
#1% increase
WheatRCAR$RCAR_1perDiff_wheat <- (WheatRCAR$RCAR_1perExpansion_wheat - WheatRCAR$RCAR_1perIntensification_wheat)/WheatRCAR$RCAR_noChange_wheat

#1% increase - old calculation
WheatRCAR$RCAR_1perDiff_wheat_old <- (WheatRCAR$RCAR_1perExpansion_wheat - WheatRCAR$RCAR_1perIntensification_wheat_old)/WheatRCAR$RCAR_noChange_wheat

#1% production increase by intensifying 50% of the area for a 2% yield increase
WheatRCAR$RCAR_1perDiff_50perArea_wheat <- (WheatRCAR$RCAR_1perExpansion_wheat - WheatRCAR$RCAR_2perIntensification_wheat)/WheatRCAR$RCAR_noChange_wheat

#1% production increase by intensifying 10% of the area for a 10% yield increase
WheatRCAR$RCAR_1perDiff_10perArea_wheat <- (WheatRCAR$RCAR_1perExpansion_wheat - WheatRCAR$RCAR_1perIntensificationPattern_wheat)/WheatRCAR$RCAR_noChange_wheat

#production increase by 1% with restoration
WheatRCAR$RCAR_1perDiff_restoration_wheat <- (WheatRCAR$RCAR_1perExpansion_wheat - WheatRCAR$RCAR_1perRestoration_wheat)/WheatRCAR$RCAR_noChange_wheat

#10% production increase
WheatRCAR$RCAR_10perDiff_wheat <- (WheatRCAR$RCAR_10perExpansion_wheat - WheatRCAR$RCAR_10perIntensification_wheat)/WheatRCAR$RCAR_noChange_wheat

#production increase by 1% of the yield gap (*cultivated hectares)
WheatRCAR$RCAR_1perGapDiff_wheat <- (WheatRCAR$RCAR_1perGapExpansion_wheat - WheatRCAR$RCAR_1perGapIntensification_wheat)/WheatRCAR$RCAR_noChange_wheat



#save the data for plotting
saveRDS(WheatRCAR, file = paste0(outDir, "WheatRCARProjections.rds"))
