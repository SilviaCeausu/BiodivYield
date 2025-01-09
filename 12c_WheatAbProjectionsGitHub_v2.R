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
AbmodelDir <- "8_AbundanceModelOutputs/"

outDir <- "12_AbundanceProjections/"

if(!dir.exists(outDir)) dir.create(outDir)


#Read model and model data
WheatEstimates_Ab <- readRDS(paste0(AbmodelDir, "WheatEstimates_Ab.rds"))

WheatAbmodel <- glmmTMB(WheatEstimates_Ab[[1]][[1]]$call$formula,
                      data = WheatEstimates_Ab[[2]][[1]],
                      family = "gaussian",
                      weights = Earthstat_area_fraction_scaled)

####  create data for projections ####
####  WHEAT ####
####  PRIMARY VEGETATION  ####
WheatModelDF_pv_noChange <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                           OrigData = WheatEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "no_change")

WheatModelDF_pv_gapClosing<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                           OrigData = WheatEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "gap_closing")

WheatModelDF_pv_1perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                    OrigData = WheatEstimates_Ab[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "1per",
                                                    intensification = TRUE)

WheatModelDF_pv_1perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                              OrigData = WheatEstimates_Ab[[2]][[1]],
                                              data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = FALSE)

WheatModelDF_pv_1perRestoration<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Primary vegetation",
                                                ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                OrigData = WheatEstimates_Ab[[2]][[1]],
                                                data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                scenario = "1per",
                                                intensification = FALSE,
                                                restoration = TRUE)

WheatModelDF_pv_10perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                     LandUse = "Primary vegetation",
                                                     ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                     OrigData = WheatEstimates_Ab[[2]][[1]],
                                                     data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                     scenario = "10per",
                                                     intensification = TRUE)

WheatModelDF_pv_10perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                               OrigData = WheatEstimates_Ab[[2]][[1]],
                                               data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                               scenario = "10per",
                                               intensification = FALSE)

WheatModelDF_pv_2perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                    OrigData = WheatEstimates_Ab[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "2per",
                                                    intensification = TRUE)

WheatModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                       LandUse = "Primary vegetation",
                                                       ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                       OrigData = WheatEstimates_Ab[[2]][[1]],
                                                       data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                       scenario = "relative2gap",
                                                       intensification = TRUE)

WheatModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                 LandUse = "Primary vegetation",
                                                 ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                 OrigData = WheatEstimates_Ab[[2]][[1]],
                                                 data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                 scenario = "relative2gap",
                                                 intensification = FALSE)



####      CROPLAND        ####

WheatModelDF_cl_noChange <- proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                           OrigData = WheatEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "no_change")

WheatModelDF_cl_gapClosing<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                           OrigData = WheatEstimates_Ab[[2]][[1]],
                                           data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                           scenario = "gap_closing")

WheatModelDF_cl_1perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                    OrigData = WheatEstimates_Ab[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "1per",
                                                    intensification = TRUE)

WheatModelDF_cl_1perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                              OrigData = WheatEstimates_Ab[[2]][[1]],
                                              data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = FALSE)

WheatModelDF_cl_1perRestoration<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                LandUse = "Cropland",
                                                ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                OrigData = WheatEstimates_Ab[[2]][[1]],
                                                data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                scenario = "1per",
                                                intensification = FALSE,
                                                restoration = TRUE)

WheatModelDF_cl_10perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                     LandUse = "Cropland",
                                                     ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                     OrigData = WheatEstimates_Ab[[2]][[1]],
                                                     data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                     scenario = "10per",
                                                     intensification = TRUE)

WheatModelDF_cl_10perExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                               OrigData = WheatEstimates_Ab[[2]][[1]],
                                               data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                               scenario = "10per",
                                               intensification = FALSE)

WheatModelDF_cl_2perIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                    OrigData = WheatEstimates_Ab[[2]][[1]],
                                                    data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                    scenario = "2per",
                                                    intensification = TRUE)

WheatModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                       LandUse = "Cropland",
                                                       ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                       OrigData = WheatEstimates_Ab[[2]][[1]],
                                                       data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                       scenario = "relative2gap",
                                                       intensification = TRUE)

WheatModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "wheat",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                                 LandUse = "Cropland",
                                                 ModTerms = c("Earthstat_yield_rs", WheatEstimates_Ab[[6]][[1]]),
                                                 OrigData = WheatEstimates_Ab[[2]][[1]],
                                                 data_location = paste0(dataDir, "wheat_ProjDF.rds"),
                                                 scenario = "relative2gap",
                                                 intensification = FALSE)

#######################################
#######################################
#######################################
####################################### 
WheatAb <- PredictFunc(mod = WheatAbmodel, 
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
                       logLink = "e"
)

#no change projections
WheatAb$Ab_noChange_wheat <- (WheatAb$PV_noChange_BiodivPred_wheat * WheatAb$PV_noChange_primVegPer_wheat) + #biodiversity in PV for no change
  (WheatAb$CL_noChange_BiodivPred_wheat * WheatAb$CL_noChange_CroplandPer_wheat)   #biodiversity in CL for no change

#fully gap closing
WheatAb$Ab_gapClosing_wheat <- (WheatAb$PV_gapClosing_BiodivPred_wheat * WheatAb$PV_gapClosing_primVegPer_wheat) + #biodiversity in PV for closing yield gaps
                                (WheatAb$CL_gapClosing_BiodivPred_wheat * WheatAb$CL_gapClosing_CroplandPer_wheat)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
WheatAb$Ab_1perIntensification_wheat <- WheatAb$PV_1perIntensification_RelFractions_wheat * ((WheatAb$PV_1perIntensification_BiodivPred_wheat * WheatAb$PV_1perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                               (WheatAb$CL_1perIntensification_BiodivPred_wheat * WheatAb$CL_1perIntensification_CroplandPer_wheat)) +   #biodiversity in CL 
                                        (1-WheatAb$PV_1perIntensification_RelFractions_wheat) * WheatAb$Ab_noChange_wheat

#production increase by 1% - intensification - old calculation
WheatAb$Ab_1perIntensification_wheat_old <- (WheatAb$PV_1perIntensification_BiodivPred_wheat * WheatAb$PV_1perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                            (WheatAb$CL_1perIntensification_BiodivPred_wheat * WheatAb$CL_1perIntensification_CroplandPer_wheat)   #biodiversity in CL 

#production increase by 1% - expansion 
WheatAb$Ab_1perExpansion_wheat <- (WheatAb$PV_1perExpansion_BiodivPred_wheat * WheatAb$PV_1perExpansion_primVegPer_wheat) + #biodiversity in PV 
                                    (WheatAb$CL_1perExpansion_BiodivPred_wheat * WheatAb$CL_1perExpansion_CroplandPer_wheat)   #biodiversity in CL 

#production increase by 1% with restoration
WheatAb$Ab_1perRestoration_wheat <- WheatAb$PV_1perRestoration_RelFractions_wheat * ((WheatAb$PV_1perRestoration_BiodivPred_wheat * WheatAb$PV_1perRestoration_primVegPer_wheat) + #biodiversity in PV 
                                                                                       (WheatAb$CL_1perRestoration_BiodivPred_wheat * WheatAb$CL_1perRestoration_CroplandPer_wheat)) +    #biodiversity in CL 
                                    (1-WheatAb$PV_1perRestoration_RelFractions_wheat) * WheatAb$Ab_noChange_wheat        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification
WheatAb$Ab_1perGapIntensification_wheat <- WheatAb$PV_1perGapIntensification_RelFractions_wheat * ((WheatAb$PV_1perGapIntensification_BiodivPred_wheat * WheatAb$PV_1perGapIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                     (WheatAb$CL_1perGapIntensification_BiodivPred_wheat * WheatAb$CL_1perGapIntensification_CroplandPer_wheat)) + #biodiversity in CL
                                            (1-WheatAb$PV_1perGapIntensification_RelFractions_wheat) * WheatAb$Ab_noChange_wheat             #biodiversity in the proportion of the cell unoccupied by wheat                                                                                                                       

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
WheatAb$Ab_1perGapExpansion_wheat <- (WheatAb$PV_1perGapExpansion_BiodivPred_wheat * WheatAb$PV_1perGapExpansion_primVegPer_wheat) + #biodiversity in PV 
                                      (WheatAb$CL_1perGapExpansion_BiodivPred_wheat * WheatAb$CL_1perGapExpansion_CroplandPer_wheat)   #biodiversity in CL 

#1% production increase by intensifying 50% of the area for a 2% yield increase
WheatAb$Ab_2perIntensification_wheat <- 0.5 * WheatAb$PV_2perIntensification_RelFractions_wheat * ((WheatAb$PV_2perIntensification_BiodivPred_wheat * WheatAb$PV_2perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                     (WheatAb$CL_2perIntensification_BiodivPred_wheat * WheatAb$CL_2perIntensification_CroplandPer_wheat)) +   #biodiversity in CL 
                                        (1 - 0.5 * WheatAb$PV_2perIntensification_RelFractions_wheat) * WheatAb$Ab_noChange_wheat 

#10% production increase through intensification
WheatAb$Ab_10perIntensification_wheat <- WheatAb$PV_10perIntensification_RelFractions_wheat * ((WheatAb$PV_10perIntensification_BiodivPred_wheat * WheatAb$PV_10perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                 (WheatAb$CL_10perIntensification_BiodivPred_wheat * WheatAb$CL_10perIntensification_CroplandPer_wheat)) +  #biodiversity in CL 
                                        (1-WheatAb$PV_10perIntensification_RelFractions_wheat) * WheatAb$Ab_noChange_wheat

#10% production increase through expansion
WheatAb$Ab_10perExpansion_wheat <- (WheatAb$PV_10perExpansion_BiodivPred_wheat * WheatAb$PV_10perExpansion_primVegPer_wheat) + #biodiversity in PV 
                                    (WheatAb$CL_10perExpansion_BiodivPred_wheat * WheatAb$CL_10perExpansion_CroplandPer_wheat)   #biodiversity in CL 


#1% production increase by intensifying 10% of the area for a 10% yield increase
WheatAb$Ab_1perIntensificationPattern_wheat <- 0.1 * WheatAb$PV_10perIntensification_RelFractions_wheat * ((WheatAb$PV_10perIntensification_BiodivPred_wheat * WheatAb$PV_10perIntensification_primVegPer_wheat) + #biodiversity in PV 
                                                                                                             (WheatAb$CL_10perIntensification_BiodivPred_wheat * WheatAb$CL_10perIntensification_CroplandPer_wheat)) +  #biodiversity in CL 
                                              (1 - 0.1 * WheatAb$PV_10perIntensification_RelFractions_wheat) * WheatAb$Ab_noChange_wheat

#calculate the differences between the different scenarios
#1% increase
WheatAb$Ab_1perDiff_wheat <- (WheatAb$Ab_1perExpansion_wheat - WheatAb$Ab_1perIntensification_wheat)/WheatAb$Ab_noChange_wheat

#1% increase - old calculation
WheatAb$Ab_1perDiff_wheat_old <- (WheatAb$Ab_1perExpansion_wheat - WheatAb$Ab_1perIntensification_wheat_old)/WheatAb$Ab_noChange_wheat

#1% production increase by intensifying 50% of the area for a 2% yield increase
WheatAb$Ab_1perDiff_50perArea_wheat <- (WheatAb$Ab_1perExpansion_wheat - WheatAb$Ab_2perIntensification_wheat)/WheatAb$Ab_noChange_wheat

#1% production increase by intensifying 10% of the area for a 10% yield increase
WheatAb$Ab_1perDiff_10perArea_wheat <- (WheatAb$Ab_1perExpansion_wheat - WheatAb$Ab_1perIntensificationPattern_wheat)/WheatAb$Ab_noChange_wheat

#production increase by 1% with restoration
WheatAb$Ab_1perDiff_restoration_wheat <- (WheatAb$Ab_1perExpansion_wheat - WheatAb$Ab_1perRestoration_wheat)/WheatAb$Ab_noChange_wheat

#10% production increase
WheatAb$Ab_10perDiff_wheat <- (WheatAb$Ab_10perExpansion_wheat - WheatAb$Ab_10perIntensification_wheat)/WheatAb$Ab_noChange_wheat

#production increase by 1% of the yield gap (*cultivated hectares)
WheatAb$Ab_1perGapDiff_wheat <- (WheatAb$Ab_1perGapExpansion_wheat - WheatAb$Ab_1perGapIntensification_wheat)/WheatAb$Ab_noChange_wheat



#save the data for plotting
saveRDS(WheatAb, file = paste0(outDir, "WheatAbProjections.rds"))
