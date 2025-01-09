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
MaizeEstimates_RCAR <- readRDS(paste0(RCARmodelDir, "MaizeEstimates_RCAR.rds"))

MaizeRCARmodel <- glmmTMB(MaizeEstimates_RCAR[[1]][[1]]$call$formula,
                        data = MaizeEstimates_RCAR[[2]][[1]],
                        family = "gaussian",
                        weights = Earthstat_area_fraction_scaled)

####  create data for projections ####
####  MAIZE ####
####  PRIMARY VEGETATION  ####
MaizeModelDF_pv_noChange <- proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                           OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           scenario = "no_change")

MaizeModelDF_pv_gapClosing<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                           LandUse = "Primary vegetation",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                           OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           scenario = "gap_closing")

MaizeModelDF_pv_1perIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                    OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                    scenario = "1per",
                                                    intensification = TRUE)

MaizeModelDF_pv_1perExpansion<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                              OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = FALSE)

MaizeModelDF_pv_1perRestoration<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                LandUse = "Primary vegetation",
                                                ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                scenario = "1per",
                                                intensification = FALSE,
                                                restoration = TRUE)

MaizeModelDF_pv_10perIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                     LandUse = "Primary vegetation",
                                                     ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                     OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                     data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                     scenario = "10per",
                                                     intensification = TRUE)

MaizeModelDF_pv_10perExpansion<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                               OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                               scenario = "10per",
                                               intensification = FALSE)

MaizeModelDF_pv_2perIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                    LandUse = "Primary vegetation",
                                                    ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                    OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                    scenario = "2per",
                                                    intensification = TRUE)

MaizeModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                       LandUse = "Primary vegetation",
                                                       ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                       OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                       data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                       scenario = "relative2gap",
                                                       intensification = TRUE)

MaizeModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                 LandUse = "Primary vegetation",
                                                 ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                 OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                 data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                 scenario = "relative2gap",
                                                 intensification = FALSE)



####      CROPLAND        ####

MaizeModelDF_cl_noChange <- proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                           OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           scenario = "no_change")

MaizeModelDF_cl_gapClosing<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                           LandUse = "Cropland",
                                           ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                           OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                           data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                           scenario = "gap_closing")

MaizeModelDF_cl_1perIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                    OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                    scenario = "1per",
                                                    intensification = TRUE)

MaizeModelDF_cl_1perExpansion<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                              OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                              data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = FALSE)

MaizeModelDF_cl_1perRestoration<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                LandUse = "Cropland",
                                                ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                scenario = "1per",
                                                intensification = FALSE,
                                                restoration = TRUE)

MaizeModelDF_cl_10perIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                     LandUse = "Cropland",
                                                     ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                     OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                     data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                     scenario = "10per",
                                                     intensification = TRUE)

MaizeModelDF_cl_10perExpansion<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                               OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                               data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                               scenario = "10per",
                                               intensification = FALSE)

MaizeModelDF_cl_2perIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                    LandUse = "Cropland",
                                                    ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                    OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                    data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                    scenario = "2per",
                                                    intensification = TRUE)

MaizeModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                       LandUse = "Cropland",
                                                       ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                       OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                       data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                       scenario = "relative2gap",
                                                       intensification = TRUE)

MaizeModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "maize",          #"maize", "soybean", "maize", "rice" or "non-crop"
                                                 LandUse = "Cropland",
                                                 ModTerms = c("Earthstat_yield_rs", MaizeEstimates_RCAR[[6]][[1]]),
                                                 OrigData = MaizeEstimates_RCAR[[2]][[1]],
                                                 data_location = paste0(dataDir, "maize_ProjDF.rds"),
                                                 scenario = "relative2gap",
                                                 intensification = FALSE)



#######################################
#######################################
#######################################
####################################### 
MaizeRCAR <- PredictFunc(mod = MaizeRCARmodel, 
                       dat = list(MaizeModelDF_pv_noChange,
                                  MaizeModelDF_pv_gapClosing,
                                  MaizeModelDF_pv_1perIntensification, 
                                  MaizeModelDF_pv_1perExpansion,
                                  MaizeModelDF_pv_1perRestoration,
                                  MaizeModelDF_pv_1perGapIntensification, 
                                  MaizeModelDF_pv_1perGapExpansion,
                                  MaizeModelDF_pv_2perIntensification, 
                                  MaizeModelDF_pv_10perIntensification, 
                                  MaizeModelDF_pv_10perExpansion, 
                                  MaizeModelDF_cl_noChange,
                                  MaizeModelDF_cl_gapClosing,
                                  MaizeModelDF_cl_1perIntensification, 
                                  MaizeModelDF_cl_1perExpansion,
                                  MaizeModelDF_cl_1perRestoration,
                                  MaizeModelDF_cl_1perGapIntensification, 
                                  MaizeModelDF_cl_1perGapExpansion,
                                  MaizeModelDF_cl_2perIntensification, 
                                  MaizeModelDF_cl_10perIntensification, 
                                  MaizeModelDF_cl_10perExpansion), 
                       crop_name = "maize",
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
MaizeRCAR$RCAR_noChange_maize <- (MaizeRCAR$PV_noChange_BiodivPred_maize * MaizeRCAR$PV_noChange_primVegPer_maize) + #biodiversity in PV for no change
                                  (MaizeRCAR$CL_noChange_BiodivPred_maize * MaizeRCAR$CL_noChange_CroplandPer_maize)   #biodiversity in CL for no change

#fully gap closing
MaizeRCAR$RCAR_gapClosing_maize <- (MaizeRCAR$PV_gapClosing_BiodivPred_maize * MaizeRCAR$PV_gapClosing_primVegPer_maize) + #biodiversity in PV for closing yield gaps
                                    (MaizeRCAR$CL_gapClosing_BiodivPred_maize * MaizeRCAR$CL_gapClosing_CroplandPer_maize)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
MaizeRCAR$RCAR_1perIntensification_maize <- MaizeRCAR$PV_1perIntensification_RelFractions_maize * ((MaizeRCAR$PV_1perIntensification_BiodivPred_maize * MaizeRCAR$PV_1perIntensification_primVegPer_maize) + #biodiversity in PV 
                                                                                               (MaizeRCAR$CL_1perIntensification_BiodivPred_maize * MaizeRCAR$CL_1perIntensification_CroplandPer_maize)) +   #biodiversity in CL 
                                        (1-MaizeRCAR$PV_1perIntensification_RelFractions_maize) * MaizeRCAR$RCAR_noChange_maize

#production increase by 1% - intensification - old calculation
MaizeRCAR$RCAR_1perIntensification_maize_old <- (MaizeRCAR$PV_1perIntensification_BiodivPred_maize * MaizeRCAR$PV_1perIntensification_primVegPer_maize) + #biodiversity in PV 
                                                (MaizeRCAR$CL_1perIntensification_BiodivPred_maize * MaizeRCAR$CL_1perIntensification_CroplandPer_maize)  #biodiversity in CL 

#production increase by 1% - expansion
MaizeRCAR$RCAR_1perExpansion_maize <- (MaizeRCAR$PV_1perExpansion_BiodivPred_maize * MaizeRCAR$PV_1perExpansion_primVegPer_maize) + #biodiversity in PV 
                                      (MaizeRCAR$CL_1perExpansion_BiodivPred_maize * MaizeRCAR$CL_1perExpansion_CroplandPer_maize)   #biodiversity in CL 

#production increase by 1% with restoration
MaizeRCAR$RCAR_1perRestoration_maize <- MaizeRCAR$PV_1perRestoration_RelFractions_maize * ((MaizeRCAR$PV_1perRestoration_BiodivPred_maize * MaizeRCAR$PV_1perRestoration_primVegPer_maize) + #biodiversity in PV 
                                                                                       (MaizeRCAR$CL_1perRestoration_BiodivPred_maize * MaizeRCAR$CL_1perRestoration_CroplandPer_maize)) +    #biodiversity in CL 
                                        (1-MaizeRCAR$PV_1perRestoration_RelFractions_maize) * MaizeRCAR$RCAR_noChange_maize        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification
MaizeRCAR$RCAR_1perGapIntensification_maize <- MaizeRCAR$PV_1perGapIntensification_RelFractions_maize * ((MaizeRCAR$PV_1perGapIntensification_BiodivPred_maize * MaizeRCAR$PV_1perGapIntensification_primVegPer_maize) + #biodiversity in PV 
                                                                                                     (MaizeRCAR$CL_1perGapIntensification_BiodivPred_maize * MaizeRCAR$CL_1perGapIntensification_CroplandPer_maize)) + #biodiversity in CL
                                                (1-MaizeRCAR$PV_1perGapIntensification_RelFractions_maize) * MaizeRCAR$RCAR_noChange_maize                                                                                                                                   

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
MaizeRCAR$RCAR_1perGapExpansion_maize <- (MaizeRCAR$PV_1perGapExpansion_BiodivPred_maize * MaizeRCAR$PV_1perGapExpansion_primVegPer_maize) + #biodiversity in PV 
                                          (MaizeRCAR$CL_1perGapExpansion_BiodivPred_maize * MaizeRCAR$CL_1perGapExpansion_CroplandPer_maize)   #biodiversity in CL 

#1% production increase by intensifying 50% of the area for a 2% yield increase
MaizeRCAR$RCAR_2perIntensification_maize <- 0.5 * MaizeRCAR$PV_2perIntensification_RelFractions_maize * ((MaizeRCAR$PV_2perIntensification_BiodivPred_maize * MaizeRCAR$PV_2perIntensification_primVegPer_maize) + #biodiversity in PV 
                                                                                                     (MaizeRCAR$CL_2perIntensification_BiodivPred_maize * MaizeRCAR$CL_2perIntensification_CroplandPer_maize)) +   #biodiversity in CL 
                                            (1 - 0.5 * MaizeRCAR$PV_2perIntensification_RelFractions_maize) * MaizeRCAR$RCAR_noChange_maize 

#10% production increase through intensification
MaizeRCAR$RCAR_10perIntensification_maize <- MaizeRCAR$PV_10perIntensification_RelFractions_maize * ((MaizeRCAR$PV_10perIntensification_BiodivPred_maize * MaizeRCAR$PV_10perIntensification_primVegPer_maize) + #biodiversity in PV 
                                                                                                 (MaizeRCAR$CL_10perIntensification_BiodivPred_maize * MaizeRCAR$CL_10perIntensification_CroplandPer_maize)) +  #biodiversity in CL 
                                              (1-MaizeRCAR$PV_10perIntensification_RelFractions_maize) * MaizeRCAR$RCAR_noChange_maize

#10% production increase through expansion
MaizeRCAR$RCAR_10perExpansion_maize <- (MaizeRCAR$PV_10perExpansion_BiodivPred_maize * MaizeRCAR$PV_10perExpansion_primVegPer_maize) + #biodiversity in PV 
                                        (MaizeRCAR$CL_10perExpansion_BiodivPred_maize * MaizeRCAR$CL_10perExpansion_CroplandPer_maize)   #biodiversity in CL 

#1% production increase by intensifying 10% of the area for a 10% yield increase
MaizeRCAR$RCAR_1perIntensificationPattern_maize <- 0.1 * MaizeRCAR$PV_10perIntensification_RelFractions_maize * ((MaizeRCAR$PV_10perIntensification_BiodivPred_maize * MaizeRCAR$PV_10perIntensification_primVegPer_maize) + #biodiversity in PV 
                                                                                                             (MaizeRCAR$CL_10perIntensification_BiodivPred_maize * MaizeRCAR$CL_10perIntensification_CroplandPer_maize)) +  #biodiversity in CL 
                                        (1 - 0.1 * MaizeRCAR$PV_10perIntensification_RelFractions_maize) * MaizeRCAR$RCAR_noChange_maize

#calculate the differences between the different scenarios
#1% increase
MaizeRCAR$RCAR_1perDiff_maize <- (MaizeRCAR$RCAR_1perExpansion_maize - MaizeRCAR$RCAR_1perIntensification_maize)/MaizeRCAR$RCAR_noChange_maize

#1% increase - old calculation
MaizeRCAR$RCAR_1perDiff_maize_old <- (MaizeRCAR$RCAR_1perExpansion_maize - MaizeRCAR$RCAR_1perIntensification_maize_old)/MaizeRCAR$RCAR_noChange_maize

#1% production increase by intensifying 50% of the area for a 2% yield increase
MaizeRCAR$RCAR_1perDiff_50perArea_maize <- (MaizeRCAR$RCAR_1perExpansion_maize - MaizeRCAR$RCAR_2perIntensification_maize)/MaizeRCAR$RCAR_noChange_maize

#1% production increase by intensifying 10% of the area for a 10% yield increase
MaizeRCAR$RCAR_1perDiff_10perArea_maize <- (MaizeRCAR$RCAR_1perExpansion_maize - MaizeRCAR$RCAR_1perIntensificationPattern_maize)/MaizeRCAR$RCAR_noChange_maize

#production increase by 1% with restoration
MaizeRCAR$RCAR_1perDiff_restoration_maize <- (MaizeRCAR$RCAR_1perExpansion_maize - MaizeRCAR$RCAR_1perRestoration_maize)/MaizeRCAR$RCAR_noChange_maize

#10% production increase
MaizeRCAR$RCAR_10perDiff_maize <- (MaizeRCAR$RCAR_10perExpansion_maize - MaizeRCAR$RCAR_10perIntensification_maize)/MaizeRCAR$RCAR_noChange_maize

#production increase by 1% of the yield gap (*cultivated hectares)
MaizeRCAR$RCAR_1perGapDiff_maize <- (MaizeRCAR$RCAR_1perGapExpansion_maize - MaizeRCAR$RCAR_1perGapIntensification_maize)/MaizeRCAR$RCAR_noChange_maize



#save the data for plotting
saveRDS(MaizeRCAR, file = paste0(outDir, "MaizeRCARProjections.rds"))


