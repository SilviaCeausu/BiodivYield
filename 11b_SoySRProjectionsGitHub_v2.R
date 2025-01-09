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

library(glmmTMB)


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
SoyEstimates_SR <- readRDS(paste0(SRmodelDir, "SoyEstimates_SR.rds"))

#rerun the model to be able to use the predict function
SoySRmodel <- glmmTMB(SoyEstimates_SR[[1]][["EarthstatBoku"]]$call$formula,
                        data = SoyEstimates_SR[[2]][["EarthstatBoku"]],
                        family = "poisson",
                        weights = Earthstat_area_fraction_scaled)

####  create data for projections ####
####  SOYBEAN ####
####  PRIMARY VEGETATION  ####
SoyModelDF_pv_noChange <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                         OrigData = SoyEstimates_SR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "no_change")

SoyModelDF_pv_gapClosing<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Primary vegetation",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                         OrigData = SoyEstimates_SR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "gap_closing")

SoyModelDF_pv_1perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Primary vegetation",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                  OrigData = SoyEstimates_SR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "1per",
                                                  intensification = TRUE)

SoyModelDF_pv_1perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                            LandUse = "Primary vegetation",
                                            ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                            OrigData = SoyEstimates_SR[[2]][[1]],
                                            data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                            scenario = "1per",
                                            intensification = FALSE,
                                            restoration = FALSE)

SoyModelDF_pv_1perRestoration<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                              LandUse = "Primary vegetation",
                                              ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                              OrigData = SoyEstimates_SR[[2]][[1]],
                                              data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = TRUE)

SoyModelDF_pv_10perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                   LandUse = "Primary vegetation",
                                                   ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                   OrigData = SoyEstimates_SR[[2]][[1]],
                                                   data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                   scenario = "10per",
                                                   intensification = TRUE)

SoyModelDF_pv_10perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                             LandUse = "Primary vegetation",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                             OrigData = SoyEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             scenario = "10per",
                                             intensification = FALSE)

SoyModelDF_pv_2perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Primary vegetation",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                  OrigData = SoyEstimates_SR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "2per",
                                                  intensification = TRUE)

SoyModelDF_pv_1perGapIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                     LandUse = "Primary vegetation",
                                                     ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                     OrigData = SoyEstimates_SR[[2]][[1]],
                                                     data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                     scenario = "relative2gap",
                                                     intensification = TRUE)

SoyModelDF_pv_1perGapExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                               LandUse = "Primary vegetation",
                                               ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                               OrigData = SoyEstimates_SR[[2]][[1]],
                                               data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                               scenario = "relative2gap",
                                               intensification = FALSE)



####      CROPLAND        ####

SoyModelDF_cl_noChange <- proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                         OrigData = SoyEstimates_SR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "no_change")

SoyModelDF_cl_gapClosing<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                         LandUse = "Cropland",
                                         ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                         OrigData = SoyEstimates_SR[[2]][[1]],
                                         data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                         scenario = "gap_closing")

SoyModelDF_cl_1perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Cropland",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                  OrigData = SoyEstimates_SR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "1per",
                                                  intensification = TRUE)

SoyModelDF_cl_1perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                            LandUse = "Cropland",
                                            ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                            OrigData = SoyEstimates_SR[[2]][[1]],
                                            data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                            scenario = "1per",
                                            intensification = FALSE,
                                            restoration = FALSE)

SoyModelDF_cl_1perRestoration<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                              LandUse = "Cropland",
                                              ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                              OrigData = SoyEstimates_SR[[2]][[1]],
                                              data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                              scenario = "1per",
                                              intensification = FALSE,
                                              restoration = TRUE)

SoyModelDF_cl_10perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                   LandUse = "Cropland",
                                                   ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                   OrigData = SoyEstimates_SR[[2]][[1]],
                                                   data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                   scenario = "10per",
                                                   intensification = TRUE)

SoyModelDF_cl_10perExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                             LandUse = "Cropland",
                                             ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                             OrigData = SoyEstimates_SR[[2]][[1]],
                                             data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                             scenario = "10per",
                                             intensification = FALSE)

SoyModelDF_cl_2perIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                  LandUse = "Cropland",
                                                  ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                  OrigData = SoyEstimates_SR[[2]][[1]],
                                                  data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                  scenario = "2per",
                                                  intensification = TRUE)

SoyModelDF_cl_1perGapIntensification<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                                     LandUse = "Cropland",
                                                     ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                                     OrigData = SoyEstimates_SR[[2]][[1]],
                                                     data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                                     scenario = "relative2gap",
                                                     intensification = TRUE)

SoyModelDF_cl_1perGapExpansion<-proj_prep.func(cropName = "soybean",          #"maize", "soybean", "soybean", "rice" or "non-crop"
                                               LandUse = "Cropland",
                                               ModTerms = c("Earthstat_yield_rs", SoyEstimates_SR[[6]][[1]]),
                                               OrigData = SoyEstimates_SR[[2]][[1]],
                                               data_location = paste0(dataDir, "soybean_ProjDF.rds"),
                                               scenario = "relative2gap",
                                               intensification = FALSE)

#######################################
#######################################
#######################################
####################################### 
SoySR <- PredictFunc(mod = SoySRmodel, 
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
                                     "CL_10perExpansion")
)

#no change projections
SoySR$SR_noChange_soybean <- (SoySR$PV_noChange_BiodivPred_soybean * SoySR$PV_noChange_primVegPer_soybean) + #biodiversity in PV for no change
                              (SoySR$CL_noChange_BiodivPred_soybean * SoySR$CL_noChange_CroplandPer_soybean)   #biodiversity in CL for no change

#fully gap closing
SoySR$SR_gapClosing_soybean <- (SoySR$PV_gapClosing_BiodivPred_soybean * SoySR$PV_gapClosing_primVegPer_soybean) + #biodiversity in PV for closing yield gaps
                                (SoySR$CL_gapClosing_BiodivPred_soybean * SoySR$CL_gapClosing_CroplandPer_soybean)   #biodiversity in CL for closing yield gaps

#production increase by 1% - intensification
SoySR$SR_1perIntensification_soybean <- SoySR$PV_1perIntensification_RelFractions_soybean * ((SoySR$PV_1perIntensification_BiodivPred_soybean * SoySR$PV_1perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                   (SoySR$CL_1perIntensification_BiodivPred_soybean * SoySR$CL_1perIntensification_CroplandPer_soybean)) +   #biodiversity in CL 
                                        (1-SoySR$PV_1perIntensification_RelFractions_soybean) * SoySR$SR_noChange_soybean

#production increase by 1% - intensification - old calculation
SoySR$SR_1perIntensification_soybean_old <- (SoySR$PV_1perIntensification_BiodivPred_soybean * SoySR$PV_1perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                            (SoySR$CL_1perIntensification_BiodivPred_soybean * SoySR$CL_1perIntensification_CroplandPer_soybean)   #biodiversity in CL 

#production increase by 1% - expansion
SoySR$SR_1perExpansion_soybean <- (SoySR$PV_1perExpansion_BiodivPred_soybean * SoySR$PV_1perExpansion_primVegPer_soybean) + #biodiversity in PV 
                                  (SoySR$CL_1perExpansion_BiodivPred_soybean * SoySR$CL_1perExpansion_CroplandPer_soybean)   #biodiversity in CL 

#production increase by 1% with restoration
SoySR$SR_1perRestoration_soybean <- SoySR$PV_1perRestoration_RelFractions_soybean * ((SoySR$PV_1perRestoration_BiodivPred_soybean * SoySR$PV_1perRestoration_primVegPer_soybean) + #biodiversity in PV 
                                                                           (SoySR$CL_1perRestoration_BiodivPred_soybean * SoySR$CL_1perRestoration_CroplandPer_soybean)) +    #biodiversity in CL 
                                    (1-SoySR$PV_1perRestoration_RelFractions_soybean) * SoySR$SR_noChange_soybean        

#production increase by 1% of the yield gap (*cultivated hectares) through intensification 
SoySR$SR_1perGapIntensification_soybean <- SoySR$PV_1perGapIntensification_RelFractions_soybean * ((SoySR$PV_1perGapIntensification_BiodivPred_soybean * SoySR$PV_1perGapIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                         (SoySR$CL_1perGapIntensification_BiodivPred_soybean * SoySR$CL_1perGapIntensification_CroplandPer_soybean)) + #biodiversity in CL
                                              (1-SoySR$PV_1perGapIntensification_RelFractions_soybean) * SoySR$SR_noChange_soybean                                                                                                                                   

#production increase by 1% of the yield gap (*cultivated hectares) through expansion
SoySR$SR_1perGapExpansion_soybean <- (SoySR$PV_1perGapExpansion_BiodivPred_soybean * SoySR$PV_1perGapExpansion_primVegPer_soybean) + #biodiversity in PV 
                                      (SoySR$CL_1perGapExpansion_BiodivPred_soybean * SoySR$CL_1perGapExpansion_CroplandPer_soybean)   #biodiversity in CL 


#1% production increase by intensifying 50% of the area for a 2% yield increase
SoySR$SR_2perIntensification_soybean <- 0.5 * SoySR$PV_2perIntensification_RelFractions_soybean * ((SoySR$PV_2perIntensification_BiodivPred_soybean * SoySR$PV_2perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                         (SoySR$CL_2perIntensification_BiodivPred_soybean * SoySR$CL_2perIntensification_CroplandPer_soybean)) +   #biodiversity in CL 
                                            (1 - 0.5 * SoySR$PV_2perIntensification_RelFractions_soybean) * SoySR$SR_noChange_soybean 

#10% production increase through intensification
SoySR$SR_10perIntensification_soybean <- SoySR$PV_10perIntensification_RelFractions_soybean * ((SoySR$PV_10perIntensification_BiodivPred_soybean * SoySR$PV_10perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                     (SoySR$CL_10perIntensification_BiodivPred_soybean * SoySR$CL_10perIntensification_CroplandPer_soybean)) +  #biodiversity in CL 
                                        (1-SoySR$PV_10perIntensification_RelFractions_soybean) * SoySR$SR_noChange_soybean

#10% production increase through expansion
SoySR$SR_10perExpansion_soybean <- (SoySR$PV_10perExpansion_BiodivPred_soybean * SoySR$PV_10perExpansion_primVegPer_soybean) + #biodiversity in PV 
                                    (SoySR$CL_10perExpansion_BiodivPred_soybean * SoySR$CL_10perExpansion_CroplandPer_soybean)   #biodiversity in CL 

#1% production increase by intensifying 10% of the area for a 10% yield increase
SoySR$SR_1perIntensificationPattern_soybean <- 0.1 * SoySR$PV_10perIntensification_RelFractions_soybean * ((SoySR$PV_10perIntensification_BiodivPred_soybean * SoySR$PV_10perIntensification_primVegPer_soybean) + #biodiversity in PV 
                                                                                                 (SoySR$CL_10perIntensification_BiodivPred_soybean * SoySR$CL_10perIntensification_CroplandPer_soybean)) +  #biodiversity in CL 
                                    (1 - 0.1 * SoySR$PV_10perIntensification_RelFractions_soybean) * SoySR$SR_noChange_soybean


#calculate the differences between the different scenarios
#1% increase
SoySR$SR_1perDiff_soybean <- (SoySR$SR_1perExpansion_soybean - SoySR$SR_1perIntensification_soybean)/SoySR$SR_noChange_soybean

#1% increase - old calculation
SoySR$SR_1perDiff_soybean_old <- (SoySR$SR_1perExpansion_soybean - SoySR$SR_1perIntensification_soybean_old)/SoySR$SR_noChange_soybean

#1% production increase by intensifying 50% of the area for a 2% yield increase
SoySR$SR_1perDiff_50perArea_soybean <- (SoySR$SR_1perExpansion_soybean - SoySR$SR_2perIntensification_soybean)/SoySR$SR_noChange_soybean

#1% production increase by intensifying 10% of the area for a 10% yield increase
SoySR$SR_1perDiff_10perArea_soybean <- (SoySR$SR_1perExpansion_soybean - SoySR$SR_1perIntensificationPattern_soybean)/SoySR$SR_noChange_soybean

#production increase by 1% with restoration
SoySR$SR_1perDiff_restoration_soybean <- (SoySR$SR_1perExpansion_soybean - SoySR$SR_1perRestoration_soybean)/SoySR$SR_noChange_soybean

#10% production increase
SoySR$SR_10perDiff_soybean <- (SoySR$SR_10perExpansion_soybean - SoySR$SR_10perIntensification_soybean)/SoySR$SR_noChange_soybean

#production increase by 1% of the yield gap (*cultivated hectares)
SoySR$SR_1perGapDiff_soybean <- (SoySR$SR_1perGapExpansion_soybean - SoySR$SR_1perGapIntensification_soybean)/SoySR$SR_noChange_soybean



#save the data for plotting
saveRDS(SoySR, file = paste0(outDir, "SoySRProjections.rds"))
