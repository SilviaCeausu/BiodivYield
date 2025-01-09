##############################################################################
##############################################################################
###                                                                        ###
##############      SPECIES RICHNESS MODELS - Maize        ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the species richness models for maize yield based on the Earthstat and MapSPAM data. 

dataDir <- "5_ModelDataframes/"

outDir <- "7_SpeciesRichnessModelOutputs/"

if(!dir.exists(outDir)) dir.create(outDir)


#Packages
library(predictsFunctions)
library(StatisticalModels)
library(glmmTMB)
library(stats)
library(DHARMa)
library(tidyr)
library(stringi)
library(MuMIn)
options("rgdal_show_exportToProj4_warnings"="none") 

#run my functions
source("00a_Functions.R")
source("00c_GLMERSelect_weights.R")
source("00d_PlotDataGLMER_TMB.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
source("00e_GlmmTMB_predict_edit.R")

############################################################
############################################################
#                                                          #
####  Upload and pre-process the data for all models    ####
#                                                          #
############################################################
############################################################


#This function prepares the data to be used in the statistical models by: 
#-downloading the data frame
#-name the columns in a standardised way
#-removing the NAs from the data
#-scaling the area fractions
#-splitting the biomes in only two groups
#-filter by Earthstat quality score, keeping only values of 0.75 (state level census data), 1 (county level census data)


MaizeModelDF_EarthstatBoku_SR <- data_prep.func(resp_variable="Species_richness",
                                    cropName = "maize",
                                    variables = c("Earthstat_yield",
                                                         "Earthstat_buffer3x3diff", 
                                                         "BOKU_subsistence2000",
                                                         "CropShannon", 
                                                         "hum_occ_resampled", 
                                                         "per_nat_resampled", 
                                                         "per_nat3x3_diff",
                                                         "annual_mean_temp_resampled", 
                                                         "annual_precip_resampled" 
                                                         ),
                                    data_location = "5_ModelDataframes/MaizeModelDF_Earthstat.csv",
                                    model_type="Earthstat"
)



############################################################
############################################################
#                                                          #
####  EarthSTAT yield data - Epic-BOKU subsistence      ####
#                                                          #
############################################################
############################################################

# - check variable distributions
# - rescale
# - calculate correlations

par(mfrow = c(3,5))

hist(MaizeModelDF_EarthstatBoku_SR[,c("Earthstat_yield",
                                      "Earthstat_buffer3x3diff", 
                                      "BOKU_subsistence2000",
                                      "CropShannon", 
                                      "hum_occ_resampled", 
                                      "per_nat_resampled", 
                                      "per_nat3x3_diff",
                                      "annual_mean_temp_resampled", 
                                      "annual_precip_resampled",
                                      #variables used in robustness check models
                                      "MapSPAM_yield",
                                      "MapSPAM_buffer3x3diff",
                                      "MapSPAM_subsistence",
                                      "BOKU_subsistence",
                                      "MapSPAM_subsistence2000"
)
])

#and if we want to save the histograms:

# pdf(file = paste0(outDir, "maize_ES_v_distr.pdf"))
# 
# par(mfrow = c(3,5))
# 
# hist(MaizeModelDF_Earthstat_SR[,c("Earthstat_yield",
#                                   "Earthstat_buffer3x3diff", 
#                                   "BOKU_subsistence2000",
#                                   "CropShannon", 
#                                   "hum_occ_resampled", 
#                                   "per_nat_resampled", 
#                                   "per_nat3x3_diff",
#                                   "annual_mean_temp_resampled", 
#                                   "annual_precip_resampled",
#                                   #variables used in robustness check models
#                                   "MapSPAM_yield",
#                                   "MapSPAM_buffer3x3diff",
#                                   "MapSPAM_subsistence",
#                                   "BOKU_subsistence",
#                                   "MapSPAM_subsistence_2000"
# )
# ])
# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation, BOKU_subsistence in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(MaizeModelDF_EarthstatBoku_SR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
MaizeModelDF_EarthstatBoku_SR$annual_precip_resampled_log <- log(MaizeModelDF_EarthstatBoku_SR$annual_precip_resampled)

table(MaizeModelDF_EarthstatBoku_SR$BOKU_subsistence == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_SR$BOKU_subsistence_log <- log(MaizeModelDF_EarthstatBoku_SR$BOKU_subsistence + 0.01)

table(MaizeModelDF_EarthstatBoku_SR$BOKU_subsistence2000 == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_SR$BOKU_subsistence2000_log <- log(MaizeModelDF_EarthstatBoku_SR$BOKU_subsistence2000 + 0.01)

table(MaizeModelDF_EarthstatBoku_SR$MapSPAM_subsistence == 0) #0s so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_SR$MapSPAM_subsistence_log <- log(MaizeModelDF_EarthstatBoku_SR$MapSPAM_subsistence + 0.01)

table(MaizeModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 == 0) #0s so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000_log <- log(MaizeModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 + 0.01)

table(MaizeModelDF_EarthstatBoku_SR$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
MaizeModelDF_EarthstatBoku_SR$MapSPAM_yield_log <- log(MaizeModelDF_EarthstatBoku_SR$MapSPAM_yield)


#tail on the left. I subtract x from 1.01*max(x)
table(MaizeModelDF_EarthstatBoku_SR$hum_occ_resampled == 0) #0s present 
MaizeModelDF_EarthstatBoku_SR$hum_occ_resampled_log <- log(2005 - MaizeModelDF_EarthstatBoku_SR$hum_occ_resampled)



#centre and standardise variables

for(v in c("Earthstat_yield",
           "Earthstat_buffer3x3diff", 
           "BOKU_subsistence2000_log",
           "CropShannon", 
           "hum_occ_resampled_log", 
           "per_nat_resampled", 
           "per_nat3x3_diff",
           "annual_mean_temp_resampled", 
           "annual_precip_resampled_log", 
           #variables used in robustness check models
           "MapSPAM_yield_log",
           "MapSPAM_buffer3x3diff",
           "MapSPAM_subsistence_log",
           "BOKU_subsistence_log",
           "MapSPAM_subsistence2000_log"
           )) {
  MaizeModelDF_EarthstatBoku_SR[,paste0(v, "_rs")] <- StdCenterPredictor(MaizeModelDF_EarthstatBoku_SR[,v])
}

#check correlations between variables
MaizeModelDF_EarthstatBoku_SR_cor <-check_corr.func(data = MaizeModelDF_EarthstatBoku_SR, variables = c("Earthstat_yield_rs",
                                                                                                "Earthstat_buffer3x3diff_rs", 
                                                                                                "BOKU_subsistence2000_log_rs",
                                                                                                "CropShannon_rs", 
                                                                                                "hum_occ_resampled_log_rs", 
                                                                                                "per_nat_resampled_rs", 
                                                                                                "per_nat3x3_diff_rs",
                                                                                                "annual_mean_temp_resampled_rs", 
                                                                                                "annual_precip_resampled_log_rs",
                                                                                                #variables used in robustness check models
                                                                                                "MapSPAM_yield_log_rs",
                                                                                                "MapSPAM_buffer3x3diff_rs",
                                                                                                "MapSPAM_subsistence_log_rs",
                                                                                                "BOKU_subsistence_log_rs",
                                                                                                "MapSPAM_subsistence2000_log_rs"), 
viz = 7)

# variable1                     variable2  cor_value
# 41         BOKU_subsistence_log_rs   BOKU_subsistence2000_log_rs  0.9686331 #not included in the same model
# 10            MapSPAM_yield_log_rs            Earthstat_yield_rs  0.8538700 #not included in the same model
# 168 MapSPAM_subsistence2000_log_rs    MapSPAM_subsistence_log_rs  0.8035037 #not included in the same model
# 8    annual_mean_temp_resampled_rs            Earthstat_yield_rs -0.6820888
# 108           MapSPAM_yield_log_rs annual_mean_temp_resampled_rs -0.5987002
# 9   annual_precip_resampled_log_rs            Earthstat_yield_rs -0.5978760
# 79  annual_precip_resampled_log_rs          per_nat_resampled_rs  0.5070276

#remove annual_mean_temp_resampled_rs because of high correlation (>0.6)

write.csv(MaizeModelDF_EarthstatBoku_SR, file = paste0(outDir, "MaizeModelDF_EarthstatBoku_SR.csv"))

############################################################
#                                                          #
####              Model selection                       ####
#                                                          #
############################################################


inter_maize_EarthstatBoku = c("poly(Earthstat_yield_rs,1):poly(BOKU_subsistence2000_log_rs,1)",
                              "poly(Earthstat_yield_rs,1):poly(per_nat_resampled_rs,1)", 
                              "poly(Earthstat_yield_rs,1):LandUse",
                              "poly(Earthstat_yield_rs,1):biome2groups",
                              "poly(per_nat_resampled_rs,1):LandUse", 
                              "poly(per_nat_resampled_rs,1):biome2groups",
                              "poly(per_nat_resampled_rs,1):poly(BOKU_subsistence2000_log_rs,1)"
)

MaizeEarthstatBoku_select_SR<-GLMERSelect_weights(modelData = MaizeModelDF_EarthstatBoku_SR,responseVar = "Species_richness",
                                      fitFamily = "poisson",
                                      fixedFactors = c("LandUse", "biome2groups"),
                                      fixedTerms = list(Earthstat_yield_rs = 1, 
                                                          Earthstat_buffer3x3diff_rs = 1, 
                                                          BOKU_subsistence2000_log_rs = 1, 
                                                          CropShannon_rs = 1,
                                                          hum_occ_resampled_log_rs = 1,
                                                          per_nat_resampled_rs = 1, 
                                                          per_nat3x3_diff_rs = 1,  
                                                          #annual_mean_temp_resampled_rs = 1,
                                                          annual_precip_resampled_log_rs = 1
                                                        ),
                                      fixedInteractions = inter_maize_EarthstatBoku, 
                                      randomStruct = "(1|SS)+(1|SSB)+(1|SSBS)",
                                      verbose = TRUE,
                                      optimizer = "nlminbwrap", 
                                      maxIters = 2e6,
                                      wghts = "Earthstat_area_fraction_scaled")


saveRDS(MaizeEarthstatBoku_select_SR, file = paste0(outDir, "MaizeEarthstatBoku_select_SR.rds"))
#MaizeEarthstatBoku_select_SR<-readRDS(paste0(outDir, "MaizeEarthstatBoku_select_SR.rds"))

simOutput <- simulateResiduals(MaizeEarthstatBoku_select_SR[[1]])
plot(simOutput) #to be saved in the script for supplimentary figures


#Negative binomial
MaizeEarthstatBoku_SRform_nBinom <- gsub(x = MaizeEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)
MaizeEarthstatBoku_SR_nBinom <- glmmTMB(formula(MaizeEarthstatBoku_SRform_nBinom), 
                           data = MaizeModelDF_EarthstatBoku_SR, 
                           weights = Earthstat_area_fraction_scaled, 
                           family = nbinom1)

simOutput <- simulateResiduals(MaizeEarthstatBoku_SR_nBinom)
plot(simOutput)
#no major difference in the residual pattern


MaizeEarthstatBoku_SRform <- MaizeEarthstatBoku_select_SR[[4]]
MaizeEarthstatMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = MaizeEarthstatBoku_SRform)
MaizeMapSPAMMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                 x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                          x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = MaizeEarthstatBoku_SRform)))
MaizeMapSPAMBoku_SRform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_rs", x = MaizeMapSPAMMapSPAM_SRform)

#List of continuous effects for all the models
MaizeContEffects_list <- ContEffectsList_func(formulas.ls = c(MaizeEarthstatBoku_SRform,
                                                              MaizeEarthstatMapSPAM_SRform,
                                                              MaizeMapSPAMMapSPAM_SRform,
                                                              MaizeMapSPAMBoku_SRform),
                                              main_effect = c("Earthstat_yield_rs",
                                                              "Earthstat_yield_rs",
                                                              "MapSPAM_yield_log_rs",
                                                              "MapSPAM_yield_log_rs")
)


#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- MaizeContEffects_list[[1]]
MaizeModelDF_EarthstatMapSPAM_SR <- MaizeModelDF_EarthstatBoku_SR[complete.cases(MaizeModelDF_EarthstatBoku_SR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
MaizeModelDF_MapSPAMMapSPAM_SR <- MaizeModelDF_EarthstatBoku_SR[complete.cases(MaizeModelDF_EarthstatBoku_SR[,c ("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
MaizeModelDF_MapSPAMBoku_SR <- MaizeModelDF_EarthstatBoku_SR[complete.cases(MaizeModelDF_EarthstatBoku_SR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


############################################################
############################################################
#                                                          #
####          Prepare data for visualisations           ####
#                                                          #
############################################################
############################################################


#Run the estimate extraction function and save the data
MaizeEstimates_SR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                            OrigFormulas = list(MaizeEarthstatBoku_SRform,
                                                                MaizeEarthstatMapSPAM_SRform,
                                                                MaizeMapSPAMMapSPAM_SRform,
                                                                MaizeMapSPAMBoku_SRform),
                                            OrigDat = list(MaizeModelDF_EarthstatBoku_SR,
                                                           MaizeModelDF_EarthstatMapSPAM_SR,
                                                           MaizeModelDF_MapSPAMMapSPAM_SR,
                                                           MaizeModelDF_MapSPAMBoku_SR),
                                            crop.name = "Maize", 
                                            contEffects_list = MaizeContEffects_list,
                                            fam = "poisson",
                                            logLink = "e",
                                            resp.var = "Species_richness",
                                            interval = c(3, 4), 
                                            wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))

MaizeEstimates_SR[[7]]

# Subsistence        Biome   Primary vegetation ES             Cropland ES   Primary vegetation MS             Cropland MS
# 1         Boku     Tropical -7.87% (-8.37%, -7.37%) -7.87% (-8.37%, -7.37%) -3.69% (-4.13%, -3.25%) -3.69% (-4.13%, -3.25%)
# 2         Boku Non-tropical -7.87% (-8.37%, -7.37%) -7.87% (-8.37%, -7.37%) -3.69% (-4.13%, -3.25%) -3.69% (-4.13%, -3.25%)
# 3         Boku R2CommonData                    0.06                    0.06                   0.035                   0.035
# 4         Boku          R2m                   0.047                   0.047                   0.036                   0.036
# 5         Boku          R2c                    0.98                    0.98                   0.977                   0.977
# 6      MapSPAM     Tropical -7.96% (-8.42%, -7.49%) -7.96% (-8.42%, -7.49%) -3.69% (-4.13%, -3.25%) -3.69% (-4.13%, -3.25%)
# 7      MapSPAM Non-tropical -7.96% (-8.42%, -7.49%) -7.96% (-8.42%, -7.49%) -3.69% (-4.13%, -3.25%) -3.69% (-4.13%, -3.25%)
# 8      MapSPAM R2CommonData                   0.053                   0.053                   0.035                   0.035
# 9      MapSPAM          R2m                    0.05                    0.05                   0.036                   0.036
# 10     MapSPAM          R2c                   0.981                   0.981                   0.977                   0.977

saveRDS(MaizeEstimates_SR, file = paste0(outDir, "MaizeEstimates_SR.rds"))

############################################################
############################################################
#                                                          #
####                Negative binomial model             ####
#                                                          #
############################################################
############################################################
#List of continuous effects for all the models
MaizeEarthstatBoku_SRform_nBinom <- gsub(x = MaizeEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)


# MaizeContEffects_list <- ContEffectsList_func(formulas.ls = c(MaizeEarthstatBoku_SRform_nBinom),
#                                               main_effect = c("Earthstat_yield_rs")
# )

#Run the estimate extraction function and save the data
MaizeEstimates_SR_NBinom <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku"), 
                                            OrigFormulas = list(MaizeEarthstatBoku_SRform_nBinom),
                                            OrigDat = list(MaizeModelDF_EarthstatBoku_SR),
                                            crop.name = "Maize", 
                                            contEffects_list = MaizeContEffects_list,
                                            fam = "nbinom1",
                                            logLink = "e",
                                            resp.var = "Species_richness",
                                            interval = c(3, 4), 
                                            wgts = c("Earthstat_area_fraction_scaled"))

MaizeEstimates_SR_NBinom[[7]]

# Biome   Primary vegetation ES             Cropland ES
# 1     Tropical -8.73% (-9.28%, -8.18%) -8.73% (-9.28%, -8.18%)
# 2 Non-tropical -8.73% (-9.28%, -8.18%) -8.73% (-9.28%, -8.18%)
# 3 R2CommonData                   0.054                   0.054
# 4          R2m                   0.074                   0.074
# 5          R2c                   0.965                   0.965

saveRDS(MaizeEstimates_SR_NBinom, file = paste0(outDir, "MaizeEstimates_SR_NBinom.rds"))



