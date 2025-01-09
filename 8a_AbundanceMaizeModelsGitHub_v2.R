#############################################################################
##############################################################################
###                                                                        ###
##############      ABUNDANCE MODELS - Maize        ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the abundance models for maize yield based on the Earthstat and MapSPAM data. 

dataDir <- "5_ModelDataframes/"

outDir <- "8_AbundanceModelOutputs/"

if(!dir.exists(outDir)) dir.create(outDir)

#Packages
library(predictsFunctions)
library(StatisticalModels)
library(glmmTMB)
library(stats)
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

#this function prepares the data to be used in the statistical models by: 
#-downloading the data frame
#-name the columns in a standardised way
#-removing the NAs from the data
#-scaling the area fractions
#-splitting thebiomes in only two groups
#-filter by Earthstat quality score, keeping only values of 0.75 (state level census data), 1 (county level census data)
#MAIZE
MaizeModelDF_EarthstatBoku_Ab <- data_prep.func(resp_variable="Log_total_abundance",
                                                crop = "maize",
                                                variables = c("Earthstat_yield",
                                                                     "Earthstat_buffer3x3diff", 
                                                                     "BOKU_subsistence",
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

hist(MaizeModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
                                      "Earthstat_buffer3x3diff", 
                                      "BOKU_subsistence",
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
# par(mfrow = c(3,3))
# 
# hist(MaizeModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
#                                       "Earthstat_buffer3x3diff", 
#                                       "BOKU_subsistence",
#                                       "CropShannon", 
#                                       "hum_occ_resampled", 
#                                       "per_nat_resampled", 
#                                       "per_nat3x3_diff",
#                                       "annual_mean_temp_resampled", 
#                                       "annual_precip_resampled"  
# )
# ])
# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation, BOKU_subsistence in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(MaizeModelDF_EarthstatBoku_Ab$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
MaizeModelDF_EarthstatBoku_Ab$annual_precip_resampled_log <- log(MaizeModelDF_EarthstatBoku_Ab$annual_precip_resampled)

table(MaizeModelDF_EarthstatBoku_Ab$BOKU_subsistence == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_Ab$BOKU_subsistence_log <- log(MaizeModelDF_EarthstatBoku_Ab$BOKU_subsistence + 0.01)

table(MaizeModelDF_EarthstatBoku_Ab$BOKU_subsistence2000 == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_Ab$BOKU_subsistence2000_log <- log(MaizeModelDF_EarthstatBoku_Ab$BOKU_subsistence2000 + 0.01)

table(MaizeModelDF_EarthstatBoku_Ab$MapSPAM_subsistence == 0) #0s so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_Ab$MapSPAM_subsistence_log <- log(MaizeModelDF_EarthstatBoku_Ab$MapSPAM_subsistence + 0.01)

table(MaizeModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000_log <- log(MaizeModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 + 0.01)

table(MaizeModelDF_EarthstatBoku_Ab$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
MaizeModelDF_EarthstatBoku_Ab$MapSPAM_yield_log <- log(MaizeModelDF_EarthstatBoku_Ab$MapSPAM_yield)


#tail on the left. I subtract x from 1.01*max(x)
MaizeModelDF_EarthstatBoku_Ab$hum_occ_resampled_log <- log(2005 - MaizeModelDF_EarthstatBoku_Ab$hum_occ_resampled)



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
           "MapSPAM_subsistence2000_log")) {
  MaizeModelDF_EarthstatBoku_Ab[,paste0(v, "_rs")] <- StdCenterPredictor(MaizeModelDF_EarthstatBoku_Ab[,v])
}

#check correlations between variables
MaizeModelDF_EarthstatBoku_Ab_cor <-check_corr.func(data = MaizeModelDF_EarthstatBoku_Ab, variables = c("Earthstat_yield_rs",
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
# 41         BOKU_subsistence_log_rs   BOKU_subsistence2000_log_rs  0.9613680 #not in the same model
# 10            MapSPAM_yield_log_rs            Earthstat_yield_rs  0.8416232 #not in the same model
# 168 MapSPAM_subsistence2000_log_rs    MapSPAM_subsistence_log_rs  0.7802373 #not in the same model
# 8    annual_mean_temp_resampled_rs            Earthstat_yield_rs -0.7038457
# 9   annual_precip_resampled_log_rs            Earthstat_yield_rs -0.6353872
# 108           MapSPAM_yield_log_rs annual_mean_temp_resampled_rs -0.6031598
# 79  annual_precip_resampled_log_rs          per_nat_resampled_rs  0.5985810

#remove annual_mean_temp_resampled_rs, and annual_precip_resampled_log_rs because of high correlation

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

MaizeEarthstatBoku_select_Ab<-GLMERSelect_weights(modelData = MaizeModelDF_EarthstatBoku_Ab,responseVar = "Log_total_abundance",
                                               fitFamily = "gaussian",
                                               fixedFactors = c("LandUse", "biome2groups"),
                                               fixedTerms = list(Earthstat_yield_rs = 1, 
                                                                 Earthstat_buffer3x3diff_rs = 1, 
                                                                 BOKU_subsistence2000_log_rs = 1, 
                                                                 CropShannon_rs = 1,
                                                                 hum_occ_resampled_log_rs = 1,
                                                                 per_nat_resampled_rs = 1, 
                                                                 per_nat3x3_diff_rs = 1#,  
                                                                 #annual_mean_temp_resampled_rs = 1,
                                                                 #annual_precip_resampled_log_rs = 1
                                                                 ),
                                               fixedInteractions = inter_maize_EarthstatBoku, 
                                               randomStruct = "(1|SS)+(1|SSB)",
                                               verbose = TRUE,
                                               maxIters = 2e6,
                                               wghts = "Earthstat_area_fraction_scaled")


saveRDS(MaizeEarthstatBoku_select_Ab, file = paste0(outDir, "MaizeEarthstatBoku_select_Ab.rds"))

#formula
MaizeEarthstatBoku_Abform <- MaizeEarthstatBoku_select_Ab[[4]]
MaizeEarthstatMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = MaizeEarthstatBoku_Abform)
MaizeMapSPAMMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                   x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                            x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = MaizeEarthstatBoku_Abform)))
MaizeMapSPAMBoku_Abform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_log_rs", x = MaizeMapSPAMMapSPAM_Abform)

#List of continuous effects for all the models
MaizeContEffects_list <- ContEffectsList_func(formulas.ls = c(MaizeEarthstatBoku_Abform,
                                                              MaizeEarthstatMapSPAM_Abform,
                                                              MaizeMapSPAMMapSPAM_Abform,
                                                              MaizeMapSPAMBoku_Abform), 
                                              main_effect = c("Earthstat_yield_rs",
                                                              "Earthstat_yield_rs", 
                                                              "MapSPAM_yield_log_rs",
                                                              "MapSPAM_yield_log_rs"
                                              ))

#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- MaizeContEffects_list[[1]]
MaizeModelDF_EarthstatMapSPAM_Ab <- MaizeModelDF_EarthstatBoku_Ab[complete.cases(MaizeModelDF_EarthstatBoku_Ab[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
MaizeModelDF_MapSPAMMapSPAM_Ab <- MaizeModelDF_EarthstatBoku_Ab[complete.cases(MaizeModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
MaizeModelDF_MapSPAMBoku_Ab <- MaizeModelDF_EarthstatBoku_Ab[complete.cases(MaizeModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################

#List of continuous effects for all the models
MaizeContEffects_list <- ContEffectsList_func(formulas.ls = c(MaizeEarthstatBoku_Abform,
                                                              MaizeEarthstatMapSPAM_Abform,
                                                              MaizeMapSPAMMapSPAM_Abform,
                                                              MaizeMapSPAMBoku_Abform), 
                                              main_effect = c("Earthstat_yield_rs",
                                                              "Earthstat_yield_rs", 
                                                              "MapSPAM_yield_log_rs",
                                                              "MapSPAM_yield_log_rs"
                                              ))

#Run the estimate extraction function and save the data
MaizeEstimates_Ab <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                         OrigFormulas = list(MaizeEarthstatBoku_Abform,
                                                             MaizeEarthstatMapSPAM_Abform,
                                                             MaizeMapSPAMMapSPAM_Abform,
                                                             MaizeMapSPAMBoku_Abform),
                                         OrigDat = list(MaizeModelDF_EarthstatBoku_Ab, MaizeModelDF_EarthstatMapSPAM_Ab, MaizeModelDF_MapSPAMMapSPAM_Ab, MaizeModelDF_MapSPAMBoku_Ab),
                                         crop.name = "Maize", 
                                         contEffects_list = MaizeContEffects_list,
                                         fam = "gaussian",
                                         logLink = "e",
                                         resp.var = "Log_total_abundance",
                                         interval = c(3, 4), 
                                         wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))


MaizeEstimates_Ab[[7]]
# Subsistence        Biome      Primary vegetation ES                Cropland ES   Primary vegetation MS            Cropland MS
# 1         Boku     Tropical     39.12% (21.34%, 59.5%)    40.83% (24.55%, 59.23%)    4.59% (2.56%, 6.67%)   3.75% (1.81%, 5.72%)
# 2         Boku Non-tropical -15.99% (-14.73%, -17.24%) -14.96% (-12.43%, -17.42%) -2.41% (-1.54%, -3.27%) -3.2% (-1.03%, -5.32%)
# 3         Boku R2CommonData                      0.053                      0.053                   0.048                  0.048
# 4         Boku          R2m                       0.22                       0.22                   0.109                  0.109
# 5         Boku          R2c                      0.628                      0.628                   0.521                  0.521
# 6      MapSPAM     Tropical    26.01% (10.52%, 43.68%)    29.72% (15.11%, 46.18%)    4.08% (1.89%, 6.33%)    3.6% (1.53%, 5.71%)
# 7      MapSPAM Non-tropical   -19.1% (-17.6%, -20.57%)  -16.72% (-14.2%, -19.15%) -3.02% (-1.65%, -4.37%) -3.47% (-0.98%, -5.9%)
# 8      MapSPAM R2CommonData                      0.036                      0.036                   0.046                  0.046
# 9      MapSPAM          R2m                      0.227                      0.227                    0.11                   0.11
# 10     MapSPAM          R2c                      0.642                      0.642                   0.522                  0.522

saveRDS(MaizeEstimates_Ab, file = paste0(outDir, "MaizeEstimates_Ab.rds"))
