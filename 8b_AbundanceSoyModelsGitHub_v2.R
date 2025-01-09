#############################################################################
##############################################################################
###                                                                        ###
##############      ABUNDANCE MODELS - Soy        ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the abundance models for soybean yield based on the Earthstat and MapSPAM data. 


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


#This function prepares the data to be used in the statistical models by: 
#-downloading the data frame
#-name the columns in a standardised way
#-removing the NAs from the data
#-scaling the area fractions
#-splitting the biomes in only two groups
#-filter by Earthstat quality score, keeping only values of 0.75 (state level census data), 1 (county level census data)


SoyModelDF_EarthstatBoku_Ab <- data_prep.func(resp_variable="Log_total_abundance",
                                              crop = "soybean",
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
                                              data_location = "5_ModelDataframes/SoyModelDF_Earthstat.csv",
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

hist(SoyModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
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

# pdf(file = paste0(outDir, "soybean_ES_v_distr.pdf"))
# 
# 
# par(mfrow = c(3,5))
# 
# hist(SoyModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
#                                     "Earthstat_buffer3x3diff", 
#                                     "BOKU_subsistence2000",
#                                     "CropShannon", 
#                                     "hum_occ_resampled", 
#                                     "per_nat_resampled", 
#                                     "per_nat3x3_diff",
#                                     "annual_mean_temp_resampled", 
#                                     "annual_precip_resampled",
#                                     #variables used in robustness check models
#                                     "MapSPAM_yield",
#                                     "MapSPAM_buffer3x3diff",
#                                     "MapSPAM_subsistence",
#                                     "BOKU_subsistence",
#                                     "MapSPAM_subsistence2000"
# )
# ])
# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(SoyModelDF_EarthstatBoku_Ab$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
SoyModelDF_EarthstatBoku_Ab$annual_precip_resampled_log <- log(SoyModelDF_EarthstatBoku_Ab$annual_precip_resampled)

table(SoyModelDF_EarthstatBoku_Ab$MapSPAM_subsistence == 0) #0s present so I need to add a constant to the current values
SoyModelDF_EarthstatBoku_Ab$MapSPAM_subsistence_log <- log(SoyModelDF_EarthstatBoku_Ab$MapSPAM_subsistence + 0.01)

table(SoyModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
SoyModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000_log <- log(SoyModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 + 0.01)

table(SoyModelDF_EarthstatBoku_Ab$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
SoyModelDF_EarthstatBoku_Ab$MapSPAM_yield_log <- log(SoyModelDF_EarthstatBoku_Ab$MapSPAM_yield)

#tail on the left. I subtract x from 1.01*max(x)
table(SoyModelDF_EarthstatBoku_Ab$hum_occ_resampled == 0) #0s present 
SoyModelDF_EarthstatBoku_Ab$hum_occ_resampled_log <- log(2005 - SoyModelDF_EarthstatBoku_Ab$hum_occ_resampled)


#centre and standardise variables

for(v in c("Earthstat_yield",
           "Earthstat_buffer3x3diff", 
           "BOKU_subsistence2000",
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
           "BOKU_subsistence",
           "MapSPAM_subsistence2000_log")) {
  SoyModelDF_EarthstatBoku_Ab[,paste0(v, "_rs")] <- StdCenterPredictor(SoyModelDF_EarthstatBoku_Ab[,v])
}

#check correlations between variables
SoyModelDF_EarthstatBoku_Ab_cor <-check_corr.func(data = SoyModelDF_EarthstatBoku_Ab, variables = c("Earthstat_yield_rs",
                                                                                                    "Earthstat_buffer3x3diff_rs", 
                                                                                                    "BOKU_subsistence2000_rs",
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
                                                                                                    "BOKU_subsistence_rs",
                                                                                                    "MapSPAM_subsistence2000_log_rs"), 
                                                  viz = 7)

# variable1                     variable2 cor_value
# 41             BOKU_subsistence_rs       BOKU_subsistence2000_rs 0.9635310  #not in the same model
# 168 MapSPAM_subsistence2000_log_rs    MapSPAM_subsistence_log_rs 0.9387221  #not in the same model
# 110     MapSPAM_subsistence_log_rs annual_mean_temp_resampled_rs 0.6336753  #these two variables will not be together in the first (earthstat-based) model
# 10            MapSPAM_yield_log_rs            Earthstat_yield_rs 0.6100527  #not in the same model
# 112 MapSPAM_subsistence2000_log_rs annual_mean_temp_resampled_rs 0.5922756
# 12      MapSPAM_subsistence_log_rs            Earthstat_yield_rs -0.5716569
# 14  MapSPAM_subsistence2000_log_rs            Earthstat_yield_rs -0.5568237


############################################################
#                                                          #
####              Model selection                       ####
#                                                          #
############################################################


inter_soybean_EarthstatBoku = c("poly(Earthstat_yield_rs,1):poly(BOKU_subsistence2000_rs,1)",
                                "poly(Earthstat_yield_rs,1):poly(per_nat_resampled_rs,1)", 
                                "poly(Earthstat_yield_rs,1):LandUse",
                                "poly(Earthstat_yield_rs,1):biome2groups",
                                "poly(per_nat_resampled_rs,1):LandUse", 
                                "poly(per_nat_resampled_rs,1):biome2groups",
                                "poly(per_nat_resampled_rs,1):poly(BOKU_subsistence2000_rs,1)"
)

SoyEarthstatBoku_select_Ab<-GLMERSelect_weights(modelData = SoyModelDF_EarthstatBoku_Ab,responseVar = "Log_total_abundance",
                                             fitFamily = "gaussian",
                                             fixedFactors = c("LandUse", "biome2groups"),
                                             fixedTerms = list(Earthstat_yield_rs = 1, 
                                                               Earthstat_buffer3x3diff_rs = 1, 
                                                               BOKU_subsistence2000_rs = 1, 
                                                               CropShannon_rs = 1,
                                                               hum_occ_resampled_log_rs = 1,
                                                               per_nat_resampled_rs = 1, 
                                                               per_nat3x3_diff_rs = 1,  
                                                               annual_mean_temp_resampled_rs = 1,
                                                               annual_precip_resampled_log_rs = 1
                                             ),
                                             fixedInteractions = inter_soybean_EarthstatBoku, 
                                             randomStruct = "(1|SS)+(1|SSB)",
                                             verbose = TRUE,
                                             optimizer = "nlminbwrap", 
                                             maxIters = 2e6,
                                             wghts = "Earthstat_area_fraction_scaled") #I am using the area fraction relative to the Hoskins data to be consistent with the natural percentage vegetation data


saveRDS(SoyEarthstatBoku_select_Ab, file = paste0(outDir, "SoyEarthstatBoku_select_Ab.rds"))

#Create the formulas for all the yield/subsistence yield combinations
SoyEarthstatBoku_Abform <- SoyEarthstatBoku_select_Ab[[4]]
SoyEarthstatMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = SoyEarthstatBoku_Abform)
SoyMapSPAMMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                 x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                          x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = SoyEarthstatBoku_Abform)))
SoyMapSPAMBoku_Abform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_rs", x = SoyMapSPAMMapSPAM_Abform)

#List of continuous effects for all the models
SoyContEffects_list <- ContEffectsList_func(formulas.ls = c(SoyEarthstatBoku_Abform,
                                                            SoyEarthstatMapSPAM_Abform,
                                                            SoyMapSPAMMapSPAM_Abform,
                                                            SoyMapSPAMBoku_Abform), 
                                            main_effect = c("Earthstat_yield_rs",
                                                            "Earthstat_yield_rs", 
                                                            "MapSPAM_yield_log_rs",
                                                            "MapSPAM_yield_log_rs"
                                            ))


#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- SoyContEffects_list[[1]]
SoyModelDF_EarthstatMapSPAM_Ab <- SoyModelDF_EarthstatBoku_Ab[complete.cases(SoyModelDF_EarthstatBoku_Ab[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
SoyModelDF_MapSPAMMapSPAM_Ab <- SoyModelDF_EarthstatBoku_Ab[complete.cases(SoyModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
SoyModelDF_MapSPAMBoku_Ab <- SoyModelDF_EarthstatBoku_Ab[complete.cases(SoyModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]

############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################



#Run the estimate extraction function and save the data
SoyEstimates_Ab <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                         OrigFormulas =  list(SoyEarthstatBoku_Abform,
                                                               SoyEarthstatMapSPAM_Abform,
                                                               SoyMapSPAMMapSPAM_Abform,
                                                               SoyMapSPAMBoku_Abform),
                                         OrigDat = list(SoyModelDF_EarthstatBoku_Ab, SoyModelDF_EarthstatMapSPAM_Ab, SoyModelDF_MapSPAMMapSPAM_Ab, SoyModelDF_MapSPAMBoku_Ab),
                                         crop.name = "Soy", 
                                         contEffects_list = SoyContEffects_list,
                                         fam = "gaussian",
                                         logLink = "e",
                                         resp.var = "Log_total_abundance",
                                         interval = c(1.5, 2.5),
                                         wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled")
                                         )

SoyEstimates_Ab[[7]]

# Subsistence        Biome      Primary vegetation ES                Cropland ES   Primary vegetation MS             Cropland MS
# 1         Boku     Tropical    38.72% (38.02%, 39.43%)    38.72% (38.02%, 39.43%) 76.72% (77.43%, 76.01%) 76.72% (77.43%, 76.01%)
# 2         Boku Non-tropical -36.22% (-34.48%, -37.92%) -36.22% (-34.48%, -37.92%) -23.08% (-20.04%, -26%) -23.08% (-20.04%, -26%)
# 3         Boku R2CommonData                       0.05                       0.05                   0.016                   0.016
# 4         Boku          R2m                       0.24                       0.24                   0.337                   0.337
# 5         Boku          R2c                      0.564                      0.564                   0.527                   0.527
# 6      MapSPAM     Tropical    79.23% (91.64%, 67.62%)    79.23% (91.64%, 67.62%) 76.72% (77.43%, 76.01%) 76.72% (77.43%, 76.01%)
# 7      MapSPAM Non-tropical -40.56% (-37.11%, -43.82%) -40.56% (-37.11%, -43.82%) -23.08% (-20.04%, -26%) -23.08% (-20.04%, -26%)
# 8      MapSPAM R2CommonData                      0.027                      0.027                   0.016                   0.016
# 9      MapSPAM          R2m                      0.311                      0.311                   0.337                   0.337
# 10     MapSPAM          R2c                      0.626                      0.626                   0.527                   0.527

saveRDS(SoyEstimates_Ab, file = paste0(outDir, "SoyEstimates_Ab.rds"))


