##############################################################################
##############################################################################
###                                                                        ###
####      RELATIVE COMMUNITY ABUNDANCE RANGE MODELS MODELS - Maize        #### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the RCAR models for maize yield based on the Earthstat and MapSPAM data. 

dataDir <- "5_ModelDataframes/"

outDir <- "9_RCARModelOutputs/"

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


MaizeModelDF_EarthstatBoku_RCAR <- data_prep.func(resp_variable="RCAR_55km",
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

hist(MaizeModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield",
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
# 
# par(mfrow = c(3,5))
# 
# hist(MaizeModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield",
#                                         "Earthstat_buffer3x3diff", 
#                                         "BOKU_subsistence",
#                                         "CropShannon", 
#                                         "hum_occ_resampled", 
#                                         "per_nat_resampled", 
#                                         "per_nat3x3_diff",
#                                         "annual_mean_temp_resampled", 
#                                         "annual_precip_resampled",
#                                         #variables used in robustness check models
#                                         "MapSPAM_yield",
#                                         "MapSPAM_buffer3x3diff",
#                                         "MapSPAM_subsistence",
#                                         "BOKU_subsistence",
#                                         "MapSPAM_subsistence2000"
# )
# ])

# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation, BOKU_subsistence in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(MaizeModelDF_EarthstatBoku_RCAR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
MaizeModelDF_EarthstatBoku_RCAR$annual_precip_resampled_log <- log(MaizeModelDF_EarthstatBoku_RCAR$annual_precip_resampled)


table(MaizeModelDF_EarthstatBoku_RCAR$BOKU_subsistence == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_RCAR$BOKU_subsistence_log <- log(MaizeModelDF_EarthstatBoku_RCAR$BOKU_subsistence + 0.01)

table(MaizeModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000 == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000_log <- log(MaizeModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000 + 0.01)

table(MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence == 0) #0s so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence_log <- log(MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence + 0.01)

table(MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000_log <- log(MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 + 0.01)

table(MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_yield_log <- log(MaizeModelDF_EarthstatBoku_RCAR$MapSPAM_yield)


#tail on the left. I subtract x from 1.01*max(x)
table(MaizeModelDF_EarthstatBoku_RCAR$hum_occ_resampled == 0) #0s present
MaizeModelDF_EarthstatBoku_RCAR$hum_occ_resampled_log <- log(2005 - MaizeModelDF_EarthstatBoku_RCAR$hum_occ_resampled)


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
           "MapSPAM_yield",
           "MapSPAM_yield_log",
           "MapSPAM_buffer3x3diff",
           "MapSPAM_subsistence_log",
           "BOKU_subsistence_log",
           "MapSPAM_subsistence2000_log")) {
  MaizeModelDF_EarthstatBoku_RCAR[,paste0(v, "_rs")] <- StdCenterPredictor(MaizeModelDF_EarthstatBoku_RCAR[,v])
}

#check correlations between variables
MaizeModelDF_EarthstatBoku_RCAR_cor <-check_corr.func(data = MaizeModelDF_EarthstatBoku_RCAR, variables = c("Earthstat_yield_rs",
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
                                                    viz = 10)

# variable1                      variable2  cor_value
# 41         BOKU_subsistence_log_rs    BOKU_subsistence2000_log_rs  0.9576488  #not in the same model
# 10            MapSPAM_yield_log_rs             Earthstat_yield_rs  0.8626420  #not in the same model
# 168 MapSPAM_subsistence2000_log_rs     MapSPAM_subsistence_log_rs  0.7571149  #not in the same model
# 8    annual_mean_temp_resampled_rs             Earthstat_yield_rs -0.7283029
# 9   annual_precip_resampled_log_rs             Earthstat_yield_rs -0.7007898
# 108           MapSPAM_yield_log_rs  annual_mean_temp_resampled_rs -0.6723895
# 122           MapSPAM_yield_log_rs annual_precip_resampled_log_rs -0.6166071
# 80            MapSPAM_yield_log_rs           per_nat_resampled_rs -0.6054644
# 6             per_nat_resampled_rs             Earthstat_yield_rs -0.5475951
# 79  annual_precip_resampled_log_rs           per_nat_resampled_rs  0.5407342

#remove annual_mean_temp_resampled_rs and annual_precip_resampled_log_rs because of over high correlation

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

MaizeEarthstatBoku_select_RCAR<-GLMERSelect_weights(modelData = MaizeModelDF_EarthstatBoku_RCAR,responseVar = "RCAR_55km",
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


saveRDS(MaizeEarthstatBoku_select_RCAR, file = paste0(outDir, "MaizeEarthstatBoku_select_RCAR.rds"))

#formula
MaizeEarthstatBoku_RCARform <- MaizeEarthstatBoku_select_RCAR[[4]]
MaizeEarthstatMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = MaizeEarthstatBoku_RCARform)
MaizeMapSPAMMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                   x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                            x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = MaizeEarthstatBoku_RCARform)))
MaizeMapSPAMBoku_RCARform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_log_rs", x = MaizeMapSPAMMapSPAM_RCARform)


#List of continuous effects for all the models
MaizeContEffects_list <- ContEffectsList_func(formulas.ls = c(MaizeEarthstatBoku_RCARform,
                                                              MaizeEarthstatMapSPAM_RCARform,
                                                              MaizeMapSPAMMapSPAM_RCARform,
                                                              MaizeMapSPAMBoku_RCARform), 
                                              main_effect = c("Earthstat_yield_rs",
                                                              "Earthstat_yield_rs", 
                                                              "MapSPAM_yield_log_rs",
                                                              "MapSPAM_yield_log_rs"
                                              ))

#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- MaizeContEffects_list[[1]]
MaizeModelDF_EarthstatMapSPAM_RCAR <- MaizeModelDF_EarthstatBoku_RCAR[complete.cases(MaizeModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
MaizeModelDF_MapSPAMMapSPAM_RCAR <- MaizeModelDF_EarthstatBoku_RCAR[complete.cases(MaizeModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
MaizeModelDF_MapSPAMBoku_RCAR <- MaizeModelDF_EarthstatBoku_RCAR[complete.cases(MaizeModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]



############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################


#Run the estimate extraction function and save the data
MaizeEstimates_RCAR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                            OrigFormulas = list(MaizeEarthstatBoku_RCARform,
                                                                           MaizeEarthstatMapSPAM_RCARform,
                                                                           MaizeMapSPAMMapSPAM_RCARform,
                                                                           MaizeMapSPAMBoku_RCARform),
                                            OrigDat = list(MaizeModelDF_EarthstatBoku_RCAR, MaizeModelDF_EarthstatMapSPAM_RCAR, MaizeModelDF_MapSPAMMapSPAM_RCAR, MaizeModelDF_MapSPAMBoku_RCAR),
                                            crop.name = "Maize", 
                                            contEffects_list = MaizeContEffects_list,
                                            fam = "gaussian",
                                            logLink = "10",
                                            resp.var = "RCAR_55km",
                                            interval = c(3, 4),
                                            wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))

MaizeEstimates_RCAR[[7]]

# Subsistence        Biome   Primary vegetation ES                Cropland ES   Primary vegetation MS                Cropland MS
# 1         Boku     Tropical    33.09% (12.11%, 58%)     22.28% (3.67%, 44.23%) -2.76% (-3.89%, -1.62%) -11.48% (-12.17%, -10.78%)
# 2         Boku Non-tropical -3.26% (-1.92%, -4.58%)  -11.12% (-9.37%, -12.83%)    1.69% (2.57%, 0.83%)     -7.42% (-6.1%, -8.72%)
# 3         Boku R2CommonData                   0.325                      0.325                   0.393                      0.393
# 4         Boku          R2m                   0.286                      0.286                     0.3                        0.3
# 5         Boku          R2c                   0.956                      0.956                   0.959                      0.959
# 6      MapSPAM     Tropical 42.63% (21.68%, 67.19%)    29.01% (10.74%, 50.28%)    2.19% (0.58%, 3.83%)    -6.02% (-7.25%, -4.78%)
# 7      MapSPAM Non-tropical  -3.08% (-1.23%, -4.9%) -12.34% (-10.66%, -13.99%)    5.76% (6.91%, 4.63%)    -2.74% (-1.37%, -4.08%)
# 8      MapSPAM R2CommonData                   0.333                      0.333                   0.428                      0.428
# 9      MapSPAM          R2m                   0.261                      0.261                   0.271                      0.271
# 10     MapSPAM          R2c                   0.957                      0.957                   0.955                      0.955

saveRDS(MaizeEstimates_RCAR, file = paste0(outDir, "MaizeEstimates_RCAR.rds"))

