##############################################################################
##############################################################################
###                                                                        ###
####      RELATIVE COMMUNITY ABUNDANCE RANGE MODELS MODELS - Wheat        #### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the RCAR models for wheat yield based on the Earthstat and MapSPAM data. 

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


WheatModelDF_EarthstatBoku_RCAR <- data_prep.func(resp_variable="RCAR_55km",
                                                crop = "wheat",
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
                                                data_location = "5_ModelDataframes/WheatModelDF_Earthstat.csv",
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

hist(WheatModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield",
                                      "Earthstat_buffer3x3diff", 
                                      "BOKU_subsistence2000",
                                      "CropShannon", 
                                      "hum_occ_resampled", 
                                      "per_nat_resampled", 
                                      "per_nat3x3_diff",
                                      "annual_mean_temp_resampled", 
                                      "annual_precip_resampled",
                                      ##variables used in robustness check models
                                      "MapSPAM_yield",
                                      "MapSPAM_buffer3x3diff",
                                      "MapSPAM_subsistence",
                                      "BOKU_subsistence",
                                      "MapSPAM_subsistence2000"
)
])

#and if we want to save the histograms:

# pdf(file = paste0(outDir, "wheat_ES_v_distr.pdf"))
# 
# 
# par(mfrow = c(3,5))
# 
# hist(WheatModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
#                                       "Earthstat_buffer3x3diff", 
#                                       "BOKU_subsistence2000",
#                                       "CropShannon", 
#                                       "hum_occ_resampled", 
#                                       "per_nat_resampled", 
#                                       "per_nat3x3_diff",
#                                       "annual_mean_temp_resampled", 
#                                       "annual_precip_resampled",
                                        ##variables used in robustness check models
#                                       "MapSPAM_yield",
#                                       "MapSPAM_buffer3x3diff",
#                                       "MapSPAM_subsistence",
#                                       "BOKU_subsistence",
#                                       "MapSPAM_subsistence2000"
# )
# ])
#
# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation, BOKU_subsistence in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(WheatModelDF_EarthstatBoku_RCAR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_RCAR$annual_precip_resampled_log <- log(WheatModelDF_EarthstatBoku_RCAR$annual_precip_resampled)

table(WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence == 0) #no 0s so no need to add a constant to the current values
#However, when doing the simulation, cells that were not included in the modelling due to their data quality, are included in the simulation.
#To maintain consistency in the data, I will add here 0.01 to the sbusistence yield too. 
WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence_log <- log(WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence + 0.01)

table(WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000 == 0) #no 0s so no need to add a constant to the current values
#Due to same reason as above, I add 0.01. 
WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000_log <- log(WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000 + 0.01)

table(WheatModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence == 0) #0s present so I need to add a constant to the current values
WheatModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence_log <- log(WheatModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence + 0.01)

table(WheatModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
WheatModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000_log <- log(WheatModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 + 0.01)

table(WheatModelDF_EarthstatBoku_RCAR$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_RCAR$MapSPAM_yield_log <- log(WheatModelDF_EarthstatBoku_RCAR$MapSPAM_yield)

#tail on the left. I subtract x from 1.01*max(x)
table(WheatModelDF_EarthstatBoku_RCAR$hum_occ_resampled == 0) #0s present 
WheatModelDF_EarthstatBoku_RCAR$hum_occ_resampled_log <- log(2005 - WheatModelDF_EarthstatBoku_RCAR$hum_occ_resampled)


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
  WheatModelDF_EarthstatBoku_RCAR[,paste0(v, "_rs")] <- StdCenterPredictor(WheatModelDF_EarthstatBoku_RCAR[,v])
}

#check correlations between variables
WheatModelDF_EarthstatBoku_RCAR_cor <-check_corr.func(data = WheatModelDF_EarthstatBoku_RCAR, variables = c("Earthstat_yield_rs",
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
# 41         BOKU_subsistence_log_rs    BOKU_subsistence2000_log_rs  0.9291485  #not in the same model
# 168 MapSPAM_subsistence2000_log_rs     MapSPAM_subsistence_log_rs  0.9238812  #not in the same model
# 10            MapSPAM_yield_log_rs             Earthstat_yield_rs  0.7770585  #not in the same model
# 37  annual_precip_resampled_log_rs    BOKU_subsistence2000_log_rs  0.6427120
# 125        BOKU_subsistence_log_rs annual_precip_resampled_log_rs  0.5635372
# 79  annual_precip_resampled_log_rs           per_nat_resampled_rs  0.5247599
# 108           MapSPAM_yield_log_rs  annual_mean_temp_resampled_rs -0.5196232
# 8    annual_mean_temp_resampled_rs             Earthstat_yield_rs -0.5066356
# 70  MapSPAM_subsistence2000_log_rs       hum_occ_resampled_log_rs -0.4321603
# 62            per_nat_resampled_rs       hum_occ_resampled_log_rs  0.4105164

#remove annual_precip_resampled_log_rs due to high correlation

############################################################
#                                                          #
####              Model selection                       ####
#                                                          #
############################################################



inter_wheat_EarthstatBoku = c("poly(Earthstat_yield_rs,1):poly(BOKU_subsistence2000_log_rs,1)",
                              "poly(Earthstat_yield_rs,1):poly(per_nat_resampled_rs,1)", 
                              "poly(Earthstat_yield_rs,1):LandUse",
                              "poly(Earthstat_yield_rs,1):biome2groups",
                              "poly(per_nat_resampled_rs,1):LandUse", 
                              "poly(per_nat_resampled_rs,1):biome2groups",
                              "poly(per_nat_resampled_rs,1):poly(BOKU_subsistence2000_log_rs,1)"
)

WheatEarthstatBoku_select_RCAR<-GLMERSelect_weights(modelData = WheatModelDF_EarthstatBoku_RCAR,responseVar = "RCAR_55km",
                                               fitFamily = "gaussian",
                                               fixedFactors = c("LandUse", "biome2groups"),
                                               fixedTerms = list(Earthstat_yield_rs = 1, 
                                                                 Earthstat_buffer3x3diff_rs = 1, 
                                                                 BOKU_subsistence2000_log_rs = 1, 
                                                                 CropShannon_rs = 1,
                                                                 hum_occ_resampled_log_rs = 1,
                                                                 per_nat_resampled_rs = 1, 
                                                                 per_nat3x3_diff_rs = 1,  
                                                                 annual_mean_temp_resampled_rs = 1#,
                                                                 #annual_precip_resampled_log_rs = 1
                                               ),
                                               fixedInteractions = inter_wheat_EarthstatBoku, 
                                               randomStruct = "(1|SS)+(1|SSB)",
                                               verbose = TRUE,
                                               optimizer = "nlminbwrap", 
                                               maxIters = 2e6,
                                               wghts = "Earthstat_area_fraction_scaled")


saveRDS(WheatEarthstatBoku_select_RCAR, file = paste0(outDir, "WheatEarthstatBoku_select_RCAR.rds"))

#formula
WheatEarthstatBoku_RCARform <- WheatEarthstatBoku_select_RCAR[[4]] #"RCAR_55km~biome2groups+poly(per_nat_resampled_rs,1)+poly(annual_mean_temp_resampled_rs,1)+(1|SS)+(1|SSB)"
#no effect of yield
WheatEarthstatMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = WheatEarthstatBoku_RCARform)

WheatMapSPAMMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                   x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                            x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = WheatEarthstatBoku_RCARform)))
WheatMapSPAMBoku_RCARform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_log_rs", x = WheatMapSPAMMapSPAM_RCARform)


#List of continuous effects for all the models
WheatContEffects_list <- ContEffectsList_func(formulas.ls = c(WheatEarthstatBoku_RCARform,
                                                              WheatEarthstatMapSPAM_RCARform,
                                                              WheatMapSPAMMapSPAM_RCARform,
                                                              WheatMapSPAMBoku_RCARform), 
                                              main_effect = c("Earthstat_yield_rs",
                                                              "Earthstat_yield_rs",
                                                              "MapSPAM_yield_log_rs",
                                                              "MapSPAM_yield_log_rs"))

#datasets for with MapSPAM yield and/or MapSPAM subsistence
covar <- WheatContEffects_list[[1]]
WheatModelDF_EarthstatMapSPAM_RCAR <- WheatModelDF_EarthstatBoku_RCAR[complete.cases(WheatModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
WheatModelDF_MapSPAMMapSPAM_RCAR <- WheatModelDF_EarthstatBoku_RCAR[complete.cases(WheatModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
WheatModelDF_MapSPAMBoku_RCAR <- WheatModelDF_EarthstatBoku_RCAR[complete.cases(WheatModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


####  Rerunning the model without the poly() transformation ####

WheatEarthstatBokuRCAR_M <- glmmTMB(RCAR_55km~biome2groups+per_nat_resampled_rs+annual_mean_temp_resampled_rs+(1|SS)+(1|SSB), 
                                data = WheatModelDF_EarthstatBoku_RCAR, 
                                weights = Earthstat_area_fraction_scaled, 
                                family = "gaussian")


summary(WheatEarthstatBokuRCAR_M)

# Family: gaussian  ( identity )
# Formula:          RCAR_55km ~ biome2groups + per_nat_resampled_rs + annual_mean_temp_resampled_rs +      (1 | SS) + (1 | SSB)
# Data: WheatModelDF_EarthstatBoku_RCAR
# Weights: Earthstat_area_fraction_scaled
# 
# AIC      BIC   logLik deviance df.resid 
# -757.4   -718.5    385.7   -771.4     1933 
# 
# Random effects:
#   
#   Conditional model:
#   Groups   Name        Variance Std.Dev.
# SS       (Intercept) 0.30252  0.5500  
# SSB      (Intercept) 0.01257  0.1121  
# Residual             0.03065  0.1751  
# Number of obs: 1940, groups:  SS, 95; SSB, 257
# 
# Dispersion estimate for gaussian family (sigma^2): 0.0307 
# 
# Conditional model:
#   Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                    5.87064    0.06467   90.78  < 2e-16 ***
#   biome2groupstropical          -0.80964    0.24837   -3.26 0.001115 ** 
#   per_nat_resampled_rs          -0.05064    0.01408   -3.60 0.000321 ***
#   annual_mean_temp_resampled_rs  0.09307    0.04583    2.03 0.042298 *  
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

r.squaredGLMM(WheatEarthstatBokuRCAR_M)

# R2m       R2c
# [1,] 0.1277991 0.9226725

############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################



#Run the estimate extraction function and save the data
WheatEstimates_RCAR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku",
                                                                       "EarthstatMapSPAM",
                                                                       "MapSPAMMapSPAM",
                                                                       "MapSPAMBoku"), 
                                            OrigFormulas = list(WheatEarthstatBoku_RCARform,
                                                                WheatEarthstatMapSPAM_RCARform,
                                                                WheatMapSPAMMapSPAM_RCARform,
                                                                WheatMapSPAMBoku_RCARform),                                         
                                            OrigDat = list(WheatModelDF_EarthstatBoku_RCAR,
                                                           WheatModelDF_EarthstatMapSPAM_RCAR, 
                                                           WheatModelDF_MapSPAMMapSPAM_RCAR,
                                                           WheatModelDF_MapSPAMBoku_RCAR),
                                            crop.name = "Wheat", 
                                            contEffects_list = WheatContEffects_list,
                                            fam = "gaussian",
                                            logLink = "e",
                                            resp.var = "RCAR_55km",
                                            interval = c(3, 4),
                                            wgts = c("Earthstat_area_fraction_scaled",
                                                     "Earthstat_area_fraction_scaled",
                                                     "Earthstat_area_fraction_scaled",
                                                     "Earthstat_area_fraction_scaled")
)

WheatEstimates_RCAR[[7]]

# Subsistence        Biome Primary vegetation ES Cropland ES Primary vegetation MS Cropland MS
# 1         Boku     Tropical           0% (0%, 0%) 0% (0%, 0%)           0% (0%, 0%) 0% (0%, 0%)
# 2         Boku Non-tropical           0% (0%, 0%) 0% (0%, 0%)           0% (0%, 0%) 0% (0%, 0%)
# 3         Boku R2CommonData                 0.063       0.063                 0.093       0.093
# 4         Boku          R2m                 0.123       0.123                 0.104       0.104
# 5         Boku          R2c                 0.921       0.921                 0.917       0.917
# 6      MapSPAM     Tropical           0% (0%, 0%) 0% (0%, 0%)           0% (0%, 0%) 0% (0%, 0%)
# 7      MapSPAM Non-tropical           0% (0%, 0%) 0% (0%, 0%)           0% (0%, 0%) 0% (0%, 0%)
# 8      MapSPAM R2CommonData                  0.06        0.06                 0.055       0.055
# 9      MapSPAM          R2m                 0.162       0.162                 0.145       0.145
# 10     MapSPAM          R2c                 0.928       0.928                 0.928       0.928

#the R2CommonData are not identical because, although the terms of the model do not change, the model is fitted on different amounts of data.
#The EarthstatBoku model is fitted on the largest amount of data and therefore is presumably better at predicting the common data

saveRDS(WheatEstimates_RCAR, file = paste0(outDir, "WheatEstimates_RCAR.rds"))



