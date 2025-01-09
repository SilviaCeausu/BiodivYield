##############################################################################
##############################################################################
###                                                                        ###
####      RELATIVE COMMUNITY ABUNDANCE RANGE MODELS MODELS - Rice        #### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the RCAR models for rice yield based on the Earthstat and MapSPAM data. 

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


RiceModelDF_EarthstatBoku_RCAR <- data_prep.func(resp_variable="RCAR_55km",
                                                  crop = "rice",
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
                                                  data_location = "5_ModelDataframes/RiceModelDF_Earthstat.csv",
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

hist(RiceModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield",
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

# pdf(file = paste0(outDir, "rice_ES_v_distr.pdf"))
# 
# 
# par(mfrow = c(3,5))
# 
# hist(RiceModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield",
#                                      "Earthstat_buffer3x3diff", 
#                                      "BOKU_subsistence2000",
#                                      "CropShannon", 
#                                      "hum_occ_resampled", 
#                                      "per_nat_resampled", 
#                                      "per_nat3x3_diff",
#                                      "annual_mean_temp_resampled", 
#                                      "annual_precip_resampled",
#                                      #variables used in robustness check models
#                                      "MapSPAM_yield",
#                                      "MapSPAM_buffer3x3diff",
#                                      "MapSPAM_subsistence",
#                                      "BOKU_subsistence",
#                                      "MapSPAM_subsistence2000"  
# )
# ])
# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation, annual mean temperature and Earthstat yield in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(RiceModelDF_EarthstatBoku_RCAR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_RCAR$annual_precip_resampled_log <- log(RiceModelDF_EarthstatBoku_RCAR$annual_precip_resampled)

table(RiceModelDF_EarthstatBoku_RCAR$Earthstat_yield == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_RCAR$Earthstat_yield_log <- log(RiceModelDF_EarthstatBoku_RCAR$Earthstat_yield)

table(RiceModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence == 0) #0s present so I need to add a constant to the current values
RiceModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence_log <- log(RiceModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence + 0.01)

table(RiceModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
RiceModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000_log <- log(RiceModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 + 0.01)

table(RiceModelDF_EarthstatBoku_RCAR$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_RCAR$MapSPAM_yield_log <- log(RiceModelDF_EarthstatBoku_RCAR$MapSPAM_yield)

#tail on the left. I subtract x from 1.01*max(x)
table(RiceModelDF_EarthstatBoku_RCAR$hum_occ_resampled == 0) #0s present 
RiceModelDF_EarthstatBoku_RCAR$hum_occ_resampled_log <- log(2005 - RiceModelDF_EarthstatBoku_RCAR$hum_occ_resampled)

table(RiceModelDF_EarthstatBoku_RCAR$annual_mean_temp_resampled == 0) 
RiceModelDF_EarthstatBoku_RCAR$annual_mean_temp_resampled_log <- log(30 - RiceModelDF_EarthstatBoku_RCAR$annual_mean_temp_resampled)

#centre and standardise variables

for(v in c("Earthstat_yield_log",
           "Earthstat_buffer3x3diff", 
           "BOKU_subsistence2000",
           "CropShannon", 
           "hum_occ_resampled_log", 
           "per_nat_resampled", 
           "per_nat3x3_diff",
           "annual_mean_temp_resampled_log", 
           "annual_precip_resampled_log",
           "MapSPAM_yield_log",
           "MapSPAM_buffer3x3diff",
           "MapSPAM_subsistence_log",
           "BOKU_subsistence",
           "MapSPAM_subsistence2000_log"
)) {
  RiceModelDF_EarthstatBoku_RCAR[,paste0(v, "_rs")] <- StdCenterPredictor(RiceModelDF_EarthstatBoku_RCAR[,v])
}

#check correlations between variables
RiceModelDF_EarthstatBoku_RCAR_cor <-check_corr.func(data = RiceModelDF_EarthstatBoku_RCAR, variables = c("Earthstat_yield_log_rs",
                                                                                                        "Earthstat_buffer3x3diff_rs", 
                                                                                                        "BOKU_subsistence2000_rs",
                                                                                                        "CropShannon_rs", 
                                                                                                        "hum_occ_resampled_log_rs", 
                                                                                                        "per_nat_resampled_rs", 
                                                                                                        "per_nat3x3_diff_rs",
                                                                                                        "annual_mean_temp_resampled_log_rs", 
                                                                                                        "annual_precip_resampled_log_rs",
                                                                                                        "MapSPAM_yield_log_rs",
                                                                                                        "MapSPAM_buffer3x3diff_rs",
                                                                                                        "MapSPAM_subsistence_log_rs",
                                                                                                        "BOKU_subsistence_rs",
                                                                                                        "MapSPAM_subsistence2000_log_rs"
), 
viz = 7)

# variable1                         variable2  cor_value
# 41                BOKU_subsistence_rs           BOKU_subsistence2000_rs  0.9842574  #not in the same model
# 79     annual_precip_resampled_log_rs              per_nat_resampled_rs  0.7750867
# 110        MapSPAM_subsistence_log_rs annual_mean_temp_resampled_log_rs -0.7368401  #not together in the earthstat-based model
# 138        MapSPAM_subsistence_log_rs              MapSPAM_yield_log_rs -0.5962319
# 36  annual_mean_temp_resampled_log_rs           BOKU_subsistence2000_rs  0.5854823
# 111               BOKU_subsistence_rs annual_mean_temp_resampled_log_rs  0.5801094
# 10               MapSPAM_yield_log_rs            Earthstat_yield_log_rs  0.5399794

#remove annual_precip_resampled_log_rs due to high correlation

############################################################
#                                                          #
####              Model selection                       ####
#                                                          #
############################################################



inter_rice_EarthstatBoku = c("poly(Earthstat_yield_log_rs,1):poly(BOKU_subsistence2000_rs,1)",
                             "poly(Earthstat_yield_log_rs,1):poly(per_nat_resampled_rs,1)", 
                             "poly(Earthstat_yield_log_rs,1):LandUse",
                             "poly(Earthstat_yield_log_rs,1):biome2groups",
                             "poly(per_nat_resampled_rs,1):LandUse", 
                             "poly(per_nat_resampled_rs,1):biome2groups",
                             "poly(per_nat_resampled_rs,1):poly(BOKU_subsistence2000_rs,1)"
)

RiceEarthstatBoku_select_RCAR<-GLMERSelect_weights(modelData = RiceModelDF_EarthstatBoku_RCAR,responseVar = "RCAR_55km",
                                               fitFamily = "gaussian",
                                               fixedFactors = c("LandUse", "biome2groups"),
                                               fixedTerms = list(Earthstat_yield_log_rs = 1, 
                                                                 Earthstat_buffer3x3diff_rs = 1, 
                                                                 BOKU_subsistence2000_rs = 1, 
                                                                 CropShannon_rs = 1,
                                                                 hum_occ_resampled_log_rs = 1,
                                                                 per_nat_resampled_rs = 1, 
                                                                 per_nat3x3_diff_rs = 1,  
                                                                 annual_mean_temp_resampled_log_rs = 1#,
                                                                 #annual_precip_resampled_log_rs = 1
                                               ),
                                               fixedInteractions = inter_rice_EarthstatBoku, 
                                               randomStruct = "(1|SS)+(1|SSB)",
                                               verbose = TRUE,
                                               optimizer = "nlminbwrap", 
                                               maxIters = 2e6,
                                               wghts = "Earthstat_area_fraction_scaled")


saveRDS(RiceEarthstatBoku_select_RCAR, file = paste0(outDir, "RiceEarthstatBoku_select_RCAR.rds"))

#formula
RiceEarthstatBoku_RCARform <- RiceEarthstatBoku_select_RCAR[[4]]
RiceEarthstatMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = RiceEarthstatBoku_RCARform)
RiceMapSPAMMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                     x = gsub(pattern = "Earthstat_yield_log_rs", replacement = "MapSPAM_yield_log_rs", 
                                              x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = RiceEarthstatBoku_RCARform)))
RiceMapSPAMBoku_RCARform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_rs", x = RiceMapSPAMMapSPAM_RCARform)


#List of continuous effects for all the models
RiceContEffects_list <- ContEffectsList_func(formulas.ls = c(RiceEarthstatBoku_RCARform,
                                                             RiceEarthstatMapSPAM_RCARform,
                                                             RiceMapSPAMMapSPAM_RCARform,
                                                             RiceMapSPAMBoku_RCARform), 
                                             main_effect = c("Earthstat_yield_log_rs",
                                                             "Earthstat_yield_log_rs", 
                                                             "MapSPAM_yield_log_rs",
                                                             "MapSPAM_yield_log_rs"
                                             ))




#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- RiceContEffects_list[[1]]
RiceModelDF_EarthstatMapSPAM_RCAR <- RiceModelDF_EarthstatBoku_RCAR[complete.cases(RiceModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield", "MapSPAM_subsistence2000",covar)]),]
RiceModelDF_MapSPAMMapSPAM_RCAR <- RiceModelDF_EarthstatBoku_RCAR[complete.cases(RiceModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "MapSPAM_subsistence",covar)]),]
RiceModelDF_MapSPAMBoku_RCAR <- RiceModelDF_EarthstatBoku_RCAR[complete.cases(RiceModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "BOKU_subsistence",covar)]),]



############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################

#Run the estimate extraction function and save the data
RiceEstimates_RCAR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                             OrigFormulas = list(RiceEarthstatBoku_RCARform,
                                                                 RiceEarthstatMapSPAM_RCARform,
                                                                 RiceMapSPAMMapSPAM_RCARform,
                                                                 RiceMapSPAMBoku_RCARform),
                                           OrigDat = list(RiceModelDF_EarthstatBoku_RCAR, RiceModelDF_EarthstatMapSPAM_RCAR, RiceModelDF_MapSPAMMapSPAM_RCAR, RiceModelDF_MapSPAMBoku_RCAR),
                                           crop.name = "Rice", 
                                           contEffects_list = RiceContEffects_list,
                                           fam = "gaussian",
                                           logLink = "10",
                                           resp.var = "RCAR_55km",
                                           interval = c(3, 4),
                                           wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))

RiceEstimates_RCAR[[7]]

# Subsistence        Biome  Primary vegetation ES            Cropland ES Primary vegetation MS          Cropland MS
# 1         Boku     Tropical 10.32% (7.22%, 13.51%) 10.32% (7.22%, 13.51%)  5.24% (4.24%, 6.25%) 5.24% (4.24%, 6.25%)
# 2         Boku Non-tropical 10.32% (7.22%, 13.51%) 10.32% (7.22%, 13.51%)  5.24% (4.24%, 6.25%) 5.24% (4.24%, 6.25%)
# 3         Boku R2CommonData                  0.547                  0.547                  0.41                 0.41
# 4         Boku          R2m                   0.24                   0.24                 0.209                0.209
# 5         Boku          R2c                  0.912                  0.912                  0.92                 0.92
# 6      MapSPAM     Tropical 10.36% (5.53%, 15.41%) 10.36% (5.53%, 15.41%)  4.55% (3.35%, 5.75%) 4.55% (3.35%, 5.75%)
# 7      MapSPAM Non-tropical 10.36% (5.53%, 15.41%) 10.36% (5.53%, 15.41%)  4.55% (3.35%, 5.75%) 4.55% (3.35%, 5.75%)
# 8      MapSPAM R2CommonData                  0.604                  0.604                 0.505                0.505
# 9      MapSPAM          R2m                  0.287                  0.287                  0.24                 0.24
# 10     MapSPAM          R2c                  0.921                  0.921                 0.921                0.921


saveRDS(RiceEstimates_RCAR, file = paste0(outDir, "RiceEstimates_RCAR.rds"))


