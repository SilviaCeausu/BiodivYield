##############################################################################
##############################################################################
###                                                                        ###
####      RELATIVE COMMUNITY ABUNDANCE RANGE MODELS MODELS - Soy        #### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the RCAR models for soybean yield based on the Earthstat and MapSPAM data. 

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


SoyModelDF_EarthstatBoku_RCAR <- data_prep.func(resp_variable="RCAR_55km",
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

hist(SoyModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield",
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
# hist(SoyModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield",
#                                       "Earthstat_buffer3x3diff", 
#                                       "BOKU_subsistence",
#                                       "CropShannon", 
#                                       "hum_occ_resampled", 
#                                       "per_nat_resampled", 
#                                       "per_nat3x3_diff",
#                                       "annual_mean_temp_resampled", 
#                                       "annual_precip_resampled",
#                                       #variables used in robustness check models
#                                       "MapSPAM_yield",
#                                       "MapSPAM_buffer3x3diff",
#                                       "MapSPAM_subsistence",
#                                       "BOKU_subsistence",
#                                       "MapSPAM_subsistence2000"
# )
# ])
# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(SoyModelDF_EarthstatBoku_RCAR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
SoyModelDF_EarthstatBoku_RCAR$annual_precip_resampled_log <- log(SoyModelDF_EarthstatBoku_RCAR$annual_precip_resampled)

table(SoyModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence == 0) #0s present so I need to add a constant to the current values
SoyModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence_log <- log(SoyModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence + 0.01)

table(SoyModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
SoyModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000_log <- log(SoyModelDF_EarthstatBoku_RCAR$MapSPAM_subsistence2000 + 0.01)

table(SoyModelDF_EarthstatBoku_RCAR$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
SoyModelDF_EarthstatBoku_RCAR$MapSPAM_yield_log <- log(SoyModelDF_EarthstatBoku_RCAR$MapSPAM_yield)

#tail on the left. I subtract x from 1.01*max(x)
table(SoyModelDF_EarthstatBoku_RCAR$hum_occ_resampled == 0) #0s present 
SoyModelDF_EarthstatBoku_RCAR$hum_occ_resampled_log <- log(2005 - SoyModelDF_EarthstatBoku_RCAR$hum_occ_resampled)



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
  SoyModelDF_EarthstatBoku_RCAR[,paste0(v, "_rs")] <- StdCenterPredictor(SoyModelDF_EarthstatBoku_RCAR[,v])
}

#check correlations between variables
SoyModelDF_EarthstatBoku_RCAR_cor <-check_corr.func(data = SoyModelDF_EarthstatBoku_RCAR, variables = c("Earthstat_yield_rs",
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
                                                  viz = 10)

# variable1                     variable2  cor_value
# 41             BOKU_subsistence_rs       BOKU_subsistence2000_rs  0.9635200 #not in the same model
# 168 MapSPAM_subsistence2000_log_rs    MapSPAM_subsistence_log_rs  0.9561629 #not in the same model
# 110     MapSPAM_subsistence_log_rs annual_mean_temp_resampled_rs  0.7127499 #not in the earthstat-based model
# 112 MapSPAM_subsistence2000_log_rs annual_mean_temp_resampled_rs  0.6720556 #not in the earthstat-based model
# 12      MapSPAM_subsistence_log_rs            Earthstat_yield_rs -0.6404308 #not in the same model
# 14  MapSPAM_subsistence2000_log_rs            Earthstat_yield_rs -0.6349351 #not in the same model
# 37  annual_precip_resampled_log_rs       BOKU_subsistence2000_rs  0.6235992
# 125            BOKU_subsistence_rs annual_precip_resampled_log_rs  0.5563783
# 10            MapSPAM_yield_log_rs             Earthstat_yield_rs  0.5554491
# 54      MapSPAM_subsistence_log_rs                 CropShannon_rs -0.4890631

#remove annual_precip_resampled_log_rs because of high correlation

############################################################
#                                                          #
####              Model selection                       ####
#                                                          #
############################################################

#convergence problems so I remove two of the subsistence yield interactions and annual_mean_temp_resampled_rs

inter_soybean_EarthstatBoku = c(#"poly(Earthstat_yield_rs,1):poly(BOKU_subsistence2000_rs,1)",
                                "poly(Earthstat_yield_rs,1):poly(per_nat_resampled_rs,1)", 
                                #"poly(Earthstat_yield_rs,1):LandUse",
                                "poly(Earthstat_yield_rs,1):biome2groups"#,
                                #"poly(per_nat_resampled_rs,1):LandUse"#, 
                                #"poly(per_nat_resampled_rs,1):biome2groups"#,
                                #"poly(per_nat_resampled_rs,1):poly(BOKU_subsistence2000_rs,1)"
)

SoyEarthstatBoku_select_RCAR<-GLMERSelect_weights(modelData = SoyModelDF_EarthstatBoku_RCAR,responseVar = "RCAR_55km",
                                             fitFamily = "gaussian",
                                             fixedFactors = c("LandUse", "biome2groups"),
                                             fixedTerms = list(Earthstat_yield_rs = 1, 
                                                               Earthstat_buffer3x3diff_rs = 1, 
                                                               BOKU_subsistence2000_rs = 1, 
                                                               CropShannon_rs = 1,
                                                               hum_occ_resampled_log_rs = 1,
                                                               per_nat_resampled_rs = 1, 
                                                               per_nat3x3_diff_rs = 1#,  
                                                               #annual_mean_temp_resampled_rs = 1#,
                                                               #annual_precip_resampled_log_rs = 1
                                             ),
                                             fixedInteractions = inter_soybean_EarthstatBoku, 
                                             randomStruct = "(1|SS)+(1|SSB)",
                                             verbose = TRUE,
                                             optimizer = "nlminbwrap", 
                                             maxIters = 2e6,
                                             wghts = "Earthstat_area_fraction_scaled")


saveRDS(SoyEarthstatBoku_select_RCAR, file = paste0(outDir, "SoyEarthstatBoku_select_RCAR.rds"))

#formula
SoyEarthstatBoku_RCARform <- SoyEarthstatBoku_select_RCAR[[4]]
SoyEarthstatMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = SoyEarthstatBoku_RCARform)
SoyMapSPAMMapSPAM_RCARform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                     x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                              x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = SoyEarthstatBoku_RCARform)))
SoyMapSPAMBoku_RCARform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_rs", x = SoyMapSPAMMapSPAM_RCARform)


#List of continuous effects for all the models
SoyContEffects_list <- ContEffectsList_func(formulas.ls = c(SoyEarthstatBoku_RCARform,
                                                            SoyEarthstatMapSPAM_RCARform,
                                                            SoyMapSPAMMapSPAM_RCARform,
                                                            SoyMapSPAMBoku_RCARform), 
                                            main_effect = c("Earthstat_yield_rs",
                                                            "Earthstat_yield_rs", 
                                                            "MapSPAM_yield_log_rs",
                                                            "MapSPAM_yield_log_rs"
                                            ))


#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- SoyContEffects_list[[1]]
SoyModelDF_EarthstatMapSPAM_RCAR <- SoyModelDF_EarthstatBoku_RCAR[complete.cases(SoyModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
SoyModelDF_MapSPAMMapSPAM_RCAR <- SoyModelDF_EarthstatBoku_RCAR[complete.cases(SoyModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
SoyModelDF_MapSPAMBoku_RCAR <- SoyModelDF_EarthstatBoku_RCAR[complete.cases(SoyModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]




############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################


#Run the estimate extraction function and save the data
SoyEstimates_RCAR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                            OrigFormulas =  list(SoyEarthstatBoku_RCARform,
                                                                 SoyEarthstatMapSPAM_RCARform,
                                                                 SoyMapSPAMMapSPAM_RCARform,
                                                                 SoyMapSPAMBoku_RCARform),                                          
                                            OrigDat = list(SoyModelDF_EarthstatBoku_RCAR, SoyModelDF_EarthstatMapSPAM_RCAR, SoyModelDF_MapSPAMMapSPAM_RCAR, SoyModelDF_MapSPAMBoku_RCAR),
                                          crop.name = "Soy", 
                                          contEffects_list = SoyContEffects_list,
                                          fam = "gaussian",
                                          logLink = "10",
                                          resp.var = "RCAR_55km",
                                          interval = c(1.5, 2),
                                          wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))

SoyEstimates_RCAR[[7]]

# Subsistence        Biome      Primary vegetation ES                Cropland ES   Primary vegetation MS             Cropland MS
# 1         Boku     Tropical 288.91% (268.24%, 310.49%) 288.91% (268.24%, 310.49%)  56.3% (54.88%, 57.73%)  56.3% (54.88%, 57.73%)
# 2         Boku Non-tropical -32.39% (-31.64%, -33.14%) -32.39% (-31.64%, -33.14%)  -7.2% (-7.24%, -7.17%)  -7.2% (-7.24%, -7.17%)
# 3         Boku R2CommonData                      0.145                      0.145                   0.217                   0.217
# 4         Boku          R2m                      0.352                      0.352                   0.225                   0.225
# 5         Boku          R2c                      0.949                      0.949                   0.926                   0.926
# 6      MapSPAM     Tropical 806.91% (939.66%, 689.62%) 806.91% (939.66%, 689.62%)  57.01% (55.33%, 58.7%)  57.01% (55.33%, 58.7%)
# 7      MapSPAM Non-tropical -40.56% (-39.06%, -42.05%) -40.56% (-39.06%, -42.05%) -6.77% (-5.32%, -8.21%) -6.77% (-5.32%, -8.21%)
# 8      MapSPAM R2CommonData                      0.131                      0.131                   0.217                   0.217
# 9      MapSPAM          R2m                      0.378                      0.378                   0.224                   0.224
# 10     MapSPAM          R2c                      0.959                      0.959                   0.925                   0.925

saveRDS(SoyEstimates_RCAR, file = paste0(outDir, "SoyEstimates_RCAR.rds"))



