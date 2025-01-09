#############################################################################
##############################################################################
###                                                                        ###
##############      ABUNDANCE MODELS - Rice               ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the abundance models for rice yield based on the Earthstat and MapSPAM data. 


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
source("00d_PlotDataGLMER_TMB0.R")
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

RiceModelDF_EarthstatBoku_Ab <- data_prep.func(resp_variable="Log_total_abundance",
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

hist(RiceModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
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
# hist(RiceModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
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
table(RiceModelDF_EarthstatBoku_Ab$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_Ab$annual_precip_resampled_log <- log(RiceModelDF_EarthstatBoku_Ab$annual_precip_resampled)

table(RiceModelDF_EarthstatBoku_Ab$Earthstat_yield == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_Ab$Earthstat_yield_log <- log(RiceModelDF_EarthstatBoku_Ab$Earthstat_yield)

table(RiceModelDF_EarthstatBoku_Ab$MapSPAM_subsistence == 0) #0s present so I need to add a constant to the current values
RiceModelDF_EarthstatBoku_Ab$MapSPAM_subsistence_log <- log(RiceModelDF_EarthstatBoku_Ab$MapSPAM_subsistence + 0.01)

table(RiceModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
RiceModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000_log <- log(RiceModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 + 0.01)

table(RiceModelDF_EarthstatBoku_Ab$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_Ab$MapSPAM_yield_log <- log(RiceModelDF_EarthstatBoku_Ab$MapSPAM_yield)

#tail on the left. I subtract x from 1.01*max(x)
table(RiceModelDF_EarthstatBoku_Ab$hum_occ_resampled == 0) #0s present 
RiceModelDF_EarthstatBoku_Ab$hum_occ_resampled_log <- log(2005 - RiceModelDF_EarthstatBoku_Ab$hum_occ_resampled)

table(RiceModelDF_EarthstatBoku_Ab$annual_mean_temp_resampled == 0) 
RiceModelDF_EarthstatBoku_Ab$annual_mean_temp_resampled_log <- log(30 - RiceModelDF_EarthstatBoku_Ab$annual_mean_temp_resampled)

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
           #variables used in robustness check models
           "MapSPAM_yield_log",
           "MapSPAM_buffer3x3diff",
           "MapSPAM_subsistence_log",
           "BOKU_subsistence",
           "MapSPAM_subsistence2000_log"
           )) {
  RiceModelDF_EarthstatBoku_Ab[,paste0(v, "_rs")] <- StdCenterPredictor(RiceModelDF_EarthstatBoku_Ab[,v])
}

#check correlations between variables
RiceModelDF_EarthstatBoku_Ab_cor <-check_corr.func(data = RiceModelDF_EarthstatBoku_Ab, variables = c("Earthstat_yield_log_rs",
                                                                                                      "Earthstat_buffer3x3diff_rs", 
                                                                                                      "BOKU_subsistence2000_rs",
                                                                                                      "CropShannon_rs", 
                                                                                                      "hum_occ_resampled_log_rs", 
                                                                                                      "per_nat_resampled_rs", 
                                                                                                      "per_nat3x3_diff_rs",
                                                                                                      "annual_mean_temp_resampled_log_rs", 
                                                                                                      "annual_precip_resampled_log_rs",
                                                                                                      #variables used in robustness check models
                                                                                                      "MapSPAM_yield_log_rs",
                                                                                                      "MapSPAM_buffer3x3diff_rs",
                                                                                                      "MapSPAM_subsistence_log_rs",
                                                                                                      "BOKU_subsistence_rs",
                                                                                                      "MapSPAM_subsistence2000_log_rs"
), 
                                                   viz = 7)

# variable1                         variable2  cor_value
# 41             BOKU_subsistence_rs           BOKU_subsistence2000_rs  0.9768027 #not in the same model
# 79  annual_precip_resampled_log_rs              per_nat_resampled_rs  0.7840469 
# 168 MapSPAM_subsistence2000_log_rs        MapSPAM_subsistence_log_rs  0.6340627 #not in the same model
# 110     MapSPAM_subsistence_log_rs annual_mean_temp_resampled_log_rs -0.6153990 #not in the earthstat-based model
# 138     MapSPAM_subsistence_log_rs              MapSPAM_yield_log_rs -0.5392748
# 10            MapSPAM_yield_log_rs            Earthstat_yield_log_rs  0.5231973
# 62            per_nat_resampled_rs          hum_occ_resampled_log_rs  0.5059638


#annual_precip_resampled_log_rs removed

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

RiceEarthstatBoku_select_Ab<-GLMERSelect_weights(modelData = RiceModelDF_EarthstatBoku_Ab,responseVar = "Log_total_abundance",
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


saveRDS(RiceEarthstatBoku_select_Ab, file = paste0(outDir, "RiceEarthstatBoku_select_Ab.rds"))

#formula
RiceEarthstatBoku_Abform <- RiceEarthstatBoku_select_Ab[[4]]

RiceEarthstatMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = RiceEarthstatBoku_Abform)
RiceMapSPAMMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                   x = gsub(pattern = "Earthstat_yield_log_rs", replacement = "MapSPAM_yield_log_rs", 
                                            x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = RiceEarthstatBoku_Abform)))
RiceMapSPAMBoku_Abform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_rs", x = RiceMapSPAMMapSPAM_Abform)


#List of continuous effects for all the models
RiceContEffects_list <- ContEffectsList_func(formulas.ls = c(RiceEarthstatBoku_Abform,
                                                             RiceEarthstatMapSPAM_Abform,
                                                             RiceMapSPAMMapSPAM_Abform,
                                                             RiceMapSPAMBoku_Abform), 
                                             main_effect = c("Earthstat_yield_log_rs",
                                                             "Earthstat_yield_log_rs", 
                                                             "MapSPAM_yield_log_rs",
                                                             "MapSPAM_yield_log_rs"
                                             ))



#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- RiceContEffects_list[[1]]
RiceModelDF_EarthstatMapSPAM_Ab <- RiceModelDF_EarthstatBoku_Ab[complete.cases(RiceModelDF_EarthstatBoku_Ab[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
RiceModelDF_MapSPAMMapSPAM_Ab <- RiceModelDF_EarthstatBoku_Ab[complete.cases(RiceModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
RiceModelDF_MapSPAMBoku_Ab <- RiceModelDF_EarthstatBoku_Ab[complete.cases(RiceModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################

#Run the estimate extraction function and save the data
RiceEstimates_Ab <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                         OrigFormulas = list(RiceEarthstatBoku_Abform,
                                                             RiceEarthstatMapSPAM_Abform,
                                                             RiceMapSPAMMapSPAM_Abform,
                                                             RiceMapSPAMBoku_Abform),
                                         OrigDat = list(RiceModelDF_EarthstatBoku_Ab, RiceModelDF_EarthstatMapSPAM_Ab, RiceModelDF_MapSPAMMapSPAM_Ab, RiceModelDF_MapSPAMBoku_Ab),
                                         crop.name = "Rice", 
                                         contEffects_list = RiceContEffects_list,
                                         fam = "gaussian",
                                         logLink = "e",
                                         resp.var = "Log_total_abundance",
                                         interval = c(3, 4),
                                         wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))

RiceEstimates_Ab[[7]]

# Subsistence        Biome    Primary vegetation ES               Cropland ES     Primary vegetation MS           Cropland MS
# 1         Boku     Tropical     8.2% (4.87%, 11.63%)    11.74% (8.89%, 14.67%)   -7.53% (-9.54%, -5.48%)   6.39% (4.5%, 8.32%)
# 2         Boku Non-tropical -14.18% (-8.7%, -19.32%) -11.36% (-3.19%, -18.85%) -12.34% (-10.97%, -13.7%) 0.86% (3.64%, -1.85%)
# 3         Boku R2CommonData                    0.076                     0.076                     0.081                 0.081
# 4         Boku          R2m                    0.233                     0.233                     0.204                 0.204
# 5         Boku          R2c                    0.673                     0.673                     0.676                 0.676
# 6      MapSPAM     Tropical      5.2% (1.85%, 8.66%)      5.96% (3.64%, 8.34%)   -7.74% (-9.81%, -5.61%)  6.76% (5.33%, 8.21%)
# 7      MapSPAM Non-tropical -8.59% (-3.57%, -13.35%)   -7.93% (0.34%, -15.52%)   -8.19% (-6.96%, -9.41%)  6.24% (9.41%, 3.16%)
# 8      MapSPAM R2CommonData                    0.075                     0.075                     0.083                 0.083
# 9      MapSPAM          R2m                    0.241                     0.241                     0.204                 0.204
# 10     MapSPAM          R2c                    0.661                     0.661                     0.661                 0.661

saveRDS(RiceEstimates_Ab, file = paste0(outDir, "RiceEstimates_Ab.rds"))


