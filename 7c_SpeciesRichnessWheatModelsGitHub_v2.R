##############################################################################
##############################################################################
###                                                                        ###
##############      SPECIES RICHNESS MODELS - Wheat       ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the species richness models for wheat yield based on the Earthstat and MapSPAM data. 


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


WheatModelDF_EarthstatBoku_SR <- data_prep.func(resp_variable="Species_richness",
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

hist(WheatModelDF_EarthstatBoku_SR[,c("Earthstat_yield",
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

# pdf(file = paste0(outDir, "wheat_ES_v_distr.pdf"))
# 
# 
# par(mfrow = c(3,5))
# 
# hist(WheatModelDF_EarthstatBoku_SR[,c("Earthstat_yield",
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

#log transform those ones that need transforming - precipitation, human occupation, BOKU_subsistence in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(WheatModelDF_EarthstatBoku_SR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_SR$annual_precip_resampled_log <- log(WheatModelDF_EarthstatBoku_SR$annual_precip_resampled)

table(WheatModelDF_EarthstatBoku_SR$MapSPAM_subsistence == 0) #0s so I need to add a constant to the current values
WheatModelDF_EarthstatBoku_SR$MapSPAM_subsistence_log <- log(WheatModelDF_EarthstatBoku_SR$MapSPAM_subsistence + 0.01)

table(WheatModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 == 0) #0s so I need to add a constant to the current values
WheatModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000_log <- log(WheatModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 + 0.01)

table(WheatModelDF_EarthstatBoku_SR$BOKU_subsistence == 0) #no 0s 
#However, when doing the simulation, cells that were not included in the modelling due to their data quality, are included in the simulation.
#To maintain consistency in the data, I will add here 0.01 to the sbusistence yield too. 
WheatModelDF_EarthstatBoku_SR$BOKU_subsistence_log <- log(WheatModelDF_EarthstatBoku_SR$BOKU_subsistence + 0.01)

table(WheatModelDF_EarthstatBoku_SR$BOKU_subsistence2000 == 0) #no 0s 
#same reason as above, I add 0.01
WheatModelDF_EarthstatBoku_SR$BOKU_subsistence2000_log <- log(WheatModelDF_EarthstatBoku_SR$BOKU_subsistence2000 + 0.01)

table(WheatModelDF_EarthstatBoku_SR$MapSPAM_yield == 0) #no 0s 
WheatModelDF_EarthstatBoku_SR$MapSPAM_yield_log <- log(WheatModelDF_EarthstatBoku_SR$MapSPAM_yield)


#tail on the left. I subtract x from 1.01*max(x)
table(WheatModelDF_EarthstatBoku_SR$hum_occ_resampled == 0) #0s present 
WheatModelDF_EarthstatBoku_SR$hum_occ_resampled_log <- log(2005 - WheatModelDF_EarthstatBoku_SR$hum_occ_resampled)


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
  WheatModelDF_EarthstatBoku_SR[,paste0(v, "_rs")] <- StdCenterPredictor(WheatModelDF_EarthstatBoku_SR[,v])
}

#check correlations between variables
WheatModelDF_EarthstatBoku_SR_cor <-check_corr.func(data = WheatModelDF_EarthstatBoku_SR, variables = c("Earthstat_yield_rs",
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

# variable1                   variable2  cor_value
# 41         BOKU_subsistence_log_rs BOKU_subsistence2000_log_rs  0.9696293 #not in the same model
# 168 MapSPAM_subsistence2000_log_rs  MapSPAM_subsistence_log_rs  0.9385890 #not in the same model
# 10            MapSPAM_yield_log_rs          Earthstat_yield_rs  0.7607815`#not in the same model`
# 62            per_nat_resampled_rs    hum_occ_resampled_log_rs  0.5701156
# 70  MapSPAM_subsistence2000_log_rs    hum_occ_resampled_log_rs -0.4541695
# 79  annual_precip_resampled_log_rs        per_nat_resampled_rs  0.4160984
# 56  MapSPAM_subsistence2000_log_rs              CropShannon_rs -0.4092779

write.csv(WheatModelDF_EarthstatBoku_SR, file = paste0(outDir, "WheatModelDF_EarthstatBoku_SR.csv"))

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

WheatEarthstatBoku_select_SR<-GLMERSelect_weights(modelData = WheatModelDF_EarthstatBoku_SR,responseVar = "Species_richness",
                                             fitFamily = "poisson",
                                             fixedFactors = c("LandUse", "biome2groups"),
                                             fixedTerms = list(Earthstat_yield_rs = 1, 
                                                               Earthstat_buffer3x3diff_rs = 1, 
                                                               BOKU_subsistence2000_log_rs = 1, 
                                                               CropShannon_rs = 1,
                                                               hum_occ_resampled_log_rs = 1,
                                                               per_nat_resampled_rs = 1, 
                                                               per_nat3x3_diff_rs = 1,  
                                                               annual_mean_temp_resampled_rs = 1,
                                                               annual_precip_resampled_log_rs = 1
                                             ),
                                             fixedInteractions = inter_wheat_EarthstatBoku, 
                                             randomStruct = "(1|SS)+(1|SSB)+(1|SSBS)",
                                             verbose = TRUE,
                                             optimizer = "nlminbwrap", 
                                             maxIters = 2e6,
                                             wghts = "Earthstat_area_fraction_scaled")


saveRDS(WheatEarthstatBoku_select_SR, file = paste0(outDir, "WheatEarthstatBoku_select_SR.rds"))
#WheatEarthstatBoku_select_SR<-readRDS(paste0(outDir, "WheatEarthstatBoku_select_SR.rds"))

simOutput <- simulateResiduals(WheatEarthstatBoku_select_SR[[1]])
plot(simOutput)

#Negative binomial
WheatEarthstatBoku_SRform_nBinom <- gsub(x = WheatEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)
WheatEarthstatBoku_SR_nBinom <- glmmTMB(formula(WheatEarthstatBoku_SRform_nBinom), 
                                        data = WheatModelDF_EarthstatBoku_SR, 
                                        weights = Earthstat_area_fraction_scaled, 
                                        family = nbinom1)

simOutput <- simulateResiduals(WheatEarthstatBoku_SR_nBinom)
plot(simOutput)
#no major difference in the residual pattern

####  Formulas for all combinations of yield/susistence yield ####
WheatEarthstatBoku_SRform <- WheatEarthstatBoku_select_SR[[4]]

WheatEarthstatMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = WheatEarthstatBoku_SRform)
WheatMapSPAMMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                   x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                            x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = WheatEarthstatBoku_SRform)))
WheatMapSPAMBoku_SRform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_log_rs", x = WheatMapSPAMMapSPAM_SRform)

#List of continuous effects for all the models
WheatContEffects_list <- ContEffectsList_func(formulas.ls = c(WheatEarthstatBoku_SRform,
                                                              WheatEarthstatMapSPAM_SRform,
                                                              WheatMapSPAMMapSPAM_SRform,
                                                              WheatMapSPAMBoku_SRform),
                                              main_effect = c("Earthstat_yield_rs",
                                                              "Earthstat_yield_rs",
                                                              "MapSPAM_yield_log_rs",
                                                              "MapSPAM_yield_log_rs")
)



####  Datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence  ####
covar <- WheatContEffects_list[[1]]
WheatModelDF_EarthstatMapSPAM_SR <- WheatModelDF_EarthstatBoku_SR[complete.cases(WheatModelDF_EarthstatBoku_SR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
WheatModelDF_MapSPAMMapSPAM_SR <- WheatModelDF_EarthstatBoku_SR[complete.cases(WheatModelDF_EarthstatBoku_SR[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
WheatModelDF_MapSPAMBoku_SR <- WheatModelDF_EarthstatBoku_SR[complete.cases(WheatModelDF_EarthstatBoku_SR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]




############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################


#Run the estimate extraction function and save the data
WheatEstimates_SR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                            OrigFormulas = list(WheatEarthstatBoku_SRform ,WheatEarthstatMapSPAM_SRform ,WheatMapSPAMMapSPAM_SRform, WheatMapSPAMBoku_SRform),
                                            OrigDat = list(WheatModelDF_EarthstatBoku_SR, WheatModelDF_EarthstatMapSPAM_SR, WheatModelDF_MapSPAMMapSPAM_SR, WheatModelDF_MapSPAMBoku_SR),
                                            crop.name = "Wheat", 
                                            contEffects_list = WheatContEffects_list,
                                            fam = "poisson",
                                            logLink = "e",
                                            resp.var = "Species_richness",
                                            interval = c(3, 4),
                                            wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))

WheatEstimates_SR[[7]]

# Subsistence        Biome      Primary vegetation ES          Cropland ES   Primary vegetation MS            Cropland MS
# 1         Boku     Tropical  -16.4% (-17.25%, -15.53%) 0.96% (0.24%, 1.69%) -1.22% (-1.69%, -0.75%) -0.23% (-0.48%, 0.02%)
# 2         Boku Non-tropical  -16.4% (-17.25%, -15.53%) 0.96% (0.24%, 1.69%) -1.22% (-1.69%, -0.75%) -0.23% (-0.48%, 0.02%)
# 3         Boku R2CommonData                      0.058                0.058                   0.042                  0.042
# 4         Boku          R2m                      0.079                0.079                   0.087                  0.087
# 5         Boku          R2c                      0.979                0.979                   0.982                  0.982
# 6      MapSPAM     Tropical -15.85% (-16.77%, -14.92%)  1.1% (0.39%, 1.82%) -1.22% (-1.69%, -0.75%) -0.23% (-0.48%, 0.02%)
# 7      MapSPAM Non-tropical -15.85% (-16.77%, -14.92%)  1.1% (0.39%, 1.82%) -1.22% (-1.69%, -0.75%) -0.23% (-0.48%, 0.02%)
# 8      MapSPAM R2CommonData                      0.053                0.053                   0.042                  0.042
# 9      MapSPAM          R2m                      0.078                0.078                   0.087                  0.087
# 10     MapSPAM          R2c                       0.98                 0.98                   0.982                  0.982


saveRDS(WheatEstimates_SR, file = paste0(outDir, "WheatEstimates_SR.rds"))

############################################################
############################################################
#                                                          #
####                Negative binomial model             ####
#                                                          #
############################################################
############################################################
#List of continuous effects for all the models
WheatEarthstatBoku_SRform_nBinom <- gsub(x = WheatEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)


# WheatContEffects_list <- ContEffectsList_func(formulas.ls = c(WheatEarthstatBoku_SRform_nBinom),
#                                               main_effect = c("Earthstat_yield_rs")
# )

#Run the estimate extraction function and save the data
WheatEstimates_SR_NBinom <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku"), 
                                                   OrigFormulas = list(WheatEarthstatBoku_SRform_nBinom),
                                                   OrigDat = list(WheatModelDF_EarthstatBoku_SR),
                                                   crop.name = "Wheat", 
                                                   contEffects_list = WheatContEffects_list,
                                                   fam = "nbinom1",
                                                   logLink = "e",
                                                   resp.var = "Species_richness",
                                                   interval = c(3, 4), 
                                                   wgts = c("Earthstat_area_fraction_scaled"))

WheatEstimates_SR_NBinom[[7]]

# Biome      Primary vegetation ES             Cropland ES
# 1     Tropical -17.01% (-17.94%, -16.06%) -2.16% (-2.81%, -1.52%)
# 2 Non-tropical -17.01% (-17.94%, -16.06%) -2.16% (-2.81%, -1.52%)
# 3 R2CommonData                      0.062                   0.062
# 4          R2m                      0.081                   0.081
# 5          R2c                      0.947                   0.947

saveRDS(WheatEstimates_SR_NBinom, file = paste0(outDir, "WheatEstimates_SR_NBinom.rds"))



