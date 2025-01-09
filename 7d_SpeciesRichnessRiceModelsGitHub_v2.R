##############################################################################
##############################################################################
###                                                                        ###
##############      SPECIES RICHNESS MODELS - Rice         ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the species richness models for rice yield based on the Earthstat and MapSPAM data. 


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

RiceModelDF_EarthstatBoku_SR <- data_prep.func(resp_variable="Species_richness",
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

hist(RiceModelDF_EarthstatBoku_SR[,c("Earthstat_yield",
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
# hist(RiceModelDF_EarthstatBoku_SR[,c("Earthstat_yield",
#                                      "Earthstat_buffer3x3diff", 
#                                      "BOKU_subsistence",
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
# 
# dev.off()

#log transform those ones that need transforming - precipitation, annual_mean_temperature, human occupation and hum_occ_resampled in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(RiceModelDF_EarthstatBoku_SR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_SR$annual_precip_resampled_log <- log(RiceModelDF_EarthstatBoku_SR$annual_precip_resampled)

table(RiceModelDF_EarthstatBoku_SR$Earthstat_yield == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_SR$Earthstat_yield_log <- log(RiceModelDF_EarthstatBoku_SR$Earthstat_yield)

table(RiceModelDF_EarthstatBoku_SR$MapSPAM_subsistence == 0) #0s present so I need to add a constant to the current values
RiceModelDF_EarthstatBoku_SR$MapSPAM_subsistence_log <- log(RiceModelDF_EarthstatBoku_SR$MapSPAM_subsistence + 0.01)

table(RiceModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
RiceModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000_log <- log(RiceModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 + 0.01)

table(RiceModelDF_EarthstatBoku_SR$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
RiceModelDF_EarthstatBoku_SR$MapSPAM_yield_log <- log(RiceModelDF_EarthstatBoku_SR$MapSPAM_yield)


#tail on the left. I subtract x from 1.01*max(x)
table(RiceModelDF_EarthstatBoku_SR$hum_occ_resampled == 0) #0s present 
RiceModelDF_EarthstatBoku_SR$hum_occ_resampled_log <- log(2005 - RiceModelDF_EarthstatBoku_SR$hum_occ_resampled)

table(RiceModelDF_EarthstatBoku_SR$annual_mean_temp_resampled == 0) #0s not present. tail on the left. 
RiceModelDF_EarthstatBoku_SR$annual_mean_temp_resampled_log <- log(30 - RiceModelDF_EarthstatBoku_SR$annual_mean_temp_resampled)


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
  RiceModelDF_EarthstatBoku_SR[,paste0(v, "_rs")] <- StdCenterPredictor(RiceModelDF_EarthstatBoku_SR[,v])
}

#check correlations between variables
RiceModelDF_EarthstatBoku_SR_cor <-check_corr.func(data = RiceModelDF_EarthstatBoku_SR, variables = c("Earthstat_yield_log_rs",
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
                                                                                                      "MapSPAM_subsistence2000_log_rs"), 
                                                    viz = 5)

# variable1                         variable2 cor_value
# 41             BOKU_subsistence_rs           BOKU_subsistence2000_rs 0.9774207  #not in the same model
# 79  annual_precip_resampled_log_rs              per_nat_resampled_rs 0.7964890
# 168 MapSPAM_subsistence2000_log_rs        MapSPAM_subsistence_log_rs 0.6205123  #not included in the same model
# 10            MapSPAM_yield_log_rs            Earthstat_yield_log_rs 0.5829727
# 108           MapSPAM_yield_log_rs annual_mean_temp_resampled_log_rs 0.5054077

write.csv(RiceModelDF_EarthstatBoku_SR, file = paste0(outDir, "RiceModelDF_EarthstatBoku_SR.csv"))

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

RiceEarthstatBoku_select_SR<-GLMERSelect_weights(modelData = RiceModelDF_EarthstatBoku_SR,responseVar = "Species_richness",
                                               fitFamily = "poisson",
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
                                               randomStruct = "(1|SS)+(1|SSB)+(1|SSBS)",
                                               verbose = TRUE,
                                               optimizer = "nlminbwrap", 
                                               maxIters = 2e6,
                                               wghts = "Earthstat_area_fraction_scaled")


saveRDS(RiceEarthstatBoku_select_SR, file = paste0(outDir, "RiceEarthstatBoku_select_SR.rds"))
#RiceEarthstatBoku_select_SR<-readRDS(paste0(outDir, "RiceEarthstatBoku_select_SR.rds"))

simOutput <- simulateResiduals(RiceEarthstatBoku_select_SR[[1]])
plot(simOutput)

#Negative binomial
RiceEarthstatBoku_SRform_nBinom <- gsub(x = RiceEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)
RiceEarthstatBoku_SR_nBinom <- glmmTMB(formula(RiceEarthstatBoku_SRform_nBinom), 
                                        data = RiceModelDF_EarthstatBoku_SR, 
                                        weights = Earthstat_area_fraction_scaled, 
                                        family = nbinom1)

simOutput <- simulateResiduals(RiceEarthstatBoku_SR_nBinom)
plot(simOutput)
#no major difference in the residual pattern

####  Formulas for all combinations of yield/susistence yield ####
RiceEarthstatBoku_SRform <- RiceEarthstatBoku_select_SR[[4]]

RiceEarthstatMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = RiceEarthstatBoku_SRform)
RiceMapSPAMMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                   x = gsub(pattern = "Earthstat_yield_log_rs", replacement = "MapSPAM_yield_log_rs", 
                                            x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = RiceEarthstatBoku_SRform)))
RiceMapSPAMBoku_SRform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_rs", x = RiceMapSPAMMapSPAM_SRform)

#List of continuous effects for all the models
RiceContEffects_list <- ContEffectsList_func(formulas.ls = c(RiceEarthstatBoku_SRform,
                                                             RiceEarthstatMapSPAM_SRform,
                                                             RiceMapSPAMMapSPAM_SRform,
                                                             RiceMapSPAMBoku_SRform),
                                             main_effect = c("Earthstat_yield_log_rs",
                                                             "Earthstat_yield_log_rs",
                                                             "MapSPAM_yield_log_rs",
                                                             "MapSPAM_yield_log_rs")
)


####  Datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence  ####
covar <- RiceContEffects_list[[1]]
RiceModelDF_EarthstatMapSPAM_SR <- RiceModelDF_EarthstatBoku_SR[complete.cases(RiceModelDF_EarthstatBoku_SR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
RiceModelDF_MapSPAMMapSPAM_SR <- RiceModelDF_EarthstatBoku_SR[complete.cases(RiceModelDF_EarthstatBoku_SR[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
RiceModelDF_MapSPAMBoku_SR <- RiceModelDF_EarthstatBoku_SR[complete.cases(RiceModelDF_EarthstatBoku_SR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################



#Run the estimate extraction function and save the data
RiceEstimates_SR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                            OrigFormulas = list(RiceEarthstatBoku_SRform ,RiceEarthstatMapSPAM_SRform ,RiceMapSPAMMapSPAM_SRform, RiceMapSPAMBoku_SRform),
                                            OrigDat = list(RiceModelDF_EarthstatBoku_SR, RiceModelDF_EarthstatMapSPAM_SR, RiceModelDF_MapSPAMMapSPAM_SR, RiceModelDF_MapSPAMBoku_SR),
                                            crop.name = "rice", 
                                            contEffects_list = RiceContEffects_list,
                                            fam = "poisson",
                                            logLink = "e",
                                            resp.var = "Species_richness",
                                            interval = c(3, 4),
                                            wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled"))

RiceEstimates_SR[[7]]

# Subsistence        Biome   Primary vegetation ES             Cropland ES   Primary vegetation MS             Cropland MS
# 1         Boku     Tropical  -0.32% (-1.38%, 0.75%)  -0.32% (-1.38%, 0.75%)  -4.36% (-4.82%, -3.9%)  -4.36% (-4.82%, -3.9%)
# 2         Boku Non-tropical  -0.32% (-1.38%, 0.75%)  -0.32% (-1.38%, 0.75%)  -4.36% (-4.82%, -3.9%)  -4.36% (-4.82%, -3.9%)
# 3         Boku R2CommonData                   0.052                   0.052                   0.022                   0.022
# 4         Boku          R2m                   0.048                   0.048                   0.042                   0.042
# 5         Boku          R2c                    0.98                    0.98                   0.976                   0.976
# 6      MapSPAM     Tropical -4.66% (-6.13%, -3.16%) -4.66% (-6.13%, -3.16%) -4.53% (-4.96%, -4.09%) -4.53% (-4.96%, -4.09%)
# 7      MapSPAM Non-tropical -4.66% (-6.13%, -3.16%) -4.66% (-6.13%, -3.16%) -4.53% (-4.96%, -4.09%) -4.53% (-4.96%, -4.09%)
# 8      MapSPAM R2CommonData                   0.093                   0.093                   0.038                   0.038
# 9      MapSPAM          R2m                   0.063                   0.063                   0.026                   0.026
# 10     MapSPAM          R2c                   0.977                   0.977                   0.976                   0.976

saveRDS(RiceEstimates_SR, file = paste0(outDir, "RiceEstimates_SR.rds"))

############################################################
############################################################
#                                                          #
####                Negative binomial model             ####
#                                                          #
############################################################
############################################################
#List of continuous effects for all the models
RiceEarthstatBoku_SRform_nBinom <- gsub(x = RiceEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)


# RiceContEffects_list <- ContEffectsList_func(formulas.ls = c(RiceEarthstatBoku_SRform_nBinom),
#                                               main_effect = c("Earthstat_yield_rs")
# )

#Run the estimate extraction function and save the data
RiceEstimates_SR_NBinom <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku"), 
                                                   OrigFormulas = list(RiceEarthstatBoku_SRform_nBinom),
                                                   OrigDat = list(RiceModelDF_EarthstatBoku_SR),
                                                   crop.name = "Rice", 
                                                   contEffects_list = RiceContEffects_list,
                                                   fam = "nbinom1",
                                                   logLink = "e",
                                                   resp.var = "Species_richness",
                                                   interval = c(3, 4), 
                                                   wgts = c("Earthstat_area_fraction_scaled"))

RiceEstimates_SR_NBinom[[7]]

# Biome  Primary vegetation ES            Cropland ES
# 1     Tropical -3.19% (-4.08%, -2.3%) -3.19% (-4.08%, -2.3%)
# 2 Non-tropical -3.19% (-4.08%, -2.3%) -3.19% (-4.08%, -2.3%)
# 3 R2CommonData                  0.032                  0.032
# 4          R2m                  0.033                  0.033
# 5          R2c                  0.955                  0.955

saveRDS(RiceEstimates_SR_NBinom, file = paste0(outDir, "RiceEstimates_SR_NBinom.rds"))

