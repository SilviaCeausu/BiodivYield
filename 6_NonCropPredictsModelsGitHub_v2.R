############################################
####           NON-CROP MODELS          ####
############################################


#This script runs the model selection for the land conversion model based on the EarthStat data

dataDir <- "5_ModelDataframes/"

outDir <- "6_Non-cropModelOutputs/"

if(!dir.exists(outDir)) dir.create(outDir)


#Packages
library(predictsFunctions)
library(StatisticalModels)
library(glmmTMB)
options("rgdal_show_exportToProj4_warnings"="none") 

#run my functions
source("00a_Functions.R")
source("00b_GLMERSelect_TMB.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))

######################
######################
######################
#SPECIES RICHNESS MODEL
NonCropModelDF_SR<-data_prep.func(resp_variable = "Species_richness", #"Species_richness", "Log_total_abundance", "RCAR_55km"
                                      cropName = "non-crop",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                      variables = c("biome2groups", 
                                                    "annual_mean_temp_reproj", 
                                                    "annual_precip_reproj",
                                                    "hum_occ_reproj"),
                                      data_location = "5_ModelDataframes/NonCropModelDF.csv",
                                      model_type = "non-crop"  #"MapSPAM", "Earthstat", "non-crop"
                                  ) 


#check variable distributions 
par(mfrow = c(1,3))

hist(NonCropModelDF_SR[,c("annual_mean_temp_reproj", 
                          "annual_precip_reproj",
                          "hum_occ_reproj" 
)])

#and if we want to save the histograms:

# pdf(file = paste0(outDir, "variable_distr.pdf"))
# par(mfrow = c(1,2))
# 
# hist(NonCropModelDF_SR[,c("annual_mean_temp_reproj", 
#                           "annual_precip_reproj" 
# )])
# 
# dev.off()

#log transform those ones that need transforming - precipitation in this case
NonCropModelDF_SR$annual_precip_reproj_log <- log(NonCropModelDF_SR$annual_precip_reproj)

#tail on the left. I subtract x from 1.01*max(x)
table(NonCropModelDF_SR$hum_occ_reproj == 0) #0s present 
NonCropModelDF_SR$hum_occ_reproj_log <- log(2005 - NonCropModelDF_SR$hum_occ_reproj)


#centre variables

NonCropModelDF_SR$annual_mean_temp_std <- StdCenterPredictor(NonCropModelDF_SR$annual_mean_temp_reproj)
NonCropModelDF_SR$annual_precip_log_std <- StdCenterPredictor(NonCropModelDF_SR$annual_precip_reproj_log)
NonCropModelDF_SR$hum_occ_reproj_log_std <- StdCenterPredictor(NonCropModelDF_SR$hum_occ_reproj_log)

#check correlations between variables
NonCropModelDF_SR_cor <-check_corr.func(data = NonCropModelDF_SR, variables = c("annual_mean_temp_std", 
                                                                                "annual_precip_log_std",
                                                                                "hum_occ_reproj_log_std"
), 
viz = 3)

# variable1             variable2  cor_value
# 2  annual_precip_log_std  annual_mean_temp_std  0.5114036
# 6 hum_occ_reproj_log_std annual_precip_log_std  0.1778990
# 3 hum_occ_reproj_log_std  annual_mean_temp_std -0.1555779

saveRDS(NonCropModelDF_SR, file = paste0(outDir, "NonCropModelDF_SR.rds"))

inter_NonCrop <- c("PrimVegAgrCateg:poly(hum_occ_reproj_log_std,1)",
                   "PrimVegAgrCateg:biome2groups")

#model selection
LandscapeCategM_SR<-GLMERSelect_TMB(modelData = NonCropModelDF_SR,
                                responseVar = "Species_richness",
                                         fitFamily = "poisson",
                                         fixedFactors = c("PrimVegAgrCateg", "biome2groups"),
                                         fixedTerms = list(annual_mean_temp_std = 1, 
                                                           annual_precip_log_std = 1,
                                                           hum_occ_reproj_log_std = 1),
                                fixedInteractions = inter_NonCrop,
                                randomStruct = "(1|SS)+(1|SSB)+(1|SSBS)",
                                verbose = TRUE,
                                optimizer = "nlminbwrap", 
                               maxIters = 2e8) 

saveRDS(LandscapeCategM_SR, paste0(outDir, "LandscapeCategM_SR.rds"))
#LandscapeCategM_SR <- readRDS(paste0(outDir, "LandscapeCategM_SR.rds"))


######################
######################
######################
#ABUNDANCE MODEL
#prepare the data
NonCropModelDF_Ab<-data_prep.func(resp_variable = "Log_total_abundance", #"Species richness", "Total abundance", "Community weighted mean"
                                  crop = "non-crop",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                  variables = c("biome2groups", 
                                                "annual_mean_temp_reproj", 
                                                "annual_precip_reproj",
                                                "hum_occ_reproj"),
                                  data_location = "5_ModelDataframes/NonCropModelDF.csv",
                                  model_type = "non-crop") #"MapSPAM", "Earthstat", "non-crop"

#log transform those ones that need transforming - precipitation in this case
NonCropModelDF_Ab$annual_precip_reproj_log <- log(NonCropModelDF_Ab$annual_precip_reproj)

#tail on the left. I subtract x from 1.01*max(x)
table(NonCropModelDF_Ab$hum_occ_reproj == 0) #0s present 
NonCropModelDF_Ab$hum_occ_reproj_log <- log(2005 - NonCropModelDF_Ab$hum_occ_reproj)

#centre variables

NonCropModelDF_Ab$annual_mean_temp_std <- StdCenterPredictor(NonCropModelDF_Ab$annual_mean_temp_reproj)
NonCropModelDF_Ab$annual_precip_log_std <- StdCenterPredictor(NonCropModelDF_Ab$annual_precip_reproj_log)
NonCropModelDF_Ab$hum_occ_reproj_log_std <- StdCenterPredictor(NonCropModelDF_Ab$hum_occ_reproj_log)

#check correlations between variables
NonCropModelDF_Ab_cor <-check_corr.func(data = NonCropModelDF_Ab, variables = c("annual_mean_temp_std", 
                                                                                "annual_precip_log_std",
                                                                                "hum_occ_reproj_log_std"
), 
viz = 3)

# variable1             variable2   cor_value
# 2  annual_precip_log_std  annual_mean_temp_std  0.52333172
# 6 hum_occ_reproj_log_std annual_precip_log_std  0.19211399
# 3 hum_occ_reproj_log_std  annual_mean_temp_std -0.05110673

saveRDS(NonCropModelDF_Ab, file = paste0(outDir, "NonCropModelDF_Ab.rds"))

LandscapeCategM_Ab<-GLMERSelect_TMB(modelData = NonCropModelDF_Ab,
                                responseVar = "Log_total_abundance",
                                fitFamily = "gaussian",
                                fixedFactors = c("PrimVegAgrCateg", "biome2groups"),
                                fixedTerms = list(annual_mean_temp_std = 1, 
                                                  annual_precip_log_std = 1, 
                                                  hum_occ_reproj_log_std = 1),
                                fixedInteractions = inter_NonCrop,
                                randomStruct = "(1|SS)+(1|SSB)",
                                verbose = TRUE,
                                optimizer = "nlminbwrap", 
                                maxIters = 2e6) 

saveRDS(LandscapeCategM_Ab, paste0(outDir, "LandscapeCategM_Ab.rds"))
#LandscapeCategM_Ab <- readRDS(paste0(outDir, "LandscapeCategM_Ab.rds"))

#RCAR MODEL
#prepare the data
NonCropModelDF_RCAR<-data_prep.func(resp_variable = "RCAR_55km", #"Species richness", "Total abundance", "Community weighted mean"
                                  crop = "non-crop",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                  variables = c("biome2groups", 
                                               "annual_mean_temp_reproj", 
                                                "annual_precip_reproj",
                                                "hum_occ_reproj"),
                                  data_location = "5_ModelDataframes/NonCropModelDF.csv",
                                  model_type = "non-crop") #"MapSPAM", "Earthstat", "non-crop"

#log transform those ones that need transforming - precipitation in this case
NonCropModelDF_RCAR$annual_precip_reproj_log <- log(NonCropModelDF_RCAR$annual_precip_reproj)

#tail on the left. I subtract x from 1.01*max(x)
table(NonCropModelDF_RCAR$hum_occ_reproj == 0) #0s present 
NonCropModelDF_RCAR$hum_occ_reproj_log <- log(2005 - NonCropModelDF_RCAR$hum_occ_reproj)

#centre variables
NonCropModelDF_RCAR$annual_mean_temp_std <- StdCenterPredictor(NonCropModelDF_RCAR$annual_mean_temp_reproj)
NonCropModelDF_RCAR$annual_precip_log_std <- StdCenterPredictor(NonCropModelDF_RCAR$annual_precip_reproj_log)
NonCropModelDF_RCAR$hum_occ_reproj_log_std <- StdCenterPredictor(NonCropModelDF_RCAR$hum_occ_reproj_log)

#check correlations between variables
NonCropModelDF_RCAR_cor <-check_corr.func(data = NonCropModelDF_RCAR, variables = c("annual_mean_temp_std", 
                                                                                    "annual_precip_log_std",
                                                                                    "hum_occ_reproj_log_std"
), 
viz = 3)

# variable1             variable2   cor_value
# 2  annual_precip_log_std  annual_mean_temp_std  0.46258697
# 6 hum_occ_reproj_log_std annual_precip_log_std  0.17838294
# 3 hum_occ_reproj_log_std  annual_mean_temp_std -0.02970158

saveRDS(NonCropModelDF_RCAR, file = paste0(outDir, "NonCropModelDF_RCAR.rds"))

LandscapeCategM_RCAR<-GLMERSelect_TMB(modelData = NonCropModelDF_RCAR,
                                      responseVar = "RCAR_55km",
                                      fitFamily = "gaussian",
                                      fixedFactors = c("PrimVegAgrCateg", "biome2groups"),
                                      fixedTerms = list(annual_mean_temp_std = 1, 
                                                        annual_precip_log_std = 1,
                                                        hum_occ_reproj_log_std = 1),
                                      fixedInteractions = inter_NonCrop,
                                      randomStruct = "(1|SS)+(1|SSB)",
                                      verbose = TRUE,
                                      optimizer = "nlminbwrap", 
                                      maxIters = 2e6)


saveRDS(LandscapeCategM_RCAR, paste0(outDir, "LandscapeCategM_RCAR.rds"))
#LandscapeCategM_RCAR <- readRDS(paste0(outDir, "LandscapeCategM_RCAR.rds"))

