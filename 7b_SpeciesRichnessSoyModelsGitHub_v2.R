##############################################################################
##############################################################################
###                                                                        ###
##############      SPECIES RICHNESS MODELS - Soybean      ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the species richness models for soybean yield based on the Earthstat and MapSPAM data. 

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


SoyModelDF_EarthstatBoku_SR <- data_prep.func(resp_variable="Species_richness",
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

hist(SoyModelDF_EarthstatBoku_SR[,c("Earthstat_yield",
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
# par(mfrow = c(3,5))
# 
# hist(SoyModelDF_EarthstatBoku_SR[,c("Earthstat_yield",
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
table(SoyModelDF_EarthstatBoku_SR$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
SoyModelDF_EarthstatBoku_SR$annual_precip_resampled_log <- log(SoyModelDF_EarthstatBoku_SR$annual_precip_resampled)

table(SoyModelDF_EarthstatBoku_SR$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
SoyModelDF_EarthstatBoku_SR$MapSPAM_yield_log <- log(SoyModelDF_EarthstatBoku_SR$MapSPAM_yield)

table(SoyModelDF_EarthstatBoku_SR$MapSPAM_subsistence == 0) #0s so I need to add a constant to the current values
SoyModelDF_EarthstatBoku_SR$MapSPAM_subsistence_log <- log(SoyModelDF_EarthstatBoku_SR$MapSPAM_subsistence + 0.01)

table(SoyModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 == 0) #0s so I need to add a constant to the current values
SoyModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000_log <- log(SoyModelDF_EarthstatBoku_SR$MapSPAM_subsistence2000 + 0.01)


#tail on the left. I subtract x from 1.01*max(x)
table(SoyModelDF_EarthstatBoku_SR$hum_occ_resampled == 0) #0s present 
SoyModelDF_EarthstatBoku_SR$hum_occ_resampled_log <- log(2005 - SoyModelDF_EarthstatBoku_SR$hum_occ_resampled)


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
  SoyModelDF_EarthstatBoku_SR[,paste0(v, "_rs")] <- StdCenterPredictor(SoyModelDF_EarthstatBoku_SR[,v])
}

#check correlations between variables
SoyModelDF_EarthstatBoku_SR_cor <-check_corr.func(data = SoyModelDF_EarthstatBoku_SR, variables = c("Earthstat_yield_rs",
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

# variable1                     variable2  cor_value
# 41             BOKU_subsistence_rs       BOKU_subsistence2000_rs  0.9587632 #not in the same model
# 168 MapSPAM_subsistence2000_log_rs    MapSPAM_subsistence_log_rs  0.9402500 #not in the same model
# 10            MapSPAM_yield_log_rs            Earthstat_yield_rs  0.6672356 #not in the same model
# 110     MapSPAM_subsistence_log_rs annual_mean_temp_resampled_rs  0.6255076 #not in the earthstat-based model
# 112 MapSPAM_subsistence2000_log_rs annual_mean_temp_resampled_rs  0.5995511
# 12      MapSPAM_subsistence_log_rs            Earthstat_yield_rs -0.5809355
# 14  MapSPAM_subsistence2000_log_rs            Earthstat_yield_rs -0.5802385

write.csv(SoyModelDF_EarthstatBoku_SR, file = paste0(outDir, "SoyModelDF_EarthstatBoku_SR.csv"))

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

SoyEarthstatBoku_select_SR<-GLMERSelect_weights(modelData = SoyModelDF_EarthstatBoku_SR,responseVar = "Species_richness",
                                               fitFamily = "poisson",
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
                                               randomStruct = "(1|SS)+(1|SSB)+(1|SSBS)",
                                               verbose = TRUE,
                                               optimizer = "nlminbwrap", 
                                               maxIters = 2e6,
                                               wghts = "Earthstat_area_fraction_scaled")


saveRDS(SoyEarthstatBoku_select_SR, file = paste0(outDir, "SoyEarthstatBoku_select_SR.rds"))
#SoyEarthstatBoku_select_SR<-readRDS(paste0(outDir, "SoyEarthstatBoku_select_SR.rds"))

simOutput <- simulateResiduals(SoyEarthstatBoku_select_SR[[1]])
plot(simOutput) 

#Negative binomial
SoyEarthstatBoku_SRform_nBinom <- gsub(x = SoyEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)
SoyEarthstatBoku_SR_nBinom <- glmmTMB(formula(SoyEarthstatBoku_SRform_nBinom), 
                                        data = SoyModelDF_EarthstatBoku_SR, 
                                        weights = Earthstat_area_fraction_scaled, 
                                        family = nbinom1)

simOutput <- simulateResiduals(SoyEarthstatBoku_SR_nBinom)
plot(simOutput)
#no major difference in the residual pattern


#formula
SoyEarthstatBoku_SRform <- SoyEarthstatBoku_select_SR[[4]]
SoyEarthstatMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = SoyEarthstatBoku_SRform)
SoyMapSPAMMapSPAM_SRform <- gsub(pattern = "BOKU_subsistence2000_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                   x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                            x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = SoyEarthstatBoku_SRform)))
SoyMapSPAMBoku_SRform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_rs", x = SoyMapSPAMMapSPAM_SRform)

#List of continuous effects for all the models
SoyContEffects_list <- ContEffectsList_func(formulas.ls = c(SoyEarthstatBoku_SRform,
                                                            SoyEarthstatMapSPAM_SRform,
                                                            SoyMapSPAMMapSPAM_SRform,
                                                            SoyMapSPAMBoku_SRform),
                                            main_effect = c("Earthstat_yield_rs",
                                                            "Earthstat_yield_rs", 
                                                            "MapSPAM_yield_log_rs",
                                                            "MapSPAM_yield_log_rs")
)

#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- SoyContEffects_list[[1]]
SoyModelDF_EarthstatMapSPAM_SR <- SoyModelDF_EarthstatBoku_SR[complete.cases(SoyModelDF_EarthstatBoku_SR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
SoyModelDF_MapSPAMMapSPAM_SR <- SoyModelDF_EarthstatBoku_SR[complete.cases(SoyModelDF_EarthstatBoku_SR[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
SoyModelDF_MapSPAMBoku_SR <- SoyModelDF_EarthstatBoku_SR[complete.cases(SoyModelDF_EarthstatBoku_SR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


####  Comparison of the model with Epic-BOKU with the MapSPAM subsistence yield ####
####  Epic-BOKU ####
####  Rerunning the model without the poly() transformation

SoyEarthstatBokuSR_M <- glmmTMB(Species_richness~per_nat_resampled_rs+annual_precip_resampled_log_rs+BOKU_subsistence2000_rs:LandUse+BOKU_subsistence2000_rs+LandUse+(1|SS)+(1|SSB)+(1|SSBS), 
                                data = SoyModelDF_EarthstatBoku_SR, 
                                weights = Earthstat_area_fraction_scaled, 
                                family = "poisson")


summary(SoyEarthstatBokuSR_M)

# AIC      BIC   logLik deviance df.resid 
# 12679.2  12731.2  -6330.6  12661.2     2395 
# 
# Random effects:
#   
#   Conditional model:
#   Groups Name        Variance Std.Dev.
# SS     (Intercept) 1.06476  1.0319  
# SSB    (Intercept) 0.10222  0.3197  
# SSBS   (Intercept) 0.05037  0.2244  
# Number of obs: 2404, groups:  SS, 118; SSB, 348; SSBS, 2404
# 
# Conditional model:
#   Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                                        2.59685    0.12859  20.195  < 2e-16 ***
#   per_nat_resampled_rs                               0.09849    0.04153   2.371  0.01772 *  
#   annual_precip_resampled_log_rs                     0.35315    0.10999   3.211  0.00132 ** 
#   BOKU_subsistence2000_rs                           -0.08855    0.03629  -2.440  0.01469 *  
#   LandUsePrimary vegetation                          0.02369    0.05480   0.432  0.66550    
# BOKU_subsistence2000_rs:LandUsePrimary vegetation  0.15694    0.07770   2.020  0.04341 *  
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

r.squaredGLMM(SoyEarthstatBokuSR_M)

# R2m       R2c
# delta     0.1309594 0.9792640
# lognormal 0.1309991 0.9795603
# trigamma  0.1309186 0.9789589
# Warning messages:
#   1: In r.squaredGLMM.glmmTMB(SoyEarthstatBokuSR_M) :
#   the effects of zero-inflation and dispersion model are ignored
# 2: the null model is correct only if all variables used by the original model remain unchanged.

####  MapSPAM subsistence ####
SoyEarthstatMapSPAMSR_M <- glmmTMB(Species_richness~per_nat_resampled_rs+annual_precip_resampled_log_rs+MapSPAM_subsistence2000_log_rs:LandUse+MapSPAM_subsistence2000_log_rs+LandUse+(1|SS)+(1|SSB)+(1|SSBS), 
                                data = SoyModelDF_EarthstatMapSPAM_SR, 
                                weights = Earthstat_area_fraction_scaled, 
                                family = "poisson")

summary(SoyEarthstatMapSPAMSR_M)

# AIC      BIC   logLik deviance df.resid 
# 12350.9  12401.9  -6166.4  12332.9     2134 
# 
# Random effects:
#   
#   Conditional model:
#   Groups Name        Variance Std.Dev.
# SS     (Intercept) 1.05658  1.0279  
# SSB    (Intercept) 0.09958  0.3156  
# SSBS   (Intercept) 0.05277  0.2297  
# Number of obs: 2143, groups:  SS, 105; SSB, 335; SSBS, 2143
# 
# Conditional model:
#   Estimate Std. Error z value Pr(>|z|)    
# (Intercept)                                               2.51872    0.13358  18.855  < 2e-16 ***
#   per_nat_resampled_rs                                      0.07796    0.05186   1.503   0.1328    
# annual_precip_resampled_log_rs                            0.48210    0.11924   4.043 5.27e-05 ***
#   MapSPAM_subsistence2000_log_rs                           -0.11179    0.10931  -1.023   0.3064    
# LandUsePrimary vegetation                                 0.14616    0.06755   2.164   0.0305 *  
#   MapSPAM_subsistence2000_log_rs:LandUsePrimary vegetation  0.20530    0.09038   2.272   0.0231 *  
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

r.squaredGLMM(SoyEarthstatMapSPAMSR_M)

# R2m       R2c
# delta     0.1417186 0.9784823
# lognormal 0.1417651 0.9788030
# trigamma  0.1416707 0.9781517
# Warning messages:
#   1: In r.squaredGLMM.glmmTMB(SoyEarthstatMapSPAMSR_M) :
#   the effects of zero-inflation and dispersion model are ignored
# 2: the null model is correct only if all variables used by the original model remain unchanged. 

############################################################
############################################################
#                                                          #
####          Prepare data for visualisations           ####
#                                                          #
############################################################
############################################################


#Run the estimate extraction function and save the data
SoyEstimates_SR <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", 
                                                                   "EarthstatMapSPAM",
                                                                   "MapSPAMMapSPAM",
                                                                   "MapSPAMBoku"), 
                                            OrigFormulas = list(SoyEarthstatBoku_SRform, 
                                                                SoyEarthstatMapSPAM_SRform,
                                                                SoyMapSPAMMapSPAM_SRform,
                                                                SoyMapSPAMBoku_SRform),
                                            OrigDat = list(SoyModelDF_EarthstatBoku_SR, 
                                                           SoyModelDF_EarthstatMapSPAM_SR,
                                                           SoyModelDF_MapSPAMMapSPAM_SR,
                                                           SoyModelDF_MapSPAMBoku_SR),
                                            crop.name = "Soy", 
                                            contEffects_list = SoyContEffects_list,
                                            fam = "poisson",
                                            logLink = "e",
                                            resp.var = "Species_richness",
                                            interval = c(3, 4), 
                                            wgts = c("Earthstat_area_fraction_scaled", 
                                                     "Earthstat_area_fraction_scaled", 
                                                     "Earthstat_area_fraction_scaled", 
                                                     "Earthstat_area_fraction_scaled"))

SoyEstimates_SR[[7]]

# Subsistence        Biome Primary vegetation ES Cropland ES Primary vegetation MS Cropland MS
# 1         Boku     Tropical                0(0,0)      0(0,0)                0(0,0)      0(0,0)
# 2         Boku Non-tropical                0(0,0)      0(0,0)                0(0,0)      0(0,0)
# 3         Boku R2CommonData                 0.163       0.163                 0.128       0.128
# 4         Boku          R2m                 0.131       0.131                 0.137       0.137
# 5         Boku          R2c                 0.979       0.979                 0.978       0.978
# 6      MapSPAM     Tropical                0(0,0)      0(0,0)                0(0,0)      0(0,0)
# 7      MapSPAM Non-tropical                0(0,0)      0(0,0)                0(0,0)      0(0,0)
# 8      MapSPAM R2CommonData                 0.168       0.168                 0.129       0.129
# 9      MapSPAM          R2m                 0.142       0.142                 0.151       0.151
# 10     MapSPAM          R2c                 0.978       0.978                 0.978       0.978

saveRDS(SoyEstimates_SR, file = paste0(outDir, "SoyEstimates_SR.rds"))

############################################################
############################################################
#                                                          #
####                Negative binomial model             ####
#                                                          #
############################################################
############################################################
#List of continuous effects for all the models
SoyEarthstatBoku_SRform_nBinom <- gsub(x = SoyEarthstatBoku_select_SR[[4]], pattern = "+(1|SSBS)", replacement = "", fixed = TRUE)


# SoyContEffects_list <- ContEffectsList_func(formulas.ls = c(SoyEarthstatBoku_SRform_nBinom),
#                                               main_effect = c("Earthstat_yield_rs")
# )

#Run the estimate extraction function and save the data
SoyEstimates_SR_NBinom <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku"), 
                                                   OrigFormulas = list(SoyEarthstatBoku_SRform_nBinom),
                                                   OrigDat = list(SoyModelDF_EarthstatBoku_SR),
                                                   crop.name = "Soy", 
                                                   contEffects_list = SoyContEffects_list,
                                                   fam = "nbinom1",
                                                   logLink = "e",
                                                   resp.var = "Species_richness",
                                                   interval = c(3, 4), 
                                                   wgts = c("Earthstat_area_fraction_scaled"))

SoyEstimates_SR_NBinom[[7]]

# Biome Primary vegetation ES Cropland ES
# 1     Tropical           0% (0%, 0%) 0% (0%, 0%)
# 2 Non-tropical           0% (0%, 0%) 0% (0%, 0%)
# 3 R2CommonData                 0.105       0.105
# 4          R2m                 0.296       0.296
# 5          R2c                  0.98        0.98

saveRDS(SoyEstimates_SR_NBinom, file = paste0(outDir, "SoyEstimates_SR_NBinom.rds"))



