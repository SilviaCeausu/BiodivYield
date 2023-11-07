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
SuppTabsFigsDir <- "11_Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)
if(!dir.exists(SuppTabsFigsDir)) dir.create(SuppTabsFigsDir)

#Packages
library(raster)
library(sp)
library(rgdal)
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)
library(performance)
library(influence.ME)
library(glmmTMB)
library(car)
library(stats)
library(unikn)
library(tidyr)
library(ggplot2)
library(MuMIn)
library(stringi)
library(maps)
library(sjPlot)


#run my functions
source("00a_Functions14092023.R")
source("00d_GLMERSelect_weights15062021.R")
source("00e_PlotDataGLMER_TMB11072023.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
source("00g_GlmmTMB_predict_edit.R")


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

hist(WheatModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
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
WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence_log <- log(WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence)

table(WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000 == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000_log <- log(WheatModelDF_EarthstatBoku_RCAR$BOKU_subsistence2000)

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
                              "poly(BOKU_subsistence2000_log_rs,1):LandUse", 
                              "poly(BOKU_subsistence2000_log_rs,1):biome2groups"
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


#datasets for with MapSPAM yield and/or MapSPAM subsistence
covar <- c("CropShannon","hum_occ_resampled","per_nat_resampled","per_nat3x3_diff", "annual_mean_temp_resampled", "annual_precip_resampled")
WheatModelDF_EarthstatMapSPAM_RCAR <- WheatModelDF_EarthstatBoku_RCAR[complete.cases(WheatModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
WheatModelDF_MapSPAMMapSPAM_RCAR <- WheatModelDF_EarthstatBoku_RCAR[complete.cases(WheatModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
WheatModelDF_MapSPAMBoku_RCAR <- WheatModelDF_EarthstatBoku_RCAR[complete.cases(WheatModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


############################################################
############################################################
#                                                          #
####  Map of PREDICTS sites for Earthstat and MapSPAM   ####
#                                                          #
############################################################
############################################################

# plot the raster in ggplot
world_map <- map_data("world")

dfs<-list(WheatModelDF_MapSPAMMapSPAM_RCAR, 
          WheatModelDF_EarthstatBoku_RCAR
)

crop.names<-c("Wheat_MapSPAM_RCAR", 
              "Wheat_Earthstat_RCAR"
)

# maps of sites
for (i in 1:length(dfs)){
  myDf<-dfs[[i]]
  p1 <-ggplot() +
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  linewidth = 0.1) + 
    geom_point(data = myDf, mapping = aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = biome2groups, fill = biome2groups), shape = 21) +
    scale_color_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    theme(axis.title = element_blank(), 
          plot.background = element_blank(), 
          panel.background = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank()) +
    ggtitle(paste("S", i, crop.names[i]))+
    coord_cartesian(ylim = c(-50, 90))+ 
    guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes"))
  # save plot
  ggsave(filename = paste0(SuppTabsFigsDir, "/PREDICTS_points_map_", crop.names[i],".pdf"), height = 4, width = 8)
}


####  Rerunning the model without the poly() transformation ####

WheatEarthstatBokuRCAR_M <- glmmTMB(RCAR_55km~biome2groups+per_nat_resampled_rs+annual_mean_temp_resampled_rs+(1|SS)+(1|SSB), 
                                data = WheatModelDF_EarthstatBoku_RCAR, 
                                weights = Earthstat_area_fraction_scaled, 
                                family = "gaussian")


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

r.squaredGLMM(WheatEarthstatBokuRCAR_M)

# R2m       R2c
# [1,] 0.1277991 0.9226725

tab_model(WheatEarthstatBokuRCAR_M, transform = NULL, file = paste0(outGraphTables, "WheatEarthstatBoku_tab.docx"))

############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################

#List of continuous effects for all the models
WheatContEffects_list <- ContEffectsList_func(formulas.ls = c(WheatEarthstatBoku_RCARform,
                                                              WheatEarthstatMapSPAM_RCARform,
                                                              WheatMapSPAMMapSPAM_RCARform,
                                                              WheatMapSPAMBoku_RCARform), 
                                              main_effect = c("Earthstat_yield_rs",
                                                              "Earthstat_yield_rs",
                                                              "MapSPAM_yield_log_rs",
                                                              "MapSPAM_yield_log_rs"))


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
# 1         Boku     Tropical                 0.000       0.000                 0.000       0.000
# 2         Boku Non-tropical                 0.000       0.000                 0.000       0.000
# 3         Boku R2CommonData                 0.050       0.050                 0.043       0.043
# 4         Boku          R2m                 0.128       0.128                 0.130       0.130
# 5         Boku          R2c                 0.923       0.923                 0.926       0.926
# 6      MapSPAM     Tropical                 0.000       0.000                 0.000       0.000
# 7      MapSPAM Non-tropical                 0.000       0.000                 0.000       0.000
# 8      MapSPAM R2CommonData                 0.049       0.049                 0.043       0.043
# 9      MapSPAM          R2m                 0.122       0.122                 0.130       0.130
# 10     MapSPAM          R2c                 0.923       0.923                 0.926       0.926

#the R2CommonData are not identical because, although the terms of the model do not change, the model is fitted on different amounts of data.
#The EarthstatBoku model is fitted on the largest amount of data and therefore is presumably better at predicting the common data

saveRDS(WheatEstimates_RCAR, file = paste0(outDir, "WheatEstimates_RCAR.rds"))



