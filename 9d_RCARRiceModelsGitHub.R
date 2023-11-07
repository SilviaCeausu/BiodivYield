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
                              "poly(BOKU_subsistence2000_rs,1):LandUse", 
                              "poly(BOKU_subsistence2000_rs,1):biome2groups"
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


#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- c("CropShannon","hum_occ_resampled","per_nat_resampled","per_nat3x3_diff", "annual_mean_temp_resampled", "annual_precip_resampled")
RiceModelDF_EarthstatMapSPAM_RCAR <- RiceModelDF_EarthstatBoku_RCAR[complete.cases(RiceModelDF_EarthstatBoku_RCAR[,c("Earthstat_yield", "MapSPAM_subsistence2000",covar)]),]
RiceModelDF_MapSPAMMapSPAM_RCAR <- RiceModelDF_EarthstatBoku_RCAR[complete.cases(RiceModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "MapSPAM_subsistence",covar)]),]
RiceModelDF_MapSPAMBoku_RCAR <- RiceModelDF_EarthstatBoku_RCAR[complete.cases(RiceModelDF_EarthstatBoku_RCAR[,c("MapSPAM_yield", "BOKU_subsistence",covar)]),]



############################################################
############################################################
#                                                          #
####  Map of PREDICTS sites for Earthstat and MapSPAM   ####
#                                                          #
############################################################
############################################################

# plot the raster in ggplot
world_map <- map_data("world")

dfs<-list(RiceModelDF_MapSPAMMapSPAM_RCAR, 
          RiceModelDF_EarthstatBoku_RCAR
)

crop.names<-c("Rice_MapSPAM_RCAR", 
              "Rice_Earthstat_RCAR"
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



############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################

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

# Subsistence        Biome Primary vegetation ES          Cropland ES Primary vegetation MS           Cropland MS
# 1         Boku     Tropical   2.013(-1.614,5.773) 10.309(7.563,13.126)    2.107(0.429,3.813) 13.727(11.396,16.107)
# 2         Boku Non-tropical   2.013(-1.614,5.773) 10.309(7.563,13.126)    2.107(0.429,3.813) 13.727(11.396,16.107)
# 3         Boku R2CommonData                 0.548                0.548                 0.378                 0.378
# 4         Boku          R2m                  0.27                 0.27                  0.16                  0.16
# 5         Boku          R2c                 0.916                0.916                 0.918                 0.918
# 6      MapSPAM     Tropical   6.842(1.363,12.618) 11.438(6.444,16.668)   1.671(-0.004,3.375) 20.399(19.995,20.805)
# 7      MapSPAM Non-tropical   6.842(1.363,12.618) 11.438(6.444,16.668)   1.671(-0.004,3.375) 20.399(19.995,20.805)
# 8      MapSPAM R2CommonData                 0.583                0.583                 0.456                 0.456
# 9      MapSPAM          R2m                 0.276                0.276                 0.203                 0.203
# 10     MapSPAM          R2c                 0.922                0.922                 0.922                 0.922


saveRDS(RiceEstimates_RCAR, file = paste0(outDir, "RiceEstimates_RCAR.rds"))


