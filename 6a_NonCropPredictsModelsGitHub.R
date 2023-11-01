##########################################################
####    NON-CROP MODELS    ################### 
##########################################################


#This script creates the data frames that will be used for the statistical models based on the EarthStat and MapSPAM data

dataDir <- "5_ModelDataframes/"

outDir <- "6_Non-cropModelOutputs/"
MainFigsDir <- "10_MainTextFigures/"

if(!dir.exists(outDir)) dir.create(outDir)
if(!dir.exists(MainFigsDir)) dir.create(MainFigsDir)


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

#run my functions
source("00c_PlotGLMERFactor_edit19042023.R")
source("00a_Functions14092023.R")
source("GLMERSelect_TMB14062021.R")
source("PlotDataGLMER_TMB03112021.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))

######################
######################
######################
#SPECIES RICHNESS MODEL
NonCropModelDF_SR<-data_prep.func(resp_variable = "Species_richness", #"Species_richness", "Log_total_abundance", "RCAR_55km"
                                      cropName = "non-crop",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                      variables = c("biome2groups", 
                                                          "annual_mean_temp_reproj", 
                                                          "annual_precip_reproj"),
                                      data_location = "5_ModelDataframes/NonCropModelDF.csv",
                                      model_type = "non-crop"  #"MapSPAM", "Earthstat", "non-crop"
                                  ) 


#check variable distributions 
par(mfrow = c(1,2))

hist(NonCropModelDF_SR[,c("annual_mean_temp_reproj", 
                          "annual_precip_reproj" 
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

#centre variables

NonCropModelDF_SR$annual_mean_temp_std <- StdCenterPredictor(NonCropModelDF_SR$annual_mean_temp_reproj)
NonCropModelDF_SR$annual_precip_log_std <- StdCenterPredictor(NonCropModelDF_SR$annual_precip_reproj_log)

#check correlations between variables
NonCropModelDF_SR_cor <-check_corr.func(data = NonCropModelDF_SR, variables = c("annual_mean_temp_std", 
                                                                              "annual_precip_log_std" 
), 
viz = 1)

# variable1            variable2 cor_value
# 2 annual_precip_log_std annual_mean_temp_std 0.4403871


#model selection
LandscapeCategM_SR<-GLMERSelect_TMB(modelData = NonCropModelDF_SR,
                                responseVar = "Species_richness",
                                         fitFamily = "poisson",
                                         fixedFactors = c("PrimVegAgrCateg", "biome2groups"),
                                         fixedTerms = list(annual_mean_temp_std = 1, 
                                                           annual_precip_log_std = 1),
                                         randomStruct = "(1|SS)+(1|SSB)+(1|SSBS)",
                                         verbose = TRUE,
                                         optimizer = "nlminbwrap", 
                                         maxIters = 2e8) 

saveRDS(LandscapeCategM_SR, paste0(outDir, "LandscapeCategM_SR.rds"))


######################
######################
######################
#ABUNDANCE MODEL
#prepare the data
NonCropModelDF_Ab<-data_prep.func(resp_variable = "Log_total_abundance", #"Species richness", "Total abundance", "Community weighted mean"
                                  crop = "non-crop",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                  variables = c("biome2groups", 
                                                       "annual_mean_temp_reproj", 
                                                       "annual_precip_reproj"),
                                  data_location = "5_ModelDataframes/NonCropModelDF.csv",
                                  model_type = "non-crop") #"MapSPAM", "Earthstat", "non-crop"

#log transform those ones that need transforming - precipitation in this case

NonCropModelDF_Ab$annual_precip_reproj_log <- log(NonCropModelDF_Ab$annual_precip_reproj)

#centre variables

NonCropModelDF_Ab$annual_mean_temp_std <- StdCenterPredictor(NonCropModelDF_Ab$annual_mean_temp_reproj)
NonCropModelDF_Ab$annual_precip_log_std <- StdCenterPredictor(NonCropModelDF_Ab$annual_precip_reproj_log)

#check correlations between variables
NonCropModelDF_Ab_cor <-check_corr.func(data = NonCropModelDF_Ab, variables = c("annual_mean_temp_std", 
                                                                                "annual_precip_log_std" 
), 
viz = 1)

# variable1            variable2 cor_value
# 2 annual_precip_log_std annual_mean_temp_std 0.4814923



LandscapeCategM_Ab<-GLMERSelect_TMB(modelData = NonCropModelDF_Ab,
                                responseVar = "Log_total_abundance",
                                fitFamily = "gaussian",
                                fixedFactors = c("PrimVegAgrCateg", "biome2groups"),
                                fixedTerms = list(annual_mean_temp_std = 1, 
                                                  annual_precip_log_std = 1),
                                randomStruct = "(1|SS)+(1|SSB)",
                                verbose = TRUE,
                                optimizer = "nlminbwrap", 
                                maxIters = 2e6) 

saveRDS(LandscapeCategM_Ab, paste0(outDir, "LandscapeCategM_Ab.rds"))

#RCAR MODEL
#prepare the data
NonCropModelDF_RCAR<-data_prep.func(resp_variable = "RCAR_55km", #"Species richness", "Total abundance", "Community weighted mean"
                                  crop = "non-crop",          #"maize", "soybean", "wheat", "rice" or "non-crop"
                                  variables = c("biome2groups", 
                                                       "annual_mean_temp_reproj", 
                                                       "annual_precip_reproj"),
                                  data_location = "5_ModelDataframes/NonCropModelDF.csv",
                                  model_type = "non-crop") #"MapSPAM", "Earthstat", "non-crop"


#log transform those ones that need transforming - precipitation in this case

NonCropModelDF_RCAR$annual_precip_reproj_log <- log(NonCropModelDF_RCAR$annual_precip_reproj)

#centre variables

NonCropModelDF_RCAR$annual_mean_temp_std <- StdCenterPredictor(NonCropModelDF_RCAR$annual_mean_temp_reproj)
NonCropModelDF_RCAR$annual_precip_log_std <- StdCenterPredictor(NonCropModelDF_RCAR$annual_precip_reproj_log)

#check correlations between variables
NonCropModelDF_RCAR_cor <-check_corr.func(data = NonCropModelDF_RCAR, variables = c("annual_mean_temp_std", 
                                                                                "annual_precip_log_std" 
), 
viz = 1)

# variable1            variable2 cor_value
# 2 annual_precip_log_std annual_mean_temp_std 0.4502245

LandscapeCategM_RCAR<-GLMERSelect_TMB(modelData = NonCropModelDF_RCAR,
                                      responseVar = "RCAR_55km",
                                      fitFamily = "gaussian",
                                      fixedFactors = c("PrimVegAgrCateg", "biome2groups"),
                                      fixedTerms = list(annual_mean_temp_std = 1, 
                                                        annual_precip_log_std = 1),
                                      randomStruct = "(1|SS)+(1|SSB)",
                                      verbose = TRUE,
                                      optimizer = "nlminbwrap", 
                                      maxIters = 2e6)


saveRDS(LandscapeCategM_RCAR, paste0(outDir, "LandscapeCategM_RCAR.rds"))


#PLOTTING
#main text figure 1

tiff(filename = paste0(MainFigsDir, "NonCrop.tiff"), width=35, height=25, units="cm", res=300)
par(mfrow = c(3,1), cex = 1, mar = c(1,1,1,1), omi=c(0.2,0.1,0.1,0.1))

LandscapeCategSR<-PlotGLMERFactor_edit(model = LandscapeCategM_SR[[1]], data = NonCropModelDF_SR, catEffects = c("PrimVegAgrCateg"), 
                responseVar = "Species richness",seMultiplier = 1.96, plotLabels = FALSE, cex = 1, params = (cex.axis = 1),
                logLink = "e" # order = c(3,1,2)
)

mtext(side = 3, line = -1, "A", adj = 0, cex = 1.2)


LandscapeCategAb<-PlotGLMERFactor_edit(model = LandscapeCategM_Ab[[1]], data = NonCropModelDF_Ab, catEffects = "PrimVegAgrCateg", 
                responseVar = "Total abundance",seMultiplier = 1.96, plotLabels = FALSE, params = (cex.lab = 1),
                logLink = "e"#, order = c(3,1,2)
)

mtext(side = 3, line = -1, "B", adj = 0, cex = 1.2)


LandscapeCategRCAR<-PlotGLMERFactor_edit(model = LandscapeCategM_RCAR[[1]], data = NonCropModelDF_RCAR, catEffects = c("PrimVegAgrCateg"),  
                responseVar = "RCAR 110km",seMultiplier = 1.96, plotLabels = FALSE, params = (cex.lab = 1),
                logLink = "10", type = "percent", ylim = c(-10, 180) #, order = c(3,1,2)
)

mtext(side = 3, line = -1, "C", adj = 0, cex = 1.2)

mtext(text = c("Primary vegetation\n in natural landscapes",
              "Primary vegetation\n in human-modified landscapes",
               "Cropland\n in natural landscapes",
              "Cropland\n in human-modified landscapes"),
               side = 1,
              outer = TRUE,
              at = c(0.2, 0.42, 0.63, 0.85),
              #adj = c(0.15, 0.4, 0.65, 0.87),
             #line = -1,
             cex = 1.2)


dev.off()

#PLOTTING for POWERPOINT

tiff(filename = paste0(outDir, "NonCrop_powerpoint.tiff"), width=35, height=25, units="cm", res=300)
par(mfrow = c(3,1), cex = 1, cex.axis = 2, mar = c(1,1.5,1,1), omi=c(1,0.3,0.1,0.1))

LandscapeCategSR<-PlotGLMERFactor_edit(model = LandscapeCategM_SR[[1]], data = NonCropModelDF_SR, catEffects = c("PrimVegAgrCateg"), 
                                       responseVar = "",
                                       seMultiplier = 1.96, plotLabels = FALSE, params = (list(cex.axis = 1.5, cex.lab = 1.5)), 
                                       pt.cex = 1.3, #cex.txt = 2,
                                       logLink = "e" # order = c(3,1,2)
)

#mtext(side = 3, line = -1, "A", adj = 0, cex = 1.2)


LandscapeCategAb<-PlotGLMERFactor_edit(model = LandscapeCategM_Ab[[1]], data = NonCropModelDF_Ab, catEffects = "PrimVegAgrCateg", 
                                       responseVar = "",
                                       seMultiplier = 1.96, plotLabels = FALSE, params = (list(cex.axis = 1.5, cex.lab = 1.5)), 
                                       pt.cex = 1.3,
                                       logLink = "e"#, order = c(3,1,2)
)

#mtext(side = 3, line = -1, "B", adj = 0, cex = 1.2)


LandscapeCategRCAR<-PlotGLMERFactor_edit(model = LandscapeCategM_RCAR[[1]], data = NonCropModelDF_RCAR, catEffects = c("PrimVegAgrCateg"),  
                                         responseVar = "",
                                         seMultiplier = 1.96, plotLabels = FALSE, params = (list(cex.axis = 1.5, cex.lab = 1.5)), 
                                         pt.cex = 1.3,
                                         logLink = "10", type = "percent", ylim = c(-10, 180) #, order = c(3,1,2)
)

#mtext(side = 3, line = -1, "C", adj = 0, cex = 1.2)

mtext(text = c("Primary vegetation\n in natural\n landscapes",
               "Primary vegetation\n in human-modified\n landscapes",
               "Cropland\n in natural\n landscapes",
               "Cropland\n in human-modified\n landscapes"),
      side = 1,
      outer = TRUE,
      at = c(0.2, 0.42, 0.63, 0.85),
      #adj = c(0.15, 0.4, 0.65, 0.87),
      line = 2,
      cex = 1.5)


dev.off()

#check results
#SPECIES RICHNESS
LandscapeCategSR[[1]]
# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                             -19.29887                             -26.60052                             -31.80069 

#upper limit of the 95% interval
LandscapeCategSR[[2]]
# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                             -11.01306                             -20.50196                             -23.67491 

#lower limit of the 95% interval
LandscapeCategSR[[3]]
# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                             -26.81317                             -32.23124                             -39.06137 

LandscapeCategAb[[1]]

# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                             -37.51734                             -30.53330                             -56.72069 

#upper limit of the 95% interval
LandscapeCategAb[[2]]

# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                             -24.55952                             -18.25869                             -46.67368 

#lower limit of the 95% interval
LandscapeCategAb[[3]]
# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                             -48.24950                             -40.96470                             -64.87479 


LandscapeCategRCAR[[1]]
# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                              33.90860                              90.12005                             102.39739 


#upper limit of the 95% interval
LandscapeCategRCAR[[2]]
# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.00000                              64.55901                             118.52829                             157.15273 


#lower limit of the 95% interval
LandscapeCategRCAR[[3]]
# <NA>       PrimVegAgrCategPV_agr_landscape PrimVegAgrCategCropland_nat_landscape PrimVegAgrCategCropland_agr_landscape 
# 0.000000                              8.967078                             65.404827                             59.301070


