##%#############################################################%##
#                                                                 #
####              Model Checks and figures S5-25                ####
#                                                                 #
##%#############################################################%##

# In this scripts, model checks are carried out and plots presented in as supplementary material generated.

# directories
NonCropdataDir <- "../results/6_Non-cropModelOutputs/"
SRdataDir <- "../results/7_SpeciesRichnessModelOutputs/"
AbdataDir <- "../results/8_AbundanceModelOutputs/"
RCARdataDir <- "../results/9_RCARModelOutputs/"

outDir <- "../results/Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)


sink(paste0(outDir,"log.txt"))

t.start <- Sys.time()

print(t.start)

#Packages

library(unikn)
library(tidyr)
library(flextable)
library(MuMIn)
library(dplyr)
library(gridGraphics)
library(brms)
library(glmmTMB)
library(DHARMa)
library(ggplot2)

#run my functions
source("00a_Functions.R")


#Read data
#######
#######
#Read models
#Conversion models - non-crop models
NonCropSRmodel <- readRDS(paste0(NonCropdataDir, "LandscapeCategM_SR.rds"))
NonCropAbmodel <- readRDS(paste0(NonCropdataDir, "LandscapeCategM_Ab.rds"))
NonCropRCARmodel <- readRDS(paste0(NonCropdataDir, "LandscapeCategM_RCAR.rds"))

#I need to load all models this way so I can use the DHARMa package. 
#simulateResiduals does not work with the models in the MaizeEstimateSR 

MaizeEstimatesSR <- readRDS(paste0(SRdataDir, "MaizeEstimates_SR.rds"))
SoyEstimatesSR <- readRDS(paste0(SRdataDir, "SoyEstimates_SR.rds"))
WheatEstimatesSR <- readRDS(paste0(SRdataDir, "WheatEstimates_SR.rds"))
RiceEstimatesSR <- readRDS(paste0(SRdataDir, "RiceEstimates_SR.rds"))

MaizeEstimatesAb <- readRDS(paste0(AbdataDir, "MaizeEstimates_Ab.rds"))
SoyEstimatesAb <- readRDS(paste0(AbdataDir, "SoyEstimates_Ab.rds"))
WheatEstimatesAb <- readRDS(paste0(AbdataDir, "WheatEstimates_Ab.rds"))
RiceEstimatesAb <- readRDS(paste0(AbdataDir, "RiceEstimates_Ab.rds"))

MaizeEstimatesRCAR <- readRDS(paste0(RCARdataDir, "MaizeEstimates_RCAR.rds"))
SoyEstimatesRCAR <- readRDS(paste0(RCARdataDir, "SoyEstimates_RCAR.rds"))
WheatEstimatesRCAR <- readRDS(paste0(RCARdataDir, "WheatEstimates_RCAR.rds"))
RiceEstimatesRCAR <- readRDS(paste0(RCARdataDir, "RiceEstimates_RCAR.rds"))

### MODEL CHECKS AND ALTERNATIVE MODELS ###
### CONVERSION NON CROP MODELS ###
#rerun the original best models without the poly() function to be able to apply all the functions
NonCropDataList <- list(NonCropSRmodel$data, NonCropAbmodel$data, NonCropRCARmodel$data)
NonCropOrigFormulas <- c(NonCropSRmodel[[4]], NonCropAbmodel[[4]], NonCropRCARmodel[[4]])
NonCropNewFormulas <- c()

#I remove the "(poly)" transformation
for(i in 1:length(NonCropOrigFormulas)){
  NonCropNewFormulas[i] <- NonCropOrigFormulas[i] %>%
    gsub(pattern = "poly(", replacement = "", fixed = TRUE) %>% 
    gsub(pattern = ",1)", replacement = "", fixed = TRUE)
}

NonCropNegBinomFormula <- gsub(pattern = "+(1|SSBS)", replacement = "", x = NonCropNewFormulas[1], fixed = TRUE)

NonCropOrigModels <- vector(mode = "list", length = length(NonCropOrigFormulas))
NonCropBayModels <- vector(mode = "list", length = length(NonCropOrigFormulas))

for(i in 1:length(NonCropOrigFormulas)){
  print(i)
  print(grepl(pattern = "Species_richness", NonCropNewFormulas[i], fixed = TRUE))
  if(grepl(pattern = "Species_richness", NonCropNewFormulas[i], fixed = TRUE)){
    NonCropOrigModels[[i]] <- glmmTMB(formula(NonCropNewFormulas[i]), 
                               data = NonCropDataList[[i]], 
                               family = poisson)
    NonCropNegBinomModel <- glmmTMB(formula(NonCropNegBinomFormula), 
                             data = NonCropDataList[[i]], 
                             family = nbinom1)
    NonCropBayModels[[i]] <- brm(NonCropNewFormulas[i], 
                                 data = NonCropDataList[[i]], 
                                 family = poisson(), 
                                 cores = 6, iter = 6000)
  } else{
    NonCropOrigModels[[i]] <- glmmTMB(formula(NonCropNewFormulas[i]), 
                               data = NonCropDataList[[i]], 
                               family = gaussian)
    NonCropBayModels[[i]] <- brm(NonCropNewFormulas[i], 
                                 data = NonCropDataList[[i]], 
                                 family = gaussian(), 
                                 cores = 6, iter = 5000)
  }
}

save(NonCropOrigModels, NonCropNegBinomModel, NonCropBayModels, file = paste0(outDir, "NonCropComparisonModels.rda"))
#load(paste0(outDir, "NonCropComparisonModels.rda"))

resp_var_list <- c("Species_richness", "Log_total_abundance","RCAR_55km")

for(i in 1:length(NonCropOrigModels)){
  print(i)
  print(grepl(pattern = "Species_richness", NonCropNewFormulas[i], fixed = TRUE))
  if(grepl(pattern = "Species_richness", NonCropNewFormulas[i], fixed = TRUE)){
    simOutput <- simulateResiduals(NonCropOrigModels[[i]])
    tiff(filename = paste0(outDir, "FigureS5_NonCropSR_checks16082024.tiff"), width=20, height=12, units = "cm", res = 300)
    plot(simOutput)
    dev.off()
    simOutput <- simulateResiduals(NonCropNegBinomModel)
    tiff(filename = paste0(outDir, "FigureS10_NegBinom_NonCRopSR_checks16082024.tiff"), width=20, height=12, units = "cm", res = 300)
    plot(simOutput)
    dev.off()
  }else{
    ## 1. Checking the fitted vs residuals relationship
    pdf(NULL)
    dev.control(displaylist="enable")
    plot(fitted(NonCropOrigModels[[i]]), residuals(NonCropOrigModels[[i]]), 
         xlab = "Fitted values", ylab = "Residuals")
    print("1")
    p1 <- recordPlot()
    invisible(dev.off())
    
    ## 2. Normality of Residuals
    pdf(NULL)
    dev.control(displaylist="enable")
    qqnorm(resid(NonCropOrigModels[[i]]), main = "")
    qqline(resid(NonCropOrigModels[[i]]))
    print("2")
    p2 <- recordPlot()
    invisible(dev.off())
    # 3. plot of observed vs fitted values
    pdf(NULL)
    dev.control(displaylist="enable")
    plot(NonCropDataList[[i]][,resp_var_list[i]],fitted(NonCropOrigModels[[i]]), 
         xlab = "Observed values", ylab = "Fitted values") 
    print("3")
    abline(a = 0, b = 1, col = "red", lwd = 2)
    p3 <- recordPlot()
    invisible(dev.off())
    
    cowplot::plot_grid(p1,p2, p3,
                       labels = c("a.", "b.", "c."))
    if(i == 2){
      ggsave(file = paste0(outDir, "FigureS16_NonCrop_", resp_var_list[i], "_model_checks.pdf"), height = 10, width = 10)
    }else{
      ggsave(file = paste0(outDir, "FigureS21_NonCrop_", resp_var_list[i], "_model_checks.pdf"), height = 10, width = 10)
    }
  }
}



#Crop models
#rerun the original best models without the poly() function to be able to apply all the functions

OrigFormulas <- list(formula(MaizeEstimatesSR[[1]][["EarthstatBoku"]]), 
                     formula(SoyEstimatesSR[[1]][["EarthstatBoku"]]), 
                     formula(WheatEstimatesSR[[1]][["EarthstatBoku"]]), 
                     formula(RiceEstimatesSR[[1]][["EarthstatBoku"]]), 
                     formula(MaizeEstimatesAb[[1]][["EarthstatBoku"]]), 
                     formula(SoyEstimatesAb[[1]][["EarthstatBoku"]]), 
                     formula(WheatEstimatesAb[[1]][["EarthstatBoku"]]), 
                     formula(RiceEstimatesAb[[1]][["EarthstatBoku"]]), 
                     formula(MaizeEstimatesRCAR[[1]][["EarthstatBoku"]]), 
                     formula(SoyEstimatesRCAR[[1]][["EarthstatBoku"]]), 
                     formula(WheatEstimatesRCAR[[1]][["EarthstatBoku"]]),
                     formula(RiceEstimatesRCAR[[1]][["EarthstatBoku"]]))

OrigData <- list(MaizeEstimatesSR[[2]][["EarthstatBoku"]], 
                 SoyEstimatesSR[[2]][["EarthstatBoku"]], 
                 WheatEstimatesSR[[2]][["EarthstatBoku"]], 
                 RiceEstimatesSR[[2]][["EarthstatBoku"]], 
                MaizeEstimatesAb[[2]][["EarthstatBoku"]], 
                SoyEstimatesAb[[2]][["EarthstatBoku"]], 
                WheatEstimatesAb[[2]][["EarthstatBoku"]], 
                RiceEstimatesAb[[2]][["EarthstatBoku"]], 
                MaizeEstimatesRCAR[[2]][["EarthstatBoku"]], 
                SoyEstimatesRCAR[[2]][["EarthstatBoku"]], 
                WheatEstimatesRCAR[[2]][["EarthstatBoku"]], 
                RiceEstimatesRCAR[[2]][["EarthstatBoku"]])
                


FamList <- c(rep("poisson", 4), rep("gaussian", 8))

#I save the formulas in text format to simplify some operations
TextFormulas <- unlist(lapply(X = OrigFormulas, FUN = function(X) paste(X[2], X[3], sep = "~")))

NegBinomFormulas <- gsub(pattern = " + (1 | SSBS)", replacement = "", x = TextFormulas, fixed = TRUE)

BayFormulas <- sub(pattern = "~", replacement = "|weights(Earthstat_area_fraction_scaled)~", 
                     x = TextFormulas)

OrigModels <- vector("list", length = length(OrigFormulas))
NegBinomModels <- vector(mode = "list", length = 4)
BayModels <- vector(mode = "list", length = length(OrigFormulas))


for(i in 1:length(OrigFormulas)){
  print(i)
  print(grepl(pattern = "Species_richness", TextFormulas[i], fixed = TRUE))
  if(grepl(pattern = "Species_richness", TextFormulas[i], fixed = TRUE)){
    OrigModels[[i]] <- glmmTMB(OrigFormulas[[i]], 
                               data = OrigData[[i]], 
                               weights = Earthstat_area_fraction_scaled, 
                               family = FamList[i])
    NegBinomModels[[i]] <- glmmTMB(formula(NegBinomFormulas[i]), 
                             data = OrigData[[i]], 
                             weights = Earthstat_area_fraction_scaled, 
                             family = nbinom1)
    BayModels[[i]] <- brm(BayFormulas[i],
                          data = OrigData[[i]],
                          family = poisson(),
                          cores = 6, iter = 6000)
  } else{
    OrigModels[[i]] <- glmmTMB(OrigFormulas[[i]], 
                               data = OrigData[[i]], 
                               weights = Earthstat_area_fraction_scaled, 
                               family = FamList[i])
    BayModels[[i]] <- brm(BayFormulas[i],
                          data = OrigData[[i]],
                          family = gaussian(),
                          cores = 6, iter = 5000)
  }
}

save(OrigModels, NegBinomModels, BayModels, file = paste0(outDir, "CropComparisonModels.rda"))
#load(paste0(outDir, , "CropComparisonModels.rda"))


resp_var_list <- c(rep("Species_richness", 4), 
                   rep("Log_total_abundance", 4),
                   rep("RCAR_55km", 4))

crop_list <- rep(c("Maize", "Soy", "Wheat", "Rice"), 3)

FigureFileNames <- c("FigureS6_", "FigureS7_", "FigureS8_", "FigureS9_", 
                     "FigureS17_", "FigureS18_", "FigureS19_", "FigureS20_",
                     "FigureS22_", "FigureS23_", "FigureS24_", "FigureS25_")

NegBinomFigureFileNames <- c("FigureS11_", "FigureS12_", "FigureS13_", "FigureS14_")

for(i in 1:length(OrigModels)){
  print(i)
  print(grepl(pattern = "Species_richness", TextFormulas[i], fixed = TRUE))
  if(grepl(pattern = "Species_richness", TextFormulas[i], fixed = TRUE)){
    simOutput <- simulateResiduals(OrigModels[[i]])
    tiff(filename = paste0(outDir, FigureFileNames[i], crop_list[i], resp_var_list[i],"_Checks.tiff"), width=20, height=12, units = "cm", res = 300)
    plot(simOutput)
    dev.off()
    simOutput <- simulateResiduals(NegBinomModels[[i]])
    tiff(filename = paste0(outDir, NegBinomFigureFileNames[i], crop_list[i], resp_var_list[i],"_NegBinChecks.tiff"), width=20, height=12, units = "cm", res = 300)
    plot(simOutput)
    dev.off()
  }else{
    ## 1. Checking the fitted vs residuals relationship
    pdf(NULL)
    dev.control(displaylist="enable")
    plot(fitted(OrigModels[[i]]), residuals(OrigModels[[i]]), 
         xlab = "Fitted values", ylab = "Residuals")
    print("1")
    p1 <- recordPlot()
    invisible(dev.off())
    
    ## 2. Normality of Residuals
    pdf(NULL)
    dev.control(displaylist="enable")
    qqnorm(resid(OrigModels[[i]]), main = "")
    qqline(resid(OrigModels[[i]]))
    print("2")
    p2 <- recordPlot()
    invisible(dev.off())
    # 3. plot of observed vs fitted values
    pdf(NULL)
    dev.control(displaylist="enable")
    plot(OrigData[[i]][,resp_var_list[i]],fitted(OrigModels[[i]]), 
         xlab = "Observed values", ylab = "Fitted values") 
    print("3")
    abline(a = 0, b = 1, col = "red", lwd = 2)
    p3 <- recordPlot()
    invisible(dev.off())
    
    cowplot::plot_grid(p1,p2, p3,
                       labels = c("a", "b", "c"))
    
    ggsave(file = paste0(outDir, FigureFileNames[i], crop_list[i], resp_var_list[i],"_Checks.pdf"), height = 10, width = 10)
  }
}


t.end <- Sys.time()

print(round(t.end - t.start,0))

sink()



