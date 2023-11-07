##%######################################################%##
#                                                          #
####                    Model Checks                    ####
#                                                          #
##%######################################################%##

# In this scripts, model checks are carried out and plots presented in 
# supplementary information generated.

# directories
predictsDir <- "1_PreparePREDICTS/"
SRdataDir <- "7_SpeciesRichnessModelOutputs/"
AbdataDir <- "8_AbundanceModelOutputs/"
RCARdataDir <- "9_RCARModelOutputs/"


# SRoutDir <- "7_SpeciesRichnessModelOutputs/GraphAndTables/"
# AboutDir <- "8_AbundanceModelOutputs/GraphAndTables/"
# RCARoutDir <- "9_RCARModelOutputs/GraphAndTables/"


outDir <- "12_Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)



sink(paste0(outdir,"log.txt"))

t.start <- Sys.time()

print(t.start)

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
#library(plotrix)
library(unikn)
library(tidyr)
library(ggplot2)
library(flextable)
library(sjPlot)
library(MuMIn)
library(dplyr)
library(gridGraphics)
library(geosphere)
library(ape)

#run my functions
source("00a_Functions14092023.R")
source("00d_GLMERSelect_weights15062021.R")
source("00e_PlotDataGLMER_TMB11072023.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
source("00g_GlmmTMB_predict_edit.R")

#Read data
MaizeBestSR <- readRDS(paste0(SRdataDir, "MaizeEarthstatBoku_select_SR.rds"))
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

predictsSites <- read.csv(paste0(predictsDir, "sites_BdYield.csv"))

# try to write a function to run these checks on each model output and save a pdf of all figs.

mod_list <- c("MaizeEstimatesSR", "SoyEstimatesSR", "WheatEstimatesSR", "RiceEstimatesSR",
              "MaizeEstimatesAb", "SoyEstimatesAb", "WheatEstimatesAb", "RiceEstimatesAb",
              "MaizeEstimatesRCAR", "SoyEstimatesRCAR", "WheatEstimatesRCAR", "RiceEstimatesRCAR")


resp_var_list <- c(rep("Species_richness", 4),
                  rep("Log_total_abundance", 4),
                  rep("RCAR_55km", 4))


# function for generating plots for checking assumptions etc
#SupplPlot_func <- function(modelList, resp_var_list, outDirList = rep(outDir, 12)){
  i <- 1
  for(x in mod_list){
    print(x)
    mod <- get(x)[[1]][[1]]
    mod.data <- get(x)[[2]][[1]]
    print(grepl("SR", x))
    # different residual plot if it is an SR model
    if(!grepl("SR", x)) {
     ## 1. Checking the fitted vs residuals relationship
      pdf(NULL)
      dev.control(displaylist="enable")
      plot(fitted(mod), residuals(mod), 
         xlab = "Fitted values", ylab = "Residuals")
      p1 <- recordPlot()
      invisible(dev.off())
    } else {
    ## 1. Checking the fitted vs residuals relationship
      pdf(NULL)
      dev.control(displaylist="enable")
      plot(fitted(mod), residuals(mod, "pearson"), 
         xlab = "Fitted values", ylab = "Pearson residuals")
      p1 <- recordPlot()
      invisible(dev.off())
    }
  
    ## 2. Normality of Residuals
    pdf(NULL)
    dev.control(displaylist="enable")
    qqnorm(resid(mod), main = "")
    qqline(resid(mod))
    p2 <- recordPlot()
    invisible(dev.off())
    # 3. plot of observed vs fitted values
    pdf(NULL)
    dev.control(displaylist="enable")
    plot(mod.data[,resp_var_list[i]],fitted(mod), 
       xlab = "Observed values", ylab = "Fitted values") 
    abline(a = 0, b = 1, col = "red", lwd = 2)
    p3 <- recordPlot()
    invisible(dev.off())
    
    cowplot::plot_grid(p1,p2, p3,
                labels = c("A.", "B.", "C."))

    ggsave(file = paste0(outDir, x, "_model_checks.pdf"), height = 10, width = 10)
    
    i <- i + 1
  }
#}

# SupplPlot_func(modelList = mod_list, 
#                resp_var_list = resp_var_list, 
#                outDirList = out_dir_list)


# ## Check for spatial autocorrelation
# NOT WORKING YET #
#model.res <- residuals(mod)
#dist.mat <- as.matrix(distGeo(p1 = as.matrix(mod.data[,c("Longitude_WGS84", "Latitude_WGS84")]), p2 = as.matrix(mod.data[,c("Longitude_WGS84", "Latitude_WGS84")])))
#dist.mat.inv <- 1/dist.mat




t.end <- Sys.time()

print(round(t.end - t.start,0))

sink()
