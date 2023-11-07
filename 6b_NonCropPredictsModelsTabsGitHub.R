##############################################################################
##############################################################################
###                                                                        ###
##########        NON-CROP MODELS - Supplementary figures      ############## 
###                                                                        ###
##############################################################################
##############################################################################

#This script creates the supplementary tables for non-crop models

dataDir <- "6_Non-cropModelOutputs/"

outDir <- "11_Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)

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

#run my functions
source("00a_Functions14092023.R")
source("00d_GLMERSelect_weights15062021.R")
source("00e_PlotDataGLMER_TMB11072023.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
source("00g_GlmmTMB_predict_edit.R")

#Read data
#Read models
NonCropSRmodel <- readRDS(paste0(dataDir, "LandscapeCategM_SR.rds"))
NonCropAbmodel <- readRDS(paste0(dataDir, "LandscapeCategM_Ab.rds"))
NonCropRCARmodel <- readRDS(paste0(dataDir, "LandscapeCategM_RCAR.rds"))

#Save model selection stats tables
dfs <- list(NonCropSRmodel[["stats"]],
            NonCropAbmodel[["stats"]],
            NonCropRCARmodel[["stats"]])

varNames <- c("SR", "Ab", "RCAR")

for (i in 1:length(dfs)){
  dfs[[i]]$P <- ifelse(dfs[[i]]$P<0.001, "<0.001", round(dfs[[i]]$P, 3))
  print(dfs[[i]]$P)
  dfs[[i]]$ChiSq <- round(dfs[[i]]$ChiSq, 2)
  dfs[[i]]$dAIC <- round(dfs[[i]]$dAIC, 2)
  ft <- flextable(dfs[[i]])
  save_as_docx(ft, path = paste0(outDir, "NonCrop", varNames[i], "modelSelectionStats.docx"))
  rm(ft)
}


####  Save data distribution  ####
data_dfs <- list(NonCropSRmodel[["data"]], 
                 NonCropAbmodel[["data"]], 
                 NonCropRCARmodel[["data"]]
)

resp_var <- c("Species richness", "Total abundance", "RCAR 55km")

i<-1
for(df in data_dfs) {
  NonCropdataSummary <- df %>%
    group_by(biome2groups, PrimVegAgrCateg) %>%
    dplyr::summarize(n()) %>%
    separate(col = PrimVegAgrCateg, into = c("Land use", "Landscape"), sep = "_", remove = TRUE, extra = "merge") %>%
    as.data.frame()

  NonCropdataSummary$`Land use` <- gsub(x = NonCropdataSummary$`Land use`, pattern = "PV", replacement = "Primary vegetation")
  NonCropdataSummary$Landscape <- gsub(x = NonCropdataSummary$Landscape, pattern = "nat_landscape", replacement = "Natural landscape")
  NonCropdataSummary$Landscape <- gsub(x = NonCropdataSummary$Landscape, pattern = "agr_landscape", replacement = "Human-modified landscape")


  colnames(NonCropdataSummary) <- c("Biome type", "Land use", "Landscape", "Number")
  NonCropdataSummary_ft <- flextable(NonCropdataSummary) %>%
    add_header_lines(values = paste0("Non-crop * ", resp_var[i]), top = TRUE) %>%
    align(align = "center", part = "all") %>%
    merge_at(i = 1:4, j = 1) %>%
    merge_at(i = 5:8, j = 1) %>%
    merge_at(i = 1:2, j = 2) %>%
    merge_at(i = 3:4, j = 2) %>%
    merge_at(i = 5:6, j = 2) %>%
    merge_at(i = 7:8, j = 2) %>%
  save_as_docx(NonCropdataSummary_ft, path = paste0(outDir, "NonCrop", varNames[i], "dataSummary.docx"))
  i<-i+1
}

#save mondel statistics
#looping through the models does not save the files for some reason. I need to run a seperate line for each model
# mods <- list(NonCropAbmodel[["model"]],
#              NonCropRCARmodel[["model"]]#, 
#              #NonCropSRmodel[["model"]]
#              )
# 
# for(i in 1:length(mods)){
#   tab_model(mods[[i]], transform = NULL, file = paste0(outDir, "NonCrop", varNames[i], "tab.docx"))
# }

tab_model(NonCropSRmodel[["model"]], transform = NULL, file = paste0(outDir, "NonCropSRtab.doc"))
tab_model(NonCropAbmodel[["model"]], transform = NULL, file = paste0(outDir, "NonCropAbtab.doc"))
tab_model(NonCropRCARmodel[["model"]], transform = NULL, file = paste0(outDir, "NonCropRCARtab.doc"))

