##############################################################################
##############################################################################
###                                                                        ###
##########        ABUNDANCE MODELS - Supplementary figures      ############## 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the species richness models for maize yield based on the Earthstat and MapSPAM data. 

dataDir <- "8_AbundanceModelOutputs/"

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

############################################################
#                                                          #
## Create flextable with the yield estimates and R2 info  ##                  
#                                                          #
############################################################

#Read data
#Read models
MaizeAbmodel <- readRDS(paste0(dataDir, "MaizeEarthstatBoku_select_Ab.rds"))
SoyAbmodel <- readRDS(paste0(dataDir, "SoyEarthstatBoku_select_Ab.rds"))
WheatAbmodel <- readRDS(paste0(dataDir, "WheatEarthstatBoku_select_Ab.rds"))
RiceAbmodel <- readRDS(paste0(dataDir, "RiceEarthstatBoku_select_Ab.rds"))

#EarthStat MapSPAM comparison
MaizeEstimatesAb <- readRDS(paste0(dataDir, "MaizeEstimates_Ab.rds"))
SoyEstimatesAb <- readRDS(paste0(dataDir, "SoyEstimates_Ab.rds"))
WheatEstimatesAb <- readRDS(paste0(dataDir, "WheatEstimates_Ab.rds"))
RiceEstimatesAb <- readRDS(paste0(dataDir, "RiceEstimates_Ab.rds"))

#Save model selection stats tables
dfs <- list(MaizeAbmodel[["stats"]],
            SoyAbmodel[["stats"]],
            WheatAbmodel[["stats"]],
            RiceAbmodel[["stats"]])

cropNames <- c("Maize", "Soy", "Wheat", "Rice")

for (i in 1:length(dfs)){
  dfs[[i]]$P <- ifelse(dfs[[i]]$P<0.001, "<0.001", round(dfs[[i]]$P, 3))
  print(dfs[[i]]$P)
  dfs[[i]]$ChiSq <- round(dfs[[i]]$ChiSq, 2)
  dfs[[i]]$dAIC <- round(dfs[[i]]$dAIC, 2)
  ft <- flextable(dfs[[i]])
  save_as_docx(ft, path = paste0(outDir, cropNames[[i]], "AbmodelSelectionStats.docx"))
  rm(ft)
}


####  Save data distribution  ####
#### Maize  ####
MaizeEarthstatBoku_Abdata <- MaizeEstimatesAb[[2]][["EarthstatBoku"]] 
MaizeEarthstatBoku_AbdataSummary <- MaizeEarthstatBoku_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(MaizeEarthstatBoku_AbdataSummary) <- c("Biome type", "Land use", "Number")
MaizeEarthstatBoku_AbdataSummary_ft <- flextable(MaizeEarthstatBoku_AbdataSummary) %>%
  add_header_lines(values = "Maize * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(MaizeEarthstatBoku_AbdataSummary_ft, path = paste0(outDir, "MaizeEarthstatBoku_AbDataSummary.docx"))

####
####
####
####

MaizeMapSPAMMapSPAM_Abdata <- MaizeEstimatesAb[[2]][["MapSPAMMapSPAM"]] 
MaizeMapSPAMMapSPAM_AbdataSummary <- MaizeMapSPAMMapSPAM_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(MaizeMapSPAMMapSPAM_AbdataSummary) <- c("Biome type", "Land use", "Number")
MaizeMapSPAMMapSPAM_AbdataSummary_ft <- flextable(MaizeMapSPAMMapSPAM_AbdataSummary)%>%
  add_header_lines(values = "Maize * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(MaizeMapSPAMMapSPAM_AbdataSummary_ft, path = paste0(outDir, "MaizeMapSPAMMapSPAM_AbDataSummary.docx"))

#### Soy  ####
SoyEarthstatBoku_Abdata <- SoyEstimatesAb[[2]][["EarthstatBoku"]] 
SoyEarthstatBoku_AbdataSummary <- SoyEarthstatBoku_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(SoyEarthstatBoku_AbdataSummary) <- c("Biome type", "Land use", "Number")
SoyEarthstatBoku_AbdataSummary_ft <- flextable(SoyEarthstatBoku_AbdataSummary) %>%
  add_header_lines(values = "Soy * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(SoyEarthstatBoku_AbdataSummary_ft, path = paste0(outDir, "SoyEarthstatBoku_AbDataSummary.docx"))

####
####
####
####

SoyMapSPAMMapSPAM_Abdata <- SoyEstimatesAb[[2]][["MapSPAMMapSPAM"]] 
SoyMapSPAMMapSPAM_AbdataSummary <- SoyMapSPAMMapSPAM_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(SoyMapSPAMMapSPAM_AbdataSummary) <- c("Biome type", "Land use", "Number")
SoyMapSPAMMapSPAM_AbdataSummary_ft <- flextable(SoyMapSPAMMapSPAM_AbdataSummary)%>%
  add_header_lines(values = "Soy * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(SoyMapSPAMMapSPAM_AbdataSummary_ft, path = paste0(outDir, "SoyMapSPAMMapSPAM_AbDataSummary.docx"))



#### Wheat  ####

WheatEarthstatBoku_Abdata <- WheatEstimatesAb[[2]][["EarthstatBoku"]] 
WheatEarthstatBoku_AbdataSummary <- WheatEarthstatBoku_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(WheatEarthstatBoku_AbdataSummary) <- c("Biome type", "Land use", "Number")
WheatEarthstatBoku_AbdataSummary_ft <- flextable(WheatEarthstatBoku_AbdataSummary) %>%
  add_header_lines(values = "Wheat * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(WheatEarthstatBoku_AbdataSummary_ft, path = paste0(outDir, "WheatEarthstatBoku_AbDataSummary.docx"))

####
####
####
####

WheatMapSPAMMapSPAM_Abdata <- WheatEstimatesAb[[2]][["MapSPAMMapSPAM"]] 
WheatMapSPAMMapSPAM_AbdataSummary <- WheatMapSPAMMapSPAM_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(WheatMapSPAMMapSPAM_AbdataSummary) <- c("Biome type", "Land use", "Number")
WheatMapSPAMMapSPAM_AbdataSummary_ft <- flextable(WheatMapSPAMMapSPAM_AbdataSummary)%>%
  add_header_lines(values = "Wheat * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(WheatMapSPAMMapSPAM_AbdataSummary_ft, path = paste0(outDir, "WheatMapSPAMMapSPAM_AbDataSummary.docx"))

#### Rice  ####
RiceEarthstatBoku_Abdata <- RiceEstimatesAb[[2]][["EarthstatBoku"]] 
RiceEarthstatBoku_AbdataSummary <- RiceEarthstatBoku_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(RiceEarthstatBoku_AbdataSummary) <- c("Biome type", "Land use", "Number")
RiceEarthstatBoku_AbdataSummary_ft <- flextable(RiceEarthstatBoku_AbdataSummary) %>%
  add_header_lines(values = "Rice * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(RiceEarthstatBoku_AbdataSummary_ft, path = paste0(outDir, "RiceEarthstatBoku_AbDataSummary.docx"))

####
####
####
####

RiceMapSPAMMapSPAM_Abdata <- RiceEstimatesAb[[2]][["MapSPAMMapSPAM"]] 
RiceMapSPAMMapSPAM_AbdataSummary <- RiceMapSPAMMapSPAM_Abdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(RiceMapSPAMMapSPAM_AbdataSummary) <- c("Biome type", "Land use", "Number")
RiceMapSPAMMapSPAM_AbdataSummary_ft <- flextable(RiceMapSPAMMapSPAM_AbdataSummary)%>%
  add_header_lines(values = "Rice * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(RiceMapSPAMMapSPAM_AbdataSummary_ft, path = paste0(outDir, "RiceMapSPAMMapSPAM_AbDataSummary.docx"))


#Save model statistics 
tab_model(MaizeEstimatesAb[[1]][[1]], transform = NULL, file = paste0(outDir, "MaizeEarthstatBoku_Abtab.doc"))
tab_model(MaizeEstimatesAb[[1]][[2]], transform = NULL, file = paste0(outDir, "MaizeEarthstatMapSPAM_Abtab.doc"))
tab_model(MaizeEstimatesAb[[1]][[3]], transform = NULL, file = paste0(outDir, "MaizeMapSPAMMapSPAM_Abtab.doc"))
tab_model(MaizeEstimatesAb[[1]][[4]], transform = NULL, file = paste0(outDir, "MaizeMapSPAMBoku_Abtab.doc"))

tab_model(SoyEstimatesAb[[1]][[1]], transform = NULL, file = paste0(outDir, "SoyEarthstatBoku_Abtab.doc"))
tab_model(SoyEstimatesAb[[1]][[2]], transform = NULL, file = paste0(outDir, "SoyEarthstatMapSPAM_Abtab.doc"))
tab_model(SoyEstimatesAb[[1]][[3]], transform = NULL, file = paste0(outDir, "SoyMapSPAMMapSPAM_Abtab.doc"))
tab_model(SoyEstimatesAb[[1]][[4]], transform = NULL, file = paste0(outDir, "SoyMapSPAMBoku_Abtab.doc"))

tab_model(WheatEstimatesAb[[1]][[1]], transform = NULL, file = paste0(outDir, "WheatEarthstatBoku_Abtab.doc"))
tab_model(WheatEstimatesAb[[1]][[2]], transform = NULL, file = paste0(outDir, "WheatEarthstatMapSPAM_Abtab.doc"))
tab_model(WheatEstimatesAb[[1]][[3]], transform = NULL, file = paste0(outDir, "WheatMapSPAMMapSPAM_Abtab.doc"))
tab_model(WheatEstimatesAb[[1]][[4]], transform = NULL, file = paste0(outDir, "WheatMapSPAMBoku_Abtab.doc"))

tab_model(RiceEstimatesAb[[1]][[1]], transform = NULL, file = paste0(outDir, "RiceEarthstatBoku_Abtab.doc"))
tab_model(RiceEstimatesAb[[1]][[2]], transform = NULL, file = paste0(outDir, "RiceEarthstatMapSPAM_Abtab.doc"))
tab_model(RiceEstimatesAb[[1]][[3]], transform = NULL, file = paste0(outDir, "RiceMapSPAMMapSPAM_Abtab.doc"))
tab_model(RiceEstimatesAb[[1]][[4]], transform = NULL, file = paste0(outDir, "RiceMapSPAMBoku_Avtab.doc"))

#Save estimates and R2 tables 
MaizeEstimatesAb_ft <- flextable(MaizeEstimatesAb[[7]])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:5, j = 1) |>
  merge_at(i = 6:10, j = 1) |>
  ##merge the R2m and R2c cells
  merge_at(i = 3, j = 3:4) |> 
  merge_at(i = 3, j = 5:6) |> 
  merge_at(i = 4, j = 3:4) |> 
  merge_at(i = 4, j = 5:6) |>
  merge_at(i = 5, j = 3:4) |> 
  merge_at(i = 5, j = 5:6) |>
  merge_at(i = 8, j = 3:4) |>
  merge_at(i = 8, j = 5:6) |>
  merge_at(i = 9, j = 3:4) |>
  merge_at(i = 9, j = 5:6) |>
  merge_at(i = 10, j = 3:4) |>
  merge_at(i = 10, j = 5:6) |>
  set_header_labels(values = c("", "", "Primary vegetation", "Cropland", "Primary vegetation", "Cropland")) |>
  add_header_row(values = c("", "EarthStat", "MapSPAM"), colwidths = c(2,2,2), top = TRUE) |>
  add_header_row(values = c("", "Maize"), colwidths = c(2, 4), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  bold(part = "body", i = 8) |>
  vline(j=2, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default()) |>
  hline(i=7:10, border = fp_border_default())

save_as_docx(MaizeEstimatesAb_ft, path = paste0(outDir, "MaizeEstimatesAb.docx"))

SoyEstimatesAb_ft <- flextable(SoyEstimatesAb[[7]])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:5, j = 1) |>
  merge_at(i = 6:10, j = 1) |>
  merge_at(i = 1, j = 3:4) |> 
  merge_at(i = 2, j = 3:4) |> 
  merge_at(i = 1, j = 5:6) |> 
  merge_at(i = 2, j = 5:6) |> 
  merge_at(i = 6, j = 3:4) |> 
  merge_at(i = 7, j = 3:4) |> 
  merge_at(i = 6, j = 5:6) |> 
  merge_at(i = 7, j = 5:6) |>
  ##merge the R2m and R2c cells
  merge_at(i = 3, j = 3:4) |> 
  merge_at(i = 3, j = 5:6) |> 
  merge_at(i = 4, j = 3:4) |> 
  merge_at(i = 4, j = 5:6) |>
  merge_at(i = 5, j = 3:4) |> 
  merge_at(i = 5, j = 5:6) |>
  merge_at(i = 8, j = 3:4) |>
  merge_at(i = 8, j = 5:6) |>
  merge_at(i = 9, j = 3:4) |>
  merge_at(i = 9, j = 5:6) |>
  merge_at(i = 10, j = 3:4) |>
  merge_at(i = 10, j = 5:6) |>
  set_header_labels(values = c("", "", "Primary vegetation", "Cropland", "Primary vegetation", "Cropland")) |>
  add_header_row(values = c("", "EarthStat", "MapSPAM"), colwidths = c(2,2,2), top = TRUE) |>
  add_header_row(values = c("", "Soy"), colwidths = c(2, 4), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  bold(part = "body", i = 8) |>
  vline(j=2, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default()) |>
  hline(i=7:10, border = fp_border_default())
  
save_as_docx(SoyEstimatesAb_ft, path = paste0(outDir, "SoyEstimatesAb.docx"))


WheatEstimatesAb_ft <- flextable(WheatEstimatesAb[[7]])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:5, j = 1) |>
  merge_at(i = 6:10, j = 1) |>
  merge_at(i = 1:2, j = 3) |>
  merge_at(i = 1:2, j = 4) |>
  merge_at(i = 1:2, j = 5) |>
  merge_at(i = 1:2, j = 6) |>
  merge_at(i = 6:7, j = 3) |>
  merge_at(i = 6:7, j = 4) |>
  merge_at(i = 6:7, j = 5) |>
  merge_at(i = 6:7, j = 6) |>
  ##merge the R2m and R2c cells
  merge_at(i = 3, j = 3:4) |> 
  merge_at(i = 3, j = 5:6) |> 
  merge_at(i = 4, j = 3:4) |> 
  merge_at(i = 4, j = 5:6) |>
  merge_at(i = 5, j = 3:4) |> 
  merge_at(i = 5, j = 5:6) |>
  merge_at(i = 8, j = 3:4) |>
  merge_at(i = 8, j = 5:6) |>
  merge_at(i = 9, j = 3:4) |>
  merge_at(i = 9, j = 5:6) |>
  merge_at(i = 10, j = 3:4) |>
  merge_at(i = 10, j = 5:6) |>
  set_header_labels(values = c("", "", "Primary vegetation", "Cropland", "Primary vegetation", "Cropland")) |>
  add_header_row(values = c("", "EarthStat", "MapSPAM"), colwidths = c(2,2,2), top = TRUE) |>
  add_header_row(values = c("", "Wheat"), colwidths = c(2, 4), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  bold(part = "body", i = 8) |>
  vline(j=2, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default()) |>
  hline(i=7:10, border = fp_border_default())

save_as_docx(WheatEstimatesAb_ft, path = paste0(outDir, "WheatEstimatesAb.docx"))

RiceEstimatesAb_ft <- flextable(RiceEstimatesAb[[7]])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:5, j = 1) |>
  merge_at(i = 6:10, j = 1) |>
  merge_at(i = 1:2, j = 3) |>
  merge_at(i = 1:2, j = 4) |>
  merge_at(i = 1:2, j = 5) |>
  merge_at(i = 1:2, j = 6) |>
  merge_at(i = 6:7, j = 3) |>
  merge_at(i = 6:7, j = 4) |>
  merge_at(i = 6:7, j = 5) |>
  merge_at(i = 6:7, j = 6) |>
  ##merge the R2m and R2c cells
  merge_at(i = 3, j = 3:4) |> 
  merge_at(i = 3, j = 5:6) |> 
  merge_at(i = 4, j = 3:4) |> 
  merge_at(i = 4, j = 5:6) |>
  merge_at(i = 5, j = 3:4) |> 
  merge_at(i = 5, j = 5:6) |>
  merge_at(i = 8, j = 3:4) |>
  merge_at(i = 8, j = 5:6) |>
  merge_at(i = 9, j = 3:4) |>
  merge_at(i = 9, j = 5:6) |>
  merge_at(i = 10, j = 3:4) |>
  merge_at(i = 10, j = 5:6) |>
  set_header_labels(values = c("", "", "Primary vegetation", "Cropland", "Primary vegetation", "Cropland")) |>
  add_header_row(values = c("", "EarthStat", "MapSPAM"), colwidths = c(2,2,2), top = TRUE) |>
  add_header_row(values = c("", "Rice"), colwidths = c(2, 4), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  bold(part = "body", i = 8) |>
  vline(j=2, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default()) |>
  hline(i=7:10, border = fp_border_default())
  
save_as_docx(RiceEstimatesAb_ft, path = paste0(outDir, "RiceEstimatesAb.docx"))


