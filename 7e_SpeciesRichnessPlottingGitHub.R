##############################################################################
##############################################################################
###                                                                        ###
##########  SPECIES RICHNESS MODELS - Supplimentary figures     ############## 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the species richness models for maize yield based on the Earthstat and MapSPAM data. 

dataDir <- "7_SpeciesRichnessModelOutputs/"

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
MaizeSRmodel <- readRDS(paste0(dataDir, "MaizeEarthstatBoku_select_SR.rds"))
SoySRmodel <- readRDS(paste0(dataDir, "SoyEarthstatBoku_select_SR.rds"))
WheatSRmodel <- readRDS(paste0(dataDir, "WheatEarthstatBoku_select_SR.rds"))
RiceSRmodel <- readRDS(paste0(dataDir, "RiceEarthstatBoku_select_SR.rds"))

#EarthStat MapSPAM comparison
MaizeEstimatesSR <- readRDS(paste0(dataDir, "MaizeEstimates_SR.rds"))
SoyEstimatesSR <- readRDS(paste0(dataDir, "SoyEstimates_SR.rds"))
WheatEstimatesSR <- readRDS(paste0(dataDir, "WheatEstimates_SR.rds"))
RiceEstimatesSR <- readRDS(paste0(dataDir, "RiceEstimates_SR.rds"))

#Save model selection stats tables
dfs <- list(MaizeSRmodel[["stats"]],
            SoySRmodel[["stats"]],
            WheatSRmodel[["stats"]],
            RiceSRmodel[["stats"]])

cropNames <- c("Maize", "Soy", "Wheat", "Rice")

for (i in 1:length(dfs)){
  dfs[[i]]$P <- ifelse(dfs[[i]]$P<0.001, "<0.001", round(dfs[[i]]$P, 3))
  print(dfs[[i]]$P)
  dfs[[i]]$ChiSq <- round(dfs[[i]]$ChiSq, 2)
  dfs[[i]]$dAIC <- round(dfs[[i]]$dAIC, 2)
  ft <- flextable(dfs[[i]])
  save_as_docx(ft, path = paste0(outDir, cropNames[[i]], "SRmodelSelectionStats.docx"))
  rm(ft)
}


####  Save data distribution  ####
#### Maize  ####
MaizeEarthstatBoku_SRdata <- MaizeEstimatesSR[[2]][["EarthstatBoku"]] 

nrow(MaizeEarthstatBoku_SRdata)
#[1] 4862

MaizeEarthstatBoku_SRdataSummary <- MaizeEarthstatBoku_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(MaizeEarthstatBoku_SRdataSummary) <- c("Biome type", "Land use", "Number")
MaizeEarthstatBoku_SRdataSummary_ft <- flextable(MaizeEarthstatBoku_SRdataSummary) %>%
  add_header_lines(values = "Maize * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(MaizeEarthstatBoku_SRdataSummary_ft, path = paste0(outDir, "MaizeEarthstatBoku_SRDataSummary.docx"))

####
####
####
####

MaizeMapSPAMMapSPAM_SRdata <- MaizeEstimatesSR[[2]][["MapSPAMMapSPAM"]] 

nrow(MaizeMapSPAMMapSPAM_SRdata)
#[1] 3697

MaizeMapSPAMMapSPAM_SRdataSummary <- MaizeMapSPAMMapSPAM_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(MaizeMapSPAMMapSPAM_SRdataSummary) <- c("Biome type", "Land use", "Number")
MaizeMapSPAMMapSPAM_SRdataSummary_ft <- flextable(MaizeMapSPAMMapSPAM_SRdataSummary)%>%
  add_header_lines(values = "Maize * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(MaizeMapSPAMMapSPAM_SRdataSummary_ft, path = paste0(outDir, "MaizeMapSPAMMapSPAM_SRDataSummary.docx"))

#### Soy  ####
SoyEarthstatBoku_SRdata <- SoyEstimatesSR[[2]][["EarthstatBoku"]] 

nrow(SoyEarthstatBoku_SRdata)
#[1] 2404

SoyEarthstatBoku_SRdataSummary <- SoyEarthstatBoku_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(SoyEarthstatBoku_SRdataSummary) <- c("Biome type", "Land use", "Number")
SoyEarthstatBoku_SRdataSummary_ft <- flextable(SoyEarthstatBoku_SRdataSummary) %>%
  add_header_lines(values = "Soy * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(SoyEarthstatBoku_SRdataSummary_ft, path = paste0(outDir, "SoyEarthstatBoku_SRDataSummary.docx"))

####
####
####
####

SoyMapSPAMMapSPAM_SRdata <- SoyEstimatesSR[[2]][["MapSPAMMapSPAM"]] 

nrow(SoyMapSPAMMapSPAM_SRdata)
#[1] 1672

SoyMapSPAMMapSPAM_SRdataSummary <- SoyMapSPAMMapSPAM_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(SoyMapSPAMMapSPAM_SRdataSummary) <- c("Biome type", "Land use", "Number")
SoyMapSPAMMapSPAM_SRdataSummary_ft <- flextable(SoyMapSPAMMapSPAM_SRdataSummary)%>%
  add_header_lines(values = "Soy * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(SoyMapSPAMMapSPAM_SRdataSummary_ft, path = paste0(outDir, "SoyMapSPAMMapSPAM_SRDataSummary.docx"))


#### Wheat  ####

WheatEarthstatBoku_SRdata <- WheatEstimatesSR[[2]][["EarthstatBoku"]] 

nrow(WheatEarthstatBoku_SRdata)
#[1] 3227

WheatEarthstatBoku_SRdataSummary <- WheatEarthstatBoku_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(WheatEarthstatBoku_SRdataSummary) <- c("Biome type", "Land use", "Number")
WheatEarthstatBoku_SRdataSummary_ft <- flextable(WheatEarthstatBoku_SRdataSummary) %>%
  add_header_lines(values = "Wheat * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(WheatEarthstatBoku_SRdataSummary_ft, path = paste0(outDir, "WheatEarthstatBoku_SRDataSummary.docx"))

####
####
####
####

WheatMapSPAMMapSPAM_SRdata <- WheatEstimatesSR[[2]][["MapSPAMMapSPAM"]] 

nrow(WheatMapSPAMMapSPAM_SRdata)
#[1] 2978

WheatMapSPAMMapSPAM_SRdataSummary <- WheatMapSPAMMapSPAM_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(WheatMapSPAMMapSPAM_SRdataSummary) <- c("Biome type", "Land use", "Number")
WheatMapSPAMMapSPAM_SRdataSummary_ft <- flextable(WheatMapSPAMMapSPAM_SRdataSummary)%>%
  add_header_lines(values = "Wheat * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(WheatMapSPAMMapSPAM_SRdataSummary_ft, path = paste0(outDir, "WheatMapSPAMMapSPAM_SRDataSummary.docx"))

#### Rice  ####
RiceEarthstatBoku_SRdata <- RiceEstimatesSR[[2]][["EarthstatBoku"]]

nrow(RiceEarthstatBoku_SRdata)
#[1] 2810

RiceEarthstatBoku_SRdataSummary <- RiceEarthstatBoku_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(RiceEarthstatBoku_SRdataSummary) <- c("Biome type", "Land use", "Number")
RiceEarthstatBoku_SRdataSummary_ft <- flextable(RiceEarthstatBoku_SRdataSummary) %>%
  add_header_lines(values = "Rice * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(RiceEarthstatBoku_SRdataSummary_ft, path = paste0(outDir, "RiceEarthstatBoku_SRDataSummary.docx"))

####
####
####
####

RiceMapSPAMMapSPAM_SRdata <- RiceEstimatesSR[[2]][["MapSPAMMapSPAM"]] 

nrow(RiceMapSPAMMapSPAM_SRdata)
#[1] 1990

RiceMapSPAMMapSPAM_SRdataSummary <- RiceMapSPAMMapSPAM_SRdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(RiceMapSPAMMapSPAM_SRdataSummary) <- c("Biome type", "Land use", "Number")
RiceMapSPAMMapSPAM_SRdataSummary_ft <- flextable(RiceMapSPAMMapSPAM_SRdataSummary)%>%
  add_header_lines(values = "Rice * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(RiceMapSPAMMapSPAM_SRdataSummary_ft, path = paste0(outDir, "RiceMapSPAMMapSPAM_SRDataSummary.docx"))


#Save model statistics 
tab_model(MaizeEstimatesSR[[1]][["EarthstatBoku"]], transform = NULL, file = paste0(outDir, "MaizeEarthstatBoku_SRtab.doc"))
tab_model(MaizeEstimatesSR[[1]][["MapSPAMMapSPAM"]], transform = NULL, file = paste0(outDir, "MaizeMapSPAMMapSPAM_SRtab.doc"))

tab_model(SoyEstimatesSR[[1]][["EarthstatBoku"]], transform = NULL, file = paste0(outDir, "SoyEarthstatBoku_SRtab.doc"))
tab_model(SoyEstimatesSR[[1]][["EarthstatMapSPAM"]], transform = NULL, file = paste0(outDir, "SoyEarthstatMapSPAM_SRtab.doc"))

tab_model(WheatEstimatesSR[[1]][["EarthstatBoku"]], transform = NULL, file = paste0(outDir, "WheatEarthstatBoku_SRtab.doc"))
tab_model(WheatEstimatesSR[[1]][["EarthstatMapSPAM"]], transform = NULL, file = paste0(outDir, "WheatEarthstatMapSPAM_SRtab.doc"))
tab_model(WheatEstimatesSR[[1]][["MapSPAMMapSPAM"]], transform = NULL, file = paste0(outDir, "WheatMapSPAMMapSPAM_SRtab.doc"))
tab_model(WheatEstimatesSR[[1]][["MapSPAMBoku"]], transform = NULL, file = paste0(outDir, "WheatMapSPAMBoku_SRtab.doc"))

tab_model(RiceEstimatesSR[[1]][["EarthstatBoku"]], transform = NULL, file = paste0(outDir, "RiceEarthstatBoku_SRtab.doc"))
tab_model(RiceEstimatesSR[[1]][["EarthstatMapSPAM"]], transform = NULL, file = paste0(outDir, "RiceEarthstatMapSPAM_SRtab.doc"))
tab_model(RiceEstimatesSR[[1]][["MapSPAMMapSPAM"]], transform = NULL, file = paste0(outDir, "RiceMapSPAMMapSPAM_SRtab.doc"))
tab_model(RiceEstimatesSR[[1]][["MapSPAMBoku"]], transform = NULL, file = paste0(outDir, "RiceMapSPAMBoku_SRtab.doc"))

#Save estimates and R2 tables 
MaizeEstimatesSR_ft <- flextable(MaizeEstimatesSR[[7]][1:5, 2:6])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:2, j = 2:3) |>
  merge_at(i = 1:2, j = 4:5) |> 
  ##merge the R2m and R2c cells
  merge_at(i = 3, j = 2:3) |> 
  merge_at(i = 3, j = 4:5) |> 
  merge_at(i = 4, j = 2:3) |> 
  merge_at(i = 4, j = 4:5) |>
  merge_at(i = 5, j = 2:3) |> 
  merge_at(i = 5, j = 4:5) |>
  set_header_labels(values = c("", "Primary vegetation", "Cropland", "Primary vegetation", "Cropland")) |>
  add_header_row(values = c("", "EarthStat", "MapSPAM"), colwidths = c(1,2,2), top = TRUE) |>
  add_header_row(values = c("", "Maize"), colwidths = c(1, 4), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  vline(j=1, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default()) 

save_as_docx(MaizeEstimatesSR_ft, path = paste0(outDir, "MaizeSREstimates.docx"))

#Save estimates and R2 tables 
SoyEstimatesSR_ft <- flextable(SoyEstimatesSR[[7]][1:5, 2:4])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:2, j = 2:3) |>
  ##merge the R2m and R2c cells
  merge_at(i = 3, j = 2:3) |> 
  merge_at(i = 4, j = 2:3) |> 
  merge_at(i = 5, j = 2:3) |> 
  set_header_labels(values = c("", "Primary vegetation", "Cropland")) |>
  add_header_row(values = c("", "EarthStat"), colwidths = c(1,2), top = TRUE) |>
  add_header_row(values = c("", "Soy"), colwidths = c(1, 2), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  vline(j=1, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default()) 

save_as_docx(SoyEstimatesSR_ft, path = paste0(outDir, "SoySREstimates.docx"))


WheatEstimatesSR_ft <- flextable(WheatEstimatesSR[[7]])  |> 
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

save_as_docx(WheatEstimatesSR_ft, path = paste0(outDir, "WheatSREstimates.docx"))

RiceEstimatesSR_ft <- flextable(RiceEstimatesSR[[7]])  |> 
  merge_at(i = 1:5, j = 1) |>
  merge_at(i = 6:10, j = 1) |>
  merge_at(i = 1:2, j = 3:4) |>
  merge_at(i = 1:2, j = 5:6) |>
  merge_at(i = 6:7, j = 3:4) |>
  merge_at(i = 6:7, j = 5:6) |>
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
  
save_as_docx(RiceEstimatesSR_ft, path = paste0(outDir, "RiceSREstimates.docx"))


