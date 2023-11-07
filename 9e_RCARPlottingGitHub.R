##############################################################################
##############################################################################
###                                                                        ###
##########        RCAR MODELS - Supplementary figures      ############## 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the species richness models for maize yield based on the Earthstat and MapSPAM data. 

dataDir <- "9_RCARModelOutputs/"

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
MaizeRCARmodel <- readRDS(paste0(dataDir, "MaizeEarthstatBoku_select_RCAR.rds"))
SoyRCARmodel <- readRDS(paste0(dataDir, "SoyEarthstatBoku_select_RCAR.rds"))
WheatRCARmodel <- readRDS(paste0(dataDir, "WheatEarthstatBoku_select_RCAR.rds"))
RiceRCARmodel <- readRDS(paste0(dataDir, "RiceEarthstatBoku_select_RCAR.rds"))

#EarthStat MapSPAM comparison
MaizeEstimatesRCAR <- readRDS(paste0(dataDir, "MaizeEstimates_RCAR.rds"))
SoyEstimatesRCAR <- readRDS(paste0(dataDir, "SoyEstimates_RCAR.rds"))
WheatEstimatesRCAR <- readRDS(paste0(dataDir, "WheatEstimates_RCAR.rds"))
RiceEstimatesRCAR <- readRDS(paste0(dataDir, "RiceEstimates_RCAR.rds"))

#Save model selection stats tables
dfs <- list(MaizeRCARmodel[["stats"]],
            SoyRCARmodel[["stats"]],
            WheatRCARmodel[["stats"]],
            RiceRCARmodel[["stats"]])

cropNames <- c("Maize", "Soy", "Wheat", "Rice")

for (i in 1:length(dfs)){
  dfs[[i]]$P <- ifelse(dfs[[i]]$P<0.001, "<0.001", round(dfs[[i]]$P, 3))
  print(dfs[[i]]$P)
  dfs[[i]]$ChiSq <- round(dfs[[i]]$ChiSq, 2)
  dfs[[i]]$dAIC <- round(dfs[[i]]$dAIC, 2)
  ft <- flextable(dfs[[i]])
  save_as_docx(ft, path = paste0(outDir, cropNames[[i]], "RCARmodelSelectionStats.docx"))
  rm(ft)
}


####  Save data distribution  ####
#### Maize  ####
MaizeEarthstatBoku_RCARdata <- MaizeEstimatesRCAR[[2]][["EarthstatBoku"]] 
MaizeEarthstatBoku_RCARdataSummary <- MaizeEarthstatBoku_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(MaizeEarthstatBoku_RCARdataSummary) <- c("Biome type", "Land use", "Number")
MaizeEarthstatBoku_RCARdataSummary_ft <- flextable(MaizeEarthstatBoku_RCARdataSummary) %>%
  add_header_lines(values = "Maize * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(MaizeEarthstatBoku_RCARdataSummary_ft, path = paste0(outDir, "MaizeEarthstatBoku_RCARDataSummary.docx"))

####
####
####
####

MaizeMapSPAMMapSPAM_RCARdata <- MaizeEstimatesRCAR[[2]][["MapSPAMMapSPAM"]] 
MaizeMapSPAMMapSPAM_RCARdataSummary <- MaizeMapSPAMMapSPAM_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(MaizeMapSPAMMapSPAM_RCARdataSummary) <- c("Biome type", "Land use", "Number")
MaizeMapSPAMMapSPAM_RCARdataSummary_ft <- flextable(MaizeMapSPAMMapSPAM_RCARdataSummary)%>%
  add_header_lines(values = "Maize * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(MaizeMapSPAMMapSPAM_RCARdataSummary_ft, path = paste0(outDir, "MaizeMapSPAMMapSPAM_RCARDataSummary.docx"))

#### Soy  ####
SoyEarthstatBoku_RCARdata <- SoyEstimatesRCAR[[2]][["EarthstatBoku"]] 
SoyEarthstatBoku_RCARdataSummary <- SoyEarthstatBoku_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(SoyEarthstatBoku_RCARdataSummary) <- c("Biome type", "Land use", "Number")
SoyEarthstatBoku_RCARdataSummary_ft <- flextable(SoyEarthstatBoku_RCARdataSummary) %>%
  add_header_lines(values = "Soy * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(SoyEarthstatBoku_RCARdataSummary_ft, path = paste0(outDir, "SoyEarthstatBoku_RCARDataSummary.docx"))

####
####
####
####

SoyMapSPAMMapSPAM_RCARdata <- SoyEstimatesRCAR[[2]][["MapSPAMMapSPAM"]] 
SoyMapSPAMMapSPAM_RCARdataSummary <- SoyMapSPAMMapSPAM_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(SoyMapSPAMMapSPAM_RCARdataSummary) <- c("Biome type", "Land use", "Number")
SoyMapSPAMMapSPAM_RCARdataSummary_ft <- flextable(SoyMapSPAMMapSPAM_RCARdataSummary)%>%
  add_header_lines(values = "Soy * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(SoyMapSPAMMapSPAM_RCARdataSummary_ft, path = paste0(outDir, "SoyMapSPAMMapSPAM_RCARDataSummary.docx"))



#### Wheat  ####

WheatEarthstatBoku_RCARdata <- WheatEstimatesRCAR[[2]][["EarthstatBoku"]] 
WheatEarthstatBoku_RCARdataSummary <- WheatEarthstatBoku_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(WheatEarthstatBoku_RCARdataSummary) <- c("Biome type", "Land use", "Number")
WheatEarthstatBoku_RCARdataSummary_ft <- flextable(WheatEarthstatBoku_RCARdataSummary) %>%
  add_header_lines(values = "Wheat * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(WheatEarthstatBoku_RCARdataSummary_ft, path = paste0(outDir, "WheatEarthstatBoku_RCARDataSummary.docx"))

####
####
####
####

WheatMapSPAMMapSPAM_RCARdata <- WheatEstimatesRCAR[[2]][["MapSPAMMapSPAM"]] 
WheatMapSPAMMapSPAM_RCARdataSummary <- WheatMapSPAMMapSPAM_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(WheatMapSPAMMapSPAM_RCARdataSummary) <- c("Biome type", "Land use", "Number")
WheatMapSPAMMapSPAM_RCARdataSummary_ft <- flextable(WheatMapSPAMMapSPAM_RCARdataSummary)%>%
  add_header_lines(values = "Wheat * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(WheatMapSPAMMapSPAM_RCARdataSummary_ft, path = paste0(outDir, "WheatMapSPAMMapSPAM_RCARDataSummary.docx"))

#### Rice  ####
RiceEarthstatBoku_RCARdata <- RiceEstimatesRCAR[[2]][["EarthstatBoku"]] 
RiceEarthstatBoku_RCARdataSummary <- RiceEarthstatBoku_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(RiceEarthstatBoku_RCARdataSummary) <- c("Biome type", "Land use", "Number")
RiceEarthstatBoku_RCARdataSummary_ft <- flextable(RiceEarthstatBoku_RCARdataSummary) %>%
  add_header_lines(values = "Rice * Earthstat", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(RiceEarthstatBoku_RCARdataSummary_ft, path = paste0(outDir, "RiceEarthstatBoku_RCARDataSummary.docx"))

####
####
####
####

RiceMapSPAMMapSPAM_RCARdata <- RiceEstimatesRCAR[[2]][["MapSPAMMapSPAM"]] 
RiceMapSPAMMapSPAM_RCARdataSummary <- RiceMapSPAMMapSPAM_RCARdata %>%
  group_by(biome2groups, LandUse) %>%
  dplyr::summarize(n()) %>%
  as.data.frame()

colnames(RiceMapSPAMMapSPAM_RCARdataSummary) <- c("Biome type", "Land use", "Number")
RiceMapSPAMMapSPAM_RCARdataSummary_ft <- flextable(RiceMapSPAMMapSPAM_RCARdataSummary)%>%
  add_header_lines(values = "Rice * MapSPAM", top = TRUE) %>%
  align(align = "center", part = "all")
save_as_docx(RiceMapSPAMMapSPAM_RCARdataSummary_ft, path = paste0(outDir, "RiceMapSPAMMapSPAM_RCARDataSummary.docx"))


#Save model statistics 
tab_model(MaizeEstimatesRCAR[[1]][[1]], transform = NULL, file = paste0(outDir, "MaizeEarthstatBoku_RCARtab.doc"))
tab_model(MaizeEstimatesRCAR[[1]][[2]], transform = NULL, file = paste0(outDir, "MaizeEarthstatMapSPAM_RCARtab.doc"))
tab_model(MaizeEstimatesRCAR[[1]][[3]], transform = NULL, file = paste0(outDir, "MaizeMapSPAMMapSPAM_RCARtab.doc"))
tab_model(MaizeEstimatesRCAR[[1]][[4]], transform = NULL, file = paste0(outDir, "MaizeMapSPAMBoku_RCARtab.doc"))

tab_model(SoyEstimatesRCAR[[1]][[1]], transform = NULL, file = paste0(outDir, "SoyEarthstatBoku_RCARtab.doc"))
tab_model(SoyEstimatesRCAR[[1]][[2]], transform = NULL, file = paste0(outDir, "SoyEarthstatMapSPAM_RCARtab.doc"))
tab_model(SoyEstimatesRCAR[[1]][[3]], transform = NULL, file = paste0(outDir, "SoyMapSPAMMapSPAM_RCARtab.doc"))
tab_model(SoyEstimatesRCAR[[1]][[4]], transform = NULL, file = paste0(outDir, "SoyMapSPAMBoku_RCARtab.doc"))

tab_model(WheatEstimatesRCAR[[1]][[1]], transform = NULL, file = paste0(outDir, "WheatEarthstatBoku_RCARtab.doc"))
tab_model(WheatEstimatesRCAR[[1]][[2]], transform = NULL, file = paste0(outDir, "WheatEarthstatMapSPAM_RCARtab.doc"))
tab_model(WheatEstimatesRCAR[[1]][[3]], transform = NULL, file = paste0(outDir, "WheatMapSPAMMapSPAM_RCARtab.doc"))
tab_model(WheatEstimatesRCAR[[1]][[4]], transform = NULL, file = paste0(outDir, "WheatMapSPAMBoku_RCARtab.doc"))

tab_model(RiceEstimatesRCAR[[1]][[1]], transform = NULL, file = paste0(outDir, "RiceEarthstatBoku_RCARtab.doc"))
tab_model(RiceEstimatesRCAR[[1]][[2]], transform = NULL, file = paste0(outDir, "RiceEarthstatMapSPAM_RCARtab.doc"))
tab_model(RiceEstimatesRCAR[[1]][[3]], transform = NULL, file = paste0(outDir, "RiceMapSPAMMapSPAM_RCARtab.doc"))
tab_model(RiceEstimatesRCAR[[1]][[4]], transform = NULL, file = paste0(outDir, "RiceMapSPAMBoku_RCARtab.doc"))

#Save estimates and R2 tables 
MaizeEstimatesRCAR_ft <- flextable(MaizeEstimatesRCAR[[7]])  |> 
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

save_as_docx(MaizeEstimatesRCAR_ft, path = paste0(outDir, "MaizeEstimatesRCAR.docx"))

SoyEstimatesRCAR_ft <- flextable(SoyEstimatesRCAR[[7]])  |> 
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
  add_header_row(values = c("", "Soy"), colwidths = c(2, 4), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  bold(part = "body", i = 8) |>
  vline(j=2, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default()) |>
  hline(i=7:10, border = fp_border_default())

save_as_docx(SoyEstimatesRCAR_ft, path = paste0(outDir, "SoyEstimatesRCAR.docx"))


WheatEstimatesRCAR_ft <- flextable(WheatEstimatesRCAR[[7]][1:5, 2:4])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:2, j = 2:3) |>
  ##merge the R2m and R2c cells
  merge_at(i = 3, j = 2:3) |> 
  merge_at(i = 4, j = 2:3) |> 
  merge_at(i = 5, j = 2:3) |> 
  set_header_labels(values = c("", "Primary vegetation", "Cropland")) |>
  add_header_row(values = c("", "EarthStat"), colwidths = c(1,2), top = TRUE) |>
  add_header_row(values = c("", "Wheat"), colwidths = c(1, 2), top = TRUE) |>
  theme_alafoli() |>
  align(align = "center", part = "all") |>
  bold(part = "head", i = 1) |>
  bold(part = "body", i = 3) |>
  vline(j=1, border = fp_border_default()) |>
  hline(i=2:5, border = fp_border_default())

save_as_docx(WheatEstimatesRCAR_ft, path = paste0(outDir, "WheatEstimatesRCAR.docx"))

RiceEstimatesRCAR_ft <- flextable(RiceEstimatesRCAR[[7]])  |> 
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

save_as_docx(RiceEstimatesRCAR_ft, path = paste0(outDir, "RiceEstimatesRCAR.docx"))


