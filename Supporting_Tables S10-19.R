##%###############################################################%##
#                                                                   #
####        Supplementary tables S10-S19                          ####
#                                                                   #
##%###############################################################%##

# directories
SRdataDir <- "../results/6_SpeciesRichnessModelOutputs/"
AbdataDir <- "../results/7_AbundanceModelOutputs/"
RCARdataDir <- "../results/8_RCARModelOutputs/"

outDir <- "../results/Supporting_tables/"

#Packages

library(unikn)
library(tidyr)
library(flextable)
library(MuMIn)
library(dplyr)
library(gridGraphics)
library(brms)

#run my functions
source("00a_Functions.R")

#EarthStat MapSPAM comparison
#Species richness
MaizeEstimatesSR <- readRDS(paste0(SRdataDir, "MaizeEstimates_SR.rds"))
SoyEstimatesSR <- readRDS(paste0(SRdataDir, "SoyEstimates_SR.rds"))
WheatEstimatesSR <- readRDS(paste0(SRdataDir, "WheatEstimates_SR.rds"))
RiceEstimatesSR <- readRDS(paste0(SRdataDir, "RiceEstimates_SR.rds"))
#Abundance
MaizeEstimatesAb <- readRDS(paste0(AbdataDir, "MaizeEstimates_Ab.rds"))
SoyEstimatesAb <- readRDS(paste0(AbdataDir, "SoyEstimates_Ab.rds"))
WheatEstimatesAb <- readRDS(paste0(AbdataDir, "WheatEstimates_Ab.rds"))
RiceEstimatesAb <- readRDS(paste0(AbdataDir, "RiceEstimates_Ab.rds"))
#RCAR
MaizeEstimatesRCAR <- readRDS(paste0(RCARdataDir, "MaizeEstimates_RCAR.rds"))
SoyEstimatesRCAR <- readRDS(paste0(RCARdataDir, "SoyEstimates_RCAR.rds"))
WheatEstimatesRCAR <- readRDS(paste0(RCARdataDir, "WheatEstimates_RCAR.rds"))
RiceEstimatesRCAR <- readRDS(paste0(RCARdataDir, "RiceEstimates_RCAR.rds"))

#Species richness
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

save_as_docx(MaizeEstimatesSR_ft, path = paste0(outDir, "TableS10_MaizeSREstimates.docx"))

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

save_as_docx(WheatEstimatesSR_ft, path = paste0(outDir, "TableS11_WheatSREstimates.docx"))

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

save_as_docx(RiceEstimatesSR_ft, path = paste0(outDir, "TableS12_RiceSREstimates.docx"))



#Total abundance 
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

save_as_docx(MaizeEstimatesAb_ft, path = paste0(outDir, "TableS13_MaizeEstimatesAb.docx"))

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

save_as_docx(SoyEstimatesAb_ft, path = paste0(outDir, "TableS14_SoyEstimatesAb.docx"))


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

save_as_docx(WheatEstimatesAb_ft, path = paste0(outDir, "TableS15_WheatEstimatesAb.docx"))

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

save_as_docx(RiceEstimatesAb_ft, path = paste0(outDir, "TableS16_RiceEstimatesAb.docx"))

#RCAR 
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

save_as_docx(MaizeEstimatesRCAR_ft, path = paste0(outDir, "TableS17_MaizeEstimatesRCAR.docx"))

SoyEstimatesRCAR_ft <- flextable(SoyEstimatesRCAR[[7]])  |> 
  #merge the cells with the same percentage change
  merge_at(i = 1:5, j = 1) |>
  merge_at(i = 6:10, j = 1) |>
  ##merge the R2m and R2c cells
  merge_at(i = 1, j = 3:4) |> 
  merge_at(i = 1, j = 5:6) |>
  merge_at(i = 2, j = 3:4) |> 
  merge_at(i = 2, j = 5:6) |>
  merge_at(i = 3, j = 3:4) |> 
  merge_at(i = 3, j = 5:6) |> 
  merge_at(i = 4, j = 3:4) |> 
  merge_at(i = 4, j = 5:6) |>
  merge_at(i = 5, j = 3:4) |> 
  merge_at(i = 5, j = 5:6) |>
  merge_at(i = 6, j = 3:4) |> 
  merge_at(i = 6, j = 5:6) |>
  merge_at(i = 7, j = 3:4) |> 
  merge_at(i = 7, j = 5:6) |>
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

save_as_docx(SoyEstimatesRCAR_ft, path = paste0(outDir, "TableS18_SoyEstimatesRCAR.docx"))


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

save_as_docx(RiceEstimatesRCAR_ft, path = paste0(outDir, "TableS19_RiceEstimatesRCAR.docx"))



