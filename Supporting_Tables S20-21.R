##%###############################################################%##
#                                                                   #
####               Supplementary Tables S20-21                  ####
#                                                                   #
##%###############################################################%##

dataDir <- "../results/Supporting_figures/"
outDir <- "../results/Supporting_tables/"


if(!dir.exists(outDir)) dir.create(outDir)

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


load(paste0(dataDir, "NonCropComparisonModels.rda"))
load(paste0(dataDir, "CropComparisonModels.rda"))



#I add the land conversion models to the crop models lists
#create a list of all the negative binomial models; rearrange them so they fit the order used in the paper (conversion and then crop models)
NegBinomModels[2:5] <- NegBinomModels #move the crop models in the 2-5 positions
NegBinomModels[[1]] <- NonCropNegBinomModel #move the conversion model in the first position 

#create a list of all original and Bayesian models; rearrange them so they fit the order used in the paper (conversion and then crop models)
AllOrigModels <- vector(mode = "list", length = 15)
AllOrigModels[c(1, 6, 11)] <- NonCropOrigModels
AllOrigModels[c(2:5, 7:10, 12:15)] <- OrigModels

AllBayModels <- vector(mode = "list", length = 15)
AllBayModels[c(1, 6, 11)] <- NonCropBayModels
AllBayModels[c(2:5, 7:10, 12:15)] <- BayModels



######################

####  Figure S20  ####

######################
#I create a separate list for the crop and land conversion species richness models for the negative binomial comparison with the original models
SROrigModels <- AllOrigModels[1:5]

ModelNames <- c("Land conversion - Species richness",
                "Maize - Species richness",
                "Soy - Species richness",
                "Wheat - Species richness",
                "Rice - Species richness")


PoiNbinomCompDFlist <- vector("list", length = length(NegBinomModels))

PoiNbinomCompDF <- data.frame(matrix(nrow = 0, ncol = 6))
colnames(PoiNbinomCompDF) <- c("Model", "Fixed effects", "Poisson estimate", "Poisson std. error", "Neg. binomial estimate", "Neg. binomial est. error")
for(i in 1:length(PoiNbinomCompDFlist)){
  print(i)
  PoiNbinomCompDFlist[[i]] <- data.frame(ModelNames[i], rownames(summary(SROrigModels[[i]])$ coefficients$cond), 
                                         round(summary(SROrigModels[[i]])$ coefficients$cond[,1:2], 2), 
                                         round(summary(NegBinomModels[[i]])$ coefficients$cond[,1:2], 2),row.names = NULL)
  colnames(PoiNbinomCompDFlist[[i]]) <- c("Model", "Fixed effects", "Poisson estimate", "Poisson std. error", "Neg. binomial estimate", "Neg. binomial est. error")
  PoiNbinomCompDF <- rbind(PoiNbinomCompDF, PoiNbinomCompDFlist[[i]])
}

ft <- flextable(PoiNbinomCompDF) |>
  merge_at(i = 1:11, j = 1) %>%
  merge_at(i = 12:20, j = 1) %>%
  merge_at(i = 21:25, j = 1) %>%
  merge_at(i = 26:37, j = 1) %>%
  merge_at(i = 38:44, j = 1) %>%
  save_as_docx(path = paste0(outDir, "TableS20_PoiNbinomCompDFCompDF25042024.docx"))

######################

####  Figure S21  ####

######################


CompDFlist <- vector("list", length = length(AllOrigModels))

ModelNames <- c("Land conversion - Species richness",
                "Maize - Species richness",
                "Soy - Species richness",
                "Wheat - Species richness",
                "Rice - Species richness", 
                "Land conversion - Total abundance",
                "Maize - Total abundance",
                "Soy - Total abundance",
                "Wheat - Total abundance",
                "Rice - Total abundance",
                "Land conversion - RCAR",
                "Maize - RCAR",
                "Soy - RCAR", 
                "Wheat - RCAR", 
                "Rice - RCAR")

CompDF <- data.frame(matrix(nrow = 0, ncol = 6))
colnames(CompDF) <- c("Model", "Fixed effects", "Frequentist estimate", "Frequentist std. error", "Bayesian estimate", "Bayesian est. error")
for(i in 1:length(CompDFlist)){
  CompDFlist[[i]] <- data.frame(ModelNames[i], 
                                rownames(fixed.effects(AllBayModels[[i]])), 
                                round(summary(AllOrigModels[[i]])$ coefficients$cond[,1:2], 2), 
                                round(fixed.effects(AllBayModels[[i]])[,1:2], 2), row.names = NULL)
  colnames(CompDFlist[[i]]) <- c("Model", "Fixed effects", "Frequentist estimate", "Frequentist std. error", "Bayesian estimate", "Bayesian est. error")
  CompDF <- rbind(CompDF, CompDFlist[[i]])
}

ft <- flextable(CompDF) |>
  merge_at(i = 1:11, j = 1) %>%
  merge_at(i = 12:20, j = 1) %>%
  merge_at(i = 21:25, j = 1) %>%
  merge_at(i = 26:37, j = 1) %>%
  merge_at(i = 38:44, j = 1) %>%
  merge_at(i = 45:53, j = 1) %>%
  merge_at(i = 54:66, j = 1) %>%
  merge_at(i = 67:75, j = 1) %>%
  merge_at(i = 76:87, j = 1) %>%
  merge_at(i = 88:98, j = 1) %>%
  merge_at(i = 99:110, j = 1) %>%
  merge_at(i = 111:122, j = 1) %>%
  merge_at(i = 123:131, j = 1) %>%
  merge_at(i = 132:139, j = 1) %>%
  merge_at(i = 140:148, j = 1) %>%
  save_as_docx(path = paste0(outDir, "TableS21_CompDF.docx"))
