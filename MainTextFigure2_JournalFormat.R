############################################
####          MAIN TEXT - FIG 2         ####
############################################

dataDir <- "../results/5_Non-cropModelOutputs/"
outDir <- "../results/MainTextFigures/"

SupplTablesDir <- "../results/Supporting_tables/"

if(!dir.exists(outDir)) dir.create(outDir)

#Packages
library(predictsFunctions)
library(StatisticalModels)
library(scales)
library(glmmTMB)
library(car)
library(stats)

#run my functions
source("00a_Functions.R")
source("00b_GLMERSelect_TMB.R")
source("00f_PredictGLMERRandIter.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))

#data upload - objects that contain the best model, the data used to run the model, the selection statistics and the best model formula
LandscapeCategM_SR <- readRDS(paste0(dataDir, "LandscapeCategM_SR.rds"))
LandscapeCategM_Ab <- readRDS(paste0(dataDir, "LandscapeCategM_Ab.rds"))
LandscapeCategM_RCAR <- readRDS(paste0(dataDir, "LandscapeCategM_RCAR.rds"))

NonCropModelDF_SR <- LandscapeCategM_SR$data
NonCropModelDF_Ab <- LandscapeCategM_Ab$data
NonCropModelDF_RCAR <- LandscapeCategM_RCAR$data

####  PREPARE DATA FOR PLOTTING ####
####  SPECIES RICHNESS  ####
set.seed(5)
SRpred_tab <- data.frame()

for(i in levels(NonCropModelDF_SR$PrimVegAgrCateg)){
  for(z in levels(NonCropModelDF_SR$biome2groups)){
    df <- data.frame(PrimVegAgrCateg = i,
                     biome2groups = z,
                     annual_mean_temp_std = median(NonCropModelDF_SR$annual_mean_temp_std),
                     annual_precip_log_std = median(NonCropModelDF_SR$annual_precip_log_std),
                     hum_occ_reproj_log_std = median(NonCropModelDF_SR$hum_occ_reproj_log_std), #approximately 1500 years of human occupation
                     Species_richness = 0)
    SRpred_tab <- rbind(SRpred_tab, df)
  }
}


SRpred_tab$PrimVegAgrCateg <- factor(SRpred_tab$PrimVegAgrCateg,
                                     levels = c("PV_nat_landscape","PV_agr_landscape","Cropland_nat_landscape","Cropland_agr_landscape"))
SRpred_tab$biome2groups <- factor(SRpred_tab$biome2groups)

#sample the variance-covariance matrix for plotting
resultSR <- PredictGLMERRandIter(model = LandscapeCategM_SR[["model"]], data = SRpred_tab)
resultSR_transformed <- exp(resultSR)

resultSR_scaled <- matrix(NA, nrow = nrow(resultSR_transformed), ncol = ncol(resultSR_transformed)) #we scale the results by the primary vegetation in natural habitats for each tropical/non-tropical category
for(i in 1:8){
  if(i%%2 == 0){
    #print(i%%10)
    resultSR_scaled[i,] <- resultSR_transformed[i,]/resultSR_transformed[2,]
  }else{
    #print(i%%10)
    resultSR_scaled[i,] <- resultSR_transformed[i,]/resultSR_transformed[1,]
  }
}

resultSR_scaled <- (resultSR_scaled*100) - 100
rownames(resultSR_scaled) <- paste(SRpred_tab$PrimVegAgrCateg, SRpred_tab$biome2groups, sep = "_")

####  ABUNDANCE ####
Abpred_tab <- data.frame()

for(i in levels(NonCropModelDF_Ab$PrimVegAgrCateg)){
  for(z in levels(NonCropModelDF_Ab$biome2groups)){
    df <- data.frame(PrimVegAgrCateg = i,
                     biome2groups = z,
                     annual_mean_temp_std = median(NonCropModelDF_Ab$annual_mean_temp_std),
                     annual_precip_log_std = median(NonCropModelDF_Ab$annual_precip_log_std),
                     hum_occ_reproj_log_std = median(NonCropModelDF_Ab$hum_occ_reproj_log_std), #approximately 1500 years of human occupation
                     Log_total_abundance = 0)
    Abpred_tab <- rbind(Abpred_tab, df)
  }
}


Abpred_tab$PrimVegAgrCateg <- factor(Abpred_tab$PrimVegAgrCateg,
                                     levels = c("PV_nat_landscape","PV_agr_landscape","Cropland_nat_landscape","Cropland_agr_landscape"))
Abpred_tab$biome2groups <- factor(Abpred_tab$biome2groups)

#sample the variance-covariance matrix for plotting
resultAb <- PredictGLMERRandIter(model = LandscapeCategM_Ab[["model"]], data = Abpred_tab)
resultAb_transformed <- exp(resultAb)

resultAb_scaled <- matrix(NA, nrow = nrow(resultAb_transformed), ncol = ncol(resultAb_transformed)) #we scale the results by the primary vegetation in natural habitats for each tropical/non-tropical category
for(i in 1:8){
  if(i%%2 == 0){
    #print(i%%10)
    resultAb_scaled[i,] <- resultAb_transformed[i,]/resultAb_transformed[2,]
  }else{
    #print(i%%10)
    resultAb_scaled[i,] <- resultAb_transformed[i,]/resultAb_transformed[1,]
  }
}

resultAb_scaled <- (resultAb_scaled*100) - 100
rownames(resultAb_scaled) <- paste(Abpred_tab$PrimVegAgrCateg, Abpred_tab$biome2groups, sep = "_")

####  RCAR  ####
RCARpred_tab <- data.frame()

for(i in levels(NonCropModelDF_RCAR$PrimVegAgrCateg)){
  for(z in levels(NonCropModelDF_RCAR$biome2groups)){
    df <- data.frame(PrimVegAgrCateg = i,
                     biome2groups = z,
                     annual_mean_temp_std = median(NonCropModelDF_RCAR$annual_mean_temp_std),
                     annual_precip_log_std = median(NonCropModelDF_RCAR$annual_precip_log_std),
                     hum_occ_reproj_log_std = median(NonCropModelDF_RCAR$hum_occ_reproj_log_std), #approximately 1500 years of human occupation
                     RCAR_55km = 0)
    RCARpred_tab <- rbind(RCARpred_tab, df)
  }
}


RCARpred_tab$PrimVegAgrCateg <- factor(RCARpred_tab$PrimVegAgrCateg,
                                       levels = c("PV_nat_landscape","PV_agr_landscape","Cropland_nat_landscape","Cropland_agr_landscape"))
RCARpred_tab$biome2groups <- factor(RCARpred_tab$biome2groups)

#sample the variance-covariance matrix for plotting
resultRCAR <- PredictGLMERRandIter(model = LandscapeCategM_RCAR[["model"]], data = RCARpred_tab)
resultRCAR_transformed <- 10^resultRCAR

resultRCAR_scaled <- matrix(NA, nrow = nrow(resultRCAR_transformed), ncol = ncol(resultRCAR_transformed)) #we scale the results by the primary vegetation in natural habitats for each tropical/non-tropical category
for(i in 1:8){
  if(i%%2 == 0){
    #print(i%%10)
    resultRCAR_scaled[i,] <- resultRCAR_transformed[i,]/resultRCAR_transformed[2,]
  }else{
    #print(i%%10)
    resultRCAR_scaled[i,] <- resultRCAR_transformed[i,]/resultRCAR_transformed[1,]
  }
}

resultRCAR_scaled <- (resultRCAR_scaled*100) - 100
rownames(resultRCAR_scaled) <- paste(RCARpred_tab$PrimVegAgrCateg, RCARpred_tab$biome2groups, sep = "_")

# SELECT DATA FOR PLOTTING  #
### TROPICAL  ###
resultSR_trop <- resultSR_scaled[grepl("_tropical", rownames(resultSR_scaled)), ]
resultAb_trop <- resultAb_scaled[grepl("_tropical", rownames(resultAb_scaled)), ]
resultRCAR_trop <- resultRCAR_scaled[grepl("_tropical", rownames(resultRCAR_scaled)), ]

### NON-TROPICAL  ###
resultSR_nontrop <- resultSR_scaled[grepl("_non-tropical", rownames(resultSR_scaled)), ]
resultAb_nontrop <- resultAb_scaled[grepl("_non-tropical", rownames(resultAb_scaled)), ]
resultRCAR_nontrop <- resultRCAR_scaled[grepl("_non-tropical", rownames(resultRCAR_scaled)), ]

SRtrop <- apply(X = resultSR_trop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)
Abtrop <- apply(X = resultAb_trop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)
RCARtrop <- apply(X = resultRCAR_trop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)

SRnontrop <- apply(X = resultSR_nontrop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)
Abnontrop <- apply(X = resultAb_nontrop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)
RCARnontrop <- apply(X = resultRCAR_nontrop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)

#PLOTTING
#main text figure 1
pdf(file = paste0(outDir, "Figure2_ConversionModels.pdf"), width=7.1, height=7.3)

MyLabels <- c("Primary\nvegetation\nin natural\nlandscapes",
              "Primary\nvegetation\nin human-modified\nlandscapes",
              "Cropland\nin\nnatural\nlandscapes",
              "Cropland\nin\nhuman-modified\nlandscapes")

par(mfcol = c(3,2), 
    #cex = 1.23, 
    mar = c(3.5,4,3.5,1), 
    omi=c(0.5,0.1,0.2,0)#,
    #xpd = NA
    )

#layout.matrix <- matrix(c(1,1,2,4,3,5), nrow = 3, ncol = 2, byrow = TRUE)
#layout(mat = layout.matrix)

predRange <- max(SRtrop["97.5%",], na.rm = T) - min(SRtrop["2.5%",], na.rm = T)

plotLims <- c(min(SRtrop["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(SRtrop["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "Species richness difference (%)",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1,
     cex.axis = 1.4,
     cex.lab = 1.4
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(SRtrop["50%",]), 
       yplus = unname(SRtrop["97.5%",]),
       yminus = unname(SRtrop["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 1.5, 
       las = 1
)

mtext(side = 3, line = 0, "a", adj = 0, cex = 1.2)
mtext(side = 3, line = 1, "Geographically undifferentiated effects", adj = 0.5, cex = 1)

Xs <- 1:4
Ys <- unname(SRtrop["97.5%",]) + 10
Ns <- table(NonCropModelDF_SR[NonCropModelDF_SR$biome2groups == "tropical",c("PrimVegAgrCateg")])

text(Xs, Ys, paste("N =", Ns), cex = 1.4)

legend(#"topright", 
  #inset = c(-1, 0),
  6, 10,
  col = c("green3", "black"), 
  c("Natural landscapes", 
    "Modified landscapes"), 
  lwd = rep(2.5, 5),
  lty = rep(1, 4), 
  cex = 1.5, bty = "n", xpd = NA)

### ABUNDANCE ###
predRange <- max(Abtrop["97.5%",], na.rm = T) - min(Abtrop["2.5%",], na.rm = T)

plotLims <- c(min(Abtrop["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(Abtrop["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "Total abundance difference (%)",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1,
     cex.axis = 1.4,
     cex.lab = 1.4
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(Abtrop["50%",]), 
       yplus = unname(Abtrop["97.5%",]),
       yminus = unname(Abtrop["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 1.5, 
       las = 1
)


mtext(side = 3, line = -0.5, "b", adj = 0, cex = 1.2)
mtext(side = 3, line = 1, "Tropical regions", adj = 0.5, cex = 1)

Ys <- unname(Abtrop["97.5%",]) + 10
Ns <- table(NonCropModelDF_Ab[NonCropModelDF_Ab$biome2groups == "tropical",c("PrimVegAgrCateg")])

text(Xs, Ys, paste("N =", Ns), cex = 1.4)

### RCAR  ###

predRange <- max(RCARtrop["97.5%",], na.rm = T) - min(RCARtrop["2.5%",], na.rm = T)

plotLims <- c(min(RCARtrop["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(RCARtrop["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "RCAR difference (%)",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1,
     cex.axis = 1.4,
     cex.lab = 1.4
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(RCARtrop["50%",]), 
       yplus = unname(RCARtrop["97.5%",]),
       yminus = unname(RCARtrop["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 1.5, 
       las = 1
)

mtext(side = 3, line = -1, "c", adj = 0, cex = 1.2)

Ys <- unname(RCARtrop["97.5%",]) + 25
Ns <- table(NonCropModelDF_RCAR[NonCropModelDF_RCAR$biome2groups == "tropical",c("PrimVegAgrCateg")])

text(Xs, Ys, paste("N =", Ns), cex = 1.4)

mtext(text = MyLabels,
      side = 1,
      outer = TRUE,
      at = c(0.13, 0.23, 0.325, 0.42),
      #adj = c(0.15, 0.4, 0.65, 0.87),
      line = -3,
      padj = 1,
      cex = 0.6)


#empy plot


plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5),
     ylim = plotLims, xlab = NA, ylab = "",
     yaxt = "n",
     xaxt = "n",
     #xlab = MyLabels,
     bty = "n",
     las = 1,
     type = "n"
     #main = main,
     #yaxp = yaxp
)


################################
################################
################################
##########  NON-TROP  ##########
################################
################################
################################

### ABUNDANCE ###
predRange <- max(Abnontrop["97.5%",], na.rm = T) - min(Abnontrop["2.5%",], na.rm = T)

plotLims <- c(min(Abnontrop["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(Abnontrop["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1,
     cex.axis = 1.4,
     cex.lab = 1.4
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(Abnontrop["50%",]), 
       yplus = unname(Abnontrop["97.5%",]),
       yminus = unname(Abnontrop["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 1.5
)


mtext(side = 3, line = -0.5, "d", adj = 0, cex = 1.2)
mtext(side = 3, line = 1, "Non-tropical regions", adj = 0.5, cex = 1)

Ys <- unname(Abnontrop["97.5%",]) + 10
Ns <- table(NonCropModelDF_Ab[NonCropModelDF_Ab$biome2groups == "non-tropical",c("PrimVegAgrCateg")])

text(Xs, Ys, paste("N =", Ns), cex = 1.4)

### RCAR  ###

predRange <- max(RCARnontrop["97.5%",], na.rm = T) - min(RCARnontrop["2.5%",], na.rm = T)

plotLims <- c(min(RCARnontrop["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(RCARnontrop["97.5%",], na.rm = T) + 0.15 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1,
     cex.axis = 1.4,
     cex.lab = 1.4
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(RCARnontrop["50%",]), 
       yplus = unname(RCARnontrop["97.5%",]),
       yminus = unname(RCARnontrop["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 1.5
)

mtext(side = 3, line = -1, "e", adj = 0, cex = 1.2)

Ys <- unname(RCARnontrop["97.5%",]) + 20
Ns <- table(NonCropModelDF_RCAR[NonCropModelDF_RCAR$biome2groups == "non-tropical",c("PrimVegAgrCateg")])

text(Xs, Ys, paste("N =", Ns), cex = 1.4)

mtext(text = MyLabels,
      side = 1,
      outer = TRUE,
      at = c(0.63, 0.73, 0.825, 0.92),
      #adj = c(0.15, 0.4, 0.65, 0.87),
      line = -3,
      padj = 1,
      cex = 0.6)


dev.off()


#check results
#SPECIES RICHNESS
SRtrop
# PV_nat_landscape_tropical PV_agr_landscape_tropical Cropland_nat_landscape_tropical Cropland_agr_landscape_tropical
# 2.5%                          0                -19.417621                       -30.77365                       -46.47627
# 50%                           0                -11.531953                       -24.56662                       -40.44397
# 97.5%                         0                 -2.892184                       -18.17101                       -33.44102
SRnontrop
# PV_nat_landscape_non-tropical PV_agr_landscape_non-tropical Cropland_nat_landscape_non-tropical Cropland_agr_landscape_non-tropical
# 2.5%                              0                    -19.417621                           -30.77365                           -46.47627
# 50%                               0                    -11.531953                           -24.56662                           -40.44397
# 97.5%                             0                     -2.892184                           -18.17101                           -33.44102
Abtrop
# PV_nat_landscape_tropical PV_agr_landscape_tropical Cropland_nat_landscape_tropical Cropland_agr_landscape_tropical
# 2.5%                          0                -28.569040                       -42.14191                       -74.57543
# 50%                           0                 -7.689687                       -30.79206                       -64.46372
# 97.5%                         0                 17.982321                       -16.82545                       -49.04830
Abnontrop
# PV_nat_landscape_non-tropical PV_agr_landscape_non-tropical Cropland_nat_landscape_non-tropical Cropland_agr_landscape_non-tropical
# 2.5%                              0                     -47.44042                          -43.826112                           -55.66958
# 50%                               0                     -36.35795                          -23.139111                           -45.68126
# 97.5%                             0                     -23.79509                            5.687643                           -34.69920
RCARtrop
# PV_nat_landscape_tropical PV_agr_landscape_tropical Cropland_nat_landscape_tropical Cropland_agr_landscape_tropical
# 2.5%                          0                -19.402894                        110.2688                       -10.93803
# 50%                           0                  8.815976                        152.6089                        59.75819
# 97.5%                         0                 43.338943                        196.3706                       174.62619
RCARnontrop
# PV_nat_landscape_non-tropical PV_agr_landscape_non-tropical Cropland_nat_landscape_non-tropical Cropland_agr_landscape_non-tropical
# 2.5%                              0                     -2.226115                           -4.240962                            25.79768
# 50%                               0                     27.467522                           22.479631                            69.53106
# 97.5%                             0                     73.655456                           58.723534                           129.36148


#save the data for publication with the article
SRtrop_DF <- data.frame(cbind(rownames(SRtrop), SRtrop))
colnames(SRtrop_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

Abtrop_DF <- data.frame(cbind(rownames(Abtrop), Abtrop))
colnames(Abtrop_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

Abnontrop_DF <- data.frame(cbind(rownames(Abnontrop), Abnontrop))
colnames(Abnontrop_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

RCARtrop_DF <- data.frame(cbind(rownames(RCARtrop), RCARtrop))
colnames(RCARtrop_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

RCARnontrop_DF <- data.frame(cbind(rownames(RCARnontrop), RCARnontrop))
colnames(RCARnontrop_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

Figure2 <- list(SpeciesRichness = SRtrop_DF, AbundanceTropical = Abtrop_DF, AbundanceNontropical = Abnontrop_DF, RCARTropical = RCARtrop_DF, RCARNontropical = RCARnontrop_DF)
write.xlsx(Figure2, file = paste0(SupplTablesDir, "Figure2.xlsx"))
