##########################################################
####    NON-CROP MODELS    ################### 
##########################################################


#This script creates the data frames that will be used for the statistical models based on the EarthStat and MapSPAM data

dataDir <- "5_Non-cropModelOutputs/"
outDir <- "Supporting_figures/"
SupplTablesDir <- "Supporting_tables/"

if(!dir.exists(outDir)) dir.create(outDir)


#Packages
library(openxlsx)

#run my functions
source("00a_Functions.R")
source("00d_PlotDataGLMER_TMB.R")
source("00f_PredictGLMERRandIter.R")

######################
######################
######################
LandscapeCategM_SR <- readRDS(paste0(dataDir, "LandscapeCategM_SR.rds"))
LandscapeCategM_Ab <- readRDS(paste0(dataDir, "LandscapeCategM_Ab.rds"))
LandscapeCategM_RCAR <- readRDS(paste0(dataDir, "LandscapeCategM_RCAR.rds"))

NonCropModelDF_SR <- readRDS(paste0(dataDir, "NonCropModelDF_SR.rds"))
NonCropModelDF_Ab <- readRDS(paste0(dataDir, "NonCropModelDF_Ab.rds"))
NonCropModelDF_RCAR <- readRDS(paste0(dataDir, "NonCropModelDF_RCAR.rds"))

#Species richness
#decide on the right values for early and late human occupation
head(NonCropModelDF_SR[,c("hum_occ_reproj", "hum_occ_reproj_log", "hum_occ_reproj_log_std")])
range(NonCropModelDF_SR$hum_occ_reproj_log_std)

head(NonCropModelDF_SR[(NonCropModelDF_SR$hum_occ_reproj_log_std > 0.85) & (NonCropModelDF_SR$hum_occ_reproj_log_std < 0.9),c("hum_occ_reproj", "hum_occ_reproj_log", "hum_occ_reproj_log_std")], 100)
head(NonCropModelDF_SR[NonCropModelDF_SR$hum_occ_reproj_log_std < -3.2,c("hum_occ_reproj", "hum_occ_reproj_log", "hum_occ_reproj_log_std")], 100)


#plot late human occupation
SRpred_tab_lateHumOcc <- data.frame()

#create the dataframe of variable values for projections with human occupation set at approximately 500 years of human occupation
for(i in levels(NonCropModelDF_SR$PrimVegAgrCateg)){
    for(z in levels(NonCropModelDF_SR$biome2groups)){
      df <- data.frame(PrimVegAgrCateg = i,
                       biome2groups = z,
                       annual_mean_temp_std = median(NonCropModelDF_SR$annual_mean_temp_std),
                       annual_precip_log_std = median(NonCropModelDF_SR$annual_precip_log_std),
                       hum_occ_reproj_log_std = 0.89, #~500 years from signficant human landscape modification
                       Species_richness = 0)
      SRpred_tab_lateHumOcc <- rbind(SRpred_tab_lateHumOcc, df)
    }
  }


SRpred_tab_lateHumOcc$PrimVegAgrCateg <- factor(SRpred_tab_lateHumOcc$PrimVegAgrCateg,
                                     levels = c("PV_nat_landscape","PV_agr_landscape","Cropland_nat_landscape","Cropland_agr_landscape"))
SRpred_tab_lateHumOcc$biome2groups <- factor(SRpred_tab_lateHumOcc$biome2groups)

#sample the variance-covariance matrix for plotting
set.seed(5)
resultSR_lateHumOcc <- PredictGLMERRandIter(model = LandscapeCategM_SR[["model"]], data = SRpred_tab_lateHumOcc) #the results is matrix with 8 rows (8 combinations of factor levels) and 1000 for the 1000 runs of the model
resultSR_lateHumOcc_transformed <- exp(resultSR_lateHumOcc)

#I will scale the results relative to PV_nat_landscape - primary vegetation in natural landscapes
resultSR_lateHumOcc_scaled <- matrix(NA, nrow = nrow(resultSR_lateHumOcc_transformed), ncol = ncol(resultSR_lateHumOcc_transformed))
for(i in 1:8){
  #for even rows, that represent tropical results, the whole row is scaled by the second row: PV_nat_landscape & tropical
  if(i%%2 == 0){
    resultSR_lateHumOcc_scaled[i,] <- (resultSR_lateHumOcc_transformed[i,]/resultSR_lateHumOcc_transformed[2,])*100 - 100
  }else{
    #for odd rows, that represent non-tropical results, the whole row is scaled by the first row: PV_nat_landscape & non-tropical
    resultSR_lateHumOcc_scaled[i,] <- (resultSR_lateHumOcc_transformed[i,]/resultSR_lateHumOcc_transformed[1,])*100 - 100
  }
}

#I name the rows of the results as a combination of the two factor levels
rownames(resultSR_lateHumOcc_scaled) <- paste(SRpred_tab_lateHumOcc$PrimVegAgrCateg, SRpred_tab_lateHumOcc$biome2groups, sep = "_") 

#plot early human occupation
SRpred_tab_earlyHumOcc <- data.frame()

#create the dataframe of variable values for projections with human occupation set at approximately 2000 years of human occupation
for(i in levels(NonCropModelDF_SR$PrimVegAgrCateg)){
  for(z in levels(NonCropModelDF_SR$biome2groups)){
    df <- data.frame(PrimVegAgrCateg = i,
                     biome2groups = z,
                     annual_mean_temp_std = median(NonCropModelDF_SR$annual_mean_temp_std),
                     annual_precip_log_std = median(NonCropModelDF_SR$annual_precip_log_std),
                     hum_occ_reproj_log_std = -3.2, #approximately 2000 years of human occupation
                     Species_richness = 0)
    SRpred_tab_earlyHumOcc <- rbind(SRpred_tab_earlyHumOcc, df)
  }
}


SRpred_tab_earlyHumOcc$PrimVegAgrCateg <- factor(SRpred_tab_earlyHumOcc$PrimVegAgrCateg,
                                                  levels = c("PV_nat_landscape","PV_agr_landscape","Cropland_nat_landscape","Cropland_agr_landscape"))
SRpred_tab_earlyHumOcc$biome2groups <- factor(SRpred_tab_earlyHumOcc$biome2groups)

#sample the variance-covariance matrix for plotting

resultSR_earlyHumOcc <- PredictGLMERRandIter(model = LandscapeCategM_SR[["model"]], data = SRpred_tab_earlyHumOcc) #the results is matrix with 8 rows (8 combinations of factor levels) and 1000 for the 1000 runs of the model
resultSR_earlyHumOcc_transformed <- exp(resultSR_earlyHumOcc)

#I will scale the results relative to PV_nat_landscape - primary vegetation in natural landscapes
resultSR_earlyHumOcc_scaled <- matrix(NA, nrow = nrow(resultSR_earlyHumOcc_transformed), ncol = ncol(resultSR_earlyHumOcc_transformed))
for(i in 1:8){
  #for even rows, that represent tropical results, the whole row is scaled by the second row: PV_nat_landscape & tropical
  if(i%%2 == 0){
    #print(i%%10)
    resultSR_earlyHumOcc_scaled[i,] <- (resultSR_earlyHumOcc_transformed[i,]/resultSR_earlyHumOcc_transformed[2,])*100 - 100
  }else{
    #for odd rows, that represent non-tropical results, the whole row is scaled by the first row: PV_nat_landscape & non-tropical
    resultSR_earlyHumOcc_scaled[i,] <- (resultSR_earlyHumOcc_transformed[i,]/resultSR_earlyHumOcc_transformed[1,])*100 - 100
  }
}

#I name the rows of the results as a combination of the two factor levels
rownames(resultSR_earlyHumOcc_scaled) <- paste(SRpred_tab_earlyHumOcc$PrimVegAgrCateg, SRpred_tab_earlyHumOcc$biome2groups, sep = "_")


#RCAR
#plot late human occupation
RCARpred_tab_lateHumOcc <- data.frame()

#create the dataframe of variable values for projectionswith human occupation set at approximately 500 years of human occupation
for(i in levels(NonCropModelDF_RCAR$PrimVegAgrCateg)){
  for(z in levels(NonCropModelDF_RCAR$biome2groups)){
    df <- data.frame(PrimVegAgrCateg = i,
                     biome2groups = z,
                     annual_mean_temp_std = median(NonCropModelDF_RCAR$annual_mean_temp_std),
                     annual_precip_log_std = median(NonCropModelDF_RCAR$annual_precip_log_std),
                     hum_occ_reproj_log_std = 0.89, #~500 years from significant human landscape modification
                     RCAR_55km = 0)
    RCARpred_tab_lateHumOcc <- rbind(RCARpred_tab_lateHumOcc, df)
  }
}


RCARpred_tab_lateHumOcc$PrimVegAgrCateg <- factor(RCARpred_tab_lateHumOcc$PrimVegAgrCateg,
                                                  levels = c("PV_nat_landscape","PV_agr_landscape","Cropland_nat_landscape","Cropland_agr_landscape"))
RCARpred_tab_lateHumOcc$biome2groups <- factor(RCARpred_tab_lateHumOcc$biome2groups)

#sample the variance-covariance matrix for plotting

resultRCAR_lateHumOcc <- PredictGLMERRandIter(model = LandscapeCategM_RCAR[["model"]], data = RCARpred_tab_lateHumOcc) #the results is matrix with 8 rows (8 combinations of factor levels) and 1000 for the 1000 runs of the model
resultRCAR_lateHumOcc_transformed <- 10^(resultRCAR_lateHumOcc)

#I will scale the results relative to PV_nat_landscape - primary vegetation in natural landscapes
resultRCAR_lateHumOcc_scaled <- matrix(NA, nrow = nrow(resultRCAR_lateHumOcc_transformed), ncol = ncol(resultRCAR_lateHumOcc_transformed))
for(i in 1:8){
  #for even rows, that represent tropical results, the whole row is scaled by the second row: PV_nat_landscape & tropical
  if(i%%2 == 0){
    resultRCAR_lateHumOcc_scaled[i,] <- (resultRCAR_lateHumOcc_transformed[i,]/resultRCAR_lateHumOcc_transformed[2,])*100 - 100
  }else{
    #for odd rows, that represent non-tropical results, the whole row is scaled by the first row: PV_nat_landscape & non-tropical
    resultRCAR_lateHumOcc_scaled[i,] <- (resultRCAR_lateHumOcc_transformed[i,]/resultRCAR_lateHumOcc_transformed[1,])*100 - 100
  }
}

#I name the rows of the results as a combination of the two factor levels
rownames(resultRCAR_lateHumOcc_scaled) <- paste(RCARpred_tab_lateHumOcc$PrimVegAgrCateg, RCARpred_tab_lateHumOcc$biome2groups, sep = "_")

#plot early human occupation
RCARpred_tab_earlyHumOcc <- data.frame()

#create the dataframe of variable values for projectionswith human occupation set at approximately 2000 years of human occupation
for(i in levels(NonCropModelDF_RCAR$PrimVegAgrCateg)){
  for(z in levels(NonCropModelDF_RCAR$biome2groups)){
    df <- data.frame(PrimVegAgrCateg = i,
                     biome2groups = z,
                     annual_mean_temp_std = median(NonCropModelDF_RCAR$annual_mean_temp_std),
                     annual_precip_log_std = median(NonCropModelDF_RCAR$annual_precip_log_std),
                     hum_occ_reproj_log_std = -3.2,  #approximately 2000 years of human occupation
                     RCAR_55km = 0)
    RCARpred_tab_earlyHumOcc <- rbind(RCARpred_tab_earlyHumOcc, df)
  }
}


RCARpred_tab_earlyHumOcc$PrimVegAgrCateg <- factor(RCARpred_tab_earlyHumOcc$PrimVegAgrCateg,
                                                levels = c("PV_nat_landscape","PV_agr_landscape","Cropland_nat_landscape","Cropland_agr_landscape"))
RCARpred_tab_earlyHumOcc$biome2groups <- factor(RCARpred_tab_earlyHumOcc$biome2groups)

#sample the variance-covariance matrix for plotting

resultRCAR_earlyHumOcc <- PredictGLMERRandIter(model = LandscapeCategM_RCAR[["model"]], data = RCARpred_tab_earlyHumOcc) #the results is matrix with 8 rows (8 combinations of factor levels) and 1000 for the 1000 runs of the model
resultRCAR_earlyHumOcc_transformed <- 10^(resultRCAR_earlyHumOcc)

resultRCAR_earlyHumOcc_scaled <- matrix(NA, nrow = nrow(resultRCAR_earlyHumOcc_transformed), ncol = ncol(resultRCAR_earlyHumOcc_transformed))

#I will scale the results relative to PV_nat_landscape - primary vegetation in natural landscapes
for(i in 1:8){
  #for even rows, that represent tropical results, the whole row is scaled by the second row: PV_nat_landscape & tropical
  if(i%%2 == 0){
    resultRCAR_earlyHumOcc_scaled[i,] <- (resultRCAR_earlyHumOcc_transformed[i,]/resultRCAR_earlyHumOcc_transformed[2,])*100 - 100
  }else{
    #for odd rows, that represent non-tropical results, the whole row is scaled by the first row: PV_nat_landscape & non-tropical
    resultRCAR_earlyHumOcc_scaled[i,] <- (resultRCAR_earlyHumOcc_transformed[i,]/resultRCAR_earlyHumOcc_transformed[1,])*100 - 100
  }
}

#I name the rows of the results as a combination of the two factor levels
rownames(resultRCAR_earlyHumOcc_scaled) <- paste(RCARpred_tab_earlyHumOcc$PrimVegAgrCateg, RCARpred_tab_earlyHumOcc$biome2groups, sep = "_")

#SelectData

resultSR_lateHumOcc_trop <- resultSR_lateHumOcc_scaled[grepl("_tropical", rownames(resultSR_lateHumOcc_scaled)), ]
resultSR_earlyHumOcc_trop <- resultSR_earlyHumOcc_scaled[grepl("_tropical", rownames(resultSR_earlyHumOcc_scaled)), ]

resultRCAR_lateHumOcc_trop <- resultRCAR_lateHumOcc_scaled[grepl("_tropical", rownames(resultRCAR_lateHumOcc_scaled)), ]
resultRCAR_earlyHumOcc_trop <- resultRCAR_earlyHumOcc_scaled[grepl("_tropical", rownames(resultRCAR_earlyHumOcc_scaled)), ]


SR_lateHumOcc <- apply(X = resultSR_lateHumOcc_trop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)
SR_earlyHumOcc <- apply(X = resultSR_earlyHumOcc_trop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)

RCAR_lateHumOcc <- apply(X = resultRCAR_lateHumOcc_trop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)
RCAR_earlyHumOcc <- apply(X = resultRCAR_earlyHumOcc_trop, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975), na.rm=TRUE)

#Plot SR
MyLabels <- c("Primary vegetation\n in natural\n landscapes",
              "Primary vegetation\n in human-modified\n landscapes",
              "Cropland\n in natural\n landscapes",
              "Cropland\n in human-modified\n landscapes")

NonCropModelDF_SR_lateHumOcc <- NonCropModelDF_SR[NonCropModelDF_SR$hum_occ_reproj<=500,]
NonCropModelDF_SR_earlyHumOcc <- NonCropModelDF_SR[NonCropModelDF_SR$hum_occ_reproj>=1900,]

NonCropModelDF_RCAR_lateHumOcc <- NonCropModelDF_RCAR[NonCropModelDF_RCAR$hum_occ_reproj<=500,]
NonCropModelDF_RCAR_earlyHumOcc <- NonCropModelDF_RCAR[NonCropModelDF_RCAR$hum_occ_reproj>=1900,]

#Species richness
#SPECIES RICHNESS
tiff(filename = paste0(outDir, "ExtendedDataFigure1_NonCropSRHumOcc.tiff"), width=18, height=12, units="cm", res=300)
par(mfrow = c(2,1), cex = 0.7, mar = c(2,4,2,1), omi=c(0.4,0.1,0.3,0.1))
predRange <- max(SR_lateHumOcc["97.5%",], na.rm = T) - min(SR_lateHumOcc["2.5%",], na.rm = T)

plotLims <- c(min(SR_lateHumOcc["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(SR_lateHumOcc["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "Species richness difference (%)",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(SR_lateHumOcc["50%",]), 
       yplus = unname(SR_lateHumOcc["97.5%",]),
       yminus = unname(SR_lateHumOcc["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       #ylab = "Species richness difference(%)",
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 0.8
)

#axis(1, at = 1:4, labels =  MyLabels, lwd.ticks = 0, padj = 0.5)

mtext(side = 3, line = 0, "a) Late human landscape modification (~500 years since significant landscapes modification by humans)", adj = 0, cex = 0.8)

Xs <- 1:4
Ys <- unname(SR_lateHumOcc["97.5%",]) + 10

Ns <- table(NonCropModelDF_SR$PrimVegAgrCateg[NonCropModelDF_SR$hum_occ_reproj<500])
text(Xs, Ys, paste("N =", Ns), cex = 0.8)


predRange <- max(SR_earlyHumOcc["97.5%",], na.rm = T) - min(SR_earlyHumOcc["2.5%",], na.rm = T)

plotLims <- c(min(SR_earlyHumOcc["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(SR_earlyHumOcc["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "Species richness difference (%)",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(SR_earlyHumOcc["50%",]), 
       yplus = unname(SR_earlyHumOcc["97.5%",]),
       yminus = unname(SR_earlyHumOcc["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       #ylab = "Species richness difference(%)",
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 0.8
)

#axis(1, at = 1:4, labels =  MyLabels, lwd.ticks = 0, padj = 0.5)

mtext(side = 3, line = 0, "b) Early human landscape modification (~2000 years since significant landscapes modification by humans)", adj = 0, cex = 0.8)

Xs <- 1:4
Ys <- unname(SR_earlyHumOcc["97.5%",]) + 10

Ns <- table(NonCropModelDF_SR$PrimVegAgrCateg[NonCropModelDF_SR$hum_occ_reproj>1900])
text(Xs, Ys, paste("N =", Ns), cex = 0.8)

axis(1, at = 1:4, labels =  MyLabels, lwd.ticks = 0, padj = 0.5, lwd = 0)
dev.off()

#RCAR
tiff(filename = paste0(outDir, "ExtendedDataFigure2_NonCropRCARHumOcc.tiff"), width=18, height=12, units="cm", res=300)
par(mfrow = c(2,1), cex = 0.7, mar = c(2,4,2,1), omi=c(0.4,0.1,0.3,0.1))
predRange <- max(RCAR_lateHumOcc["97.5%",], na.rm = T) - min(RCAR_lateHumOcc["2.5%",], na.rm = T)

plotLims <- c(min(RCAR_lateHumOcc["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(RCAR_lateHumOcc["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "RCAR difference (%)",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(RCAR_lateHumOcc["50%",]), 
       yplus = unname(RCAR_lateHumOcc["97.5%",]),
       yminus = unname(RCAR_lateHumOcc["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       #ylab = "Species richness difference(%)",
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 0.8
)

#axis(1, at = 1:4, labels =  MyLabels, lwd.ticks = 0, padj = 0.5)

mtext(side = 3, line = 0, "a) Late human landscape modification (~500 years since significant landscapes modification by humans)", adj = 0, cex = 0.8)

Xs <- 1:4
Ys <- unname(RCAR_lateHumOcc["97.5%",]) + 10

Ns <- table(NonCropModelDF_RCAR$PrimVegAgrCateg[NonCropModelDF_RCAR$hum_occ_reproj<500])
text(Xs, Ys, paste("N =", Ns), cex = 0.8)


predRange <- max(RCAR_earlyHumOcc["97.5%",], na.rm = T) - min(RCAR_earlyHumOcc["2.5%",], na.rm = T)

plotLims <- c(min(RCAR_earlyHumOcc["2.5%",], na.rm = T) - 0.35 * predRange, 
              max(RCAR_earlyHumOcc["97.5%",], na.rm = T) + 0.5 * predRange)

plot(-99999, -99999, xlim = c(0.5, length(MyLabels) + 0.5), 
     ylim = plotLims, xlab = NA, ylab = "RCAR difference (%)",
     xaxt = "n", 
     #xlab = MyLabels,
     bty = "n", 
     las = 1
     #main = main, 
     #yaxp = yaxp
)

abline(h = 0, col = "dark grey")

errbar(x = 1:4,
       y = unname(RCAR_earlyHumOcc["50%",]), 
       yplus = unname(RCAR_earlyHumOcc["97.5%",]),
       yminus = unname(RCAR_earlyHumOcc["2.5%",]),
       add = TRUE, 
       ylim = plotLims, 
       xlab = MyLabels,
       #ylab = "Species richness difference(%)",
       errbar.col = c("green3", "black", "green3", "black"),
       col = c("green3", "black", "green3", "black"), 
       lwd = 1.5,
       pch = 19,
       cex = 0.8
)

#axis(1, at = 1:4, labels =  MyLabels, lwd.ticks = 0, padj = 0.5)

mtext(side = 3, line = 0, "b) Early human landscape modification (~2000 years since significant landscapes modification by humans)", adj = 0, cex = 0.8)

axis(1, at = 1:4, labels =  MyLabels, lwd.ticks = 0, padj = 0.5, lwd = 0)

Xs <- 1:4
Ys <- unname(RCAR_earlyHumOcc["97.5%",]) + 50

Ns <- table(NonCropModelDF_RCAR$PrimVegAgrCateg[NonCropModelDF_RCAR$hum_occ_reproj>1900])
text(Xs, Ys, paste("N =", Ns), cex = 0.8)


dev.off()

#save the data for publication with the article
SR_lateHumOcc_DF <- data.frame(cbind(rownames(SR_lateHumOcc), SR_lateHumOcc))
colnames(SR_lateHumOcc_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

SR_earlyHumOcc_DF <- data.frame(cbind(rownames(SR_earlyHumOcc), SR_earlyHumOcc))
colnames(SR_earlyHumOcc_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

SR_HumOcc <- list(Late_Human_Occupation = SR_lateHumOcc_DF, Early_Human_Occupation = SR_earlyHumOcc_DF)
write.xlsx(SR_HumOcc, file = paste0(SupplTablesDir, "ExtendedDataFigure1.xlsx"))

##############
RCAR_lateHumOcc_DF <- data.frame(cbind(rownames(RCAR_lateHumOcc), RCAR_lateHumOcc))
colnames(RCAR_lateHumOcc_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

RCAR_earlyHumOcc_DF <- data.frame(cbind(rownames(RCAR_earlyHumOcc), RCAR_earlyHumOcc))
colnames(RCAR_earlyHumOcc_DF) <- c("Quantile", "PrimVeg_NaturalLandscapes", "PrimVeg_ModifiedLandscapes", "Cropland_NaturalLandscapes", "Cropland_ModifiedLandscapes")

RCAR_HumOcc <- list(Late_Human_Occupation = RCAR_lateHumOcc_DF, Early_Human_Occupation = RCAR_earlyHumOcc_DF)
write.xlsx(RCAR_HumOcc, file = paste0(SupplTablesDir, "ExtendedDataFigure2.xlsx"))


