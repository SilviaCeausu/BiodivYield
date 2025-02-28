###########################################################
#                                                          #
####                Main text figures                    ####
#                                                          #
############################################################
#This script creates the figures 1a and b, 3, 4 and 5. 

SRdataDir <- "../results/10_SpeciesRichnessProjections/"
AbdataDir <- "../results/11_AbundanceProjections/"
RCARdataDir <- "../results/12_RCARProjections/"

outDir <- "../results/MainTextFigures/"
SupplTablesDir <- "../results/Supporting_tables/"

if(!dir.exists(outDir)) dir.create(outDir)

MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#Packages
library(raster)
library(sp)
library(scales)
library(car)
library(ggplot2)
library(patchwork)
library(maps)
library(cowplot)
library(gplots)
library(ggpubr)


#run my functions
source("00a_Functions.R")

#upload projections data
#SPECIES RICHNESS
MaizeSR <- readRDS(paste0(SRdataDir, "MaizeSRProjections.rds"))
SoySR <- readRDS(paste0(SRdataDir, "SoySRProjections.rds"))
WheatSR <- readRDS(paste0(SRdataDir, "WheatSRProjections.rds"))
RiceSR <- readRDS(paste0(SRdataDir, "RiceSRProjections.rds"))

#TOTAL ABUNDANCE
MaizeAb <- readRDS(paste0(AbdataDir, "MaizeAbProjections.rds"))
SoyAb <- readRDS(paste0(AbdataDir, "SoyAbProjections.rds"))
WheatAb <- readRDS(paste0(AbdataDir, "WheatAbProjections.rds"))
RiceAb <- readRDS(paste0(AbdataDir, "RiceAbProjections.rds"))

#RCAR
MaizeRCAR <- readRDS(paste0(RCARdataDir, "MaizeRCARProjections.rds"))
SoyRCAR <- readRDS(paste0(RCARdataDir, "SoyRCARProjections.rds"))
WheatRCAR <- readRDS(paste0(RCARdataDir, "WheatRCARProjections.rds"))
RiceRCAR <- readRDS(paste0(RCARdataDir, "RiceRCARProjections.rds"))

####################################
####    	YIELD GAP    	####
####################################
#Figure 4 in the main text

#### SPECIES RICHNESS ####
#merge all crops calculations
AllSR <- merge(x = MaizeSR, y = SoySR, by = c("x", "y"), all = TRUE)  %>% 
  merge(y = WheatSR, by = c("x", "y"), all = TRUE) %>%
  merge(y = RiceSR, by = c("x", "y"), all = TRUE)

#set NAs to 0 to faciliatate calculations
AllSR[is.na(AllSR)] <- 0

#calculate initial species richness for year 2000
AllSR$InitialSR <- AllSR$SR_noChange_maize*AllSR$PV_noChange_RelFractions_maize + 
  AllSR$SR_noChange_soybean*AllSR$PV_noChange_RelFractions_soybean + 
  AllSR$SR_noChange_wheat*AllSR$PV_noChange_RelFractions_wheat + 
  AllSR$SR_noChange_rice*AllSR$PV_noChange_RelFractions_rice

#caclulate species richness when closing yield gap
AllSR$GapSR <- AllSR$SR_gapClosing_maize*AllSR$PV_gapClosing_RelFractions_maize + 
  AllSR$SR_gapClosing_soybean*AllSR$PV_gapClosing_RelFractions_soybean + 
  AllSR$SR_gapClosing_wheat*AllSR$PV_gapClosing_RelFractions_wheat + 
  AllSR$SR_gapClosing_rice*AllSR$PV_gapClosing_RelFractions_rice


#calculate the difference between species richness for year 2000 and species richness when closing yield gap
AllSR$GapSRChange <- ((AllSR$GapSR - AllSR$InitialSR)/AllSR$InitialSR) * 100

#calculate descriptive statistics
mean(AllSR$GapSRChange, na.rm = TRUE)
# -8.987698

median(AllSR$GapSRChange, na.rm = TRUE)
#  -8.672372

range(AllSR$GapSRChange, na.rm = TRUE)
#-95.9157 505.7897

nrow(AllSR[AllSR$GapSRChange >= 0,])/nrow(AllSR)
# 0.2643825

nrow(AllSR[AllSR$GapSRChange == 0,])/nrow(AllSR)
#  0.02471709

nrow(AllSR[AllSR$GapSRChange < 0,])/nrow(AllSR)
#  0.7356175

nrow(AllSR[AllSR$GapSRChange < -7,])/nrow(AllSR)
#[1] 0.5361546

###################################################
#### TOTAL ABUNDANCE ####
#### SPECIES RICHNESS ####
#merge all crops calculations
AllAb <- merge(x = MaizeAb, y = SoyAb, by = c("x", "y"), all = TRUE)  %>% 
  merge(y = WheatAb, by = c("x", "y"), all = TRUE) %>%
  merge(y = RiceAb, by = c("x", "y"), all = TRUE)

#set NAs to 0 to faciliatate calculations
AllAb[is.na(AllAb)] <- 0

#calculate initial species richness for year 2000
AllAb$InitialAb <- AllAb$Ab_noChange_maize*AllAb$PV_noChange_RelFractions_maize + 
  AllAb$Ab_noChange_soybean*AllAb$PV_noChange_RelFractions_soybean + 
  AllAb$Ab_noChange_wheat*AllAb$PV_noChange_RelFractions_wheat + 
  AllAb$Ab_noChange_rice*AllAb$PV_noChange_RelFractions_rice

#caclulate species richness when closing yield gap
AllAb$GapAb <- AllAb$Ab_gapClosing_maize*AllAb$PV_gapClosing_RelFractions_maize + 
  AllAb$Ab_gapClosing_soybean*AllAb$PV_gapClosing_RelFractions_soybean + 
  AllAb$Ab_gapClosing_wheat*AllAb$PV_gapClosing_RelFractions_wheat + 
  AllAb$Ab_gapClosing_rice*AllAb$PV_gapClosing_RelFractions_rice


#calculate the difference between species richness for year 2000 and species richness when closing yield gap
AllAb$GapAbChange <- ((AllAb$GapAb - AllAb$InitialAb)/AllAb$InitialAb) * 100


#calculate descriptive statistics
mean(AllAb$GapAbChange, na.rm = TRUE)
# 36.93386

median(AllAb$GapAbChange, na.rm = TRUE)
# -10.62121

range(AllAb$GapAbChange, na.rm = TRUE)
#-99.66281 18352.28111

nrow(AllAb[AllAb$GapAbChange >= 0,])/nrow(AllAb)
# 0.3850998

nrow(AllAb[AllAb$GapAbChange < 0,])/nrow(AllAb)
# 0.6149002

nrow(AllAb[AllAb$GapAbChange < -13,])/nrow(AllAb)
# 0.4702066

###################################################
#### RCAR ####
#merge all crops calculations
#merge all crops calculations
AllRCAR <- merge(x = MaizeRCAR, y = SoyRCAR, by = c("x", "y"), all = TRUE)  %>% 
  merge(y = WheatRCAR, by = c("x", "y"), all = TRUE) %>%
  merge(y = RiceRCAR, by = c("x", "y"), all = TRUE)

#set NAs to 0 to faciliatate calculations
AllRCAR[is.na(AllRCAR)] <- 0

#calculate initial species richness for year 2000
AllRCAR$InitialRCAR <- AllRCAR$RCAR_noChange_maize*AllRCAR$PV_noChange_RelFractions_maize + 
  AllRCAR$RCAR_noChange_soybean*AllRCAR$PV_noChange_RelFractions_soybean + 
  AllRCAR$RCAR_noChange_wheat*AllRCAR$PV_noChange_RelFractions_wheat + 
  AllRCAR$RCAR_noChange_rice*AllRCAR$PV_noChange_RelFractions_rice

#caclulate species richness when closing yield gap
AllRCAR$GapRCAR <- AllRCAR$RCAR_gapClosing_maize*AllRCAR$PV_gapClosing_RelFractions_maize + 
  AllRCAR$RCAR_gapClosing_soybean*AllRCAR$PV_gapClosing_RelFractions_soybean + 
  AllRCAR$RCAR_gapClosing_wheat*AllRCAR$PV_gapClosing_RelFractions_wheat + 
  AllRCAR$RCAR_gapClosing_rice*AllRCAR$PV_gapClosing_RelFractions_rice


#calculate the difference between species richness for year 2000 and species richness when closing yield gap
AllRCAR$GapRCARChange <- ((AllRCAR$GapRCAR - AllRCAR$InitialRCAR)/AllRCAR$InitialRCAR) * 100

#calculate descriptive statistics
mean(AllRCAR$GapRCARChange, na.rm = TRUE)
# 68.59897

median(AllRCAR$GapRCARChange, na.rm = TRUE)
# 0

range(AllRCAR$GapRCARChange, na.rm = TRUE)
#-96.80202 51868.77215

nrow(AllRCAR[AllRCAR$GapRCARChange > 0,])/nrow(AllRCAR)
#  0.3842925

nrow(AllRCAR[AllRCAR$GapRCARChange == 0,])/nrow(AllRCAR)
#  0.1550266

nrow(AllRCAR[AllRCAR$GapRCARChange <= 0,])/nrow(AllRCAR)
#  0.6157075

#PLOTTING
data.ls <- c("AllSR", "AllAb", "AllRCAR")

output.ls <- paste0(data.ls, "_mapping")

key.columns <- c("GapSRChange", 
                 "GapAbChange",  
                 "GapRCARChange") 

Gap.combined.values <- c()

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  Gap.combined.values <- c(Gap.combined.values, dat[,key.columns[i]])
  #print(head(dat))
  r<-rasterFromXYZ(xyz = data.frame(x = dat$x, y = dat$y, z = dat[,key.columns[i]]),
                   crs = MyCRS)
  r.reproj <- projectRaster(r, crs = "+proj=longlat +datum=WGS84 +no_defs")
  plot(r.reproj)
  assign(output.ls[i], as.data.frame(r.reproj, na.rm = TRUE, xy = TRUE))
  print(i)
}

#### PLOTTING ####
world_map <- map_data("world")

SRGap_p <- ggplot(AllSR_mapping[!is.na(AllSR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = scales::rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "a") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


AbGap_p <- ggplot(AllAb_mapping[!is.na(AllAb_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = scales::rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "b") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


RCARGap_p <- ggplot(AllRCAR_mapping[!is.na(AllRCAR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = scales::rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "c") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


MyGapPlot <- SRGap_p + AbGap_p + RCARGap_p & theme(legend.position = "bottom")# & coord_cartesian(clip = "off")

MyGapPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(outDir, "Figure4_GapClosingScenrio.pdf"),
        width = 18,
        height = 7,
        units = "cm")

#save data for publication
#change header to informative names
colnames(AllSR_mapping) <- c("lon_WGS84", "lat_WGS84", "SR")
colnames(AllAb_mapping) <- c("lon_WGS84", "lat_WGS84", "Ab")
colnames(AllRCAR_mapping) <- c("lon_WGS84", "lat_WGS84", "RCAR")

#save as csv
write.csv(AllSR_mapping, paste0(SupplTablesDir, "GapClosingSR.csv"))
write.csv(AllAb_mapping, paste0(SupplTablesDir, "GapClosingAb.csv"))
write.csv(AllRCAR_mapping, paste0(SupplTablesDir, "GapClosingRCAR.csv"))


################################################
####    Intensification vs expansion map    ####
################################################
#This is the script for figure 5 in the main text of the article, for the 1% production increase through either expansion or intensification
#First, I calculate how many cells have invalid land-use cover percentages and need to be removed from the analysis
data.ls <- c("MaizeSR", "SoySR", "WheatSR", "RiceSR", 
             "MaizeAb", "SoyAb", "WheatAb", "RiceAb", 
             "MaizeRCAR", "SoyRCAR", "WheatRCAR", "RiceRCAR")

key.columns <- c("SR_noChange_maize", "SR_noChange_soybean", "SR_noChange_wheat", "SR_noChange_rice",
                 "Ab_noChange_maize", "Ab_noChange_soybean", "Ab_noChange_wheat", "Ab_noChange_rice",
                 "RCAR_noChange_maize", "RCAR_noChange_soybean", "RCAR_noChange_wheat", "RCAR_noChange_rice")

NoCells_initial <- data.frame(Maize = rep(0,3), Soy = rep(0,3), Wheat = rep(0,3), Rice = rep(0,3))
rownames(NoCells_initial) <- c("SR", "Ab", "RCAR")

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  NoCells_initial[ifelse(i%%3 == 0, 3, i%%3), ifelse(i%%4 == 0, 4, i%%4)] <- nrow(dat[!is.na(dat[,key.columns[i]]),])
}

condition1.columns <- rep(c("PV_1perExpansion_primVegPer_maize", 
                        "PV_1perExpansion_primVegPer_soybean", 
                        "PV_1perExpansion_primVegPer_wheat", 
                        "PV_1perExpansion_primVegPer_rice"), 3)

condition2.columns <- rep(c("PV_1perExpansion_CroplandPer_maize", 
                        "PV_1perExpansion_CroplandPer_soybean", 
                        "PV_1perExpansion_CroplandPer_wheat", 
                        "PV_1perExpansion_CroplandPer_rice"), 3)

key.columns <- c("SR_1perDiff_maize", "SR_1perDiff_soybean", "SR_1perDiff_wheat", "SR_1perDiff_rice",
                 "Ab_1perDiff_maize", "Ab_1perDiff_soybean", "Ab_1perDiff_wheat", "Ab_1perDiff_rice",
                 "RCAR_1perDiff_maize", "RCAR_1perDiff_soybean", "RCAR_1perDiff_wheat", "RCAR_1perDiff_rice")


for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  print(table((dat[,condition1.columns[i]]<0) | (dat[,condition2.columns[i]]>1)))
  dat[((dat[,condition1.columns[i]]<0) | (dat[,condition2.columns[i]]>1)), key.columns[i]] <- NA
  assign(data.ls[i], dat)
}

NoCells <- data.frame(Maize = rep(0,3), Soy = rep(0,3), Wheat = rep(0,3), Rice = rep(0,3))
rownames(NoCells) <- c("SR", "Ab", "RCAR")

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  NoCells[ifelse(i%%3 == 0, 3, i%%3), ifelse(i%%4 == 0, 4, i%%4)] <- nrow(dat[!is.na(dat[,key.columns[i]]),])
}

PerRemoved <- ((NoCells_initial - NoCells)/NoCells_initial)*100
PerRemoved

# Maize     Soy     Wheat      Rice
# SR   0.8655885 2.27002 0.4879348 0.1631321
# Ab   0.8655885 2.27002 0.4879348 0.1631321
# RCAR 0.8655885 2.27002 0.4879348 0.1631321

#second,calculate the different ratios of raster cells in which farmland expansion/intensification had better biodiversity outcomes
output.ls <- paste0(data.ls, "_mapping")


combined.values <- c()

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  combined.values <- c(combined.values, 100*dat[,key.columns[i]])
  #print(head(dat))
  r<-rasterFromXYZ(xyz = data.frame(x = dat$x, y = dat$y, z = 100*dat[,key.columns[i]]),
                   crs = MyCRS)
  r.reproj <- projectRaster(r, crs = "+proj=longlat +datum=WGS84 +no_defs")
  assign(output.ls[i], as.data.frame(r.reproj, na.rm = TRUE, xy = TRUE))
  print(i)
}

YieldVsAreaDFexpansion <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))
YieldVsAreaDFintensification <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))
YieldVsAreaDFequal <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  C <- unname(which(sapply(X = colnames(YieldVsAreaDFexpansion), FUN = function(X) {grepl(X, data.ls[[i]])})))
  print(C)
  R <- unname(which(sapply(X = rownames(YieldVsAreaDFexpansion), FUN = function(X) {grepl(X, data.ls[[i]])})))
  print(R)
  YieldVsAreaDFequal[R,C] <- length(which(dat[,key.columns[i]] == 0))/nrow(dat)
  if (C == 3){
    YieldVsAreaDFintensification[R,C] <- length(which(dat[,key.columns[i]] > 0))/nrow(dat)
    YieldVsAreaDFexpansion[R,C] <- length(which(dat[,key.columns[i]] < 0))/nrow(dat)
  } else {
    YieldVsAreaDFexpansion[R,C] <- length(which(dat[,key.columns[i]] > 0))/nrow(dat)
    YieldVsAreaDFintensification[R,C] <- length(which(dat[,key.columns[i]] < 0))/nrow(dat)
  }
}



YieldVsAreaDFexpansion
#this is the ratio of raster cells in which farmland expansion had a better biodiversity outcome 
#          SR        Ab      RCAR
# Maize 0.7012817 0.5774293 0.2539417
# Soy   0.1436873 0.6166484 0.2667787
# Wheat 0.3527960 0.6555509 0.2791040
# Rice  0.4313717 0.3683219 0.5156969

YieldVsAreaDFintensification
##this is the ratio of raster cells in which intensification had a better biodiversity outcome
#          SR        Ab      RCAR
# Maize 0.2900624 0.4139148 0.7374024
# Soy   0.8333102 0.3606514 0.7105211
# Wheat 0.6423247 0.3395698 0.7158079
# Rice  0.5669970 0.6300467 0.4826718

YieldVsAreaDFequal
# SR Ab         RCAR
# Maize 0.0000000000  0 0.0000000000
# Soy   0.0003023468  0 0.0000000000
# Wheat 0.0000000000  0 0.0002086709
# Rice  0.0000000000  0 0.0000000000

#old calculation for intensification
key.columns <- c("SR_1perDiff_maize_old", "SR_1perDiff_soybean_old", "SR_1perDiff_wheat_old", "SR_1perDiff_rice_old",
                 "Ab_1perDiff_maize_old", "Ab_1perDiff_soybean_old", "Ab_1perDiff_wheat_old", "Ab_1perDiff_rice_old",
                 "RCAR_1perDiff_maize_old", "RCAR_1perDiff_soybean_old", "RCAR_1perDiff_wheat_old", "RCAR_1perDiff_rice_old")


YieldVsAreaDFexpansion_old <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))
YieldVsAreaDFintensification_old <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))
YieldVsAreaDFequal_old <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  C <- unname(which(sapply(X = colnames(YieldVsAreaDFexpansion_old), FUN = function(X) {grepl(X, data.ls[[i]])})))
  print(C)
  R <- unname(which(sapply(X = rownames(YieldVsAreaDFexpansion_old), FUN = function(X) {grepl(X, data.ls[[i]])})))
  print(R)
  YieldVsAreaDFequal_old[R,C] <- length(which(dat[,key.columns[i]] == 0))/nrow(dat)
  if (C == 3){
    YieldVsAreaDFintensification_old[R,C] <- length(which(dat[,key.columns[i]] > 0))/nrow(dat)
    YieldVsAreaDFexpansion_old[R,C] <- length(which(dat[,key.columns[i]] < 0))/nrow(dat)
  } else {
    YieldVsAreaDFexpansion_old[R,C] <- length(which(dat[,key.columns[i]] > 0))/nrow(dat)
    YieldVsAreaDFintensification_old[R,C] <- length(which(dat[,key.columns[i]] < 0))/nrow(dat)
  }
}

YieldVsAreaDFexpansion_old
# SR        Ab      RCAR
# Maize 0.9820313 0.6285836 0.3971952
# Soy   0.1446971 0.7550568 0.3132676
# Wheat 0.4740471 0.8133594 0.2817813
# Rice  0.5207535 0.4387048 0.6225301

YieldVsAreaDFintensification_old
# SR        Ab      RCAR
# Maize 0.01796871 0.3714164 0.6028048
# Soy   0.85500051 0.2449432 0.6867324
# Wheat 0.52595289 0.1866406 0.7180101
# Rice  0.47924655 0.5612952 0.3774699

############################################
####                			              ####
####  	EXPANSION VS INTENSIFICATION  	####
####                			              ####
############################################

#Third, create the map with a common color scale
####  SPECIES RICHNESS ####

world_map <- map_data("world")

MaizeSRChange_p <- ggplot(MaizeSR_mapping[MaizeSR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +  
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "a", title = "Species richness", y = "Maize") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 10),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 10),
        #plot.tag = element_text(hjust = 0),
        #plot.tag.location = "panel",
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  SOYBEAN ####

SoySRChange_p <- ggplot(SoySR_mapping[SoySR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "b", y = "Soybean") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 10),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  WHEAT ####


WheatSRChange_p <- ggplot(WheatSR_mapping[WheatSR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "c", y = "Wheat") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 10),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

# ####  RICE ####

RiceSRChange_p <- ggplot(RiceSR_mapping[RiceSR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +  
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "d", y = "Rice") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 10),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))


####  ABUNDANCE ####

####  MAIZE ####

MaizeAbChange_p <- ggplot(MaizeAb_mapping[MaizeAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "e", title = "Total abundance") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 10),
        #plot.tag.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  SOYBEAN ####

SoyAbChange_p <- ggplot(SoyAb_mapping[SoyAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "f") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  WHEAT ####

WheatAbChange_p <- ggplot(WheatAb_mapping[WheatAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "g") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  RICE ####

RiceAbChange_p <- ggplot(RiceAb_mapping[RiceAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "h") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  RCAR ####

####  MAIZE ####

MaizeRCARChange_p <- ggplot(MaizeRCAR_mapping[MaizeRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "i", title = "RCAR") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 10),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

# ####  SOYBEAN ####

SoyRCARChange_p <- ggplot(SoyRCAR_mapping[SoyRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +  
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "j") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  WHEAT ####

WheatRCARChange_p <- ggplot(WheatRCAR_mapping[WheatRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "k") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  RICE ####

RiceRCARChange_p <- ggplot(RiceRCAR_mapping[RiceRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "l") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        plot.tag.position = c(0.15,0.95),
        plot.tag = element_text(size = 10),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))


MyPlot <- (MaizeSRChange_p + MaizeAbChange_p + MaizeRCARChange_p) /
  (SoySRChange_p + SoyAbChange_p + SoyRCARChange_p) /
  (WheatSRChange_p + WheatAbChange_p + WheatRCARChange_p) /
  (RiceSRChange_p + RiceAbChange_p + RiceRCARChange_p) & theme(legend.position = "bottom")# & coord_cartesian(clip = "off")

MyPlot + plot_layout(guides = "collect")


ggsave2(filename = paste0(outDir, "Figure5_AreaVsYieldDiff.pdf"),
        width = 18,
        height = 21,
        units = "cm")


#save data for publication
#change header to informative names and then save as .csv files
for(i in list("MaizeSR_mapping", "SoySR_mapping", "WheatSR_mapping", "RiceSR_mapping")){
  dat <- get(i)
  colnames(dat) <- c("lon_WGS84", "lat_WGS84", "SRdiff_Exp-Int")
  write.csv(dat, paste0(SupplTablesDir, substr(i, 1, nchar(i)-8), ".csv"))
}

for(i in list("MaizeAb_mapping", "SoyAb_mapping", "WheatAb_mapping", "RiceAb_mapping")){
  dat <- get(i)
  colnames(dat) <- c("lon_WGS84", "lat_WGS84", "Abdiff_Exp-Int")
  write.csv(dat, paste0(SupplTablesDir, substr(i, 1, nchar(i)-8), ".csv"))
}

for(i in list("MaizeRCAR_mapping", "SoyRCAR_mapping", "WheatRCAR_mapping", "RiceRCAR_mapping")){
  dat <- get(i)
  colnames(dat) <- c("lon_WGS84", "lat_WGS84", "RCARdiff_Exp-Int")
  write.csv(dat, paste0(SupplTablesDir, substr(i, 1, nchar(i)-8), ".csv"))
}


