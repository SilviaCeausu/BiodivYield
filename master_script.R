#Data preparation
#PREDICTS
source("1_PreparePREDICTSdataGitHub_v2.R")

#Land conversion
source("2.1_PrepareNaturalHabitatDataGitHub_v2.R")
source("2.2_ClimateGitHub.R")
source("2.3_HumanOccupationGitHub.R")

#Yield
#EarthStat
source("3.1_PrepareEarthstatData_EarthstatGitHub_v2.R")
source("3.2_LandCoverAreas_EarthstatGitHub_v2.R")
source("3.3_PrepareEpicBokuData_EarthstatGitHub.R")
source("3.4_CropShannonDiv_EarthstatGitHub_v2.R")
source("3.5_HumanOccupation_EarthstatGitHub.R")
source("3.6_Climate_EarthstatGitHub.R")
source("3.7_PrepareMapSPAMDataGitHub.R")
source("3.8_BiomeTypes_Earthstat_v2.R")

#Model selection

#Create data frames for statistical modelling
source("4_Create_model_dataframeGitHub_v3.R")

#Land conversion
source("5_NonCropPredictsModelsGitHub_v3.R")

#Yield models
#Species richness models
source("6a_SpeciesRichnessMaizeModelsGitHub_v3.R")
source("6b_SpeciesRichnessSoyModelsGitHub_v3.R")
source("6c_SpeciesRichnessWheatModelsGitHub_v3.R")
source("6d_SpeciesRichnessRiceModelsGitHub_v3.R")

#Abundance models
source("7a_AbundanceMaizeModelsGitHub_v3.R")
source("7b_AbundanceSoyModelsGitHub_v3.R")
source("7c_AbundanceWheatModelsGitHub_v3.R")
source("7d_AbundanceRiceModelsGitHub_v3.R")

#RCAR models
source("8a_RCARMaizeModelsGitHub_v3.R")
source("8b_RCARSoyModelsGitHub_v3.R")
source("8c_RCARWheatModelsGitHub_v3.R")
source("8d_RCARRiceModelsGitHub_v3.R")

#Model checks and diagnostics
source("Supporting_Figures S5-25.R")
source("Supporting_Tables S10-19.R")
source("Supporting_Tables S20-21.R")

#Projections
#Create data frames for projections
source("9_Create_projections_dataframeGitHub_v3.R")

#Species Richness Projections
source("10a_MaizeSRProjectionsGitHub_v3.R")
source("10b_SoySRProjectionsGitHub_v3.R")
source("10c_WheatSRProjectionsGitHub_v3.R")
source("10d_RiceSRProjectionsGitHub_v3.R")

#Abundance Projections
source("11a_MaizeAbProjectionsGitHub_v3.R")
source("11b_SoyAbProjectionsGitHub_v3.R")
source("11c_WheatAbProjectionsGitHub_v3.R")
source("11d_RiceAbProjectionsGitHub_v3.R")

#RCAR Projections
source("12a_MaizeRCARProjectionsGitHub_v3.R")
source("12b_SoyRCARProjectionsGitHub_v3.R")
source("12c_WheatRCARProjectionsGitHub_v3.R")
source("12d_RiceRCARProjectionsGitHub_v3.R")

#Main text figures 1-3
source("MainTextFigure1a_b.R")
source("MainTextFigure2.R")
source("MainTextFigures3.R")
source("MainTextFigures4_5.R")

#Supplementary figures
source("ExtendedDataFigure.R")

source("Supporting_Figures S1-5.R")
source("SupplFigureS15_SRNegBinom.R")
source("SupplFigureS26.R")
source("SupplFigures_S27_S28.R")
source("SupplFigures_S29_S30_S31.R")
source("SupplFiguresS32.R")
source("SupplFiguresS33.R")
source("SupplFiguresS34.R")
source("SupplFiguresS35.R")
source("SupplFiguresS36_onlyReview.R")




