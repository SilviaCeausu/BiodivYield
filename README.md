# BiodivYield

#The scripts are run according to the master_script.R.
#The figure and table scripts can generally be run in any order after the numbered scripts except Supporting_Figures S5-25.R, which needs to be run before Supporting_Tables S20-21.R and SupplFigureS15_SRNegBinom.R. 

#The paths in the scripts assume the existence of 3 directories: data, code and results. The initial working directory is the one where the code is located. 

#The data resulting from script 4 and used to run the statistical models in script 5, 6a, 6b, 6c, 6d, 7a, 7b, 7c, 7d, 8a, 8b, 8c, 8d can be downloaded from: https://figshare.com/articles/dataset/Datasets_used_for_modelling_the_impact_of_land_conversion_yield_on_biodiversity_for_the_article_Geography_and_availability_of_natural_habitat_determine_whether_cropland_intensification_or_expansion_is_more_detrimental_to_biodiversity_/28592393. 

sessionInfo()
R version 4.2.2 (2022-10-31 ucrt)
Platform: x86_64-w64-mingw32/x64 (64-bit)
Running under: Windows 10 x64 (build 26100)

attached base packages:
[1] parallel  stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] rgeos_0.6-4           MuMIn_1.47.5          stringi_1.7.12        tidyr_1.3.0           glmmTMB_1.1.7         flextable_0.9.2       influence.ME_0.9-9   
 [8] performance_0.10.4    ncdf4_1.21            StatisticalModels_0.1 snow_0.4-4            spdep_1.2-8           sf_1.0-14             spData_2.3.0         
[15] mgcv_1.9-0            nlme_3.1-162          RColorBrewer_1.1-3    Hmisc_5.1-0           arm_1.13-1            MASS_7.3-60           lme4_1.1-34          
[22] Matrix_1.6-0          predictsFunctions_1.0 ggpubr_0.6.0          gplots_3.1.3          cowplot_1.1.1         maps_3.4.1            patchwork_1.1.2      
[29] ggplot2_3.4.2         car_3.1-2             carData_3.0-5         scales_1.2.1          raster_3.6-23         sp_2.0-0             

loaded via a namespace (and not attached):
  [1] uuid_1.1-0              backports_1.4.1         systemfonts_1.0.4       TMB_1.9.5               splines_4.2.2           digest_0.6.33          
  [7] htmltools_0.5.5         fansi_1.0.4             magrittr_2.0.3          checkmate_2.2.0         cluster_2.1.4           officer_0.6.2          
 [13] askpass_1.1             gfonts_0.2.0            colorspace_2.1-0        textshaping_0.3.6       xfun_0.39               dplyr_1.1.2            
 [19] crayon_1.5.2            jsonlite_1.8.7          glue_1.6.2              gtable_0.3.3            emmeans_1.8.7           abind_1.4-5            
 [25] fontquiver_0.2.1        mvtnorm_1.2-2           DBI_1.1.3               rstatix_0.7.2           Rcpp_1.0.11             xtable_1.8-4           
 [31] htmlTable_2.4.1         units_0.8-2             foreign_0.8-84          proxy_0.4-27            Formula_1.2-5           stats4_4.2.2           
 [37] fontLiberation_0.1.0    htmlwidgets_1.6.2       wk_0.7.3                ellipsis_0.3.2          pkgconfig_2.0.3         nnet_7.3-19            
 [43] deldir_1.0-9            utf8_1.2.3              crul_1.4.0              tidyselect_1.2.0        rlang_1.1.1             later_1.3.1            
 [49] munsell_0.5.0           tools_4.2.2             cli_3.6.1               generics_0.1.3          broom_1.0.5             evaluate_0.21          
 [55] stringr_1.5.0           fastmap_1.1.1           ragg_1.2.5              knitr_1.43              zip_2.3.0               caTools_1.18.2         
 [61] purrr_1.0.1             s2_1.1.4                mime_0.12               xml2_1.3.5              compiler_4.2.2          rstudioapi_0.15.0      
 [67] curl_5.0.1              e1071_1.7-13            ggsignif_0.6.4          tibble_3.2.1            gdtools_0.3.3           lattice_0.21-8         
 [73] classInt_0.4-9          fontBitstreamVera_0.1.1 nloptr_2.0.3            vctrs_0.6.3             pillar_1.9.0            lifecycle_1.0.3        
 [79] estimability_1.4.1      data.table_1.14.8       bitops_1.0-7            insight_0.19.10         httpuv_1.6.11           R6_2.5.1               
 [85] promises_1.2.0.1        KernSmooth_2.23-22      gridExtra_2.3           codetools_0.2-19        boot_1.3-28.1           gtools_3.9.4           
 [91] openssl_2.1.0           withr_2.5.0             httpcode_0.3.0          terra_1.7-39            grid_4.2.2              rpart_4.1.19           
 [97] coda_0.19-4             class_7.3-22            minqa_1.2.5             rmarkdown_2.23          numDeriv_2016.8-1.1     shiny_1.7.4.1          
[103] base64enc_0.1-3      
