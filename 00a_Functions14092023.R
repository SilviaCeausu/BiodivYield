##########################################################
####    FUNCTIONS    ################### 
##########################################################

#This script introduces functions used across several stages of the project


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
library(flextable)


#######################################################################################
#######################################################################################
#######################################################################################
#Helping function
#function to identify which variables have NAs and how many NAs there are in the data frame
# NA.func<-function(df, num_vars){
#   NA.df<-c()
#   counter<-1
#   for(v in num_vars){
#     NA.df[counter]<-table(is.na(df[,v]))["TRUE"]
#     counter<-counter+1
#   }
#   names(NA.df)<-num_vars
#   return(NA.df)
# }
# 
# #function to identify which covariates are highly correlated
# collinearity_func<-function(data, num_var = numeric.variables, cor.level = 0.7){
#   var_cor<-cor(data[,num_var], method = c("pearson"))
#   collinear<-data.frame(cbind(var1 = character(0), var2 = character(0)), stringsAsFactors = FALSE)
#   counter<-1
#   for (i in 1:nrow(var_cor)){
#     var<-names(which(var_cor[i,]>cor.level & var_cor[i,] != 1))
#     if(length(var) != 0){
#       for(j in 1:length(var)){
#         collinear[counter,]<-c(as.character(rownames(var_cor)[i]), as.character(var[j]))
#         counter <- counter + 1
#       }
#     }
#   }
#   return(collinear)
# }

#function ot check whether models are overdispersed. This function is the one suggested by Ben Bolker:
#https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#overdispersion
overdisp_func <- function(model) {
  rdf <- df.residual(model)
  rp <- residuals(model,type="pearson")
  Pearson.chisq <- sum(rp^2)
  prat <- Pearson.chisq/rdf
  pval <- pchisq(Pearson.chisq, df=rdf, lower.tail=FALSE)
  c(chisq=Pearson.chisq,ratio=prat,rdf=rdf,p=pval)
}

#function to write the formula for the models
form.func<-function(resp_var, fixed_eff, interactions, random_str){
  form.text<-paste(resp_var, "~", fixed_eff[1])
  for (term in c(fixed_eff[-1], interactions, random_str)){
    form.text<-paste(form.text, "+")
    form.text<-paste(form.text, term)
  }
  return(formula(form.text))
}

# #function to run all optimizers and analyse the output for models that do not converge
# allOptCoef_func<-function(model, data, plotHist = TRUE){
#   if(!is.null(model)){
#     allOpt<-allFit(model)
#   } else {
#     allOpt<-data
#   }
#   allOptCoef<-matrix(nrow = length(allOpt[[1]]@optinfo[["val"]]), ncol = length(allOpt))
#   for(i in 1:length(allOpt)){
#     if(class(allOpt[[i]])[1] == "glmerMod"){
#       allOptCoef[,i]<-allOpt[[i]]@optinfo[["val"]]
#     }
#   }
#   for(i in 1:nrow(allOptCoef)){
#     allOptCoef[i,]<-allOptCoef[i,]/max(allOptCoef[i,], na.rm = TRUE)
#   }
#   if(plotHist){
#     hist(allOptCoef)
#   }
#   coefRange<-c(meanCoef = mean(allOptCoef, na.rm = TRUE),
#                minCoef = min(allOptCoef, na.rm = TRUE), 
#                maxCoef = max(allOptCoef, na.rm = TRUE))
#   ####################################################
#   allOptWarn<-list()
#   WarnNames<-names(allOpt)
#   for(i in 1:length(allOpt)){
#     if(class(allOpt[[i]])[1] == "glmerMod"){
#       if(is.null(allOpt[[i]]@optinfo[["conv"]][["lme4"]][["messages"]])){
#         allOptWarn[[i]]<-"No warning"
#       } else{
#         allOptWarn[[i]]<-allOpt[[i]]@optinfo[["conv"]][["lme4"]][["messages"]]
#       }
#     } else{
#       allOptWarn[[i]]<-"Model did not run"
#     }
#   }
#   names(allOptWarn)<-WarnNames
#   return(list(coefRange, allOptWarn, list(allOpt)))
# }


#function to compare coefficients of models
coef_comp_func<-function(models){
  coef_names<-c()
  for (m in models){
    coef_names<-union(coef_names, rownames(summary(m)[["coefficients"]][["cond"]]))
  }
  coef_df<-matrix(NA, nrow = length(coef_names), ncol = 2*length(models))
  for(i in 1:length(models)){
    m_coef_names<-rownames(summary(models[[i]])[["coefficients"]][["cond"]])
    m_coef<-summary(models[[i]])[["coefficients"]][["cond"]][,1]
    m_p<-summary(models[[i]])[["coefficients"]][["cond"]][,4]
    for (j in 1:nrow(coef_df)){
      if(coef_names[j] %in% m_coef_names){
        coef_df[j,(2*i)-1]<-m_coef[m_coef_names %in% coef_names[j]]
        coef_df[j,2*i]<-round(m_p[m_coef_names %in% coef_names[j]], digits = 3)
      } 
    }
  }
  coef_df<-data.frame(coef_df)
  coef_df<-cbind(coef_names, coef_df)
  colnames(coef_df)<-paste0(rep("m", length(models)), sort(rep(1:length(models),2)), c("", "_p"))
  return(coef_df)
}

#function to run the glmmTMB models for checking the buffers

compare_buffers.func<-function(variables2compare, 
                               other_Cont, 
                               other_Factors = NULL, 
                               byFactor = NULL,
                               interactions = NULL, 
                               response_var = "Species_richness",
                               data = MaizeModelDFImage,
                               random = "(1|SS)+(1|SSB)+(1|SSBS)", 
                               fam = "poisson",
                               weights.col = "area_fraction_scaled"
                               #seMultiplier=1.96
){
  wghts <- data[,weights.col]
  models<-list()
  # new.data.dfs<-list()
  # y.dfs<-list()
  # yplus.dfs<-list()
  # yminus.dfs<-list()
  counter<-1
  for (v in variables2compare){
    fixed.v<-c(paste0("poly(", v, ",2)"), 
               other_Cont[[counter]],
               byFactor,
               names(other_Factors[[counter]]))
    inter.v <- interactions[[counter]]
    random.v <- random
    form <- form.func(resp_var = response_var, 
                      fixed_eff = fixed.v, 
                      interactions = inter.v,
                      random_str = random.v)
    print(form)
    models[[counter]]<-glmmTMB(form, data = data, 
                               weights = wghts, family = fam)
    counter <-counter + 1
  }
  return(models)
}


compare_buffers.plot<-function(models,                  #list of models to compare
                               variables2compare,        #list of variables to compareo on the same plot
                               other_Cont,               #list of other continuous variables that are present in each of the models
                               other_Factors = NULL,     #list of other factors that are present in each of the models under the format, for example: biomes2groups = "tropical"
                               byFactor = NULL,          #this is the factor of the level that is plotted
                               level2plot = NULL,        #this is the level that is plotted
                               #interactions = NULL,      
                               response_var = "Species_richness",
                               data = MaizeModelDFImage,
                               colours = NULL,
                               fam = "poisson",
                               #weights.col = "area_fraction_scaled",
                               plotUncertainty = FALSE,
                               seMultiplier=1.96,
                               x.label = NULL,
                               y.label = NULL,
                               title = NULL,
                               legend.text = NULL,
                               max.yvalue = 250
){
  new.data.dfs<-list()
  y.dfs<-list()
  yplus.dfs<-list()
  yminus.dfs<-list()
  ylims<-list(c(), c())
  counter <- 1
  for (v in variables2compare){
    eval(substitute(newdat <- data.frame(seq(from = min(data$x, 
                                                        na.rm = TRUE), to = max(data$x, na.rm = TRUE), length.out = 100)), 
                    list(x = v)))
    print("here2")
    names(newdat) <- v
    if(!is.null(other_Factors[[counter]])){
      for (i in 1:length(other_Factors[[counter]])) {
        col <- names(other_Factors[[counter]])[i]
        newdat[, col] <- factor(other_Factors[[counter]][i], levels = levels(data[, 
                                                                                  col]))
      }
    }
    print("here3")
    newdat[, names(models[[counter]]$frame)[1]] <- 0
    y <- data.frame(x = newdat[, 1])
    yplus <- data.frame(x = newdat[, 1])
    yminus <- data.frame(x = newdat[, 1])
    print("here4")
    for (l in levels(models[[counter]]$frame[, byFactor])) {
      newdat[, byFactor] <- factor(l, levels = levels(models[[counter]]$frame[, 
                                                                              byFactor]))
      print("loop here1")
      for (o in other_Cont[[counter]]) {
        newdat[, o] <- median(data[, o][(data[, byFactor] == 
                                           l)])
      }
      print("loop here2")
      print(head(newdat),10)
      mm <- model.matrix(terms(models[[counter]]), newdat)
      print("loop here3")
      if (ncol(mm) > length(fixef(models[[counter]])[["cond"]])) {
        mm <- mm[, -which(!(names(mm[1, ]) %in% names(fixef(models[[counter]])[["cond"]])))]
        print("loop loop here1")
      }
      pvar1 <- diag(mm %*% base::tcrossprod(as.matrix(vcov(models[[counter]])[[1]]), 
                                            mm))
      y[, l] <- mm %*% fixef(models[[counter]])[["cond"]]
      print("loop here4")
      if (fam == "poisson") {
        yplus[, l] <- exp(y[, l] + seMultiplier * sqrt(pvar1))
        yminus[, l] <- exp(y[, l] - seMultiplier * sqrt(pvar1))
        y[, l] <- exp(y[, l])
      }
      else {
        yplus[, l] <- (y[, l] + seMultiplier * sqrt(pvar1))
        yminus[, l] <- (y[, l] - seMultiplier * sqrt(pvar1))
      }
      try(y[y$x > quantile(data[data[, byFactor] == l, 
      ][, effects[1]], 0.975), ][, l] <- NA, silent = TRUE)
      try(yplus[yplus$x > quantile(data[data[, byFactor] == 
                                          l, ][, effects[1]], 0.975), ][, l] <- NA, silent = TRUE)
      try(yminus[yminus$x > quantile(data[data[, byFactor] == 
                                            l, ][, effects[1]], 0.975), ][, l] <- NA, silent = TRUE)
      try(y[y$x < quantile(data[data[, byFactor] == l, 
      ][, effects[1]], 0.025), ][, l] <- NA, silent = TRUE)
      try(yplus[yplus$x < quantile(data[data[, byFactor] == 
                                          l, ][, effects[1]], 0.025), ][, l] <- NA, silent = TRUE)
      try(yminus[yminus$x < quantile(data[data[, byFactor] == 
                                            l, ][, effects[1]], 0.025), ][, l] <- NA, silent = TRUE)
    }
    print("here5")
    #models[[counter]]<-model
    new.data.dfs[[counter]]<-newdat
    y.dfs[[counter]]<-y
    yplus.dfs[[counter]]<-yplus
    yminus.dfs[[counter]]<-yminus
    ylims[[1]][counter]<-min(yminus)
    ylims[[2]][counter]<-max(yplus)
    counter<-counter + 1
  }
  
  for (i in 1:length(y.dfs)){
    if(i == 1){
      plot(y.dfs[[i]][,1], y.dfs[[i]][,level2plot], type = "l", col = colours[i], 
           ylim = c(min(ylims[[1]]), ifelse(max(ylims[[2]])>max.yvalue, max.yvalue, max(ylims[[2]]))), 
           ylab = y.label, xlab = x.label, main = title)
    } else {
      points(y.dfs[[i]][,1], y.dfs[[i]][,level2plot], type = "l", col = colours[i])
    }
    if(plotUncertainty){
      X.Vec<-c(y.dfs[[i]][,"x"], max(y.dfs[[i]][,"x"]), rev(y.dfs[[i]][,"x"]), min(y.dfs[[i]][,"x"]))
      Y.Vec<-c(yminus.dfs[[i]][,level2plot], tail(yplus.dfs[[i]][,level2plot], 1), rev(yplus.dfs[[i]][,level2plot]), head(yminus.dfs[[i]][,level2plot], 1))
      polygon(X.Vec, Y.Vec, col = rgb(t(col2rgb(colours[i])), alpha = 50, maxColorValue = 255), border = NA)
    }
    #print(names(other_Factors)[i])
    #print(other_Factors[i])
    rug(data[,variables2compare[i]][data[,byFactor]==level2plot & data[,names(other_Factors[[i]])]==other_Factors[[i]]], ticksize=0.03, side=1, lwd=0.5, col = colours[i], quiet = TRUE)
  }
  legend("topright", legend = legend.text,
         col = colours, lwd = 3)
  return(list(new.data.dfs, y.dfs, yplus.dfs, yminus.dfs))
}

#upload and prepare data for modelling

#this function prepares the data to be used in the statistical models by: 
#-downloading the data frame
#-name the columns in a standardised way, especially for MapSPAM data
#-choose the year of the data for the MapSPAM datasets
#-removing the NAs from the data
#-scaling the area fractions
#-filter by Earthstat quality score, keeping only values of 0.75 (state level census data), 1 (county level census data)

data_prep.func<-function(resp_variable, #"Species_richness", "Total_abundance", "RCAR_55km"
                         cropName,          #"maize", "soybean", "wheat", "rice" or "non-crop"
                         variables,
                         data_location,
                         model_type       #"MapSPAM", "Earthstat", "non-crop"
){
  df<-read.csv(data_location, sep = ",", header = TRUE)
  #print(colnames(df))
  if(model_type == "MapSPAM" | model_type == "Earthstat"){
      #print(colnames(df))
      #print(cropName)
      #print(paste0(cropName, "2000_relativeFractions$"))
      #print(head(df$Sample_midpoint))
      df <- df[!is.na(df$Sample_midpoint),]
      #print(head(df$Sample_midpoint))
      df$MapSPAM_yield <- NA
      df$MapSPAM_buffer3x3diff <- NA
      df$MapSPAM_subsistence <- NA
      df$BOKU_subsistence <- NA
      df$MapSPAM_area <- NA
      df$MapSPAM_area_fraction <- NA
        for (i in 1:nrow(df)){
          year_midpoint<-as.numeric(substr(as.character(df$Sample_midpoint[i]), start = 1, stop = 4))
          #print(year_midpoint)
          if(which.min(c(abs(2000-year_midpoint), abs(2005-year_midpoint), abs(2010-year_midpoint))) == 1){
            #print(which.min(c(abs(2000-year_midpoint), abs(2005-year_midpoint), abs(2010-year_midpoint))))
            #print(grep(paste0(cropName, "2000_YieldPerHectare$"),colnames(df)))
            df$MapSPAM_yield[i]<-df[i,grep(paste0(cropName, "2000_YieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
            df$BOKU_subsistence[i]<-df[i,grep(paste0("BOKUsubsistence_2000", cropName),colnames(df))]
            df$MapSPAM_subsistence[i]<-df[i,grep(paste0(cropName, "2000_SubsYieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
            df$MapSPAM_area[i]<-df[i,grep(paste0(cropName, "2000_HarvestedAreaHectares$"),colnames(df))]
            df$MapSPAM_area_fraction[i] <- df[i,grep(paste0(cropName, "2000_relativeFractions$"),colnames(df))]#/df[i, "total_agr_areas2000"]
            #if(is.na(df$MapSPAM_area_fraction[i])) print(i)
            #df$MapSPAM_area_fractionHoskins[i] <- df[i,grep(paste0(cropName, "2000_HarvestedAreaHectares$"),colnames(df))]/df[i, "area_cropland"]
            df$MapSPAM_buffer3x3diff[i] <- df[i,grep(paste0(cropName, "2000_yield_buffer3x3_diff$"),colnames(df))]
          } else {
            if(which.min(c(abs(2000-year_midpoint), abs(2005-year_midpoint), abs(2010-year_midpoint))) == 2){
              #print(which.min(c(abs(2000-year_midpoint), abs(2005-year_midpoint), abs(2010-year_midpoint))))
              #print(grep(paste0(cropName, "2005_YieldPerHectare$"),colnames(df)))
              df$MapSPAM_yield[i]<-df[i,grep(paste0(cropName, "2005_YieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
              df$BOKU_subsistence[i]<-df[i,grep(paste0("BOKUsubsistence_2005", cropName),colnames(df))]
              df$MapSPAM_subsistence[i]<-df[i,grep(paste0(cropName, "2005_SubsYieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
              df$MapSPAM_area[i]<-df[i,grep(paste0(cropName, "2005_HarvestedAreaHectares$"),colnames(df))]
              df$MapSPAM_area_fraction[i] <- df[i,grep(paste0(cropName, "2005_relativeFractions$"),colnames(df))]#/df[i, "total_agr_areas2005"]
              #if(is.na(df$MapSPAM_area_fraction[i])) print(i)
              #df$MapSPAM_area_fractionHoskins[i] <- df[i,grep(paste0(cropName, "2005_HarvestedAreaHectares$"),colnames(df))]/df[i, "area_cropland"]
              df$MapSPAM_buffer3x3diff[i] <- df[i,grep(paste0(cropName, "2005_yield_buffer3x3_diff$"),colnames(df))]
            } else{
              #print(which.min(c(abs(2000-year_midpoint), abs(2005-year_midpoint), abs(2010-year_midpoint))))
              #print(grep(paste0(cropName, "2010_YieldPerHectare$"),colnames(df)))
              df$MapSPAM_yield[i]<-df[i,grep(paste0(cropName, "2010_YieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
              df$BOKU_subsistence[i]<-df[i,grep(paste0("BOKUsubsistence_2010", cropName),colnames(df))]
              df$MapSPAM_subsistence[i]<-df[i,grep(paste0(cropName, "2010_SubsYieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
              df$MapSPAM_area[i]<-df[i,grep(paste0(cropName, "2010_HarvestedAreaHectares$"),colnames(df))]
              df$MapSPAM_area_fraction[i] <- df[i,grep(paste0(cropName, "2010_relativeFractions$"),colnames(df))]#/df[i, "total_agr_areas2010"]
              #if(is.na(df$MapSPAM_area_fraction[i])) print(i)
              #df$MapSPAM_area_fractionHoskins[i] <- df[i,grep(paste0(cropName, "2010_HarvestedAreaHectares$"),colnames(df))]/df[i, "area_cropland"]
              df$MapSPAM_buffer3x3diff[i] <- df[i,grep(paste0(cropName, "2010_yield_buffer3x3_diff$"),colnames(df))]
              }
          }
        }#
        print(colnames(df))
        df$Earthstat_yield <- df[,paste0(cropName, "_YieldPerHectare")]
        df$Earthstat_buffer3x3diff <- df[,paste0(cropName, "_yield_buffer3x3_diff")]
        df$BOKU_subsistence2000<-df[,grep(paste0("BOKUsubsistence_2000", cropName),colnames(df))]
        #if(grepl(paste0(cropName, "2000_SubsYieldPerHectare$"),colnames(df))){
          df$MapSPAM_subsistence2000<-df[,grep(paste0(cropName, "2000_SubsYieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
        #}
        #if(grepl(paste0("MapSPAM_", cropName, "2000_SubsYieldPerHectare$"),colnames(df))){
        #  df$MapSPAM_subsistence2000<-df[,grep(paste0(cropName, "2000_SubsYieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
        #  }
        #df.complete <- df[complete.cases(df[,variables]),]
          if(model_type == "Earthstat") {
            df<-df[df[,paste0(cropName, "_DataQuality_Yield")] > 0.5, ]
          }
        df.complete <- df[complete.cases(df[,variables]),]
      #print("here2") 
      ##############
      #df.complete$Earthstat_area_fractionHoskins <- df.complete[,grep(paste0(cropName, "_HarvestedAreaHectares$"),colnames(df.complete))]/df.complete[, "area_cropland"]
      #print("Earthstat_area_fractionHoskins")
      #print(table(is.infinite(df.complete$Earthstat_area_fractionHoskins)))
      #df.complete$Earthstat_area_fractionHoskins[is.infinite(df.complete$Earthstat_area_fractionHoskins)]<-1
      #print(table(df.complete$Earthstat_area_fractionHoskins > 1))
      #df.complete$Earthstat_area_fractionHoskins[df.complete$Earthstat_area_fractionHoskins > 1]<-1
      #df.complete$Earthstat_area_fractionHoskins_scaled <-(df.complete$Earthstat_area_fractionHoskins * nrow(df.complete))/(sum(df.complete$Earthstat_area_fractionHoskins))
    } else {
      df.complete <- df[complete.cases(df[,c(variables)]),]
      df.complete <- df.complete[complete.cases(df.complete[,"per_nat"]),]
      df.complete$PrimVegAgrCateg<-""
      #df.complete$SSBS <- as.character(df.complete$SSBS)
      print(dim(df.complete))
      for(ID in df.complete$SSBS){
        if (df.complete$LandUse[df.complete$SSBS == ID] == "Cropland"){
          if (df.complete$per_nat[df.complete$SSBS == ID] <= 300){
            df.complete$PrimVegAgrCateg[df.complete$SSBS == ID]<- "Cropland_agr_landscape"
          } else {
            if (df.complete$per_nat[df.complete$SSBS == ID] >= 700){
              df.complete$PrimVegAgrCateg[df.complete$SSBS == ID]<- "Cropland_nat_landscape"
            } else {
              df.complete$PrimVegAgrCateg[df.complete$SSBS == ID]<- NA
            }
          }
        } else{
          if (df.complete$LandUse[df.complete$SSBS == ID] == "Primary vegetation"){
            if (df.complete$per_nat[df.complete$SSBS == ID] <= 300){
              df.complete$PrimVegAgrCateg[df.complete$SSBS == ID]<- "PV_agr_landscape"
            } else {
              if (df.complete$per_nat[df.complete$SSBS == ID] >= 700){
                df.complete$PrimVegAgrCateg[df.complete$SSBS == ID]<- "PV_nat_landscape"
              } else {
                df.complete$PrimVegAgrCateg[df.complete$SSBS == ID]<- NA
              }
            }
          }
        }
      }
    #print(dim(df.complete))
      df.complete$PrimVegAgrCateg <- factor(df.complete$PrimVegAgrCateg, levels = c("PV_nat_landscape", 
                                                                    "PV_agr_landscape", 
                                                                    "Cropland_nat_landscape", 
                                                                    "Cropland_agr_landscape"))
      #print(dim(df.complete))
      }
      if(resp_variable == "Log_total_abundance"){
        df.complete<-df.complete[!is.na(df.complete$Total_abundance),]
        for(ss in unique(df.complete$SS)){
        df.complete$Total_abundance_scaled[df.complete$SS == ss]<-(df.complete$Total_abundance[df.complete$SS == ss])/max(df.complete$Total_abundance[df.complete$SS == ss])
        }
        df.complete$Log_total_abundance<-log(df.complete$Total_abundance_scaled + 0.01)
        if(model_type == "MapSPAM" | model_type == "Earthstat"){
          print("MapSPAM")
          df.complete$MapSPAM_area_fraction[df.complete$MapSPAM_area_fraction > 1]<-1
          print(nrow(df.complete))
          print(sum(df.complete$MapSPAM_area_fraction, na.rm = TRUE))
          df.complete$MapSPAM_area_fraction_scaled <-(df.complete$MapSPAM_area_fraction * nrow(df.complete))/(sum(df.complete$MapSPAM_area_fraction, na.rm = TRUE))
          df.complete[,paste0(cropName, "_relativeFractions")][df.complete[,paste0(cropName, "_relativeFractions")] > 1] <- 1
          print("Earthstat")
          print(head(df.complete[, paste0(cropName, "_relativeFractions")]))
          print((sum(df.complete[, paste0(cropName, "_relativeFractions")], na.rm = TRUE)))
          print(nrow(df.complete))
          df.complete$Earthstat_area_fraction_scaled <-(df.complete[, paste0(cropName, "_relativeFractions")] * nrow(df.complete))/(sum(df.complete[, paste0(cropName, "_relativeFractions")], na.rm = TRUE))
        }
      }else{
        if(resp_variable == "Species_richness"){
          #print(dim(df.complete))
          #print("SRhere")
          #print(table(is.na(df.complete[,c("Species_richness")])))
          df.complete<-df.complete[!is.na(df.complete[,c("Species_richness")]),]
          #df.complete<-df.complete[complete.cases(df.complete[,variables]),]
          if(model_type == "MapSPAM" | model_type == "Earthstat"){
            print("MapSPAM")
            df.complete$MapSPAM_area_fraction[df.complete$MapSPAM_area_fraction > 1]<-1
            print(nrow(df.complete))
            print(sum(df.complete$MapSPAM_area_fraction, na.rm = TRUE))
            df.complete$MapSPAM_area_fraction_scaled <-(df.complete$MapSPAM_area_fraction * nrow(df.complete))/(sum(df.complete$MapSPAM_area_fraction, na.rm = TRUE))
            df.complete[,paste0(cropName, "_relativeFractions")][df.complete[,paste0(cropName, "_relativeFractions")] > 1] <- 1
            print("Earthstat")
            print(head(df.complete[, paste0(cropName, "_relativeFractions")]))
            print((sum(df.complete[, paste0(cropName, "_relativeFractions")], na.rm = TRUE)))
            print(nrow(df.complete))
            df.complete$Earthstat_area_fraction_scaled <-(df.complete[, paste0(cropName, "_relativeFractions")] * nrow(df.complete))/(sum(df.complete[, paste0(cropName, "_relativeFractions")], na.rm = TRUE))
}
        } else {
          df.complete<-df.complete[!is.na(df.complete[,resp_variable]),]
          #df.complete<-df.complete[complete.cases(df.complete[,variables]),]
          if(model_type == "MapSPAM" | model_type == "Earthstat"){
            print("MapSPAM")
            df.complete$MapSPAM_area_fraction[df.complete$MapSPAM_area_fraction > 1]<-1
            print(nrow(df.complete))
            print(sum(df.complete$MapSPAM_area_fraction, na.rm = TRUE))
            df.complete$MapSPAM_area_fraction_scaled <-(df.complete$MapSPAM_area_fraction * nrow(df.complete))/(sum(df.complete$MapSPAM_area_fraction, na.rm = TRUE))
            df.complete[,paste0(cropName, "_relativeFractions")][df.complete[,paste0(cropName, "_relativeFractions")] > 1] <- 1
            print("Earthstat")
            print(head(df.complete[, paste0(cropName, "_relativeFractions")]))
            print((sum(df.complete[, paste0(cropName, "_relativeFractions")], na.rm = TRUE)))
            print(nrow(df.complete))
            df.complete$Earthstat_area_fraction_scaled <-(df.complete[, paste0(cropName, "_relativeFractions")] * nrow(df.complete))/(sum(df.complete[, paste0(cropName, "_relativeFractions")], na.rm = TRUE))
}
        }
      }
  df.complete$biome2groups <- factor(df.complete$biome2groups, levels = c("non-tropical", "tropical"))
  df.complete$LandUse <- factor(df.complete$LandUse, levels = c("Cropland", "Primary vegetation"))
  return(df.complete)
}

##Function for standardizing and centering predictor variables on different scales
StdCenterPredictor <- function(x) {
  variable <- x
  sd <- sd(na.omit(variable))
  mean <- mean(na.omit(variable))
  variable.s <- (variable - mean)/sd
  return(variable.s)
}

##Function to backtransform standardised and centered predictor variables
BackTransformCentreredPredictor <- function(transformedX,originalX){
  
  sd <- sd(na.omit(originalX))
  mean <- mean(na.omit(originalX))
  backTX <- (transformedX * sd) + mean
  
  return(backTX)
  
}

##Function to create new values of backtransformed standardised and centered predictor variables based on new original values
StdCenterNewPredictor <- function(NewX,originalX){
  
  sd <- sd(na.omit(originalX))
  mean <- mean(na.omit(originalX))
  newVariable <- (NewX - mean)/sd
  return(newVariable)
  
}


#function to check correlation between variables

check_corr.func <- function(data, variables, viz){
  require(tidyr)
  #check correlations between variables
  data_cor<-data.frame(cor(data[,variables], use =  "complete.obs"))
  
  #the results for the operation above was a matrix with the row and column names representing the variables between which the correlation is calculated. 
  #after I transformed the matrix in a data frame, I need to save the row names into a column,otherwise they can get lost in the following operations.  
  data_cor$variable1 <- rownames(data_cor)
  
  #transform the data from the wide into the long format
  data_cor_long<-gather(data_cor, variable2, cor_value, variables[1]:variables[length(variables)], factor_key = TRUE)
  
  #as all correlations are repeated twice, I remove the duplicates. 
  data_cor_long<-data_cor_long[!(duplicated(data_cor_long$cor_value)),]
  
  #I also remove correlations between the same variable
  data_cor_long<-data_cor_long[!(data_cor_long$cor_value == 1),]
  
  #and now order correlations from the highest to lowest
  data_cor_long<-data_cor_long[order(abs(data_cor_long$cor_value), decreasing = TRUE),]
  
  print(head(data_cor_long, viz))
  return(data_cor_long)
}

#function to extract estimates into a data frame to be converted afterwards into a flextable

EstimateExtracton_func <- function(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                   OrigFormulas,
                                   OrigDat,
                                   crop.name, 
                                   contEffects_list,
                                   fam = "poisson",
                                   logLink = "e", 
                                   resp.var = "Species_richness",
                                   interval = c(3,4),
                                   wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled")
                                   )
  {
  #model_list<-paste0(crop.name, yield_subsist_combos, "_select_SR")
  #data_list <- paste0(crop.name, "ModelDF_", yield_subsist_combos, "_SR")
  
  NewMdls <- vector(mode = "list", length = length(yield_subsist_combos))
  #CommonDat <- vector(mode = "list", length = length(yield_subsist_combos))
  R2CommonData <- vector(length = length(yield_subsist_combos))
  #CommonDatMdls <- vector(mode = "list", length = length(yield_subsist_combos))
  PlotDat<-vector(mode = "list", length = length(yield_subsist_combos))
  #OrigDat <- vector(mode = "list", length = length(yield_subsist_combos))
  #summaries <-  vector(mode = "list", length = length(yield_subsist_combos))
  names(OrigFormulas) <- yield_subsist_combos
  names(OrigDat) <- yield_subsist_combos
  names(NewMdls) <- yield_subsist_combos
  #names(CommonDatMdls) <- yield_subsist_combos
  #names(CommonDat) <- yield_subsist_combos
  names(PlotDat) <- yield_subsist_combos
  #commonSSBS <- intersect(intersect(intersect(OrigDat[[1]][,"SSBS"], OrigDat[[2]][,"SSBS"]), OrigDat[[3]][,"SSBS"]), OrigDat[[4]][,"SSBS"])
  #print(colnames(OrigDat[[1]]))
  #print(str(OrigDat))
  CommonDat <- OrigDat[[1]][complete.cases(OrigDat[[1]][,c("Earthstat_yield",
                                                 "MapSPAM_yield",
                                                 "MapSPAM_subsistence2000",
                                                 "MapSPAM_subsistence",
                                                 "BOKU_subsistence2000",
                                                 "BOKU_subsistence2000",
                                                 resp.var,
                                                 unique(unlist(contEffects_list)))]),]
  print(class(CommonDat))
  df <- as.data.frame(matrix(0, ncol = 2, nrow = 5))
  print(dim(df))
  i<-1
  #assign values for r and c based on 1 in order to organise them in the tables
  for (combo in yield_subsist_combos){ 
#    if(length(yield_subsist_combos) == 4){
      if (yield_subsist_combos[i] == "EarthstatBoku"){
        r <- 1
        c <- 1
      } 
      if (yield_subsist_combos[i] == "EarthstatMapSPAM"){
        r <- 6
        c <- 1
      } 
      if (yield_subsist_combos[i] == "MapSPAMMapSPAM"){
        r <- 6
        c <- 3
      } 
      if (yield_subsist_combos[i] == "MapSPAMBoku"){
        r <- 1
        c <- 3
      }

    if(grepl("Earthstat", combo, fixed = TRUE)){
      if(grepl("Earthstat_yield_log_rs", OrigFormulas[[i]], fixed = TRUE)){
        eff <- "Earthstat_yield_log_rs"
        OrigEff <- "Earthstat_yield_log"
        OrigYield <- "Earthstat_yield"
        #wgts <- wgts[i]
      }else{
        eff <- "Earthstat_yield_rs"
        OrigEff <- "Earthstat_yield"
        OrigYield <- "Earthstat_yield"
        #wgts <- wgts[i]
      }
    } else{
      if(grepl("MapSPAM_yield_log_rs", OrigFormulas[[i]], fixed = TRUE)){
      eff <- "MapSPAM_yield_log_rs"
      OrigEff <- "MapSPAM_yield_log"
      OrigYield <- "MapSPAM_yield"
      #wgts <- wgts[i]
      } else {
        eff <- "MapSPAM_yield_rs"
        OrigEff <- "MapSPAM_yield"
        OrigYield <- "MapSPAM_yield"
        #wgts <- wgts[i]
      }
    }
    YieldValues <- seq(from = min(OrigDat[[i]][,OrigYield],na.rm = TRUE), 
                     to = max(OrigDat[[i]][,OrigYield], na.rm = TRUE), length.out = 100)
    #change 2 values in this sequence in order to have for all 4 models the same interval of yield increases in order to allow comparison
    #I change the values from this sequence that are closest to the two ends of the chosen interval
    YieldValues[which.min(abs(YieldValues-interval[1]))] <- interval[1]
    YieldValues[which.min(abs(YieldValues-interval[2]))] <- interval[2]
    #centre them and, if needed, log them to correspond to the values used in the statistical model
    if(grepl("log", eff, fixed = TRUE)){
      effValues <- StdCenterNewPredictor(log(YieldValues), OrigDat[[i]][,OrigEff])
    } else {
      effValues <- StdCenterNewPredictor(YieldValues, OrigDat[[i]][,OrigEff])
    }
 
    #####################################################################
    new.formula <- OrigFormulas[i] %>%
      gsub(pattern = "poly(", replacement = "", fixed = TRUE) %>% 
      gsub(pattern = ",1)", replacement = "", fixed = TRUE)
    print("1")
    NewMdls[[i]]<-glmmTMB(formula(new.formula),
                       data = OrigDat[[i]], 
                        weights = OrigDat[[i]][,wgts[i]],
                       family = fam)
    print(i)

    CommonDat$Pred <- predict(NewMdls[[i]], newdat = CommonDat, re.form = NA, type = "response")
    R2CommonData[[i]] <- cor(CommonDat[,resp.var], CommonDat[,"Pred"])^2
    print(R2CommonData[[i]])

    interLandUse <- paste0(eff, ":LandUse")
    interBiome <- paste0(eff, ":biome2groups")
    if(grepl(interLandUse, new.formula, fixed = TRUE)){
      if(grepl(interBiome, new.formula, fixed = TRUE)){
        dat <- vector(mode = "list", length = 2)
        #create the data for figures and calculation

        dat[[1]]<-PlotDataGLMER_TMB(model = NewMdls[[i]], data = OrigDat[[i]], effects = eff, 
                                           otherContEffects = contEffects_list[[i]], 
                                           byFactor = "LandUse",
                                           otherFactors = list(biome2groups = "tropical"),  
                                           seMultiplier = 1.96,
                                           logLink = logLink, 
                                          effValues = effValues)
 
        if(grepl("log", eff, fixed = TRUE)){
          dat[[1]]$y$OrigX <- exp(BackTransformCentreredPredictor(dat[[1]]$y$x, OrigDat[[i]][,OrigEff]))
          dat[[1]]$yplus$OrigX <- exp(BackTransformCentreredPredictor(dat[[1]]$yplus$x, OrigDat[[i]][,OrigEff]))
          dat[[1]]$yminus$OrigX <- exp(BackTransformCentreredPredictor(dat[[1]]$yminus$x, OrigDat[[i]][,OrigEff]))
        } else {
          dat[[1]]$y$OrigX <- BackTransformCentreredPredictor(dat[[1]]$y$x, OrigDat[[i]][,OrigEff])
          dat[[1]]$yplus$OrigX <- BackTransformCentreredPredictor(dat[[1]]$yplus$x, OrigDat[[i]][,OrigEff])
          dat[[1]]$yminus$OrigX <- BackTransformCentreredPredictor(dat[[1]]$yminus$x, OrigDat[[i]][,OrigEff])
        }
        dat[[1]]$y <-cbind(dat[[1]]$y, YieldValues)
        dat[[1]]$yplus <-cbind(dat[[1]]$yplus, YieldValues)
        dat[[1]]$yminus <-cbind(dat[[1]]$yminus, YieldValues)
        DAT <- dat[[1]]$y[complete.cases(dat[[1]]$y),]
        DATplus <- dat[[1]]$yplus[complete.cases(dat[[1]]$yplus),]
        DATminus <- dat[[1]]$yminus[complete.cases(dat[[1]]$yminus),]
        #calculate the change in response variable with an yield increase corresponding to the interval
        Y <- round((DAT[DAT$YieldValues == interval[2],"Primary vegetation"]-DAT[DAT$YieldValues == interval[1],"Primary vegetation"])/
                            (DAT[DAT$YieldValues == interval[1],"Primary vegetation"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"Primary vegetation"]-DATplus[DATplus$YieldValues == interval[1],"Primary vegetation"])/
                (DATplus[DATplus$YieldValues == interval[1],"Primary vegetation"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"Primary vegetation"]-DATminus[DATminus$YieldValues == interval[1],"Primary vegetation"])/
                (DATminus[DATminus$YieldValues == interval[1],"Primary vegetation"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        df[r, c] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r+2, c] <- round(R2CommonData[[i]], 3)
        if(fam == "gaussian"){
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }
      
        ###########
        Y <- round((DAT[DAT$YieldValues == interval[2],"Cropland"]-DAT[DAT$YieldValues == interval[1],"Cropland"])/
                              (DAT[DAT$YieldValues == interval[1],"Cropland"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"Cropland"]-DATplus[DATplus$YieldValues == interval[1],"Cropland"])/
                     (DATplus[DATplus$YieldValues == interval[1],"Cropland"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"Cropland"]-DATminus[DATminus$YieldValues == interval[1],"Cropland"])/
                     (DATminus[DATminus$YieldValues == interval[1],"Cropland"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        df[r, c+1] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r+2, c+1] <- round(R2CommonData[[i]], 3)
        if(fam == "gaussian"){
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }

        ###########
        #print("3")
        #print(str(OrigDat[[i]]))
        dat[[2]]<-PlotDataGLMER_TMB(model = NewMdls[[i]], data = OrigDat[[i]], effects = eff, 
                                           otherContEffects = contEffects_list[[i]], 
                                           byFactor = "LandUse",
                                           otherFactors = list(biome2groups = "non-tropical"),  
                                           seMultiplier = 1.96,
                                           logLink = logLink, 
                                    effValues = effValues)
        
        if(grepl("log", eff, fixed = TRUE)){
          dat[[2]]$y$OrigX <- exp(BackTransformCentreredPredictor(dat[[2]]$y$x, OrigDat[[i]][,OrigEff]))
          dat[[2]]$yplus$OrigX <- exp(BackTransformCentreredPredictor(dat[[2]]$yplus$x, OrigDat[[i]][,OrigEff]))
          dat[[2]]$yminus$OrigX <- exp(BackTransformCentreredPredictor(dat[[2]]$yminus$x, OrigDat[[i]][,OrigEff]))
        } else {
          dat[[2]]$y$OrigX <- BackTransformCentreredPredictor(dat[[2]]$y$x, OrigDat[[i]][,OrigEff])
          dat[[2]]$yplus$OrigX <- BackTransformCentreredPredictor(dat[[2]]$yplus$x, OrigDat[[i]][,OrigEff])
          dat[[2]]$yminus$OrigX <- BackTransformCentreredPredictor(dat[[2]]$yminus$x, OrigDat[[i]][,OrigEff])
        }
        dat[[2]]$y <-cbind(dat[[2]]$y, YieldValues)
        dat[[2]]$yplus <-cbind(dat[[2]]$yplus, YieldValues)
        dat[[2]]$yminus <-cbind(dat[[2]]$yminus, YieldValues)
        DAT <- dat[[2]]$y[complete.cases(dat[[2]]$y),]
        DATplus <- dat[[2]]$yplus[complete.cases(dat[[2]]$yplus),]
        DATminus <- dat[[2]]$yminus[complete.cases(dat[[2]]$yminus),]
        Y <- round((DAT[DAT$YieldValues == interval[2],"Primary vegetation"]-DAT[DAT$YieldValues == interval[1],"Primary vegetation"])/
                              (DAT[DAT$YieldValues == interval[1],"Primary vegetation"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"Primary vegetation"]-DATplus[DATplus$YieldValues == interval[1],"Primary vegetation"])/
                     (DATplus[DATplus$YieldValues == interval[1],"Primary vegetation"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"Primary vegetation"]-DATminus[DATminus$YieldValues == interval[1],"Primary vegetation"])/
                     (DATminus[DATminus$YieldValues == interval[1],"Primary vegetation"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        df[r+1, c] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r+2, c] <- round(R2CommonData[[i]], 3)
        if(fam == "gaussian"){
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }
        Y <- round((DAT[DAT$YieldValues == interval[2],"Cropland"]-DAT[DAT$YieldValues == interval[1],"Cropland"])/
                                (DAT[DAT$YieldValues == interval[1],"Cropland"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"Cropland"]-DATplus[DATplus$YieldValues == interval[1],"Cropland"])/
                     (DATplus[DATplus$YieldValues == interval[1],"Cropland"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"Cropland"]-DATminus[DATminus$YieldValues == interval[1],"Cropland"])/
                     (DATminus[DATminus$YieldValues == interval[1],"Cropland"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        df[r+1, c+1] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r+2, c+1] <- round(R2CommonData[[i]], 3)
        if(fam == "gaussian"){
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }

      } else {
        if(grepl("biome2groups", new.formula, fixed = TRUE)) {
          oF <- list(biome2groups = 'tropical') #we take "tropical as the default when there is no interaction between yield and biome
        } else {
          oF <- NULL}
        
        dat<-PlotDataGLMER_TMB(model = NewMdls[[i]], data = OrigDat[[i]], effects = eff, 
                                      otherContEffects = contEffects_list[[i]], 
                                      byFactor = "LandUse",
                                      otherFactors = oF,  
                                      seMultiplier = 1.96,
                                      logLink = logLink, 
                               effValues = effValues)

        if(grepl("log", eff, fixed = TRUE)){
          dat$y$OrigX <- exp(BackTransformCentreredPredictor(dat$y$x, OrigDat[[i]][,OrigEff]))
          dat$yplus$OrigX <- exp(BackTransformCentreredPredictor(dat$yplus$x, OrigDat[[i]][,OrigEff]))
          dat$yminus$OrigX <- exp(BackTransformCentreredPredictor(dat$yminus$x, OrigDat[[i]][,OrigEff]))
        } else {
          dat$y$OrigX <- BackTransformCentreredPredictor(dat$y$x, OrigDat[[i]][,OrigEff])
          dat$yplus$OrigX <- BackTransformCentreredPredictor(dat$yplus$x, OrigDat[[i]][,OrigEff])
          dat$yminus$OrigX <- BackTransformCentreredPredictor(dat$yminus$x, OrigDat[[i]][,OrigEff])
        }
        dat$y <-cbind(dat$y, YieldValues)
        dat$yplus <-cbind(dat$yplus, YieldValues)
        dat$yminus <-cbind(dat$yminus, YieldValues)
        DAT <- dat$y[complete.cases(dat$y),]
        DATplus <- dat$yplus[complete.cases(dat$yplus),]
        DATminus <- dat$yminus[complete.cases(dat$yminus),]
        Y <- round((DAT[DAT$YieldValues == interval[2],"Primary vegetation"]-DAT[DAT$YieldValues == interval[1],"Primary vegetation"])/
                           (DAT[DAT$YieldValues == interval[1],"Primary vegetation"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"Primary vegetation"]-DATplus[DATplus$YieldValues == interval[1],"Primary vegetation"])/
                     (DATplus[DATplus$YieldValues == interval[1],"Primary vegetation"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"Primary vegetation"]-DATminus[DATminus$YieldValues == interval[1],"Primary vegetation"])/
                     (DATminus[DATminus$YieldValues == interval[1],"Primary vegetation"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"])) * 100, 2)
        df[r,c] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r+1,c] <- df[r,c]
        df[r+2, c] <- round(R2CommonData[[i]], 3)
        if (fam == "gaussian"){
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }

        Y <- round((DAT[DAT$YieldValues == interval[2],"Cropland"]-DAT[DAT$YieldValues == interval[1],"Cropland"])/
                             (DAT[DAT$YieldValues == interval[1],"Cropland"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"Cropland"]-DATplus[DATplus$YieldValues == interval[1],"Cropland"])/
                     (DATplus[DATplus$YieldValues == interval[1],"Cropland"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"Cropland"]-DATminus[DATminus$YieldValues == interval[1],"Cropland"])/
                     (DATminus[DATminus$YieldValues == interval[1],"Cropland"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        df[r,c+1] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r+1,c+1] <- df[r, c+1]
        df[r+2, c+1] <- round(R2CommonData[[i]], 3)
        if (fam == "gaussian"){
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
          print("here")
        } else {
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }

      }
    }else{
      if(grepl(interBiome, new.formula, fixed = TRUE)){
        if(grepl("LandUse", new.formula, fixed = TRUE)) {
          oF <- list(LandUse = 'Cropland')
        } else {
          oF <- NULL
        }
        #print("5")
        #print(str(OrigDat[[i]]))
        dat<-PlotDataGLMER_TMB(model = NewMdls[[i]], data = OrigDat[[i]], effects = eff, 
                                      otherContEffects = contEffects_list[[i]], 
                                      byFactor = "biome2groups",
                                      otherFactors = oF,  
                                      seMultiplier = 1.96,
                                      logLink = logLink, 
                               effValues = effValues)
        if(grepl("log", eff, fixed = TRUE)){
          dat$y$OrigX <- exp(BackTransformCentreredPredictor(dat$y$x, OrigDat[[i]][,OrigEff]))
          dat$yplus$OrigX <- exp(BackTransformCentreredPredictor(dat$yplus$x, OrigDat[[i]][,OrigEff]))
          dat$yminus$OrigX <- exp(BackTransformCentreredPredictor(dat$yminus$x, OrigDat[[i]][,OrigEff]))
        } else {
          dat$y$OrigX <- BackTransformCentreredPredictor(dat$y$x, OrigDat[[i]][,OrigEff])
          dat$yplus$OrigX <- BackTransformCentreredPredictor(dat$yplus$x, OrigDat[[i]][,OrigEff])
          dat$yminus$OrigX <- BackTransformCentreredPredictor(dat$yminus$x, OrigDat[[i]][,OrigEff])
        }
        dat$y <-cbind(dat$y, YieldValues)
        dat$yplus <-cbind(dat$yplus, YieldValues)
        dat$yminus <-cbind(dat$yminus, YieldValues)
        DAT <- dat$y[complete.cases(dat$y),]
        DATplus <- dat$yplus[complete.cases(dat$yplus),]
        DATminus <- dat$yminus[complete.cases(dat$yminus),]
        Y <- round((DAT[DAT$YieldValues == interval[2],"tropical"]-DAT[DAT$YieldValues == interval[1],"tropical"])/
                           (DAT[DAT$YieldValues == interval[1],"tropical"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"tropical"]-DATplus[DATplus$YieldValues == interval[1],"tropical"])/
                     (DATplus[DATplus$YieldValues == interval[1],"tropical"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"tropical"]-DATminus[DATminus$YieldValues == interval[1],"tropical"])/
                     (DATminus[DATminus$YieldValues == interval[1],"tropical"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        df[r,c] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r,c+1] <- df[r,c]
        df[r+2, c] <- round(R2CommonData[[i]], 3)
        if (fam == "gaussian"){
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }
        
        Y <- round((DAT[DAT$YieldValues == interval[2],"non-tropical"]-DAT[DAT$YieldValues == interval[1],"non-tropical"])/
                             (DAT[DAT$YieldValues == interval[1],"non-tropical"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yplus <- round((DATplus[DATplus$YieldValues == interval[2],"non-tropical"]-DATplus[DATplus$YieldValues == interval[1],"non-tropical"])/
                             (DATplus[DATplus$YieldValues == interval[1],"non-tropical"]*(DATplus[DATplus$YieldValues == interval[2],"YieldValues"]-DATplus[DATplus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        Yminus <- round((DATminus[DATminus$YieldValues == interval[2],"non-tropical"]-DATminus[DATminus$YieldValues == interval[1],"non-tropical"])/
                             (DATminus[DATminus$YieldValues == interval[1],"non-tropical"]*(DATminus[DATminus$YieldValues == interval[2],"YieldValues"]-DATminus[DATminus$YieldValues == interval[1],"YieldValues"]))*100, 2)
        df[r+1,c] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        df[r+1,c+1] <- df[r+1,c]
        df[r+2, c+1] <- round(R2CommonData[[i]], 3)
        if (fam == "gaussian"){
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c+1] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }
      } else {
        if(grepl("LandUse", new.formula, fixed = TRUE) & grepl("biome2groups", new.formula, fixed = TRUE)){
          oF <- list(biome2groups = 'tropical', LandUse = 'Cropland')
        } else{
          if (!grepl("LandUse", new.formula, fixed = TRUE) & grepl("biome2groups", new.formula, fixed = TRUE)){
            oF <- list(biome2groups = 'tropical')
          } else{
            if (grepl("LandUse", new.formula, fixed = TRUE) & !grepl("biome2groups", new.formula, fixed = TRUE)){
              oF <- list(LandUse = 'Cropland')
            }else {
              oF <- NULL
            }}}
        
        dat<-PlotDataGLMER_TMB(model = NewMdls[[i]], data = OrigDat[[i]], effects = eff, 
                                      otherContEffects = contEffects_list[[i]], 
                                      byFactor = NULL,
                                      otherFactors = oF,
                                      seMultiplier = 1.96,
                                      logLink = logLink, 
                               effValues = effValues)
        
        if(grepl("log", eff, fixed = TRUE)){
          dat$OrigX <- exp(BackTransformCentreredPredictor(dat[,eff], OrigDat[[i]][,OrigEff]))
        } else {
          dat$OrigX <- BackTransformCentreredPredictor(dat[,eff], OrigDat[[i]][,OrigEff])
        }
        
        dat <-cbind(dat, YieldValues)
        
        DAT <- dat[complete.cases(dat),]
        # print(r)
        # print(df)
        # print(length(round(((DAT[DAT$YieldValues == interval[2],"y"]-DAT[DAT$YieldValues == interval[1],"y"])/
        #               (DAT[DAT$YieldValues == interval[1],"y"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))) * 100, 3)))
        Y <- round(((DAT[DAT$YieldValues == interval[2],"y"]-DAT[DAT$YieldValues == interval[1],"y"])/
                           (DAT[DAT$YieldValues == interval[1],"y"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))) * 100, 2)
        Yplus <- round(((DAT[DAT$YieldValues == interval[2],"yplus"]-DAT[DAT$YieldValues == interval[1],"yplus"])/
                            (DAT[DAT$YieldValues == interval[1],"yplus"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))) * 100, 2)
        Yminus <- round(((DAT[DAT$YieldValues == interval[2],"yminus"]-DAT[DAT$YieldValues == interval[1],"yminus"])/
                            (DAT[DAT$YieldValues == interval[1],"yminus"]*(DAT[DAT$YieldValues == interval[2],"YieldValues"]-DAT[DAT$YieldValues == interval[1],"YieldValues"]))) * 100, 2)
        df[r,c] <- paste0(Y, "% (", Yminus, "%, ", Yplus, "%)")
        #print(df[r,c])
        #print(c)
        df[r+1,c] <- df[r,c]
        df[r+1,c+1] <- df[r,c]
        df[r,c+1] <- df[r,c]
        #print(df)
        #print(R2CommonData[[i]])
        df[r+2, c] <- round(R2CommonData[[i]], 3)
        #print(round(R2CommonData[[i]], 3))
        if (fam == "gaussian"){
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])[1, "R2c"], 3)
        } else {
          df[r+3, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2m"], 3)
          df[r+4, c] <- round(r.squaredGLMM(NewMdls[[i]])["trigamma", "R2c"], 3)
        }
        df[r+2, c+1] <- round(R2CommonData[[i]], 3)
        df[r+3, c+1] <- df[r+3, c]
        df[r+4, c+1] <- df[r+4, c]
      }
    }
    #mtx[c(r, r, r + 3, r + 3), c(c, c + 1, c, c + 1)] <- mtx[c(r, r, r + 3, r + 3), c(c, c + 1, c, c + 1)]*100
    #print(combo)
    PlotDat[[combo]] <- dat
    #print(combo)
    i <- i + 1
  }
  #print("here1")
  if(dim(df)[2] == 4){
    colnames(df)<-c("Primary vegetation ES", "Cropland ES", "Primary vegetation MS", "Cropland MS")
  } else {
    if(dim(df)[2] == 2){
      colnames(df)<-c("Primary vegetation ES", "Cropland ES")
    } else{
      print("The matrix is not designed for this case")
    }
  }
  
  print("here2")
  if(dim(df)[1] == 10){
    df<-cbind(Subsistence = c(rep("Boku", 5), rep("MapSPAM", 5)),
              Biome = c("Tropical", "Non-tropical", "R2CommonData", "R2m", "R2c", "Tropical", "Non-tropical", "R2CommonData", "R2m", "R2c"), 
              df)
  } else {
    if(dim(df)[1] == 5){
      df<-cbind(Biome = c("Tropical", "Non-tropical", "R2CommonData", "R2m", "R2c"), 
                df)
    } else {
      print("The matrix is not designed for this case")
    }
  }
  return(list(NewMdls, OrigDat, R2CommonData, CommonDat, PlotDat, contEffects_list, df))
}

######
ContEffectsList_func <- function(formulas.ls, main_effect){
  ContEff_ls <- vector(mode = "list", length = length(formulas.ls))
  for(i in 1:length(ContEff_ls)){
    MyStr <- unlist(strsplit(formulas.ls[i], split = "~", fixed = TRUE))[-1] %>%
      strsplit(split = "poly(", fixed = TRUE) %>%
      unlist %>%
      gsub(pattern = "+(1|SS)", replacement = "", fixed = TRUE) %>%
      gsub(pattern = "+(1|SSB)", replacement = "", fixed = TRUE) %>%
      gsub(pattern = "+(1|SSBS)", replacement = "", fixed = TRUE) %>%
      gsub(pattern = "biome2groups", replacement = "", fixed = TRUE) %>%
      gsub(pattern = "LandUse", replacement = "", fixed = TRUE) %>%
      gsub(pattern = ")", replacement = "", fixed = TRUE) %>%
      gsub(pattern = "+", replacement = "", fixed = TRUE) %>%
      gsub(pattern = ":", replacement = "", fixed = TRUE) %>%
      gsub(pattern = "(", replacement = "", fixed = TRUE) %>%
      gsub(pattern = ",1", replacement = "", fixed = TRUE) %>%
      unique %>%
      stri_remove_empty
    print(MyStr)
    print(grepl(main_effect[i], MyStr))
    if(any(grepl(main_effect[i], MyStr))){
      MyStr <- MyStr[-grep(main_effect[i], MyStr)]
    }
    print(MyStr)
    ContEff_ls[[i]] <- MyStr
  }
  return(ContEff_ls)
}

#Function to prepare data for projections
proj_prep.func<-function(cropName,          #"maize", "soybean", "wheat", "rice" or "non-crop"
                         LandUse,
                         ModTerms,
                         OrigData,
                         data_location,
                         time, #present or future 
                         gapClosing = FALSE #TRUE or FALSE
){
  df<-readRDS(data_location)
  if (time == "present"){
    df$MapSPAM_yield<-df[,grep(paste0(cropName, "2000_YieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
    df$Earthstat_yield <- df[,paste0(cropName, "_YieldPerHectare")]
  } 
  if (time == "future"){
    df$MapSPAM_yield<-df[,grep(paste0(cropName, "2000_YieldPerHectare$"),colnames(df))]/1000 + 1 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
    if(gapClosing == TRUE){
      df$Earthstat_yield <- df[,paste0(cropName, "_YieldPerHectare")] + df[,paste0(cropName, "_yieldgap")] #using the yield potential would not work because some of the current yield is higher than the yield potential (95th percentiale of reported yields). 
    } else {
      df$Earthstat_yield <- df[,paste0(cropName, "_YieldPerHectare")] + 1
    }
  } 
  df$BOKU_subsistence<-df[,grep(paste0("BOKUsubsistence_2000", cropName),colnames(df))]
  df$MapSPAM_subsistence<-df[,grep(paste0(cropName, "2000_SubsYieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
  df$MapSPAM_area<-df[,grep(paste0(cropName, "2000_HarvestedAreaHectares$"),colnames(df))]
  df$MapSPAM_area_fraction <- df[,grep(paste0(cropName, "2000_relativeFractions$"),colnames(df))]#/df[i, "total_agr_areas2000"]
  df$MapSPAM_buffer3x3diff <- df[,grep(paste0(cropName, "2000_yield_buffer3x3_diff$"),colnames(df))]
  df$Earthstat_buffer3x3diff <- df[,paste0(cropName, "_yield_buffer3x3_diff")]
  df$BOKU_subsistence2000<-df[,grep(paste0("BOKUsubsistence_2000", cropName),colnames(df))]
  df$MapSPAM_subsistence2000<-df[,grep(paste0(cropName, "2000_SubsYieldPerHectare$"),colnames(df))]/1000 #the unit for MapSPAM data is kg/ha. I transform it into t/ha as in Earthstat
  df$biome2groups <- factor(df$biome2groups, levels = c("non-tropical", "tropical"))
  df$LandUse <- LandUse
  df$LandUse <- factor(df$LandUse, levels = LandUse)
  if(cropName == "maize"){
    df$annual_precip_resampled_log <- log(df$annual_precip_resampled)
    df$BOKU_subsistence_log <- log(df$BOKU_subsistence + 0.01)
    df$BOKU_subsistence2000_log <- log(df$BOKU_subsistence2000 + 0.01)
    df$MapSPAM_subsistence_log <- log(df$MapSPAM_subsistence + 0.01)
    df$MapSPAM_subsistence2000_log <- log(df$MapSPAM_subsistence2000 + 0.01)
    df$MapSPAM_yield_log <- log(df$MapSPAM_yield)
    df$hum_occ_resampled_log <- log(2005 - df$hum_occ_resampled)
  }
  if(cropName == "soybean"){
    df$annual_precip_resampled_log <- log(df$annual_precip_resampled)
    df$MapSPAM_subsistence_log <- log(df$MapSPAM_subsistence + 0.01)
    df$MapSPAM_subsistence2000_log <- log(df$MapSPAM_subsistence2000 + 0.01)
    df$MapSPAM_yield_log <- log(df$MapSPAM_yield)
    df$hum_occ_resampled_log <- log(2005 - df$hum_occ_resampled)
  }
  if(cropName == "wheat"){
    df$annual_precip_resampled_log <- log(df$annual_precip_resampled)
    df$BOKU_subsistence_log <- log(df$BOKU_subsistence)
    df$BOKU_subsistence2000_log <- log(df$BOKU_subsistence2000)
    df$MapSPAM_subsistence_log <- log(df$MapSPAM_subsistence + 0.01)
    df$MapSPAM_subsistence2000_log <- log(df$MapSPAM_subsistence2000 + 0.01)
    df$MapSPAM_yield_log <- log(df$MapSPAM_yield)
    df$hum_occ_resampled_log <- log(2005 - df$hum_occ_resampled)
  }
  if(cropName == "rice"){
    df$annual_precip_resampled_log <- log(df$annual_precip_resampled)
    df$MapSPAM_subsistence_log <- log(df$MapSPAM_subsistence + 0.01)
    df$MapSPAM_subsistence2000_log <- log(df$MapSPAM_subsistence2000 + 0.01)
    df$MapSPAM_yield_log <- log(df$MapSPAM_yield)
    df$Earthstat_yield_log <- log(df$Earthstat_yield)
    df$hum_occ_resampled_log <- log(2005 - df$hum_occ_resampled)
    df$annual_mean_temp_resampled_log <- log(30 - df$annual_mean_temp_resampled)
  }
  OrigTerms <- gsub(pattern = "_rs", replacement = "", ModTerms)
  for (i in 1:length(ModTerms)){
    df[,ModTerms[i]] <- StdCenterNewPredictor(df[,OrigTerms[i]], OrigData[,OrigTerms[i]])
  }
  df.complete <- df[complete.cases(df[,ModTerms]),]
  return(df.complete)
}


  
######function to scale CWRS

scaleFunc<-function(column2scale, column2scaleBy, yieldColumn){
  scalingAmount <- column2scaleBy[which(yieldColumn == min(yieldColumn[!is.na(column2scaleBy)]))]
  dat<-column2scale/scalingAmount
  return(dat)
}


