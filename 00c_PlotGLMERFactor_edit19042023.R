PlotGLMERFactor_edit <- function (model, data, responseVar, seMultiplier = 1.96, logLink = "n", 
          catEffects = NULL, xtext.srt = 0, ylim = NA, yaxp = NULL, 
          order = NULL, rescale = NULL, errbar.cols = NULL, errbar.cap = 0.015, 
          errbar.lwd = 1, pt.pch = NULL, errbar.lty = 1, params = list(), 
          add = FALSE, offset = 0, plotLabels = TRUE, cex.txt = NULL, 
          pt.cex = 1, pt.bg = "white", main = NULL, type = "percent") 
{
  labels <- character(0)
  coef.labels <- character(0)
  for (e in catEffects) {
    if (class(model) == "glmmadmb") {
      names <- levels(model$frame[, e])
    }
    else {
      names <- levels(model$frame[, e])
    }
    labels <- c(labels, names)
    coef.labels <- c(coef.labels, paste(e, names, sep = ""))
  }
  print(1)
  print(coef.labels)
  o <- match(tolower(coef.labels), tolower(names(fixef(model)[["cond"]]))) #added [["cond"]] in order to be able to access the fixed effects of the glmmTMB model 
  print(o)
  y <- fixef(model)[["cond"]][o] #added [["cond"]] in order to be able to access the fixed effects of the glmmTMB model 
  print(2)
  if (class(model) == "glmmadmb") {
    yplus <- y + summary(model)$stdbeta[o] * seMultiplier
    yminus <- y - summary(model)$stdbeta[o] * seMultiplier
    print(3)
  }
  else {
    yplus <- y + sqrt(diag(vcov(model)$cond))[o] * seMultiplier #I replaced the se.fixef function with sqrt(diag(vcov(model)$cond)) in order to match the structure of the glmmTMB model
    yminus <- y - sqrt(diag(vcov(model)$cond))[o] * seMultiplier #I replaced the se.fixef function with sqrt(diag(vcov(model)$cond)) in order to match the structure of the glmmTMB model
    print(3)
  }
  for (e in catEffects) {
    if (class(model) == "glmmadmb") {
      ref.name <- paste(e, levels(model$frame[, e])[1], 
                        sep = "")
    }
    else {
      ref.name <- paste(e, levels(model$frame[, e])[1], 
                        sep = "")
    }
    print(4)
    o <- match(tolower(ref.name), tolower(coef.labels))
    y[o] <- 0
    yplus[o] <- 0
    yminus[o] <- 0
  }
  if (!is.null(order)) {
    labels <- labels[order]
    coef.labels <- coef.labels[order]
    y <- y[order]
    yplus <- yplus[order]
    yminus <- yminus[order]
  }
  if (!is.null(rescale)) {
    y <- y + rescale
    yplus <- yplus + rescale
    yminus <- yminus + rescale
  }
  intercept <- fixef(model)[["cond"]]["(Intercept)"]
  if (logLink == "e") {
    y <- (exp(y + ifelse(type == "percent", 0, intercept))) - 
      ifelse(type == "percent", 0, exp(intercept))
    yplus <- (exp(yplus + ifelse(type == "percent", 
                                 0, intercept))) - ifelse(type == "percent", 
                                                          0, exp(intercept))
    yminus <- (exp(yminus + ifelse(type == "percent", 
                                   0, intercept))) - ifelse(type == "percent", 
                                                            0, exp(intercept))
  }
  else if (logLink == "10") {
    y <- (10^(y + ifelse(type == "percent", 0, intercept))) - 
      ifelse(type == "percent", 0, 10^(intercept))
    yplus <- (10^(yplus + ifelse(type == "percent", 
                                 0, intercept))) - ifelse(type == "percent", 
                                                          0, 10^(intercept))
    yminus <- (10^(yminus + ifelse(type == "percent", 
                                   0, intercept))) - ifelse(type == "percent", 
                                                            0, 10^(intercept))
  }
  else if (logLink == "inv10") {
    y <- (1/(10^(y)))
    yplus <- (1/(10^(yplus + ifelse(type == "percent", 
                                    0, intercept))))
    yminus <- (1/(10^(yminus + ifelse(type == "percent", 
                                      0, intercept))))
  }
  else if (logLink == "b") {
    y <- (1/(1 + exp(-(intercept + y))))
    yplus <- (1/(1 + exp(-(intercept + yplus))))
    yminus <- (1/(1 + exp(-(intercept + yminus))))
  }
  else if (logLink == "n") {
  }
  else {
    stop("Error: the specified log link is not supported")
  }
  print(paste(y, yplus, yminus))
  if ((type == "percent") & (logLink != "n")) {
    if (logLink == "b") {
      y <- ((y/(1/(1 + exp(-(intercept))))) * 100) - 100
      yplus <- ((yplus/(1/(1 + exp(-(intercept))))) * 100) - 
        100
      yminus <- ((yminus/(1/(1 + exp(-(intercept))))) * 
                   100) - 100
    }
    else {
      y <- y * 100 - 100
      yplus <- yplus * 100 - 100
      yminus <- yminus * 100 - 100
    }
  }
  predRange <- max(yplus, na.rm = T) - min(yminus, na.rm = T)
  if (all(is.na(ylim))) {
    plotLims <- c(min(yminus, na.rm = T) - 0.35 * predRange, 
                  max(yplus, na.rm = T) + 0.05 * predRange)
  }
  else {
    plotLims <- ylim
    predRange <- ylim[2] - ylim[1]
  }
  par(mar = c(0.2, 3.5, 0.2, 0.2))
  par(cex.lab = 1)
  par(cex.axis = 0.7)
  cex.pt <- 0.5
  par(mgp = c(2, 1, 0))
  cex.txt <- ifelse(is.null(cex.txt), 0.75, cex.txt)
  par(las = 1)
  for (p in names(params)) {
    eval(parse(text = gsub("x", p, "par(x=params$x)")))
  }
  if (responseVar != "") {
    if (logLink == "n") {
      ylabel = paste("Relative", responseVar)
    }
    else {
      if (type != "response") {
        ylabel = paste(responseVar, "difference (%)")
      }
      else {
        ylabel = paste(responseVar)
      }
    }
  }
  else {
    ylabel <- ""
  }
  plot.cols <- "#000000"
  if (!is.null(errbar.cols)) {
    plot.cols <- errbar.cols
  }
  if (!add) {
    plot(-99999, -99999, xlim = c(0.5, length(labels) + 0.5), 
         ylim = plotLims, xlab = NA, ylab = ylabel, xaxt = "n", 
         bty = "n", main = main, yaxp = yaxp)
  }
  for (i in 1:length(catEffects)) {
    if (i != length(catEffects)) {
      abline(v = max(grep(catEffects[i], coef.labels)) + 
               0.5, lwd = 1, col = "dark grey")
    }
  }
  if (!add) {
    if (plotLabels) {
      text(1:length(labels), plotLims[1] + 0.05 * predRange, 
           labels, cex = cex.txt, srt = xtext.srt, xpd = TRUE)
    }
    if (logLink == "n") {
      abline(h = 0, col = "dark grey")
    }
    else {
      abline(h = 0, col = "dark grey")
    }
  }
  if (is.null(pt.pch)) {
    pt.pch <- 16
  }
  if (is.null(yaxp)) {
    errbar((1:length(labels)) + offset, y, yplus, yminus, 
           col = plot.cols, errbar.col = plot.cols, add = T, 
           pch = pt.pch, cex = pt.cex, lty = errbar.lty, cap = errbar.cap, 
           lwd = errbar.lwd)
  }
  else {
    errbar((1:length(labels)) + offset, y, yplus, yminus, 
           col = plot.cols, errbar.col = plot.cols, add = T, 
           pch = pt.pch, cex = pt.cex, lty = errbar.lty, cap = errbar.cap, 
           lwd = errbar.lwd)
  }
  if (pt.bg == "match") {
    points((1:length(labels)) + offset, y, col = plot.cols, 
           bg = plot.cols, pch = pt.pch, cex = pt.cex)
  }
  else {
    points((1:length(labels)) + offset, y, col = plot.cols, 
           bg = pt.bg, pch = pt.pch, cex = pt.cex)
  }
  return(list(y, yplus, yminus))
}

environment(PlotGLMERFactor_edit) <- asNamespace('StatisticalModels')
