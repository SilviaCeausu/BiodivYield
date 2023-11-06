predict.glmmTMB <- function(object,
                            newdata=NULL,
                            newparams=NULL,
                            se.fit=FALSE,
                            cov.fit=FALSE,
                            re.form=NULL, allow.new.levels=FALSE,
                            type = c("link", "response",
                                     "conditional", "zprob", "zlink",
                                     "disp"),
                            zitype = NULL,
                            na.action = na.pass,
                            fast=NULL,
                            debug=FALSE,
                            ...) {
  ## FIXME: add re.form
  
  check_dots(..., .action = "warning")
  
  if (cov.fit) {
    if (!se.fit) message("se.fit set to TRUE because cov.fit = TRUE")
    se.fit <- TRUE
  }
  
  if (!is.null(zitype)) {
    warning("zitype is deprecated: please use type instead")
    type <- zitype
  }
  type <- match.arg(type)
  
  ## FIXME: better test? () around re.form==~0 are *necessary*
  ## could steal isRE from lme4 predict.R ...
  pop_pred <- (!is.null(re.form) && ((re.form==~0) ||
                                       identical(re.form,NA)))
  if (!(is.null(re.form) || pop_pred)) {
    stop("re.form must equal NULL, NA, or ~0")
  }
  
  ## match type arg with internal name
  ## FIXME: warn if "link"
  ziPredNm <- switch(type,
                     response   = "corrected",
                     link       =,
                     conditional= "uncorrected",
                     zlink      = ,
                     zprob      = "prob",
                     disp       = "disp", #zi irrelevant; just reusing variable
                     stop("unknown type ",type))
  ziPredCode <- .valid_zipredictcode[ziPredNm]
  
  ## oldPar <- get_pars(object)
  oldPar <- object$fit$par
  if (!is.null(newparams)) oldPar <- newparams
  
  new_stuff <- !is.null(newdata) || !is.null(newparams) || pop_pred
  if (isTRUE(fast) && new_stuff) {
    stop("fast=TRUE is not compatible with newdata/newparams/population-level prediction")
  }
  
  if (is.null(fast)) fast <- !new_stuff
  
  ## what to ADREPORT:
  ## 0 = no pred; 1 = response scale; 2 = link scale
  do_pred_val <- if (!se.fit) 0 else if (!grepl("link",type)) 1 else 2
  
  na.act <- attr(model.frame(object),"na.action")
  do.napred <- missing(newdata) && !is.null(na.act)
  
  ## DRY: there is a little bit of repeated code here but didn't
  ## want to make a giant if-block
  ## ('goto' would be handy here ...)
  if (noZI(object) && type %in% c("zprob", "zlink")) {
    dd <- if (!is.null(newdata)) newdata else object$obj$env$data$Xd
    pred <- se <- setNames(numeric(nrow(dd)), rownames(dd))
    se[] <- NA_real_
    pred[] <- if (type == "zprob") 0 else -Inf
    if (do.napred) {
      pred <- napredict(na.act, pred)
      if (se.fit) se <- napredict(na.act,se)
    }
    if (cov.fit) covfit <- matrix(NA_real_, nrow = length(se.fit), ncol = length(se.fit), dimnames = list(names(se.fit), names(se.fit)))
    if (!se.fit) return(pred) else if (cov.fit) return(list(fit=pred, se.fit=se, cov.fit = covfit)) else return(list(fit=pred, se.fit=se))
  }
  
  if (fast) {
    ee <- environment(object$obj$fn)
    lp <- ee$last.par.best                 ## used in $report() call below
    dd <- ee$data         ## data object
    orig_vals <- dd[c("whichPredict", "doPredict", "ziPredictCode")]
    dd$whichPredict <- as.numeric(seq(nobs(object)))  ## replace 'whichPredict' entry
    if (se.fit) {
      dd$doPredict <- do_pred_val
    }
    dd$ziPredictCode <- ziPredCode
    assign("data",dd, ee) ## stick this in the appropriate environment
    newObj <- object$obj
    
    ## restore original values to environment of the object
    ## putting add=TRUE first would be more readable,
    ##  but that tickles a bug in R < 4.0.2
    on.exit(
      expr=    {
        for (i in names(orig_vals)) {
          dd[[i]] <- orig_vals[[i]]
          assign("data",dd, environment(object$obj$fn))
        }
      },
      add = TRUE)
    ## end of 'fast predict'
  }  else {
    
    mc <- mf <- object$call
    ## FIXME: DRY so much
    ## now work on evaluating model frame
    ## do we want to re-do this part???
    
    ## need to 'fix' call to proper model.frame call whether or not
    ## we have new data, because ... (??)
    m <- match(c("subset", "weights", "offset", "na.action"),
               names(mf), 0L)
    mf <- mf[c(1L, m)]
    
    mf$drop.unused.levels <- TRUE
    mf[[1]] <- as.name("model.frame")
    ## substitute *combined* data frame, in hopes of getting all of the
    ##  bits we need for any of the model frames ...
    tt <- terms(object$modelInfo$allForm$combForm)
    pv <- attr(terms(model.frame(object)),"predvars")
    ## get rid of response variable     
    attr(tt,"predvars") <- pv[-2] ## was: fix_predvars(pv,tt)
    mf$formula <- RHSForm(tt, as.form=TRUE)
    
    ## fix_predvars (in utils.R) is NO LONGER USED
    ## We now rely on the 'variables' and 'predvars' attributes matching
    ## up correctly, **except for the response variable**, from the
    ## terms of 'combForm' and the model frame, and working with whatever
    ## newdata= argument is provided.
    ## Passes existing tests/known cases.
    ## We should still be on the lookout for crazy/unforeseen
    ## usage of data-dependent bases (e.g. polynomials or splines with
    ## different arguments in different parts of the model ...)
    ## This could be further improved by making RHSForm()
    ##  use delete.response() -- handles dropping response from predvars
    ## Would still need careful testing etc..
    
    if (is.null(newdata)) {
      mf$data <- mc$data ## restore original data
      newFr <- object$frame
    } else {
      mf$data <- newdata
      mf$na.action <- na.action
      mf$weights <- rep(1, nrow(mf$data))
      newFr <- eval.parent(mf)
    }
    
    omi <- object$modelInfo  ## shorthand ("**o**bject$**m**odel**I**nfo")
    
    respCol <- match(respNm <- names(omi$respCol),names(newFr))
    ## create *or* overwrite response column for prediction data with NA
    newFr[[respNm]] <- NA
    
    ## FIXME: not yet handling population-level predictions (re.form
    ##  or new levels/allow.new.levels)
    
    ## append to existing model frame
    ## rbind loses attributes!
    ## https://stackoverflow.com/questions/46258816/copy-attributes-when-using-rbind
    ## at this point I'm not even sure if contrasts are actually *used*
    ## for anything in the prediction process: do mismatches even matter?
    safe_contrasts <- function(x) {
      if (length(levels(x))<2) return(NULL) else return(contrasts(x))
    }
    aug_contrasts <- function(c1,new_levels) {
      rbind(c1,
            matrix(0,
                   ncol=ncol(c1),
                   nrow=length(new_levels),
                   dimnames=list(new_levels,colnames(c1))))
    }
    augFr <- rbind(object$frame,newFr)
    facs <- which(vapply(augFr,is.factor,logical(1)))
    for (fnm in names(augFr)[facs]) {
      c1 <- safe_contrasts(object$frame[[fnm]])
      c2 <- safe_contrasts(newFr[[fnm]])
      if (!allow.new.levels) {
        c1_sub <- c1[rownames(c2),colnames(c2),drop=FALSE]
        if (!is.null(c2) &&
            ## maybe too coarse, but as mentioned above, I don't
            ##  even know if such mismatches really matter ...
            !(isTRUE(all.equal(c1_sub,c2)) ||
              isTRUE(all.equal(c1,c2)))) {
          stop("contrasts mismatch between original and prediction frame in variable ",
               sQuote(fnm))
        }
      }
      ## DON'T check for contrasts mismatch with new levels
      ##   (hope we don't miss anything important!)
      ## what do we do here?
      ## the new levels aren't actually going to get used for anything,
      ##  but they break the contrast construction. Extend the contrast
      ##  matrix with a properly labeled zero matrix.
      if (!is.null(c1)) {
        new_levels <- stats::na.omit(setdiff(unique(newFr[[fnm]]),levels(object$frame[[fnm]])))
        contrasts(augFr[[fnm]]) <- aug_contrasts(c1,new_levels)
      }
    }
    
    ## Pointers into 'new rows' of augmented data frame.
    w <- nrow(object$fr) + seq_len(nrow(newFr))
    
    ## Variety of possible binomial inputs are taken care of by
    ## 'mkTMBStruc' further down.
    yobs <- augFr[[names(omi$respCol)]]
    
    
    ## need eval.parent() because we will do eval(mf) down below ...
    TMBStruc <-
      ## FIXME: make first arg of mkTMBStruc into a formula list
      ## with() interfering with eval.parent() ?
      eval.parent(mkTMBStruc(RHSForm(omi$allForm$formula,as.form=TRUE),
                             omi$allForm$ziformula,
                             omi$allForm$dispformula,
                             omi$allForm$combForm,
                             mf,
                             fr=augFr,
                             yobs=yobs,
                             respCol=respCol,
                             weights=model.weights(augFr),
                             contrasts=omi$contrasts,
                             family=omi$family,
                             ziPredictCode=ziPredNm,
                             doPredict=do_pred_val,
                             whichPredict=w,
                             REML=omi$REML,
                             map=omi$map,
                             sparseX=omi$sparseX))
    
    ## short-circuit
    if(debug) return(TMBStruc)
    
    ## Check that the model specification is unchanged:
    assertIdenticalModels(TMBStruc$data.tmb,
                          object$obj$env$data, allow.new.levels)
    
    ## Check that the necessary predictor variables are finite (not NA nor NaN)
    if (se.fit) {
      with(TMBStruc$data.tmb, if(any(!is.finite(X)) |
                                 any(!is.finite(Z@x)) |
                                 any(!is.finite(Xzi)) |
                                 any(!is.finite(Zzi@x)) |
                                 any(!is.finite(Xd))
      ) stop("Some variables in newdata needed for predictions contain NAs or NaNs.
           This is currently incompatible with se.fit=TRUE or cov.fit=TRUE."))
    }
    
    ## FIXME: what if newparams only has a subset of components?
    
    if (!is.null(maparg <- TMBStruc$mapArg)) {
      full_pars <- get_pars(object, unlist=FALSE)
      for (i in names(maparg)) {
        mapind <- which(is.na(maparg[[i]]))
        if (length(mapind)>0) {
          TMBStruc$parameters[[i]][mapind] <- full_pars[[i]][mapind]
        }
      }
    }
    
    if (pop_pred) {
      TMBStruc <- within(TMBStruc, {
        parameters$b[] <- 0
        mapArg$b <- factor(rep(NA,length(parameters$b)))
      })
    }
    
    n_orig <- openmp(n = object$modelInfo$parallel)
    on.exit(openmp(n_orig), add = TRUE)
    
    newObj <- with(TMBStruc,
                   MakeADFun(data.tmb,
                             parameters,
                             map = mapArg,
                             random = randomArg,
                             profile = NULL, # TODO: Optionally "beta"
                             silent = TRUE,
                             DLL = "glmmTMB"))
    newObj$fn(oldPar)  ## call once to update internal structures
    lp <- newObj$env$last.par
    
  }  ## NOT fast
  
  ## set TMB threads to value from original model fit/reset on exit
  if (!is.null(parallel <- object$modelInfo$parallel)) {
    n_orig <- openmp(NULL)
    if (debug_openmp) cat("resetting TMB threads to ",  parallel, "\n")
    openmp(parallel)
    on.exit(openmp(n = n_orig), add = TRUE)
  }
  
  if (debug_openmp) cat("TMB threads currently set to ", openmp(NULL), "\n")
  return_eta <- type %in% c("zlink", "link")
  if (!se.fit) {
    rr <- newObj$report(lp)
    pred <- if (return_eta) rr$eta_predict else rr$mu_predict
  } else {
    H <- with(object,optimHess(oldPar,obj$fn,obj$gr))
    ## FIXME: Eventually add 'getReportCovariance=FALSE' to this sdreport
    ##        call to fix memory issue (requires recent TMB version)
    ## Fixed! (but do we want a flag to get it ? ...)
    if (cov.fit) {
      sdr <- sdreport(newObj,oldPar,hessian.fixed=H,getReportCovariance=TRUE)
      covfit <- sdr$cov
    } else sdr <- sdreport(newObj,oldPar,hessian.fixed=H,getReportCovariance=FALSE)
    sdrsum <- summary(sdr, "report") ## TMB:::summary.sdreport(sdr, "report")
    w <- if (return_eta) "eta_predict" else "mu_predict"
    ## multiple rows with identical names; naive indexing
    ## e.g. sdrsum["mu_predict", ...] returns only the first instance
    w <- which(rownames(sdrsum)==w)
    pred <- sdrsum[w,"Estimate"]
    se <- sdrsum[w,"Std. Error"]
    if (cov.fit) covfit <- covfit[w, w]
  }
  if (do.napred) {
    pred <- napredict(na.act,pred)
    if (se.fit) se <- napredict(na.act,se)
    if (cov.fit) {
      tmp <- covfit
      covfit <- matrix(NA_real_, nrow = length(se.fit), ncol = length(se.fit), dimnames = list(names(se.fit), names(se.fit)))
      covfit[!is.na(covfit)] <- as.vector(tmp)
    }
  }
  if (!se.fit) return(pred) else if (cov.fit) return(list(fit=pred, se.fit=se, cov.fit = covfit)) else return(list(fit=pred, se.fit=se))
}

environment(predict.glmmTMB) <- asNamespace('glmmTMB')