#!/usr/bin/env Rscript

rm(list=ls())

# set how warnings are handled
myOption_warn <- 0 # +ve promotes warnings to errors
options( warn=myOption_warn )

# set how errors are handled
myOption_error <- recover
myOption_error <- NULL
options( error=myOption_error)

options(stringsAsFactors = FALSE) # hurray!!!



fnReadListOfRegressionObjectsFromFile <- function( 
    sDirRegressionRoot, sFileRegression="lRegression.rds", 
    vscRequiredOutcome=NULL, vscRequiredSep=NULL, vscRequiredAdiposityLevel=NULL )
{
  llRegression <- list()
  
  vscOutcome <- dir( sDirRegressionRoot )
  for( scOutcome in vscOutcome) {
    if( !is.null(vscRequiredOutcome) & ! scOutcome %in% vscRequiredOutcome ) next
    sPath <- file.path( sDirRegressionRoot,scOutcome )
    if( !dir.exists(sPath) ) next
    fnStr(scOutcome)
    vscSep <- dir( sPath )
    for( scSep in vscSep){
      if( !is.null(vscRequiredSep) & ! scSep %in% vscRequiredSep ) next
      
      sPath <- file.path( sDirRegressionRoot,scOutcome,scSep )
      if( !dir.exists(sPath) ) next
      fnStr(scSep)
      vscAdiposityLevel <- dir( sPath )
      for( scAdiposityLevel in vscAdiposityLevel){
        if( !is.null(vscRequiredAdiposityLevel) & ! scAdiposityLevel %in% vscRequiredAdiposityLevel ) next
        
        sPath <- file.path( sDirRegressionRoot,scOutcome,scSep,scAdiposityLevel )
        if( !dir.exists(sPath) ) next
        fnStr(scAdiposityLevel)
        sPathRegression <- file.path( sPath, sFileRegression )
        if( file.exists(sPathRegression)){
          fnRep("read survival analysis results from file -", sPathRegression )
          lRegression <- readRDS(sPathRegression)
          lRegression$sPath <- sPath
          sAnalysis <- paste(scOutcome,scSep,scAdiposityLevel)
          llRegression[[sAnalysis]] <- lRegression
          
        } # end of current survival analysis
      } # end of for loop over adiposity
    } # end of for loop over sep
  } # end of for loop over outcome
  
  llRegression
}



# returns the mode, i.e. most common value from vector
fnMode <- function(v) {
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}



# this function is a side effects only function
# it generates log minus log plots
fnDoLogMinusLogPlotsOLD <- function( llRegression2 )
{
  for( sAnalysis in names(llRegression2) ){
    fnRep("do log minus log plot for -",sAnalysis)
    
    # extract current bits
    lRegression <- llRegression2[[sAnalysis]]
    scSep <- lRegression$scSep
    scOutcome <- lRegression$scOutcome
    scAdiposityLevel <- lRegression$scAdiposityLevel
    lSurvFit <- lRegression$lSurvFit
    
    # construct a dataset with a row for each adiSep category and mode values for rest of regressors
    # NB
    # construction of this dataset is not strictly necessary anymore since we are using plot(lSurvFit,...)
    # it was required for ggsurvplot( lSurvFit, data=dfTmp, fun = "cloglog", censor=F,...)
    dfTmp <- NULL
    for( sValueCurr in unique(lRegression$dfRegressionData$adiSep)){
      dfTmp <- rbind( dfTmp, lRegression$dfRegressionData |> filter( adiSep==sValueCurr ) |> head(1) )
    }
    dfTmp <- dfTmp %>% arrange(adiSep)
    dfTmp <- dfTmp %>% select( -c(eid) ) %>% select( -matches(scOutcome))
    
    # get a sample from the dataset (to find most common values)
    vsRegressor <- all.vars(as.formula(lRegression$formula))
    dfSample <- lRegression$dfRegressionData[,vsRegressor] %>% select(-adiSep) %>% slice_sample(n=1e5)
    
    # replace each covariate with their most common value
    for( sCol in colnames(dfSample)) dfTmp[[sCol]] <- fnMode(dfSample[[sCol]])
    
    # this just gives parallel survival curves because it is the cox fit
    #lSurvFit <- survfit( lRegression$lFit, newdata=dfTmp )
    
    
    
    # specify colours
    vsColour <- fnMakeColourVector( as.character(dfTmp$adiSep), start = 0, end = 4/6 ) # red to blue
    dfuColour <- data.frame( col=unique(vsColour), label=unique(names(vsColour)) )
    
    # get human readable
    sDisorder <- fnConvertUsing1to1Mapping( scOutcome, dfMapShortLong )
    sAdiposityMeasure <- fnConvertUsing1to1Mapping( scAdiposityLevel, dfMapShortLong )
    sSepMeasure <- fnConvertUsing1to1Mapping( scSep, dfMapShortLong )
    # construct plot title
    sMain <- paste0( sDisorder, "\n", "Adi. = ", sAdiposityMeasure, "\nSEP = ",sSepMeasure )
    
    # make plot
    plot( lSurvFit, fun = "cloglog", col = vsColour, 
         xlab = "Followup (days)", ylab = "Log minus Log Survival", main=sMain )
    legend( "topleft", pch="-", legend=dfuColour$label, col=dfuColour$col, 
            title="Adiposity-SEP Stratum", bg="transparent", bty="n" )
  }
  NULL # this function works by side effects only
}

# returns a list of log minus log plots
fnDoLogMinusLogPlots <- function( llRegression2 )
{
  lPlot <- list()
  for( sAnalysis in names(llRegression2) ){
    fnRep("make log minus log plot for -",sAnalysis)
    
    # extract current bits
    lRegression <- llRegression2[[sAnalysis]]
    scSep <- lRegression$scSep
    scOutcome <- lRegression$scOutcome
    scAdiposityLevel <- lRegression$scAdiposityLevel
    lSurvFit <- lRegression$lSurvFit
    
    # get human readable
    shOutcome <- fnConvertUsing1to1Mapping( scOutcome, dfMapShortLong)
    shAdiposityLevel <- fnConvertUsing1to1Mapping( scAdiposityLevel, dfMapShortLong)
    shSep <- fnConvertUsing1to1Mapping( scSep, dfMapShortLong)
    
    # construct a dataset with a row for each adiSep category and mode values for rest of regressors
    # NB
    # construction of this dataset is not strictly necessary anymore since we are using plot(lSurvFit,...)
    # it was required for ggsurvplot( lSurvFit, data=dfTmp, fun = "cloglog", censor=F,...)
    dfTmp <- NULL
    for( sValueCurr in unique(lRegression$dfRegressionData$adiSep)){
      dfTmp <- rbind( dfTmp, lRegression$dfRegressionData |> filter( adiSep==sValueCurr ) |> head(1) )
    }
    dfTmp <- dfTmp %>% arrange(adiSep)
    dfTmp <- dfTmp %>% select( -c(eid) ) %>% select( -matches(scOutcome))
    
    # get a sample from the dataset (to find most common values)
    vsRegressor <- all.vars(as.formula(lRegression$formula))
    dfSample <- lRegression$dfRegressionData[,vsRegressor] %>% select(-adiSep) %>% slice_sample(n=1e5)
    
    # replace each covariate with their most common value
    for( sCol in colnames(dfSample)) dfTmp[[sCol]] <- fnMode(dfSample[[sCol]])
    
    # this just gives parallel survival curves because it is the cox fit
    #lSurvFit <- survfit( lRegression$lFit, newdata=dfTmp )
    
    lPlot[[sAnalysis]] <- ggsurvplot( 
      lSurvFit, data=dfTmp, fun = "cloglog", censor=F,
      legend.title = "Adiposity-SEP", legend.labs=levels(dfTmp$adiSep), legend = "right", 
      xlab="Followup (days)",
      title=paste0( shOutcome ),
      subtitle=paste0( "Adi. = ", shAdiposityLevel, "\nSEP = ", shSep ) )
  }
  
  lPlot
}



#### MMMM #####################################################

suppressWarnings(library(tidyverse))
suppressWarnings(library(survival))
suppressWarnings(library(survminer)) # for ggcoxzph()
suppressWarnings(library(ggplot2))
suppressWarnings(library(gridExtra)) # for grid.arrange()
suppressWarnings(library(ggplotify)) # for as.ggplot()
suppressWarnings(library(patchwork)) # for plot_layout()



sDirProject <- "Z:/Projects/Biobank Work Study S00101/Desmond/BmiSesHealth/BmiSepHealth"
sDirData <- file.path( sDirProject, "auxiliary")
sDirCode <- file.path( sDirProject, "code")

bCmdLine <- !interactive()
if( bCmdLine ) {
  vsArg <- commandArgs(TRUE)
  vsArgFull <- commandArgs(FALSE)
  
  options(width=170)
  
  options( warn=2)
  options( error=NULL) # error can't be set to recover when run from cmd line
  
} else {
  options(width=170)
  cat("WARNING: INPUTS ARE HARD CODED !!!!!!!!!\n", file=stderr() )
  
  sWD <- file.path(sDirProject,"analyses")
  setwd(sWD)
  if( getwd() != sWD ) stop("Couldn't change working directory")
  
  vsArg <- c(
    "All/neutral/survival/adjusted"
  )
}
source(file.path(sDirCode,"utilityFunctions.R"))



# report program arguments
if( bCmdLine ) {
  fnRep("program arguments =", vsArgFull)
} else {
  fnRep("program arguments =", vsArg)
}
fnRep("sessionInfo() ="); sessionInfo(); cat("\n")



# read arguments
aa <- 0
sDirRegressionRoot <- vsArg[ aa <- aa + 1 ]



# validate
if(!dir.exists(sDirRegressionRoot)) stop("bad program argument, not a directory - ", sDirRegressionRoot )



sFileMapShortLong <- file.path( sDirData, "mapShortLong.csv")
fnRep("read mapping from file -", sFileMapShortLong)
dfMapShortLong <- read.csv( sFileMapShortLong )



#### load survival fits ######################################

sFileRegression <- "lRegression.rds"
fnRep("read all regression objects from file")
llRegression <- fnReadListOfRegressionObjectsFromFile(sDirRegressionRoot)
date()

sDirOutput <- sDirRegressionRoot



#### calc survival curves ######################################

fnRep("calc survival curves")
llSurvFit <- list()
for( sAnalysis in names(llRegression) ){
  fnRep("calc survival curves for -", sAnalysis)
  
  # extract current bits
  lRegression <- llRegression[[sAnalysis]]
  scSep <- lRegression$scSep
  scOutcome <- lRegression$scOutcome
  scAdiposityLevel <- lRegression$scAdiposityLevel
  
  # find survival curves for adiSep strata
  sFormula2 <- lRegression$formula  
  # as adiSep is the first regressor this strips out all the other regressors
  #sFormula2 <- sub( "strata\\((.+)\\)", "\\1", sFormula2 )
  #sFormula2 <- sub( "bs\\((.+)\\,knots.+\\)", "\\1", sFormula2 )
  sFormula2 <- sub( "adiSep.*$", "adiSep", sFormula2 )
  sFormula2
  dfRegressionData <- lRegression$dfRegressionData %>% arrange(adiSep)
  vix <- seq(from=1,to=nrow(dfRegressionData ), by=4 )
  dfRegressionData <- dfRegressionData[vix,]
  lSurvFit <- survfit( as.formula(sFormula2), data=dfRegressionData )
  
  # how to explain why I need to do the next line?
  # it caused a bug
  # this element (lSurvFit$call) is an unevaluated expression
  # the expression variables are not dipped in aspic, so its evaluated value could change
  # better to evaluate it now
  #XXXX lSurvFit$call$formula <- eval(lSurvFit$call$formula)
  lSurvFit$call$formula[[2]] <- eval(lSurvFit$call$formula[[2]])
  
  # using the original multi-regressor formula doesn't work
  #lSurvFit <- survfit( as.formula(lRegression$formula), data=lRegression$dfRegressionData )
  
  # decorate
  lSurvFit$scSep <- scSep
  lSurvFit$scAdiposityLevel <- scAdiposityLevel
  lSurvFit$scOutcome <- scOutcome
  
  # collate
  llRegression[[sAnalysis]]$lSurvFit <- lSurvFit
} 



#### LmL plots for - each disorder in turn ############################

fnRep("LmL plots for - each disorder in turn")
msParse <- fnParseStringVector( names(llRegression), " ")
if(ncol(msParse)!=3) stop("expected 3 parts to parse")
vsuDisorder <- unique(msParse[,1])
fnStr(vsuDisorder)

for( sDisorder in vsuDisorder ){
  fnStr(sDisorder)
  
  lPlot <- fnDoLogMinusLogPlots( llRegression[msParse[,1] == sDisorder] )
  
  nofCol <- 4
  nofRow <- ceiling(length(lPlot)/nofCol)
  pp <- arrange_ggsurvplots( x=lPlot, nrow=nofRow, ncol=nofCol, print=F )
  
  # plot to file, various formats
  sPathPlotPrefix <- file.path( sDirOutput, paste("lmlPlot",sDisorder, sep=".") )
  fnPlotToFileMultiFormat( pp, sPathPlotPrefix, width=26, height=nofRow*4 )
}




#### LmL plots for - a specific adiSep, all disorders #######

fnRep("LmL plots for - a specific adiSep, all disorders")
# all disorders, a specific adiSep
sAdiCurr <- "bmi_level"
sSepCurr <- "fTdiQuartile"
msParse <- fnParseStringVector(names(llRegression)," ")
if(ncol(msParse)!=3) stop("expected 3 parts to parse")

vbx <- msParse[,2] == sSepCurr & msParse[,3] == sAdiCurr
if(!any(vbx)) stop("invalid adi-sep stratum specified")
lPlotA <- fnDoLogMinusLogPlots( llRegression[vbx] )

nofCol <- 4
nofRow <- ceiling(length(lPlotA)/nofCol)
pp <- arrange_ggsurvplots( x=lPlotA, nrow=nofRow, ncol=nofCol, print=F )

# plot to file, various formats
sPathPlotPrefix <- file.path( sDirOutput, paste("lmlPlot",sAdiCurr, sSepCurr, sep=".") )
fnPlotToFileMultiFormat( pp, sPathPlotPrefix, width=26, height=nofRow*4 )



#### LmL plots for - random #######

fnRep("LmL plots for - random analyses")

# select a random subset
vix <- sort( head( fnSample( seq_along(llRegression) ), 16 ) )
lPlotR <- fnDoLogMinusLogPlots( llRegression[vix] )

nofCol <- 4
nofRow <- ceiling(length(lPlotR)/nofCol)
pp <- arrange_ggsurvplots( x=lPlotR, nrow=nofRow, ncol=nofCol, print=F )

# plot to file, various formats
sPathPlotPrefix <- file.path( sDirOutput, paste("lmlPlot", "random", sep=".") )
fnPlotToFileMultiFormat( pp, sPathPlotPrefix, width=26, height=nofRow*4 )



fnRep("completed successfully")
