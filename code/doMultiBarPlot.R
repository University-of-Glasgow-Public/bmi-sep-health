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




fnMapShortToLong <- function( dfMapShortLong, vsTarget )
{
  vsLong <- NULL
  for( sTarget in vsTarget ){
    vbx <- dfMapShortLong$short == sTarget
    if( sum(vbx)==0) stop("no matches found for short form = ",sTarget)
    if( sum(vbx)>1 ) stop("multiple matches found for short form = ",sTarget)
    vsLong <- c( vsLong, dfMapShortLong$long[vbx] )
  }
  vsLong
}




fnReadListOfRegressionObjectsFromFile <- function( 
    sDirRegressionRoot, sFileRegression="lRegression.rds", 
    vscRequiredOutcome=NULL, vscRequiredSep=NULL, vscRequiredAdiposityLevel=NULL )
{
  llRegression <- list()
  
  vscOutcome <- dir( sDirRegressionRoot, include.dirs=T )
  for( scOutcome in vscOutcome) {
    if( !is.null(vscRequiredOutcome) & ! scOutcome %in% vscRequiredOutcome ) next
    sPath <- file.path( sDirRegressionRoot,scOutcome )
    if( !dir.exists(sPath) ) next
    fnStr(scOutcome)
    vscSep <- dir( sPath, include.dirs=T )
    for( scSep in vscSep){
      if( !is.null(vscRequiredSep) & ! scSep %in% vscRequiredSep ) next
      
      sPath <- file.path( sDirRegressionRoot,scOutcome,scSep )
      if( !dir.exists(sPath) ) next
      fnStr(scSep)
      vscAdiposityLevel <- dir( sPath, include.dirs=T )
      for( scAdiposityLevel in vscAdiposityLevel){
        if( !is.null(vscRequiredAdiposityLevel) & ! scAdiposityLevel %in% vscRequiredAdiposityLevel ) next
        
        sPath <- file.path( sDirRegressionRoot,scOutcome,scSep,scAdiposityLevel )
        if( !dir.exists(sPath) ) next
        #fnStr(scAdiposityLevel)
        sPathRegression <- file.path( sPath, sFileRegression )
        if( file.exists(sPathRegression) ){
          fnRep("read survival analysis results from file -", sPathRegression )
          #lRegression <- readRDS(sPathRegression)
          
          sPathAnalysis <- sPath
          
          sAnalysis <- paste(scOutcome,scSep,scAdiposityLevel)
          llRegression[[sAnalysis]] <- readRDS(sPathRegression)
          
        } # end of current survival analysis
      } # end of for loop over adiposity
    } # end of for loop over sep
  } # end of for loop over outcome
  
  llRegression
}




fnMultiBarPlotStataHrAcrossAdiposity <- function( dfTidyAgg, scRequiredOutcome, scRequiredSep )
{
  scRequiredAdiposityLevel <- NULL
  dfTidyAgg2 <- dfTidyAgg
  if( !is.null(scRequiredAdiposityLevel)) dfTidyAgg2 <- dfTidyAgg2 %>% filter( scAdiposityLevel==scRequiredAdiposityLevel )
  if( !is.null(scRequiredOutcome)) dfTidyAgg2 <- dfTidyAgg2 %>% filter( scOutcome==scRequiredOutcome )
  if( !is.null(scRequiredSep)) dfTidyAgg2 <- dfTidyAgg2 %>% filter( scSep==scRequiredSep )
  if(!nrow(dfTidyAgg2)) stop("no rows")
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(sep="short",sep_long="long") )
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(scSep="short",scSep_long="long") )
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(bmi="short",bmi_long="long") )
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(scAdiposityLevel="short",scAdiposityLevel_long="long") )
  shAdiposityLevel <- "Adiposity"
  hr.max <- max( (dfTidyAgg2 %>% filter( regressor==scStratum ) )$HR_CI_hi )
  hr.min <- min( (dfTidyAgg2 %>% filter( regressor==scStratum ) )$HR_CI_lo )
  pAgg <- NULL
  vscuAdiposityLevel <- unique(dfTidyAgg2$scAdiposityLevel)
  for( scAdiposityLevelCurr in vscuAdiposityLevel){
    fnStr(scAdiposityLevelCurr)
    #if(scAdiposityLevelCurr == "fHome") stop()
    bFirst <- scAdiposityLevelCurr == vscuAdiposityLevel[1]
    bLast <- scAdiposityLevelCurr == rev(vscuAdiposityLevel)[1]
    
    dfTidyCurr <- dfTidyAgg2 %>% filter( scAdiposityLevel == scAdiposityLevelCurr)
    
    # next line alters the order of the x axis to match the dfTidy
    dfTidyCurr$bmi <- factor(dfTidyCurr$bmi, levels=unique(dfTidyCurr$bmi) )
    dfTidyCurr$sep_long <- factor(dfTidyCurr$sep_long, levels=unique(dfTidyCurr$sep_long) )
    fnStr(dfTidyCurr)
    sSubTitle <- unique(dfTidyCurr$scAdiposityLevel_long)
    p <- NA; p <- ggplot(dfTidyCurr, aes(x=sep_long, y=HR, fill=bmi)) +
      geom_bar( stat="identity", position=position_dodge() ) +
      geom_errorbar( aes(x=sep_long, ymin=HR_CI_lo, ymax=HR_CI_hi), position=position_dodge(0.8), width=0.4 ) +
      geom_hline(yintercept = 1, linetype='dashed') +
      ylim( 0, hr.max) + 
      labs( subtitle=sSubTitle, x=NULL, y="Hazard Ratio", fill=shAdiposityLevel ) +
      coord_flip()
    #print(p)
    
    if(!bLast){
      p <- p + labs(y=NULL)
      p <- p + theme( axis.text.x=element_blank() )
      p <- p + theme(legend.position = "none")
    }
    if(bLast){
      p <- p + theme(legend.position = "bottom")
    }
    
    # collate
    if( is.null(pAgg)) pAgg <- p else pAgg <- pAgg / p
  }
  pAgg
}

fnMultiBarPlotStataHrAcrossSepOLD <- function( dfTidyAgg, scRequiredOutcome, scRequiredAdiposityLevel )
{
  scRequiredSep <- NULL
  dfTidyAgg2 <- dfTidyAgg
  if( !is.null(scRequiredAdiposityLevel)) dfTidyAgg2 <- dfTidyAgg2 %>% filter( scAdiposityLevel==scRequiredAdiposityLevel )
  if( !is.null(scRequiredOutcome)) dfTidyAgg2 <- dfTidyAgg2 %>% filter( scOutcome==scRequiredOutcome )
  if( !is.null(scRequiredSep)) dfTidyAgg2 <- dfTidyAgg2 %>% filter( scSep==scRequiredSep )
  if(!nrow(dfTidyAgg2)) stop("no rows")
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(sep="short",sep_long="long") )
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(scSep="short",scSep_long="long") )
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(bmi="short",bmi_long="long") )
  dfTidyAgg2 <- left_join( dfTidyAgg2, dfMapShortLong %>% rename(scAdiposityLevel="short",scAdiposityLevel_long="long") )
  shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, scRequiredAdiposityLevel )
  hr.max <- max( (dfTidyAgg2 %>% filter( regressor==scStratum ) )$HR_CI_hi )
  hr.min <- min( (dfTidyAgg2 %>% filter( regressor==scStratum ) )$HR_CI_lo )
  pAgg <- NULL
  vscuSep <- unique(dfTidyAgg2$scSep)
  for( scSepCurr in vscuSep){
    fnStr(scSepCurr)
    #if(scSepCurr == "fHome") stop()
    bFirst <- scSepCurr == vscuSep[1]
    bLast <- scSepCurr == rev(vscuSep)[1]
    dfTidyCurr <- dfTidyAgg2 %>% filter( scSep == scSepCurr)
    
    # next line alters the order of the x axis to match the dfTidy
    dfTidyCurr$bmi <- factor(dfTidyCurr$bmi, levels=unique(dfTidyCurr$bmi) )
    dfTidyCurr$sep_long <- factor(dfTidyCurr$sep_long, levels=unique(dfTidyCurr$sep_long) )
    #fnStr(dfTidyCurr)
    sSubTitle <- unique(dfTidyCurr$scSep_long)
    p <- NA; p <- ggplot(dfTidyCurr, aes(x=sep_long, y=HR, fill=bmi)) +
      geom_bar( stat="identity", position=position_dodge() ) +
      geom_errorbar( aes(x=sep_long, ymin=HR_CI_lo, ymax=HR_CI_hi), position=position_dodge(0.8), width=0.4 ) +
      geom_hline(yintercept = 1, linetype='dashed') +
      ylim( 0, hr.max) + 
      labs( subtitle=sSubTitle, x=NULL, y="Hazard Ratio", fill=shAdiposityLevel ) +
      coord_flip()
    #print(p)
    
    if(!bLast){
      p <- p + labs(y=NULL)
      p <- p + theme( axis.text.x=element_blank() )
      p <- p + theme(legend.position = "none")
    }
    if(bLast){
      p <- p + theme(legend.position = "bottom")
    }
    
    # collate
    if( is.null(pAgg)) pAgg <- p else pAgg <- pAgg / p
  }
  #pAgg <- pAgg + plot_layout( ncol=1, byrow=F)
  pAgg
}

fnMultiBarPlotStataHrAcrossSep <- function( lPlotAcrossSep, hr.min=NULL, hr.max=NULL )
{
  # verify input
  if(!length(lPlotAcrossSep)) stop("list of plots empty")
  # verify input
  scOutcome <- unique(sapply( lPlotAcrossSep, function(pp) unique(pp@data$scOutcome)))
  if(length(scOutcome)!=1) stop("expected a single outcome")
  scAdiposityLevel <- unique(sapply( lPlotAcrossSep, function(pp) unique(pp@data$scAdiposityLevel)))
  if(length(scAdiposityLevel)!=1) stop("expected a single adiposity level")
  
  # find HR max and min
  if(is.null(hr.max)) hr.max <- max( sapply( lPlotAcrossSep, function( pp ) max( pp@data$HR_CI_hi ) ) )
  if(is.null(hr.min)) hr.min <- min( c(0, sapply( lPlotAcrossSep, function( pp ) min( pp@data$HR_CI_lo ) ) ) )
  
  # create pw
  pwPlotAcrossSep <- wrap_plots( lPlotAcrossSep )

  # mods on all
  for( ii in seq_along(pwPlotAcrossSep)) {
    shSep <- unique(pwPlotAcrossSep[[ii]]@data$scSep_long)
    pwPlotAcrossSep[[ii]] <- pwPlotAcrossSep[[ii]] + labs( subtitle=shSep )
  }
  # mods on all
  pwPlotAcrossSep <- pwPlotAcrossSep & xlim( hr.min, hr.max)
  pwPlotAcrossSep <- pwPlotAcrossSep & labs( title=NULL)
  pwPlotAcrossSep <- pwPlotAcrossSep & labs( y=NULL)
  pwPlotAcrossSep <- pwPlotAcrossSep & theme( axis.ticks.y = element_blank() )

  # mods on first
  ii <- 1
  {
    shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, scAdiposityLevel )
    pwPlotAcrossSep[[ii]] <- pwPlotAcrossSep[[ii]] + labs( title=shAdiposityLevel )
  }
  
  # mods on all except last
  for( ii in seq_along(pwPlotAcrossSep)) {
    if( ii == length(pwPlotAcrossSep) ) next
    pwPlotAcrossSep[[ii]] <- pwPlotAcrossSep[[ii]] + 
      theme(legend.position = "none") +
      labs(x=NULL) + theme( axis.text.x = element_blank() )
  }
  # mods on last
  ii <- length(pwPlotAcrossSep)
  {
    pwPlotAcrossSep[[ii]] <- pwPlotAcrossSep[[ii]] + theme(legend.position = "bottom")
  }
  
  pwPlotAcrossSep <- pwPlotAcrossSep + plot_layout(ncol=1)
  pwPlotAcrossSep
}



#### MMMM #####################################################

suppressWarnings(library(ggplot2))
suppressWarnings(library(tidyverse))

suppressWarnings(library(survminer)) # for ggcoxzph()
suppressWarnings(library(ggplot2))
suppressWarnings(library(gridExtra)) # for grid.arrange()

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



# read arguments
aa <- 0
sDirRegressionRoot <- vsArg[ aa <- aa + 1 ]



# validate
if(!dir.exists(sDirRegressionRoot)) stop("bad program argument, not a directory - ", sDirRegressionRoot )



scStratum <- "adiSep"


sFileMapShortLong <- file.path( sDirData, "mapShortLong.csv")
fnRep("read mapping from file -", sFileMapShortLong)
dfMapShortLong <- read.csv( sFileMapShortLong )



#### create list of regression objects ####################################################

sFileRegression <- "lRegression.rds"
sDirOutput <- sDirRegressionRoot



fnRep("load regression objects from file")
llRegression <- fnReadListOfRegressionObjectsFromFile(sDirOutput)
date()



#### collate dfTidy ######################################

fnRep("collate dfTidy")

ldfTidyCurr <- list()
for( sAnalysis in names(llRegression) ){
  fnStr(sAnalysis)
  
  lRegression <- llRegression[[sAnalysis]]
  
  scSep <- lRegression$scSep
  scOutcome <- lRegression$scOutcome
  scAdiposityLevel <- lRegression$scAdiposityLevel
  
  dfTidyCurr <- NA; dfTidyCurr <- lRegression$dfTidy %>% filter( regressor==scStratum )
  msParse <- NA; msParse <- fnParseStringVector( dfTidyCurr$contrast, " ")
  if(ncol(msParse)!=2) stop("expected parse of contrast to yield two parts")
  dfTidyCurr$bmi <- msParse[,1]
  dfTidyCurr$sep <- msParse[,2]
  
  # create reference stratum row
  dfTidyCurrRef <- dfTidyCurr[1,]
  dfTidyCurrRef[1,-1] <- NA
  dfTidyCurrRef$formula <- dfTidyCurr[1,"formula"]
  for(sCol in c("estimate","std.error","conf.low","conf.high")) dfTidyCurrRef[[sCol]] <- 0
  for(sCol in c("HR","HR_CI_lo","HR_CI_hi")) dfTidyCurrRef[[sCol]] <- 1
  dfTidyCurrRef$regressor <- scStratum
  dfTidyCurrRef$bmi <- levels(lRegression$dfRegressionData[[scAdiposityLevel]])[1]
  dfTidyCurrRef$sep <- levels(lRegression$dfRegressionData[[scSep]])[1]
  dfTidyCurrRef$contrast <- with( dfTidyCurrRef, paste( bmi, sep ) )
  dfTidyCurrRef$term <- with( dfTidyCurrRef, paste0( regressor, bmi, sep ) )
  # add reference stratum row
  dfTidyCurr <- rbind( dfTidyCurrRef, dfTidyCurr)
  
  # decorate
  dfTidyCurr$scSep <- scSep
  dfTidyCurr$scOutcome <- scOutcome
  dfTidyCurr$scAdiposityLevel <- scAdiposityLevel
  
  # collate
  ldfTidyCurr[[sAnalysis]] <- dfTidyCurr
}

# convert into dataframe
dfTidyAgg <- do.call( rbind, ldfTidyCurr)



#### create list of barplot of stratum HR ###############################################

fnRep("create list of barplot of stratum HR")
lPlot <- list()
for(sAnalysis in names(ldfTidyCurr)){
  fnStr(sAnalysis)
  
  dfTidyCurr <- ldfTidyCurr[[sAnalysis]]
  suppressMessages({
    dfTidyCurr <- left_join( dfTidyCurr, dfMapShortLong %>% rename( scOutcome="short",scOutcome_long="long") )
    dfTidyCurr <- left_join( dfTidyCurr, dfMapShortLong %>% rename( scAdiposityLevel="short",scAdiposityLevel_long="long") )
    dfTidyCurr <- left_join( dfTidyCurr, dfMapShortLong %>% rename( scSep="short",scSep_long="long") )
    dfTidyCurr <- left_join( dfTidyCurr, dfMapShortLong %>% rename( bmi="short",bmi_long="long") )
    dfTidyCurr <- left_join( dfTidyCurr, dfMapShortLong %>% rename( sep="short",sep_long="long") )
  })

  # next line alters the order of the x axis to match the dfTidy
  dfTidyCurr$bmi <- factor(dfTidyCurr$bmi, levels=unique(dfTidyCurr$bmi) )
  dfTidyCurr$sep_long <- factor(dfTidyCurr$sep_long, levels=unique(dfTidyCurr$sep_long) )
  #fnStr(dfTidyCurr)
  shAdiposityLevel <- unique(dfTidyCurr$scAdiposityLevel_long)
  shOutcome <- unique(dfTidyCurr$scOutcome_long)
  shSep <- unique(dfTidyCurr$scSep_long)

  # create barplot
  p <- NA; p <- ggplot( dfTidyCurr, aes(y=sep_long, x=HR, fill=bmi) ) +
    geom_bar( stat="identity", position=position_dodge() ) +
    geom_errorbar( aes(y=sep_long, xmin=HR_CI_lo, xmax=HR_CI_hi), position=position_dodge(0.8), width=0.4 ) +
    geom_vline( xintercept = 1, linetype='dashed') +
    #xlim( 0, hr.max) + 
    labs( caption=sAnalysis ) +
    labs( title=shOutcome, subtitle=NULL ) +
    labs( x="Hazard Ratio", y=shSep, fill=shAdiposityLevel )
  p

  # collate
  lPlot[[sAnalysis]] <- p
}



#### for a outcome-adi-sep, barplot bmisep HRs (from agg) ###################################################

fnRep("barplot bmisep HRs - for a specific outcome-adiposity-sep")
scAdiposityLevel <- "bmi_level"
scSep <- "fTdiQuartile"
# specify outcome
scOutcome <- "earliestDiag_Diabetes"
if( !scOutcome %in% unique(dfTidyAgg$scOutcome) ) {
  scOutcome <- "earliestDiag_Injury"
  if( !scOutcome %in% unique(dfTidyAgg$scOutcome) ) {
    scOutcome <- unique(dfTidyAgg$scOutcome)[1]
  }
}
fnStr(scOutcome)
fnStr(scAdiposityLevel)
fnStr(scSep)
# retain only plots of specified outcome-adiposity-sep
vbx <- 
  sapply( lPlot, function(pp) unique(pp@data$scOutcome) %in% scOutcome ) & 
  sapply( lPlot, function(pp) unique(pp@data$scAdiposityLevel) %in% scAdiposityLevel ) &
  sapply( lPlot, function(pp) unique(pp@data$scSep) %in% scSep )

if(!sum(vbx)){
  fnRep("There are no results for the specified outcome-adiposity-sep")

} else {
  if(sum(vbx)!=1) stop("expected to identify a single plot")
  pCurr <- lPlot[vbx][[1]]
  pCurr <- pCurr + labs( caption=NULL)
  
  # plot to file, various formats
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome )
  sLabel <- paste( shOutcome, scAdiposityLevel, scSep, sep=".")
  sPathPlotPrefix <- file.path( sDirOutput, paste( "barplot", sLabel, sep=".") )
  fnPlotToFileMultiFormat( pCurr, sPathPlotPrefix, width=6, height=3 )
}



#### for a outcome-adi, barplot bmisep HRs, across sep (from agg) ##########################################

fnRep("barplot of bmisep HRs - for a single outcome, adiposity - across sep")
scOutcome <- "earliestDiag_Diabetes"
scOutcome <- "earliestDiag_Injury"
scAdiposityLevel <- "bmi_level"
# retain only plots of scOutcome and scAdiposityLevel
vbx <- sapply( lPlot, function(pp) unique(pp@data$scOutcome) %in% scOutcome ) & 
  sapply( lPlot, function(pp) unique(pp@data$scAdiposityLevel) %in% scAdiposityLevel )
if(!sum(vbx)){
  fnRep("There are no results for the specified outcome-adiposity")
  
} else {
  lPlotAcrossSep <- lPlot[vbx]
  # plot across adiposity
  pwPlotOutcomeAdi <- fnMultiBarPlotStataHrAcrossSep( lPlotAcrossSep )
  #pwPlotOutcomeAdi
  
  # plot to file, various formats
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome )
  sLabel <- paste( shOutcome, scAdiposityLevel, sep=".")
  sPathPlotPrefix <- file.path( sDirOutput, paste( "barplot", sLabel, sep=".") )
  fnPlotToFileMultiFormat( pwPlotOutcomeAdi, sPathPlotPrefix, width=6, height=10 )
}



#### per outcome - barplot bmisep HRs across adiposity sep strata ####################################

fnRep("per outcome - barplot bmisep HRs across adiposity sep strata")
vscuOutcome <- unique( sapply( lPlot, function(pp) unique(pp@data$scOutcome )))
vscuAdiposityLevel <- unique( sapply( lPlot, function(pp) unique(pp@data$scAdiposityLevel )))
for(scOutcome in vscuOutcome ){
  fnStr(scOutcome)
  
  # retain only plots of scOutcome
  vbx <- sapply( lPlot, function(pp) unique(pp@data$scOutcome) %in% scOutcome )
  lPlotAcrossAdiSep <- lPlot[vbx]
  
  # find HR max and min
  hr.min <- min( c(0, sapply( lPlotAcrossAdiSep, function( pp ) min( pp@data$HR_CI_lo ) ) ) )
  hr.max <- max( sapply( lPlotAcrossAdiSep, function( pp ) max( pp@data$HR_CI_hi ) ) )
  
  lpwPlotOutcome <- list()
  for(scAdiposityLevel in vscuAdiposityLevel ){
    fnStr(scAdiposityLevel)
    bFirst <- scAdiposityLevel == vscuAdiposityLevel[1]
    bLast <- scAdiposityLevel == rev(vscuAdiposityLevel)[1]
    
    # retain only plots of scOutcome and scAdiposityLevel
    vbx <- sapply( lPlotAcrossAdiSep, function(pp) unique(pp@data$scAdiposityLevel) %in% scAdiposityLevel )
    lPlotAcrossSep <- lPlotAcrossAdiSep[vbx]
    
    # plot across adiposity
    pwPlotOutcomeCurr <- fnMultiBarPlotStataHrAcrossSep( lPlotAcrossSep, hr.min=hr.min, hr.max=hr.max )
    
    # mods on all but first col
    if(!bFirst){
      # mods on all rows
      pwPlotOutcomeCurr <- pwPlotOutcomeCurr & labs( subtitle = " ") # required for horizontal alignment of plot areas with col 1 plot area
      pwPlotOutcomeCurr <- pwPlotOutcomeCurr & theme( axis.text.y = element_blank() )
    }
    
    # collate
    lpwPlotOutcome[[ paste(scOutcome,scAdiposityLevel) ]] <- pwPlotOutcomeCurr
  }
  # create pw
  pwPlotOutcome <- wrap_plots( lpwPlotOutcome )
  pwPlotOutcome <- pwPlotOutcome + plot_layout(nrow=1)
  
  # plot to file, various formats
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome )
  sLabel <- shOutcome
  sPathPlotPrefix <- file.path( sDirOutput, paste( "barplot", sLabel, sep=".") )
  fnPlotToFileMultiFormat( pwPlotOutcome, sPathPlotPrefix, width=18, height=10 )
}



fnRep("completed successfully")
