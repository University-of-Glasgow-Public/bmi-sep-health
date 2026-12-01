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
        #fnStr(scAdiposityLevel)
        sPathRegression <- file.path( sPath, sFileRegression )
        if( file.exists(sPathRegression)){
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




fnMultiBarPlotStataHrAcrossSep <- function( dfTidyAgg, scRequiredOutcome, scRequiredAdiposityLevel )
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




# extracts a named dataframe from a list of Regression objects
# decorates it
# returns as list of dataframes
fnExtractDataFrameListFromRegressionList <- function( llRegression, sDataFrameName )
{
  ldfModelComponent <- list()
  for( sAnalysis in names(llRegression) ){
    #fnStr(sAnalysis)
    
    lRegression <- llRegression[[sAnalysis]]
    dfModelComponentCurr <- lRegression[[sDataFrameName]]
    scSep <- lRegression$scSep
    scOutcome <- lRegression$scOutcome
    scAdiposityLevel <- lRegression$scAdiposityLevel
    
    # decorate
    dfModelComponentCurr$scSep <- scSep
    dfModelComponentCurr$scOutcome <- scOutcome
    dfModelComponentCurr$scAdiposityLevel <- scAdiposityLevel
    
    # collate
    ldfModelComponent[[sAnalysis]] <- dfModelComponentCurr
  }
  ldfModelComponent
}



fnMultiStackedPlotAcrossAdiposity <- function( lPlotAcrossAdi, hr.min=NULL, hr.max=NULL )
{
  # verify input
  if(!length(lPlotAcrossAdi)) stop("list of plots empty")
  
  # verify input
  scOutcome <- unique(sapply( lPlotAcrossAdi, function(pp) unique(pp@data$scOutcome)))
  if(length(scOutcome)!=1) stop("expected a single outcome")
  scSep <- unique(sapply( lPlotAcrossAdi, function(pp) unique(pp@data$scSep)))
  if(length(scSep)!=1) stop("expected a single sep")
  
  # find HR max and min
  if(is.null(hr.max)) hr.max <- max( sapply( lPlotAcrossAdi, 
                                             function( pp ) max( pp@data$sample.CI95_hi.cum, na.rm=T ) ) )
  if(is.null(hr.min)) hr.min <- min( c(0, sapply( lPlotAcrossAdi, 
                                                  function( pp ) min( pp@data$sample.CI95_lo.cum, na.rm=T ) ) ) )
  
  # create pw
  pwPlotAcrossAdi <- wrap_plots( lPlotAcrossAdi )
  
  # mods on all
  for( ii in seq_along(pwPlotAcrossAdi)) {
    shAdiposityCurr <- unique(pwPlotAcrossAdi[[ii]]@data$scAdiposityLevel_long)
    pwPlotAcrossAdi[[ii]] <- pwPlotAcrossAdi[[ii]] + 
      labs( subtitle=shAdiposityCurr) +
      #labs( y=shAdiposityCurr ) +
      scale_y_discrete(label=shAdiposityCurr )
    #scale_y_discrete( name="scAdiposityLevel_long" )
    #pwPlotAcrossAdi[[ii]] <- pwPlotAcrossAdi[[ii]] + 
    #  theme( axis.title.y = element_text(angle = 0, hjust = 0))
    #pwPlotAcrossAdi[[ii]] <- pwPlotAcrossAdi[[ii]] + 
    #  labs(subtitle=NULL)
  }
  # mods on all
  pwPlotAcrossAdi <- pwPlotAcrossAdi & xlim( hr.min, hr.max)
  pwPlotAcrossAdi <- pwPlotAcrossAdi & labs( title=NULL)
  pwPlotAcrossAdi <- pwPlotAcrossAdi & labs(subtitle=NULL)
  pwPlotAcrossAdi <- pwPlotAcrossAdi & labs( y=NULL)
  pwPlotAcrossAdi <- pwPlotAcrossAdi & theme( axis.ticks.y = element_blank() )
  #pwPlotAcrossAdi <- pwPlotAcrossAdi & theme( axis.text.y = element_blank() )
  #pwPlotAcrossAdi <- pwPlotAcrossAdi & theme( axis.title.y = element_text(angle = 0, hjust = 0))
  
  # mods on first
  ii <- 1
  {
    shSep <- fnMapShortToLong( dfMapShortLong, scSep )
    pwPlotAcrossAdi[[ii]] <- pwPlotAcrossAdi[[ii]] + labs( title=shSep)
  }
  
  # mods on all except last
  for( ii in seq_along(pwPlotAcrossAdi)) {
    if( ii == length(pwPlotAcrossAdi) ) next
    pwPlotAcrossAdi[[ii]] <- pwPlotAcrossAdi[[ii]] + labs(x=NULL) +
      theme(legend.position = "none") +
      theme( axis.text.x = element_blank() )
  }
  # mods on last
  ii <- length(pwPlotAcrossAdi)
  {
    pwPlotAcrossAdi[[ii]] <- pwPlotAcrossAdi[[ii]] +
      theme(legend.position = "bottom")
  }
  
  pwPlotAcrossAdi <- pwPlotAcrossAdi + plot_layout(ncol=1)
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome )
  shSep <- fnMapShortToLong( dfMapShortLong, scSep )
  pwPlotAcrossAdi # + plot_annotation(title=paste( shOutcome, shSep))
}




fnMultiStackedPlotAcrossOutcome <- function( lPlotAcrossOut, hr.min=NULL, hr.max=NULL )
{
  # verify input
  if(!length(lPlotAcrossOut)) stop("list of plots empty")
  
  # verify input
  scAdiposityLevel <- unique(sapply( lPlotAcrossOut, function(pp) unique(pp@data$scAdiposityLevel)))
  if(length(scAdiposityLevel)!=1) stop("expected a single adiposity measure")
  scSep <- unique(sapply( lPlotAcrossOut, function(pp) unique(pp@data$scSep)))
  if(length(scSep)!=1) stop("expected a single sep")
  
  # find HR max and min
  if(is.null(hr.max)) hr.max <- max( sapply( lPlotAcrossOut, 
                                             function( pp ) max( pp@data$sample.CI95_hi.cum, na.rm=T ) ) )
  if(is.null(hr.min)) hr.min <- min( c(0, sapply( lPlotAcrossOut, 
                                                  function( pp ) min( pp@data$sample.CI95_lo.cum, na.rm=T ) ) ) )
  
  # create pw
  pwPlotAcrossOut <- wrap_plots( lPlotAcrossOut )
  
  # mods on all
  for( ii in seq_along(pwPlotAcrossOut)) {
    shOutcomeCurr <- unique(pwPlotAcrossOut[[ii]]@data$scOutcome_long)
    pwPlotAcrossOut[[ii]] <- pwPlotAcrossOut[[ii]] + 
      labs( subtitle=shOutcomeCurr) + scale_y_discrete(label=shOutcomeCurr )
  }
  # mods on all
  pwPlotAcrossOut <- pwPlotAcrossOut & xlim( hr.min, hr.max)
  pwPlotAcrossOut <- pwPlotAcrossOut & labs( title=NULL)
  pwPlotAcrossOut <- pwPlotAcrossOut & labs(subtitle=NULL)
  pwPlotAcrossOut <- pwPlotAcrossOut & labs( y=NULL)
  pwPlotAcrossOut <- pwPlotAcrossOut & theme( axis.ticks.y = element_blank() )

  # mods on first
  ii <- 1
  {
    shSep <- fnMapShortToLong( dfMapShortLong, scSep )
    pwPlotAcrossOut[[ii]] <- pwPlotAcrossOut[[ii]] + labs( title=shSep)
  }
  
  # mods on all except last
  for( ii in seq_along(pwPlotAcrossOut)) {
    if( ii == length(pwPlotAcrossOut) ) next
    pwPlotAcrossOut[[ii]] <- pwPlotAcrossOut[[ii]] + labs(x=NULL) +
      theme(legend.position = "none") +
      theme( axis.text.x = element_blank() )
  }
  # mods on last
  ii <- length(pwPlotAcrossOut)
  {
    pwPlotAcrossOut[[ii]] <- pwPlotAcrossOut[[ii]] +
      theme(legend.position = "bottom")
  }
  
  pwPlotAcrossOut <- pwPlotAcrossOut + plot_layout(ncol=1)
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome )
  shSep <- fnMapShortToLong( dfMapShortLong, scSep )
  pwPlotAcrossOut # + plot_annotation(title=paste( shOutcome, shSep))
}



#### MMMM #####################################################

suppressWarnings(library(ggplot2))
suppressWarnings(library(tidyverse))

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
fnRep("sessionInfo() ="); sessionInfo(); cat("\n")



# read arguments
aa <- 0
sDirRegressionRoot <- vsArg[ aa <- aa + 1 ]



# validate
if(!dir.exists(sDirRegressionRoot)) stop("bad program argument, not a directory - ", sDirRegressionRoot )

sDirOutput <- sDirRegressionRoot



scStratum <- "adiSep"


sFileMapShortLong <- file.path( sDirData, "mapShortLong.csv")
fnRep("read mapping from file -", sFileMapShortLong)
dfMapShortLong <- read.csv( sFileMapShortLong )




#### load survival fits ######################################

sFileRegression <- "lRegression.rds"
fnRep("read all regression objects from file")
llRegression <- fnReadListOfRegressionObjectsFromFile(sDirRegressionRoot)
date()



#### collate dfStatsComponentsAdd ######################################

fnRep("collate dfStatsComponentsAdd")
ldfModelComponent <- fnExtractDataFrameListFromRegressionList( llRegression, "dfStatsComponentsAdd" )
sModel <- "additive"
# convert into dataframe
#dfModelComponent <- do.call( rbind, ldfModelComponent)



#### create list of stacked barplot ###############################################

fnRep("create list of stacked barplot of model components")
lPlot <- list()
for(sAnalysis in names(ldfModelComponent)){
  fnStr(sAnalysis)
  
  dfModelComponent <- ldfModelComponent[[sAnalysis]]
  suppressMessages({
    dfModelComponent <- left_join( dfModelComponent, dfMapShortLong %>% rename( scSep="short",scSep_long="long") )
    dfModelComponent <- left_join( dfModelComponent, dfMapShortLong %>% rename( scOutcome="short",scOutcome_long="long") )
    dfModelComponent <- left_join( dfModelComponent, dfMapShortLong %>% rename( scAdiposityLevel="short",scAdiposityLevel_long="long") )
  })
  
  # change component name
  dfModelComponent$component2 <- dfModelComponent$component
  dfModelComponent$component2[ dfModelComponent$component2=="sep"] <- "low SEP"
  dfModelComponent$component2[ dfModelComponent$component2=="reference"] <- "ref."
  dfModelComponent$component2[ dfModelComponent$component2=="obese"] <- "high adi."
  dfModelComponent$component2[ dfModelComponent$component2=="interaction"] <- "RERI"
  dfModelComponent$component2 <- factor(dfModelComponent$component2, levels=rev(unique(dfModelComponent$component2)))
  
  dfModelComponent$component <- factor(dfModelComponent$component, levels=rev(unique(dfModelComponent$component)))
  
  # could not find a way to call geom_errorbar() to stack error bars, so have had to calc stacked CI positions manually here
  # first calculate the cumulative mean
  sumCurr <- 0
  dfModelComponent$sample.mean.cum <- NA
  for( sStratum in (rev(levels(dfModelComponent$component)))){
    vbx <- dfModelComponent$component==sStratum
    sumCurr <- sumCurr + unique(dfModelComponent$sample.mean[vbx])
    dfModelComponent$sample.mean.cum[dfModelComponent$component==sStratum] <- sumCurr
  }
  # XXXX dirty hack for the one negative value
  vbx <- dfModelComponent$sample.mean<0
  dfModelComponent$sample.mean.cum[vbx] <- dfModelComponent$sample.mean[vbx]
  
  # calc the stacked error bar positions as the sum of the CI hi/lo and the cumulative mean
  dfModelComponent$sample.CI95_lo.cum <- with( dfModelComponent, sample.mean.cum - qnorm(0.975)*sample.sd )
  dfModelComponent$sample.CI95_hi.cum <- with( dfModelComponent, sample.mean.cum + qnorm(0.975)*sample.sd )
  
  # drop error bar for reference stratum
  vbx <- dfModelComponent$component=="reference"
  if(sum(vbx)!=1) stop("expected one matching row")
  dfModelComponent$sample.CI95_lo.cum[vbx] <- NA
  dfModelComponent$sample.CI95_hi.cum[vbx] <- NA
  
  # report model components - all SEP measures, all disorders
  sTitle <- paste( "Stacked Barplot of components of", sModel, "model" )
  sSubTitle <- with(dfModelComponent, paste( scOutcome,scAdiposityLevel,scSep ) )
  p <- dfModelComponent %>% 
    ggplot( aes( fill=component2, x=sample.mean, y=scOutcome_long)) + 
    geom_bar(position="stack", stat="identity") +
    geom_errorbar( aes(y=scOutcome_long, xmin=sample.CI95_lo.cum, xmax=sample.CI95_hi.cum), stat="identity", position=position_dodge(0.8), width=0.4 ) +
    labs( title=sTitle, subtitle=sSubTitle, 
          y=element_blank(), x="Hazard Ratio", 
          fill="Component" )
  
  # collate
  lPlot[[sAnalysis]] <- p
}



# single outcome-sep, stacked barplot of model components across adiposity ##############################

fnRep("single outcome-sep - stacked barplot of model components across adiposity")

scSep <- "fTdiQuartile"
# specify outcome
vscuOutcome <- unique(sapply( lPlot, function(pp) unique(pp@data$scOutcome) ))
scOutcome <- "earliestDiag_Diabetes"
if( !scOutcome %in% vscuOutcome ) {
  scOutcome <- "earliestDiag_Injury"
  if( !scOutcome %in% vscuOutcome ) {
    scOutcome <- vscuOutcome[1]
  }
}
fnStr(scOutcome)
fnStr(scSep)

# retain only plots of scOutcome and scSep
vbx <- sapply( lPlot, function(pp) unique(pp@data$scOutcome) %in% scOutcome ) & 
  sapply( lPlot, function(pp) unique(pp@data$scSep) %in% scSep )
if(!any(vbx)){
  fnRep("There are no results for the specified outcome-sep")
  
} else {
  lPlotAcrossAdi <- lPlot[vbx]
  # plot across adiposity
  pwPlotAcrossAdiDiabetesTdi <- fnMultiStackedPlotAcrossAdiposity( lPlotAcrossAdi )
  #pwPlotAcrossAdiDiabetesTdi

  # plot to file, various formats
  sLabel <- paste( sModel, sub( "^earliestDiag_","", scOutcome ), scSep, sep=".")
  sPathPlotPrefix <- file.path( sDirOutput, paste( "stackedBarplot", sLabel, sep=".") )
  fnPlotToFileMultiFormat( pwPlotAcrossAdiDiabetesTdi, sPathPlotPrefix, width=16, height=4 )
}



#### per outcome - across adiposity stacked barplot of model components ###############################

fnRep("all outcomes - across adiposity stacked barplot of model components")
# all outcomes
vscuOutcome <- unique(sapply( lPlot, function(pp) unique(pp@data$scOutcome)))
for( scOutcome in vscuOutcome ){
  fnRep(scOutcome)
  vbx <- sapply( lPlot, function(pp) unique(pp@data$scOutcome) %in% scOutcome )
  lPlotOutcome <- lPlot[vbx]
  if(!length(lPlotOutcome)) stop("no plots left")
  
  # find HR max and min
  hr.max <- max( sapply( lPlotOutcome, 
                        function( pp ) max( pp@data$sample.CI95_hi.cum, na.rm=T ) ) )
  hr.min <- min( sapply( lPlotOutcome, 
                        function( pp ) min( pp@data$sample.CI95_lo.cum, na.rm=T ) ) )
  hr.min <- min( c(0, hr.min ) )
  
  lpwPlotAcrossAdi <- list()
  vscuSep <- unique(sapply( lPlot, function(pp) unique(pp@data$scSep) ))
  for( scSepCurr in vscuSep ){
    fnStr(scSepCurr)
    
    # retain only plots of current scOutcome and scSep
    vbx <- sapply( lPlotOutcome, function(pp) unique(pp@data$scSep) %in% scSepCurr )
    lPlotAcrossAdi <- lPlotOutcome[vbx]
    if(!length(lPlotOutcome)) stop("no plots left")
    
    pwPlotAcrossAdiCurr <- fnMultiStackedPlotAcrossAdiposity( lPlotAcrossAdi, hr.min, hr.max )
    
    # mods on all but first col
    if( length(lpwPlotAcrossAdi )){
      # mods on all rows
      pwPlotAcrossAdiCurr <- pwPlotAcrossAdiCurr & labs( y=NULL )
      pwPlotAcrossAdiCurr <- pwPlotAcrossAdiCurr & theme(legend.position = "none")
      pwPlotAcrossAdiCurr <- pwPlotAcrossAdiCurr & theme( axis.text.y = element_blank() )
    }
    
    lpwPlotAcrossAdi[[scSepCurr]] <- pwPlotAcrossAdiCurr
  }
  # mods last col, last row
  {
    ii <- length(lpwPlotAcrossAdi)
    jj <- length(lpwPlotAcrossAdi[[ii]])
    lpwPlotAcrossAdi[[ii]][[jj]] <- lpwPlotAcrossAdi[[ii]][[jj]] + labs( caption=fnMapShortToLong( dfMapShortLong, scOutcome ) )
  }
  
  # create pw
  pwPlotAcrossAdi <- wrap_plots( lpwPlotAcrossAdi )
  pwPlotAcrossAdi <- pwPlotAcrossAdi + plot_layout(nrow=1)
  
  # plot to file
  sLabel <- paste( sModel, sub( "^earliestDiag_","", scOutcome ), sep=".")
  sPathPlotPrefix <- file.path( sDirOutput, paste( "stackedBarplot", sLabel, sep="." ) )
  fnPlotToFileMultiFormat( pwPlotAcrossAdi, sPathPlotPrefix, width=19, height=4 )
}



#### single sep-adiposity - stacked barplot of model components across outcomes ##############################
# TABLE

fnRep("single sep-adiposity - stacked barplot of model components across outcomes")
scAdiposityLevel <- "bmi_level"
scSep <- "fTdiQuartile"
# retain only plots of scAdiposityLevel and scSep
vbx <- sapply( lPlot, function(pp) unique(pp@data$scAdiposityLevel) %in% scAdiposityLevel ) & 
  sapply( lPlot, function(pp) unique(pp@data$scSep) %in% scSep )
lPlotAcrossOutcome <- lPlot[vbx]
# plot across outcome
pwPlotAcrossOutcomeBmiTdi <- fnMultiStackedPlotAcrossOutcome( lPlotAcrossOutcome )
#pwPlotAcrossOutcomeBmiTdi

# plot to file
sLabel <- paste( sModel, scSep, scAdiposityLevel, sep=".")
sPathPlotPrefix <- file.path( sDirOutput, paste( "stackedBarplot", sLabel, sep="." ) )
fnPlotToFileMultiFormat( pwPlotAcrossOutcomeBmiTdi, sPathPlotPrefix, width=8, height=4 )



#### per adiposity - across outcomes stacked barplot of model components ###############################

fnRep("per adiposity - across outcomes stacked barplot of model components")

# all adiposity measures
vscuAdiposityLevel <- unique(sapply( lPlot, function(pp) unique(pp@data$scAdiposityLevel)))
for( scAdiposityLevel in vscuAdiposityLevel ){
  fnRep(scAdiposityLevel)
  vbx <- sapply( lPlot, function(pp) unique(pp@data$scAdiposityLevel) %in% scAdiposityLevel )
  lPlotAdiposityLevel <- lPlot[vbx]
  if(!length(lPlotAdiposityLevel)) stop("no plots left")
  
  # find HR max and min
  hr.max <- max( sapply( lPlotAdiposityLevel, 
                         function( pp ) max( pp@data$sample.CI95_hi.cum, na.rm=T ) ) )
  hr.min <- min( sapply( lPlotAdiposityLevel,
                         function( pp ) min( pp@data$sample.CI95_lo.cum, na.rm=T ) ) )
  hr.min <- min( c(0, hr.min ) )
  
  lpwPlotAcrossOut <- list()
  vscuSep <- unique(sapply( lPlot, function(pp) unique(pp@data$scSep) ))
  for( scSepCurr in vscuSep ){
    fnStr(scSepCurr)
    
    # retain only plots of current scAdiposityLevel and scSep
    vbx <- sapply( lPlotAdiposityLevel, function(pp) unique(pp@data$scSep) %in% scSepCurr )
    lPlotAcrossOut <- lPlotAdiposityLevel[vbx]
    if(!length(lPlotAdiposityLevel)) stop("no plots left")
    
    pwPlotAcrossOutCurr <- fnMultiStackedPlotAcrossOutcome( lPlotAcrossOut, hr.min, hr.max )
    
    # mods on all but first col
    if( length(lpwPlotAcrossOut )){
      # mods on all rows
      pwPlotAcrossOutCurr <- pwPlotAcrossOutCurr & labs( y=NULL )
      pwPlotAcrossOutCurr <- pwPlotAcrossOutCurr & theme(legend.position = "none")
      pwPlotAcrossOutCurr <- pwPlotAcrossOutCurr & theme( axis.text.y = element_blank() )
    }
    
    lpwPlotAcrossOut[[scSepCurr]] <- pwPlotAcrossOutCurr
  }
  # mods last col, last row
  {
    ii <- length(lpwPlotAcrossOut)
    jj <- length(lpwPlotAcrossOut[[ii]])
    lpwPlotAcrossOut[[ii]][[jj]] <- lpwPlotAcrossOut[[ii]][[jj]] + labs( caption=fnMapShortToLong( dfMapShortLong, scAdiposityLevel ) )
  }
  
  # create pw
  pwPlotAcrossOut <- wrap_plots( lpwPlotAcrossOut )
  pwPlotAcrossOut <- pwPlotAcrossOut + plot_layout(nrow=1)
  
  # plot to file
  sLabel <- paste( sModel, scAdiposityLevel, sep=".")
  sPathPlotPrefix <- file.path( sDirOutput, paste( "stackedBarplot", sLabel, sep="." ) )
  fnPlotToFileMultiFormat( pwPlotAcrossOut, sPathPlotPrefix, width=16, height=6 )
}



fnRep("completed successfully")
