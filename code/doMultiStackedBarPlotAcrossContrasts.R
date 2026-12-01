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
          fnRep("read analysis results from file -", sPathRegression )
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




# returns a model components list from a lRegression, but decorated 
# decorated with labels
# sDataFrameName - either ldfStatsComponentsAdd or ldfStatsComponentsMul
fnExtractModelComponentListFRomRegression <- function( lRegression, sDataFrameName )
{
  ldfModelComponent <- list()
  ldfModelComponentCurr <- lRegression[[sDataFrameName]]
  scSep <- lRegression$scSep
  scOutcome <- lRegression$scOutcome
  scAdiposityLevel <- lRegression$scAdiposityLevel
  
  for( sContrastPair in names(ldfModelComponentCurr)){
    dfModelComponentCurr <- ldfModelComponentCurr[[sContrastPair]]
    vsContrast <- fnParseStringVector(sContrastPair, sSplit=" ")[1,]
    if(length(vsContrast)!=4) stop("bad contrast pair")
    adi1 <- vsContrast[1]
    adi2 <- vsContrast[3]
    sep1 <- vsContrast[2]
    sep2 <- vsContrast[4]
    
    # decorate
    dfModelComponentCurr$scSep <- scSep
    dfModelComponentCurr$scOutcome <- scOutcome
    dfModelComponentCurr$scAdiposityLevel <- scAdiposityLevel
    # decorate
    dfModelComponentCurr$adi1 <- adi1
    dfModelComponentCurr$sep1 <- sep1
    dfModelComponentCurr$adi2 <- adi2
    dfModelComponentCurr$sep2 <- sep2
    # decorate
    dfModelComponentCurr$contrast1 <- paste(adi1,sep1)
    dfModelComponentCurr$contrast2 <- paste(adi2,sep2)
    
    # collate
    ldfModelComponent[[sContrastPair]] <- dfModelComponentCurr
  }
  ldfModelComponent
}




fnStackedBarPlotAcrossContrasts <- function( lRegression )
{
  sModel <- "additive"
  sDataFrameName <- "ldfStatsComponentsAdd"
  
  scSep <- lRegression$scSep
  scAdi <- lRegression$scAdiposityLevel
  scOutcome <- lRegression$scOutcome
  #lRegression$vsLevel_AdiposityLevel
  #lRegression$vsLevel_Sep
  
  # get human readable labels
  shAdi <- fnMapShortToLong( dfMapShortLong, scAdi )
  shSep <- fnMapShortToLong( dfMapShortLong, scSep )
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome )
  
  ldfModelComponentCurr <- fnExtractModelComponentListFRomRegression( lRegression, sDataFrameName )
  #str(ldfModelComponentCurr)
  
  for( sAnalysis in names(ldfModelComponentCurr) )
  {
    dfModelComponent <- ldfModelComponentCurr[[sAnalysis]]
    
    suppressMessages({
      dfModelComponent <- left_join( dfModelComponent, dfMapShortLong %>% rename( scSep="short",scSep_long="long") )
      dfModelComponent <- left_join( dfModelComponent, dfMapShortLong %>% rename( scOutcome="short",scOutcome_long="long") )
      dfModelComponent <- left_join( dfModelComponent, dfMapShortLong %>% rename( scAdiposityLevel="short",scAdiposityLevel_long="long") )
    })
    
    # change component name
    dfModelComponent$component2 <- dfModelComponent$component
    dfModelComponent$component2[ dfModelComponent$component2=="sep"] <- "low SEP"
    dfModelComponent$component2[ dfModelComponent$component2=="reference"] <- "ref."
    dfModelComponent$component2[ dfModelComponent$component2=="obese"] <- "high adiposity"
    dfModelComponent$component2 <- factor(dfModelComponent$component2, levels=rev(unique(dfModelComponent$component2)))
    
    dfModelComponent$component <- factor(dfModelComponent$component, levels=rev(unique(dfModelComponent$component)))
    
    # could not find a way to call geom_errorbar() to stack error bars, 
    # so have had to calc stacked CI positions manually here
    # first calculate the cumulative mean
    sumCurr <- 0
    dfModelComponent$sample.mean.cum <- NA
    for( sStratum in (rev(levels(dfModelComponent$component)))){
      vbx <- dfModelComponent$component==sStratum
      if(!sum(vbx)==1) stop("problem")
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
    
    ldfModelComponentCurr[[sAnalysis]] <- dfModelComponent
  }
  
  dfModelComponent <- do.call( rbind, ldfModelComponentCurr)
  
  # specify order of sep and adiposity measures
  dfModelComponent$sep1 <- factor( dfModelComponent$sep1, levels=lRegression$vsLevel_Sep )
  dfModelComponent$sep2 <- factor( dfModelComponent$sep2, levels=lRegression$vsLevel_Sep )
  dfModelComponent$adi1 <- factor( dfModelComponent$adi1, levels=lRegression$vsLevel_AdiposityLevel )
  dfModelComponent$adi2 <- factor( dfModelComponent$adi2, levels=lRegression$vsLevel_AdiposityLevel )
  
  # rearrange so extracted contrasts will be in appropriate order
  dfModelComponent <- dfModelComponent %>% arrange( adi1, sep1, adi2, sep2)
  vsuContrast1 <- unique(dfModelComponent$contrast1)
  vsuContrast2 <- unique(dfModelComponent$contrast2)
  
  # specify ordering of contrasts
  dfModelComponent$contrast1 <- factor( dfModelComponent$contrast1, levels=vsuContrast1 )
  dfModelComponent$contrast2 <- factor( dfModelComponent$contrast2, levels=vsuContrast2 )
  
  # stacked barplot
  #fnStr(dfModelComponent)
  sTitle <- paste( "Stacked Barplot of components of", sModel, "model" )
  sSubTitle <- with(dfModelComponent, paste0( shOutcome,", ", shAdi,", ", shSep ) )
  p <- dfModelComponent %>% 
    ggplot( aes( fill=component2, x=sample.mean, y=scOutcome_long)) + 
    geom_bar(position="stack", stat="identity") +
    #geom_bar( aes( fill=component2, x=sample.mean, y=scOutcome_long), position="stack", stat="identity") +
    geom_errorbar( aes(y=scOutcome_long, xmin=sample.CI95_lo.cum, xmax=sample.CI95_hi.cum), 
                   stat="identity", position=position_dodge(0.8), width=0.4 ) +
    labs( title=sTitle, subtitle=sSubTitle, 
          #y=element_blank(), x="Hazard Ratio", 
          y=NULL, x="Hazard Ratio", 
          fill="Component" )
  
  # matrix plot them
  p <- p + facet_grid( vars(contrast1), vars(contrast2) ) + 
    theme( strip.text.y = element_text(angle = 0), # regarding row label that appears on RHS
           axis.text.y = element_blank() # remove RHS text that appears by tick on each row
           )
  
  p
}

fnStatsAcrossContrasts <- function( lRegression )
{
  sDataFrameName <- "ldfStatsComponentsAdd"

  ldfModelComponentCurr <- fnExtractModelComponentListFRomRegression( lRegression, sDataFrameName )
  dfModelComponent <- do.call( rbind, ldfModelComponentCurr)
  
  dfStatCurr <- dfModelComponent %>% summarise( .by=c(scOutcome, scAdiposityLevel, scSep, component), 
                                  n=n(), 
                                  sample.mean.gt0.n=sum(sample.mean>0), 
                                  sample.CI95_lo.gt0.n=sum(sample.CI95_lo>0), 
                                  sample.CI95_hi.lt0.n=sum(sample.CI95_hi<0) )
  
  dfStatCurr
}




#### MMMM #####################################################

suppressWarnings(library(tidyverse))
suppressWarnings(library(ggplot2))

#suppressWarnings(library(grid))
#suppressWarnings(library(lattice))
suppressWarnings(library(gridExtra)) # for grid.arrange()

#suppressWarnings(library(patchwork)) # for plot_layout()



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
    "All/implicated/survival/adjusted"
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



# validate command line args
if( !dir.exists(sDirRegressionRoot) ) stop("path to root directory not a directory")

sDirOutput <- sDirRegressionRoot


scStratum <- "adiSep"


sFileMapShortLong <- file.path( sDirData, "mapShortLong.csv")
fnRep("read mapping from file -", sFileMapShortLong)
dfMapShortLong <- read.csv( sFileMapShortLong )




#### create list of regression objects ####################################################

sFileRegression <- "lRegression.rds"



fnRep("read all regression objects from file")
llRegression <- fnReadListOfRegressionObjectsFromFile(sDirRegressionRoot)
date()




#### stats #####################################################################

fnRep("stats")

ldfStat <- list()
for( sAnalysis in names(llRegression) ){
  #fnStr(sAnalysis)
  dfStatCurr <- fnStatsAcrossContrasts( llRegression[[sAnalysis]] )
  ldfStat[[ sAnalysis ]] <- dfStatCurr
}
dfStat <- do.call( rbind, ldfStat )
row.names(dfStat) <- NULL

dfStat$est.gt0.prop <- with( dfStat, sample.mean.gt0.n / n )
dfStat$lo.gt0.prop <- with( dfStat, sample.CI95_lo.gt0.n / n )
dfStat$hi.lt0.prop <- with( dfStat, sample.CI95_hi.lt0.n / n )

dfStat$hi.gte0.prop <- 1-dfStat$hi.lt0.prop
dfStat$hi.lt0.prop <- NULL

# report on main effects
# reference - as expected all positive
# obese - all positive
# sep - mostly positive
# interaction - mostly positive
dfStat %>% select( -matches("^sample"), -c(scOutcome,scAdiposityLevel,scSep)) %>% filter( component=="reference") %>% fnSS
dfStat %>% select( -matches("^sample"), -c(scOutcome,scAdiposityLevel,scSep)) %>% filter( component=="obese") %>% fnSS
dfStat %>% select( -matches("^sample"), -c(scOutcome,scAdiposityLevel,scSep)) %>% filter( component=="sep") %>% fnSS
dfStat %>% select( -matches("^sample"), -c(scOutcome,scAdiposityLevel,scSep)) %>% filter( component=="interaction") %>% fnSS


# rearrange in decreasing positive effect
dfStatSorted <- dfStat |> arrange( -est.gt0.prop, -lo.gt0.prop, -hi.gte0.prop )
dfStatSorted %>% head
dfStatSorted %>% tail

# report the additive model positive effects for obesity that are weakest
# still fine
dfStatSorted %>% select( -matches("^sample")) %>% filter( component=="obese") %>% tail(9)

# report the additive model positive effect for sep that are weakest
# have to go to the rank 68th last of 128 before all effects positive
dfStatSorted %>% select( -matches("^sample")) %>% filter( component=="sep") %>% tail(9)

# report the additive model positive effect for interaction that are weakest
dfStatSorted %>% select( -matches("^sample")) %>% filter( component=="interaction") %>% tail(9)

# calc by outcome - additive model component, the proportion of estimates positive, report in descending order 
dfStatOutcomeComponent <- dfStat %>% 
  summarise( .by=c(scOutcome,component), est.gt0.prop.mean=mean(est.gt0.prop)) %>% 
  arrange(-est.gt0.prop.mean)
dfStatOutcomeComponent

vscuOutcome <- (dfStatOutcomeComponent %>% filter(component=="interaction"))$scOutcome
# report 
for( scOutcomeCurr in vscuOutcome ){
  fnStr(scOutcomeCurr)
  dfStatCurr <- dfStat %>% filter( component=="interaction" & scOutcome==scOutcomeCurr)
  print(dfStatCurr %>% select( -matches("^sample")))
}
# plot
par(mfrow=c(2,4))
for( scOutcomeCurr in vscuOutcome ){
  fnStr(scOutcomeCurr)
  dfStatCurr <- dfStat %>% filter( component=="interaction" & scOutcome==scOutcomeCurr)
  # get human readable label
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcomeCurr )
  sMain <- shOutcome
  try({
    plot( dfStatCurr$est.gt0.pro, ylim=c(0,1), main=sMain )
    abline( h=0.5, col="grey")
  })
}

# per outcome - additive model component, calc over contrasts the prop of positive estimates
dfStatOutcomeComponent <- dfStat %>% 
  summarise( .by=c(scOutcome,component), n.sum=sum(n), est.gt0.n.sum=sum(sample.mean.gt0.n)) %>% 
  arrange(-est.gt0.n.sum)
dfStatOutcomeComponent$est.lte0.n.sum <- with( dfStatOutcomeComponent, n.sum - est.gt0.n.sum )
dfStatOutcomeComponent$prop <- with( dfStatOutcomeComponent, est.gt0.n.sum / n.sum )
dfStatOutcomeComponent

dfStatOutcomeInteraction <- dfStatOutcomeComponent %>% filter( component=="interaction")
sFileStatInteraction <- "dfStatOutcomeInteraction.csv"
sPathStatInteraction <- file.path( sDirOutput, sFileStatInteraction )
fnRep("write stats on interaction component to file -", sPathStatInteraction)
write.csv( dfStatOutcomeInteraction, file=sPathStatInteraction, row.names=F)




#### create contrast pair stacked barplots #########################################
fnRep("create contrast pair stacked barplots")

vscOutcome <- sapply( llRegression, function(lRegression) lRegression$scOutcome)
vscuOutcome <- unique(vscOutcome)
for( scOutcomeCurr in vscuOutcome ){
  fnStr(scOutcomeCurr)
  
  fnRep("create plot objects")
  lPlot <- list()
  vixllRegression <- which(vscOutcome == scOutcomeCurr)
  for( rr in vixllRegression){
    #fnStr(rr)
    lRegression <- llRegression[[rr]]
    p <- fnStackedBarPlotAcrossContrasts( lRegression )
    
    sLabel <- names(llRegression)[rr]
    lPlot[[sLabel]] <- p
  }
  
  # get human readable label
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcomeCurr )
  
  # plot to file
  sFilePlot <- paste( "stackedBarplot_allContrasts",shOutcome,"pdf", sep=".")
  sPathPlot <- file.path( sDirOutput, sFilePlot )
  fnRep("plot to file -", sPathPlot )
  pdf( file=sPathPlot, width=11, height=7.5, paper="a4r")
  # each plot plots a facet_grid
  # some combos of the facet_grid x and y do not exist
  # when facet_grid attempts to created the stacked plot for the like there will be no data
  # geom_bar() attempts to determine axis limits by calling min() (and presumably max)
  # when no data, min() returns inf and this raises a warning
  suppressWarnings(
    for( sLabel in names(lPlot) ) print(lPlot[[sLabel]])
  )
  dev.off()
}



#### create specimen contrast pair stacked barplots #########################################
fnRep("create specimen contrast pair stacked barplots")

vscOutcome <- sapply( llRegression, function(lRegression) lRegression$scOutcome)
vscuOutcome <- unique(vscOutcome)
scAdiposityLevel <- "bmi_level"
scSep <- "fTdiQuartile"
for( scOutcomeCurr in vscuOutcome ){
  fnStr(scOutcomeCurr)
  
  # get regression
  sRegression <- paste( sub( "earliestDiag_","",scOutcomeCurr), scSep, scAdiposityLevel )
  llRegressionCurr <- llRegression[sRegression]
  if(length(llRegressionCurr)!=1) stop( "problem getting specimen regression")
  lRegression <- llRegressionCurr[[1]]
  
  # create plot
  pCurr <- fnStackedBarPlotAcrossContrasts( lRegression )
  
  # plot to file
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcomeCurr ) # get human readable
  sLabel <- paste( shOutcome, scAdiposityLevel, scSep, sep=".")
  sPathPlotPrefix <- file.path( sDirOutput, paste( "stackedBarplot_allContrasts", sLabel, sep="." ) )
  # pCurr plots a facet_grid
  # some combos of the facet_grid x and y do not exist
  # when facet_grid attempts to created the stacked plot for the like there will be no data
  # geom_bar() attempts to determine axis limits by calling min() (and presumably max)
  # when no data, min() returns inf and this raises a warning
  suppressWarnings( 
    fnPlotToFileMultiFormat( pCurr, sPathPlotPrefix, width=12, height=3.8 )
  )
}



#### per disorder - create contrast pair stacked barplots #########################################
fnRep("per disorder - create specimen contrast pair stacked barplots")

for( sRegCurr in names(llRegression) ){
  fnStr(sRegCurr)
  lRegression <- llRegression[[sRegCurr]]
  
  # create plot
  pCurr <- fnStackedBarPlotAcrossContrasts( lRegression )
  
  scOutcome <- lRegression$scOutcome
  scAdiposityLevel <- lRegression$scAdiposityLevel
  scSep <- lRegression$scSep
  
  # plot to file
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome ) # get human readable
  sLabel <- paste( shOutcome, scAdiposityLevel, scSep, sep=".")
  sPathPlotPrefix <- file.path( sDirOutput, paste( "stackedBarplot_allContrasts", sLabel, sep="." ) )
  # pCurr plots a facet_grid
  # some combos of the facet_grid x and y do not exist
  # when facet_grid attempts to created the stacked plot for the like there will be no data
  # geom_bar() attempts to determine axis limits by calling min() (and presumably max)
  # when no data, min() returns inf and this raises a warning
  suppressWarnings( 
    fnPlotToFileMultiFormat( pCurr, sPathPlotPrefix, width=12, height=3.8 )
  )
}



fnRep("completed successfully")
