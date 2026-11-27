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



#### MMMM #####################################################

suppressWarnings(library(ggplot2))
suppressWarnings(library(openxlsx2))
suppressWarnings(library(patchwork)) # for plot_annotation()
suppressWarnings(library(tidyverse))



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
     "All/implicated/survival/adjusted/survivalAnalyses.xlsx"
    ,"All/implicated/survival/unadjusted/survivalAnalyses.xlsx"
    ,"Adjusted","Unadjusted"
    ,"All/implicated/survival"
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
sPathRegression1 <- vsArg[ aa <- aa + 1 ]
sPathRegression2 <- vsArg[ aa <- aa + 1 ]
sDatasetLabel1 <- vsArg[ aa <- aa + 1 ]
sDatasetLabel2 <- vsArg[ aa <- aa + 1 ]
sDirOutput <- vsArg[ aa <- aa + 1 ]



# check inputs are directories
if(!file.exists(sPathRegression1)) stop( "not a file -",sPathRegression1)
if(!file.exists(sPathRegression2)) stop( "not a file -",sPathRegression2)
if(!dir.exists(sDirOutput)) stop( "not a dir -", sDirOutput)



#### additive model ########################################################

sWorksheetAdd <- "Additive_Model"
sWorksheetTidy <- "tidy"
ldfModelAdd <- list()
vsPathResult <- c( sPathRegression1,sPathRegression2)
names(vsPathResult) <- c( sDatasetLabel1,sDatasetLabel2)
vsPathResult
for( sPathResult in vsPathResult ){
  fnStr(sPathResult)
  
  fnRep("get dataset label")
  sDatasetLabel <- names(vsPathResult)[vsPathResult==sPathResult]
  
  if(!file.exists(sPathResult)) stop("expected file to exist -", sPathResult)
  
  fnRep("read spreadsheet -", sPathResult)
  wb <- wb_load(sPathResult)
  #print(wb)
  
  if( ! sWorksheetTidy %in% wb$get_sheet_names() ) stop("expected worksheet -", sWorksheetAdd )
  dfTidy <- wb$to_df( sheet=sWorksheetTidy)
  dfTidy$sDataset <- sDatasetLabel
  dfTmp <- dfTidy %>% 
    filter( regressor=="adiSep" & adiLevelCoarse=="last" & sepLevelCoarse=="last") %>% 
    select( shOutcome,shSep,shAdiposityLevel, HR,HR_CI_lo,HR_CI_hi) 
  #fnStr(dfTmp)
  
  if( ! sWorksheetAdd %in% wb$get_sheet_names() ) stop("expected worksheet -", sWorksheetAdd )
  dfModelAdd <- wb$to_df( sheet=sWorksheetAdd)
  # decorate with identifier
  dfModelAdd$sDataset <- sDatasetLabel
  
  dfModelAdd <- left_join( dfModelAdd, dfTmp )
  dfModelAdd$sample.mean.prop <- with( dfModelAdd, sample.mean/HR)
  #fnStr(dfModelAdd)
  
  ldfModelAdd[[sPathResult]] <- dfModelAdd
}
#dfModelAdd <- do.call( rbind, ldfModelAdd )
#fnStr(dfModelAdd)



#### join the two datasets #######################

fnRep("join the two datasets")
vsBy <- c("shOutcome","shSep","shAdiposityLevel","component","scSep","scOutcome","scAdiposityLevel")
dfWide <- full_join( ldfModelAdd[[1]], ldfModelAdd[[2]], by=vsBy )
fnStr(dim(dfWide))

# assign colour based on adiposity measure
dfWide$sColour <- fnMakeColourVector( dfWide$shAdiposityLevel )
# assign pch symbol based on sep measure
sMapSepPch <- c( e="Highest Educational Attainment",
                 h="Home Ownership",
                 i="Annual Household Income",
                 t="TDI Quartile")
dfWide$sPch <- NA
for( ii in seq_along(sMapSepPch)) dfWide$sPch[ 
  fnNaToFalse( dfWide$shSep == sMapSepPch[ii] ) ] <- names(sMapSepPch)[ii]



#### create scatterplots #####################################

fnRep("create plots comparing additive model components for the two datasets (ggplot2 way)")

# create a more understandable name for sep level
ldfMap <- list(
   data.frame( short="reference",   long="reference")
  ,data.frame( short="obese",       long="obesity main effect")
  ,data.frame( short="sep",         long="SEP main effect")
  ,data.frame( short="interaction", long="RERI")
)
dfMap <- do.call( rbind, ldfMap )

# create a more understandable name for adiposity-sep level
dfWide$fComponent <- factor( fnMapShortToLong( dfMap, dfWide$component ), levels=dfMap$long )

vsuOutcome <- unique(dfWide$shOutcome)
vsXY3 <- c(x="sample.mean.prop.x",y="sample.mean.prop.y")
vsXY3 <- c(x="sample.mean.x",y="sample.mean.y")

sX <- vsXY3["x"]; sY <- vsXY3["y"]

lPlot <- list()
for( sOutcomeCurr in vsuOutcome ){
  dfWideCurr <- dfWide %>% filter( shOutcome == sOutcomeCurr )
  fnStr(sOutcomeCurr)
  
  vbxNa <- is.na(dfWideCurr[[sX]]) | is.na(dfWideCurr[[sY]])
  if(any(vbxNa)){
    #dfReportNa <- dfWideCurr[vbxNa,] %>% select(shOutcome,shSep, shAdiposityLevel, all_of(c(sX,sY)))
    dfReportNa <- dfWideCurr[vbxNa,c("shOutcome","shSep", "shAdiposityLevel",sX,sY)]
    dfReportNa <- dfReportNa %>% mutate( isNa.x=is.na(!!sym(sX)), isNa.y=is.na(!!sym(sY)) ) %>% 
      select( -all_of(c(sX,sY))) %>% distinct
    fnRep("missing regression results found")
    #print(dfReportNa)
    dfWideCurr <- dfWideCurr %>% filter(!vbxNa)
  }
  if(nrow(dfWideCurr)==0) next
  
  # get dataset labels
  sLabel.x <- paste( unique(dfWideCurr$sDataset.x) )
  sLabel.y <- paste( unique(dfWideCurr$sDataset.y) )
  
  # plot
  p <- ggplot( dfWideCurr, aes(x=!!sym(sX), y=!!sym(sY), colour = shAdiposityLevel, shape=shSep ) ) + geom_point()
  p <- p + coord_fixed(ratio = 1)
  p <- p + geom_hline( yintercept = 0 ) 
  p <- p + geom_vline( xintercept = 0 ) 
  p <- p + geom_abline( intercept = 0, slope = 1 ) 
  p <- p + facet_grid( cols=vars(fComponent) )
  p <- p + xlab(sLabel.x)
  p <- p + ylab(sLabel.y)
  p <- p + guides(col=guide_legend( title="Adiposity", position="top" ) )
  p <- p + guides(shape=guide_legend( title="SEP", position="bottom") )
  
  # collate
  lPlot[[sOutcomeCurr]] <- p
}



#### write plots to file ##############################################

fnRep("write plots to file")
for( sOutcomeCurr in names(lPlot)){
  fnRep(sOutcomeCurr)
  
  p <- lPlot[[sOutcomeCurr]]
  p <- p + plot_annotation( caption = sOutcomeCurr )
  
  # plot to file, various formats
  sPathPlotPrefix <- file.path( 
    sDirOutput, paste( "compareAdditiveModels", sDatasetLabel1, sDatasetLabel2, sOutcomeCurr, sep="_") )
  fnPlotToFileMultiFormat( p, sPathPlotPrefix, width=8, height=4 )
}



fnRep("completed successfully")
