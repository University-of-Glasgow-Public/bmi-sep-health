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
     "Male/implicated/survival/adjusted/survivalAnalyses.xlsx"
    ,"Female/implicated/survival/adjusted/survivalAnalyses.xlsx"
    ,"Male","Female"
    ,"Hazard Ratio","Hazard Ratio"
    ,"."
  )
  vsArg <- c(
    "All/implicated/survival/adjusted/survivalAnalyses.xlsx"
    ,"All/implicated/survival/unadjusted/survivalAnalyses.xlsx"
    ,"Adjusted","Unadjusted"
    ,"Hazard Ratio","Hazard Ratio"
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
sEstimand1 <- vsArg[ aa <- aa + 1 ]
sEstimand2 <- vsArg[ aa <- aa + 1 ]
sDirOutput <- vsArg[ aa <- aa + 1 ]



# validate program inputs
if(!file.exists(sPathRegression1)) stop( "not a file -", sPathRegression1)
if(!file.exists(sPathRegression2)) stop( "not a file -", sPathRegression2) 
if(!dir.exists(sDirOutput)) stop( "not a dir -", sDirOutput)



#### stratum HR ###################################

sWorksheetTidy <- "tidy"
vsPathResult <- c( sPathRegression1,sPathRegression2)
names(vsPathResult) <- c( sDatasetLabel1,sDatasetLabel2)
vsPathResult
ldfTidy <- list()
for( sPathResult in vsPathResult ){
  fnStr(sPathResult)
  
  fnRep("get dataset label")
  sDatasetLabel <- names(vsPathResult)[vsPathResult==sPathResult]
  
  if(!file.exists(sPathResult)) stop("expected file to exist -", sPathResult)
  
  fnRep("read spreadsheet -", sPathResult)
  wb <- wb_load(sPathResult)
  
  if( ! sWorksheetTidy %in% wb$get_sheet_names() ) stop("expected worksheet -", sWorksheetAdd )
  dfTidy <- wb$to_df( sheet=sWorksheetTidy)
  dfTidy$sDataset <- sDatasetLabel
  dfTmp <- dfTidy %>% 
    filter( regressor=="adiSep" & 
              adiLevelCoarse %in% c("first","last") & 
              sepLevelCoarse %in% c("first","last")
    ) #%>% 
  #select( shOutcome,shSep,shAdiposityLevel, HR,HR_CI_lo,HR_CI_hi)
  #fnStr(dfTmp)
  
  ldfTidy[[sPathResult]] <- dfTmp
}
#dfTidy <- do.call( rbind, dfTidy )
#fnStr(dfTidy)



#### join the two datasets #######################

fnRep("join the two datasets")
if(F){
  vsBy <- NULL
  for( sCol in colnames(ldfTidy[[1]])){
    vbx <- ldfTidy[[1]][[sCol]] == ldfTidy[[2]][[sCol]]
    if(all(vbx)) vsBy <- c( vsBy,sCol )
  }
  #vsBy
}
vsBy <- c("shOutcome","shSep","shAdiposityLevel","scSep","scOutcome","scAdiposityLevel",
          "adiLevelCoarse","sepLevelCoarse")
dfWide <- full_join( ldfTidy[[1]], ldfTidy[[2]], by=vsBy )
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

fnRep("create plots comparing HRs for the two datasets (ggplot2 way)")

vsuOutcome <- unique(dfWide$shOutcome)
vsXY1 <- c(x="HR.x",y="HR.y")

# create a more understandable name for adiposity level
ldfMap <- list(
   data.frame( short="first", long="normal adiposity")
  ,data.frame( short="last",  long="high adiposity")
)
dfMap <- do.call( rbind, ldfMap )
dfWide$adiLevelCoarse2 <- fnMapShortToLong( dfMap, dfWide$adiLevelCoarse )

# create a more understandable name for sep level
ldfMap <- list(
   data.frame( short="first", long="high SEP")
  ,data.frame( short="last",  long="low SEP")
)
dfMap <- do.call( rbind, ldfMap )

# create a more understandable name for adiposity-sep level
dfWide$sepLevelCoarse2 <- fnMapShortToLong( dfMap, dfWide$sepLevelCoarse )



dfWide$sAdiSepLevel <- with( dfWide, paste(adiLevelCoarse2,"-",sepLevelCoarse2))
fnTable(dfWide$sAdiSepLevel)
dfWide$fAdiSepLevel <- factor( dfWide$sAdiSepLevel, 
                               levels=c(
                                 "high adiposity - high SEP",
                                 "normal adiposity - low SEP",
                                 "high adiposity - low SEP"))

sX <- vsXY1["x"]; sY <- vsXY1["y"]
lPlot <- list()
for( sOutcomeCurr in vsuOutcome ){
  fnStr(sOutcomeCurr)
  dfWideCurr <- dfWide %>% filter( shOutcome == sOutcomeCurr )
  
  vbxNa <- is.na(dfWideCurr[[sX]]) | is.na(dfWideCurr[[sY]])
  if(any(vbxNa)){
    #dfReportNa <- dfWideCurr[vbxNa,] %>% select(shOutcome,shSep, shAdiposityLevel, all_of(c(sX,sY)))
    dfReportNa <- dfWideCurr[vbxNa,c("shOutcome","shSep", "shAdiposityLevel",sX,sY)]
    dfReportNa <- dfReportNa %>% mutate( isNa.x=is.na(!!sym(sX)), isNa.y=is.na(!!sym(sY)) ) %>% 
      select( -all_of(c(sX,sY))) %>% distinct
    fnRep("missing regression results found")
    print(dfReportNa)
    dfWideCurr <- dfWideCurr %>% filter(!vbxNa)
  }
  if(nrow(dfWideCurr)==0) next
  
  # get dataset labels
  sDatasetLabel.x <- unique(dfWideCurr$sDataset.x)
  if(length(sDatasetLabel.x)!=1) stop( "bad dataset label x -", sDatasetLabel.x )
  sDatasetLabel.y <- unique(dfWideCurr$sDataset.y)
  if(length(sDatasetLabel.y)!=1) stop( "bad dataset label y -", sDatasetLabel.y )
  
  # get axis labels
  sLabel.x <- paste( sDatasetLabel.x, sEstimand1 )
  sLabel.y <- paste( sDatasetLabel.y, sEstimand2 )
  
  # plot
  p <- ggplot( dfWideCurr, aes(x=!!sym(sX), y=!!sym(sY), colour = shAdiposityLevel, shape=shSep ) ) + geom_point()
  p <- p + scale_x_continuous(trans='log10')
  p <- p + scale_y_continuous(trans='log10')
  p <- p + coord_fixed(ratio = 1)
  p <- p + geom_hline( yintercept = 1 ) 
  p <- p + geom_vline( xintercept = 1 ) 
  p <- p + geom_abline( intercept = 0, slope = 1 ) 
  p <- p + facet_grid( cols=vars(fAdiSepLevel) )
  p <- p + xlab(sLabel.x)
  p <- p + ylab(sLabel.y)
  #p <- p + ggtitle(label=paste( sOutcomeCurr, "- Survival models") )
  p <- p + guides(col=guide_legend(title="Adiposity"))
  p <- p + guides(shape=guide_legend(title="SEP"))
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
    sDirOutput, paste( "compareStratumHRs", sDatasetLabel.x, sDatasetLabel.y, sOutcomeCurr, sep="_") )
  fnPlotToFileMultiFormat( p, sPathPlotPrefix, width=11, height=4 )
}



fnRep("completed successfully")
#### XXXX ###########################################



if(F){
  # do plots the old way
  
  sXLab <- unique(dfWide$sDataset.x)
  sXLab <- sXLab[!is.na(sXLab)]
  sYLab <- unique(dfWide$sDataset.y)
  sYLab <- sYLab[!is.na(sYLab)]
  sFilePlot <- paste0( paste("compareStratumHRs",sXLab,sYLab, sep="_"),".pdf")
  sPathPlot <- file.path( sDirOutput, sFilePlot )
  fnRep("write plot to file -",sPathPlot)
  pdf( file=sPathPlot, width=13, height=6)
  
  vsuOutcome <- unique(dfWide$shOutcome)
  dfuColour <- dfWide %>% select(shAdiposityLevel,sColour) %>% distinct
  dfuPch <- dfWide %>% select(shSep,sPch) %>% distinct
  vsXY1 <- c(x="HR.x",y="HR.y")
  par(mfrow=c(1,3))
  for( sOutcomeCurr in vsuOutcome ){
    
    sMain <- paste(sOutcomeCurr, "\nhigh adiposity, high SEP" )
    dfWideCurr <- dfWide %>% 
      filter( shOutcome == sOutcomeCurr ) %>% 
      filter( adiLevelCoarse == "last" & sepLevelCoarse == "first" )
    sX <- vsXY1["x"]; sY <- vsXY1["y"]
    vLim <- range(c(1,dfWideCurr[[sX]],dfWideCurr[[sY]]), na.rm=T)
    with( dfWideCurr, plot( x=dfWideCurr[[sX]], y=dfWideCurr[[sY]]
                            ,main=sMain, xlab=sXLab, ylab=sYLab, xlim=vLim, ylim=vLim
                            ,asp=1, col=sColour, pch=sPch, cex=1.5, log="xy" ))
    abline(h=1,v=1, col="grey"); abline(0,1, col="grey")
    legend("bottomleft", dfuColour$shAdiposityLevel, col=dfuColour$sColour, pch=21)
    legend("bottomright", dfuPch$shSep, pch=dfuPch$sPch )
    
    sMain <- paste(sOutcomeCurr, "\nlow adiposity, low SEP" )
    dfWideCurr <- dfWide %>% 
      filter( shOutcome == sOutcomeCurr ) %>% 
      filter( adiLevelCoarse == "first" & sepLevelCoarse == "last" )
    sX <- vsXY1["x"]; sY <- vsXY1["y"]
    vLim <- range(c(1,dfWideCurr[[sX]],dfWideCurr[[sY]]), na.rm=T)
    with( dfWideCurr, plot( x=dfWideCurr[[sX]], y=dfWideCurr[[sY]]
                            ,main=sMain, xlab=sXLab, ylab=sYLab, xlim=vLim, ylim=vLim
                            ,asp=1, col=sColour, pch=sPch, cex=1.5, log="xy" ))
    abline(h=1,v=1, col="grey"); abline(0,1, col="grey")
    
    sMain <- paste(sOutcomeCurr, "\nhigh adiposity, low SEP" )
    dfWideCurr <- dfWide %>% 
      filter( shOutcome == sOutcomeCurr ) %>% 
      filter( adiLevelCoarse == "last" & sepLevelCoarse == "last" )
    sX <- vsXY1["x"]; sY <- vsXY1["y"]
    vLim <- range(c(1,dfWideCurr[[sX]],dfWideCurr[[sY]]), na.rm=T)
    with( dfWideCurr, plot( x=dfWideCurr[[sX]], y=dfWideCurr[[sY]]
                            ,main=sMain, xlab=sXLab, ylab=sYLab, xlim=vLim, ylim=vLim
                            ,asp=1, col=sColour, pch=sPch, cex=1.5, log="xy" ))
    abline(h=1,v=1, col="grey"); abline(0,1, col="grey")
  }
  dev.off()
}