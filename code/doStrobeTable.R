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




fnReadListOfCsvs <- function( 
    sDirOutput, sFileCsv, 
    vscRequiredOutcome=NULL, vscRequiredSep=NULL, vscRequiredAdiposityLevel=NULL )
{
  ldfCsv <- list()
  
  vscOutcome <- dir( sDirOutput )
  for( scOutcome in vscOutcome) {
    if( !is.null(vscRequiredOutcome) & ! scOutcome %in% vscRequiredOutcome ) next
    sPath <- file.path( sDirOutput,scOutcome )
    if( !dir.exists(sPath) ) next
    fnStr(scOutcome)
    vscSep <- dir( sPath )
    for( scSep in vscSep){
      if( !is.null(vscRequiredSep) & ! scSep %in% vscRequiredSep ) next
      
      sPath <- file.path( sDirOutput,scOutcome,scSep )
      if( !dir.exists(sPath) ) next
      fnStr(scSep)
      vscAdiposityLevel <- dir( sPath )
      for( scAdiposityLevel in vscAdiposityLevel){
        if( !is.null(vscRequiredAdiposityLevel) & ! scAdiposityLevel %in% vscRequiredAdiposityLevel ) next
        
        sPath <- file.path( sDirOutput,scOutcome,scSep,scAdiposityLevel )
        if( !dir.exists(sPath) ) next
        #fnStr(scAdiposityLevel)
        sPathCsv <- file.path( sPath, sFileCsv )
        if( file.exists(sPathCsv)){
          fnRep("read csv results from file -", sPathCsv )
          dfCsv <- read.csv(sPathCsv)
          dfCsv$sPath <- sPath
          sAnalysis <- paste(scOutcome,scSep,scAdiposityLevel)
          ldfCsv[[sAnalysis]] <- dfCsv
          
        } # end of current survival analysis
      } # end of for loop over adiposity
    } # end of for loop over sep
  } # end of for loop over outcome
  
  ldfCsv
}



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
suppressWarnings(library(tidyverse))

suppressWarnings(library(survminer)) # for ggcoxzph()
suppressWarnings(library(ggplot2))
suppressWarnings(library(gridExtra)) # for grid.arrange()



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
    #"regression_Male"
    "All/survival/adjusted"
  )
}
source(file.path(sDirCode,"utilityFunctions.R"))



fnRep("program arguments =", vsArg); 
# read arguments
aa <- 0
sDirRegressionRoot <- vsArg[ aa <- aa + 1 ]



sFileMapShortLong <- file.path( sDirData, "mapShortLong.csv")
fnRep("read mapping from file -", sFileMapShortLong)
dfMapShortLong <- read.csv( sFileMapShortLong )



sFileRegression <- "lRegression.rds"
sDirOutput <- sDirRegressionRoot



fnRep("read all csvs from file")
ldfCsv <- fnReadListOfCsvs( sDirOutput, sFileCsv="dfExclusionCount.csv" )



vscRename <- c( bPriorDisqualifier="bExclusion", 
                bUnderweight="bExclude_Underweight", bAdiposityNa="bExclude_adiposityNa",
                bSepNa="bExclude_SepNa", 
                bCovarNa="bExclude_CovarNa"
)



# specify exclusion criteria - this needs to match with exclusion counts created in doSurvivalAnalysis.R
vscCriterion <- c(
  "bPriorDisqualifier","bSelfReportNonCancer_Excl" # prior problematic alcohol behaviour
  ,"bPriorCondition","bSelfReportNonCancer", "bSelfReportDocDiagnosed" # prior disorder of interest
  ,"bDiagAndDateMismatch" # invalid HES data
  ,"bUnderweight"
  ,"bAdiposityNa"
  ,"bSepNa"
  ,"bCovarNa"
)

# extra exclusion criteria for diabetes and hypertension
vscCriterionOptional <- c("bSelfReportDocDiagnosed")



#### calc STROBE info from count of exclusion combos ############################

ldfStrobe <- list()
for( sAnalysis in names(ldfCsv)){
  fnRep("calc STROBE info for -", sAnalysis)
  
  dfExclusionCount <- ldfCsv[[sAnalysis]]
  
  # get human readable
  scOutcome <- unique(dfExclusionCount$scOutcome)
  if(length(scOutcome)!=1) stop("bad dfExclusionCount")
  shOutcome <- fnMapShortToLong( dfMapShortLong, scOutcome )
  
  # get human readable
  scAdiposityLevel <- unique(dfExclusionCount$scAdiposityLevel)
  if(length(scAdiposityLevel)!=1) stop("bad dfExclusionCount")
  shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, scAdiposityLevel )
  # get human readable
  scSep <- unique(dfExclusionCount$scSep)
  if(length(scSep)!=1) stop("bad dfExclusionCount")
  shSep <- fnMapShortToLong( dfMapShortLong, scSep )
  
  # drop outcome from column names
  colnames(dfExclusionCount) <- sub( scOutcome, "", colnames(dfExclusionCount))
  colnames(dfExclusionCount) <- sub( sub("earliestDiag_","",scOutcome), "", colnames(dfExclusionCount))
  colnames(dfExclusionCount) <- sub( shOutcome, "", colnames(dfExclusionCount))
  colnames(dfExclusionCount) <- sub( "_$", "", colnames(dfExclusionCount))
  
  # rename cols
  dfExclusionCount <- dfExclusionCount %>% rename( all_of(vscRename))
  
  # validate all exclusions are columns in exclusion count table
  vscExclusionNotFoundInCriterion <- 
    setdiff( colnames(dfExclusionCount), 
             c( vscCriterion, c("scOutcome","scAdiposityLevel","scSep","bDrop","n","sPath","proportion") ) )
  if( length(vscExclusionNotFoundInCriterion)) {
    fnStr(vscExclusionNotFoundInCriterion)
    stop("Exclusion(s) missing from exclusion count table")
  }
  
  dfStrobe <- dfExclusionCount %>% select( scOutcome,scAdiposityLevel,scSep) %>% distinct
  # add human readable
  dfStrobe$shOutcome <- shOutcome
  dfStrobe$shAdiposityLevel <- shAdiposityLevel
  dfStrobe$shSep <- shSep
  
  # starting count
  dfStrobe$n.pre_exclusions <- sum(dfExclusionCount$n)
  # iterate over exclusion criteria
  for( scCriterion in vscCriterion ){
    #fnStr(scCriterion)
    
    iDrop <- 0
    vbxDrop <- F
    if( scCriterion %in% colnames(dfExclusionCount) ){
      # get index on rows meeting criterion
      vbxDrop <- dfExclusionCount[[scCriterion]]
      # calc count meeting criterion 
      iDrop <- sum(dfExclusionCount$n[vbxDrop])
    } else {
      if( ! scCriterion %in% vscCriterionOptional ) stop( "missing criterion col - ", scCriterion )
    }

    # drop from the exclusion table, rows meeting criterion
    dfExclusionCount <- dfExclusionCount %>% filter( !vbxDrop )
    #print(dfExclusionCount)
    
    # calc count remaining 
    iKeep <- sum(dfExclusionCount$n)
    
    # record
    scKeep <- paste0( "n.after_", scCriterion)
    scDrop <- paste0( "n.drop_", scCriterion)
    dfStrobe[[scKeep]] <- iKeep
    dfStrobe[[scDrop]] <- iDrop
  }
  # final count
  dfStrobe$n.post_exclusions <- iKeep
  
  # collate
  ldfStrobe[[sAnalysis]] <- dfStrobe
}

#dfStrobeAgg <- do.call( rbind, ldfStrobe )
dfStrobeAgg <- NULL; for( sAnalysis in names(ldfStrobe)) dfStrobeAgg <- fnRowBindRobust( dfStrobeAgg, ldfStrobe[[sAnalysis]] )
fnStr(dfStrobeAgg)




# reorder cols
dfStrobeAgg <- dfStrobeAgg %>% select( shOutcome,shAdiposityLevel,shSep, 
                                       n.pre_exclusions, n.post_exclusions, 
                                       starts_with("n.after"), starts_with("n.drop"),
                                       everything()
)
rownames(dfStrobeAgg) <- NULL
dfStrobeAgg <- dfStrobeAgg %>% arrange( scAdiposityLevel, scSep, scOutcome)

sFileStrobe <- "dfStrobe.csv"
sPathStrobe <- file.path( sDirOutput, sFileStrobe )
fnRep("write STROBE diagram info to file -", sPathStrobe )
write.csv( dfStrobeAgg, file=sPathStrobe, row.names=F )




fnRep("completed successfully")
