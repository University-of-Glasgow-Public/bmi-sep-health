#!/usr/bin/env Rscript

rm(list=ls())

# set how warnings are handled
myOption_warn <- 0 # 2+ promotes warnings to errors
options( warn=myOption_warn )

# set how errors are handled
myOption_error <- recover
myOption_error <- NULL
options( error=myOption_error)

options(stringsAsFactors = FALSE) # hurray!!!




fnGetMatchingFieldNames <- function( viFieldId, iInstance=0 )
{
  vbx.instance0 <- with( dfUkbMeta, instance %in% iInstance & !is.na(instance) )
  vbxCol_Match <- dfUkbMeta$field.showcase %in% viFieldId & vbx.instance0
  if(any(is.na(vbxCol_Match))) stop("bug")
  vscMatch <- dfUkbMeta$col.name[vbxCol_Match]
  
  # report
  fnRep("viFieldId = ")
  print(viFieldId)
  
  fnRep("dfUkbMeta =")
  dfMetaTmp <- dfUkbMeta[vbxCol_Match,]
  if(nrow(dfMetaTmp)<10) print(dfMetaTmp) else str(dfMetaTmp)
  
  fnRep("dfDataDict =")
  dfDataDictTmp <- dfDataDict %>% filter( FieldID %in% dfUkbMeta$field.showcase[vbxCol_Match] )
  print(dfDataDictTmp)
  
  fnRep("dfDataCoding =")
  dfDataCodingTmp <- dfDataCoding %>% filter( Coding %in% dfDataDictTmp$Coding)
  if(nrow(dfDataCodingTmp)<20) print( dfDataCodingTmp ) else str(dfDataCodingTmp)
  
  vscMatch
}



fnGetDiagnosisAndDateAsMatrices <- function(dfData, vscDiagnosis, vscDate, bValidateMatchInstance=T )
{
  # validate matching lengths of field vectors
  if(length(vscDiagnosis) != length(vscDate)) stop("incompatible inputs, vectors not the same length")
  
  # validate the field vectors match
  if(bValidateMatchInstance) if( ! fnSameInstanceArray( vscDiagnosis, vscDate ) ) stop("incompatible col name vectors") # validate
  
  fnRep("get diagnosis codes")
  msDiag <- as.matrix(dfData[,vscDiagnosis])
  rownames(msDiag) <- dfData$eid
  #fnStr(msDiag) # matrix of string
  
  fnRep("get diagnosis dates (as days since epoch start)")
  #miDate <- as.matrix(dfData[,vscDate]) # very slow
  #rownames(miDate) <- dfData$eid
  miDate <- fnInitMatrix( dfData[[scPersonId]], vscDate )
  for( sCol in  colnames(miDate)) miDate[,sCol] <- dfData[[sCol]]
  #fnStr(miDate) # matrix of integer (days since epoch start)
  
  mbMatch <- is.na(msDiag)==is.na(miDate)
  if(F){ # this used to investigate mismatch between diagnoses and dates
    # sometimes there is no date for a diagnosis and maybe vice versa
    vbxR <- apply( !mbMatch, 1, any)
    vbxC <- apply( !mbMatch, 2, any)
    fnRep( "number of mismatches between diag and date =", sum(as.vector(!mbMatch)) )
    fnRep( "number of rows with a mismatch =",sum(vbxR))
    fnRep( "number of cols with a mismatch =",sum(vbxC))
    #mbMatch[vbxR,vbxC]
    #msDiag[vbxR,vbxC]
    #miDate[vbxR,vbxC]
  }
  # now we exclude rows where there is a mismatch
  if(F){  
    fnRep( "where mismatch, set date and diag to NA")
    msDiag[!mbMatch] <- NA
    miDate[!mbMatch] <- NA
  }
  
  list(diag=msDiag, diagDate=miDate, mbMatch=mbMatch )
}



# returns a vector of earliest date with a matching diagnosis
# inputs
# lmDiagAndDate - list of matrices diag, date
# sreDiag - matching diagnosis regular expression
#
fnGetEarliestDateMatchingDiagnosis <- function( lmDiagAndDate, sreDiag )
{
  require(lubridate) # for lubridate::origin
  msDiag <- lmDiagAndDate$diag
  miDate <- lmDiagAndDate$diagDate
  
  # find affected
  sreDiag <- paste0( "^ *(", sreDiag, ") *$") # allow leading trailing spaces
  fnRep("find diagnoses matching -", sreDiag)
  mbAffected <- apply( msDiag, 2, function(x) grepl(sreDiag, x ) )
  #fnStr(mbAffected)
  
  fnRep("counts for matching diagnoses are -")
  print(sort(fnTable(msDiag[mbAffected]),decr=T))
  
  # find per person, the date of earliest matching diagnoses
  miDateAffected <- miDate
  miDateAffected[!mbAffected] <- NA
  viEarliest <- rep( NA, nrow(miDateAffected) )
  vbAffected <- apply( mbAffected, 1, any, na.rm=T)
  if(any(vbAffected,na.rm=T)) {
    viEarliest[vbAffected] <- 
      suppressWarnings( apply( miDateAffected[vbAffected,], 1, min, na.rm=T ) 
                        ) # suppress warning that there is no date for a diagnosis
    # if no date for diagnosis then above returned inf
    viEarliest[ is.infinite(viEarliest) ] <- NA
    #vix <- which(is.infinite(viEarliest))
    #miDateAffected[vix,]
    #mbAffected[vix,]
    #msDiag[vix,]
    #dfData[vix,vscDate]
    #miDateAffected[vix,]
  }
  # convert to Date class
  vAffectedEarliest <- as.Date( viEarliest, lubridate::origin )
  
  vAffectedEarliest
}



# used to check two string vectors are matching
fnSameInstanceArray <- function( vscDiagnosis_Icd10, vscDiagnosisDate_Icd10 )
{
  # validate compatible
  msParse1 <- fnParseStringVector( vscDiagnosis_Icd10, "_")
  vix <- (ncol(msParse1)-1):ncol(msParse1)
  if(any(vix<1)) stop("problem")
  msParse1 <- msParse1[,vix]
  
  msParse2 <- fnParseStringVector( vscDiagnosisDate_Icd10, "_")
  vix <- (ncol(msParse2)-1):ncol(msParse2)
  if(any(vix<1)) stop("problem")
  msParse2 <- msParse2[,vix]
  
  if( any(dim(msParse1)!=dim(msParse2))) return(FALSE)
  
  all(msParse1==msParse2)
}



fnGetFamilyHistory <- function( dfData, vscFamilyHistory, sreDontKnow, sreDiag )
{
  fnRep("get family history")
  msDiag <- as.matrix(dfData[,vscFamilyHistory])
  fnStr(msDiag) # matrix of string
  
  # find rows where the subject says they dont know
  mbNa <- apply( msDiag, 2, function(x) grepl(sreDontKnow, x ) )
  fnRep("dont know counts are -")
  print(sort(fnTable(msDiag[mbNa])))
  vNofNa <- apply( mbNa, 1, sum, na.rm=T)
  vbNa <- vNofNa > 0
  
  # find affected
  sreDiag <- paste0( "^ *(", sreDiag, ") *$") # allow leading trailing spaces
  fnRep("find diagnoses matching -", sreDiag)
  mbAffected <- apply( msDiag, 2, function(x) grepl(sreDiag, x ) )
  fnStr(mbAffected)
  fnRep("counts for affected are -")
  print(sort(fnTable(msDiag[mbAffected])))
  vNofAffected <- apply( mbAffected, 1, sum, na.rm=T)
  (fnTable(vNofAffected))
  vbAffected <- vNofAffected > 0
  
  # adjust for the dont knows
  vbAffected[ vbNa ] <- NA
  (fnTable(vbAffected))
  
  vbAffected
}



fnGetMappingFromFile <- function( sFileMapEthnicity )
{
  dfMapEthnicity1 <- read.csv(sFileMapEthnicity)
  # rename colnames in case colnames are altered, e.g. header converts ' ' to '.'
  colnames(dfMapEthnicity1) <- read.csv(sFileMapEthnicity,header=F, nrows =1)[1,]
  
  dfMapEthnicity1 <- dfMapEthnicity1 %>% dplyr::select(-c(Freq,sum)) %>% filter( dfMapEthnicity1[,1]!="All")
  rownames(dfMapEthnicity1) <- dfMapEthnicity1[,1]
  mMap <- as.matrix(dfMapEthnicity1[,-1])
  mbMap <- mMap==1
  mbMap[is.na(mbMap)] <- F
  if(!all(apply(mbMap,1,sum)==1)) stop("expected each row mapped to one column") # validate
  # convert to map pairings
  vsOut <- apply( mbMap, 1, function(x) colnames(mbMap)[x] )
  dfMap <- data.frame( input=dfMapEthnicity1[,1], output=vsOut )
  dfMap
}




fnPlotCmfEventDate <- function( dfDeath2, scEventDate )
{
  sFilePlot <- paste0("cmfDate_",scEventDate,".pdf")
  pdf( file=sFilePlot, width=12, height=8)
  fnRep("plot CMF for event date to file -", sFilePlot )
  
  scDecimalDate <- paste0(scEventDate,".decimal")
  dfDeath2[[scDecimalDate]] <- decimal_date(dfDeath2[[scEventDate]])
  vRangeDate <- range(dfDeath2[[scDecimalDate]],na.rm=T)
  
  # all of UK
  fnPlotEmpiricalCmf( dfDeath2[[scDecimalDate]], pch=".", sX=scEventDate, xlim=vRangeDate )
  abline(v=seq(1950,2050,by=1/12), col="grey", lty="dotted")
  abline(v=seq(1950,2050,by=1/4), col="grey", lty="dashed")
  abline(v=seq(1950,2050), col="grey")
  abline(v=seq(1950,2050,by=5))
  
  # per country
  par(mfrow=c(1,1))
  for( sCountry in sort(unique(dfDeath2$country)) ){
    fnStr(sCountry)
    sX <- paste( scEventDate, paste0("(",sCountry,")") ) 
    fnPlotEmpiricalCmf( (dfDeath2 %>% filter(country==sCountry))[[scDecimalDate]], pch=".", sX=sX, xlim=vRangeDate )
    abline(v=seq(1950,2050,by=1/12), col="grey", lty="dotted")
    abline(v=seq(1950,2050,by=1/4), col="grey", lty="dashed")
    abline(v=seq(1950,2050), col="grey")
    abline(v=seq(1950,2050,by=5))
  }
  
  # per city
  par(mfrow=c(1,2))
  for( sCentre in sort(unique(dfDeath2$assessmentCentre)) ){
    fnStr(sCentre)
    sX <- paste( scEventDate, paste0("(",sCentre,")") ) 
    fnPlotEmpiricalCmf( (dfDeath2 %>% filter(assessmentCentre==sCentre))[[scDecimalDate]], pch=".", sX=sX, xlim=vRangeDate )
    abline(v=seq(1950,2050,by=1/12), col="grey", lty="dotted")
    abline(v=seq(1950,2050,by=1/4), col="grey", lty="dashed")
    abline(v=seq(1950,2050), col="grey")
    abline(v=seq(1950,2050,by=5))
  }
  dev.off()
}



fnAddSurvivalRegressandToDerived <- function( dfUkbData, dfDerived, scEventDate, dfRightCensoringDate )
{
  fnRep("find time from baseline until event")
  dfDerived <- left_join( dfUkbData[,c(scPersonId, scAttendDate)], dfDerived )
  
  if(!all(dfRightCensoringDate$scEventDate==scEventDate)) stop("clash between inputs - scEventDate, dfRightCensoringDate")
  dfRightCensoringDate$scEventDate <- NULL # need to drop col for following left_join
  # add right censoring date
  scRightCensoringDate <- paste0( "rightCensoringDate_", scEventDate)
  sRename <- "rightCensoringDate"; names(sRename) <- scRightCensoringDate
  dfDerived[[scRightCensoringDate]] <- NULL
  dfDerived <- left_join( dfDerived, dfRightCensoringDate %>% rename( all_of(sRename)) )
  
  # find end of followup date (earliest of these date fields)
  scEndOfFollowupDate <- paste0("endOfFollowup_",scEventDate)
  dfDerived[[scEndOfFollowupDate]] <- NULL
  dfDerived[[scEndOfFollowupDate]] <- NA
  vscEndOfFollowupDateInput <- c( "date_of_death", scEventDate, scRightCensoringDate )
  for( sCol in vscEndOfFollowupDateInput ) dfDerived[[scEndOfFollowupDate]] <- pmin( dfDerived[[scEndOfFollowupDate]], dfDerived[[sCol]], na.rm=T )
  dfDerived[[scEndOfFollowupDate]] <- as.Date(dfDerived[[scEndOfFollowupDate]])
  #vbx <- fnNaToTrue( dfDerived[[scEndOfFollowupDate]] < dfDerived[[scAttendDate]] )
  #fnTable(vbx)
  #dfDerived[vbx,scEndOfFollowupDate] <- NA
  
  # calc days survival
  scSurvivalUntilEvent <- paste0("iDaysTo_",scEventDate)
  dfDerived[[scSurvivalUntilEvent]] <- NULL
  dfDerived[[scSurvivalUntilEvent]] <- dfDerived[[scEndOfFollowupDate]] - dfDerived[[scAttendDate]]
  
  # calc event indicator
  scEventInt <- paste0("iEvent_",scEventDate)
  dfDerived[[scEventInt]] <- NULL
  dfDerived[[scEventInt]] <- ifelse( fnNaToFalse(
    dfDerived[[scEventDate]] <= dfDerived[[scEndOfFollowupDate]] &
      dfDerived[[scEventDate]] > dfDerived[[scAttendDate]] ), 
    1,0
  )
  fnTable(dfDerived[[scEventInt]])
  
  fnRep("report")
  vscTmp <- c(scAttendDate,fnGetMatchingStrings( colnames(dfDerived), scEventDate))
  dfTmp <- dfDerived %>% 
    group_by( !!sym(c(scEventInt))) %>% summarise(n=n()) %>% as.data.frame
  print(dfTmp)
  dfTmp$n <- NULL
  if(nrow(dfTmp)) for( rr in 1:nrow(dfTmp)){
    print(dfTmp[rr,])
    vbx <- T; for(sCol in colnames(dfTmp)) {
      vbxCurr <- ( dfDerived[[sCol]] == dfTmp[rr,sCol] | (is.na(dfDerived[[sCol]]) & is.na(dfTmp[rr,sCol])) )
      vbxCurr[is.na(vbxCurr)] <- F
      vbx <- vbx & vbxCurr
    }
    print(head(dfDerived[vbx, vscTmp]))
    #print(dfDerived[vbx, vscTmp] %>% fnSS)
    cat("\n")
  }
  
  dfDerived
}



fnDiscardZeroFreqLevelsFromFactor <- function( vData, bOrdered )
{
  tbl <- table( vData, useNA='if' )
  vsLevel <- levels(vData)
  vsLevel <- vsLevel[ vsLevel %in% names(tbl)[tbl!=0] ]
  vData <- factor( vData, levels=vsLevel, ordered=bOrdered)
  vData
}



# creates an ordinal variable by coarsening a numeric variable
fnMapNumericToOrdinal <- function( vNumeric, vThrOrdinal, vsLevel )
{
  # verify
  if(length(vThrOrdinal)!=length(vsLevel)) { stop("inputs of different lengths - vThrOrdinal, vsLevel") }
  if( any( sort(vThrOrdinal)!=vThrOrdinal ) ) stop("sort your thresholds in ascending order")
  
  #assign level according to numeric value
  vOrdinal <- rep( NA, length(vNumeric) )
  for( ii in rev(seq_along(vThrOrdinal))){
    vOrdinal[ vNumeric >= vThrOrdinal[ii] & is.na(vOrdinal) ] <- vsLevel[ii]
  }

  # convert to ordinal
  vOrdinal <- ordered( vOrdinal, levels=vsLevel )
  
  vOrdinal
}




fnCreateCategoricalAdiposity <- function( dfAdiposity, scAdiposityLevel, scAdiposity, vProb, vsAdiposityLevel )
{
  # find cut-offs overall
  #quantile( dfAdiposity[[scAdiposity]], probs=vProb, na.rm=T )
  # find cut-offs per stratum
  vsuSex <- levels(dfAdiposity[[scSex]])
  dfQuantile <- sapply( vsuSex, function(sSexCurr) quantile( (dfAdiposity %>% filter(!!sym(scSex)==sSexCurr))[[scAdiposity]], probs=vProb, na.rm=T ) )
  dfQuantile <- as.data.frame(dfQuantile)
  
  # calc categorical levels
  dfAdiposity[[scAdiposityLevel]] <- NA
  for(sSexCurr in colnames(dfQuantile) ){
    vbx <- fnNaToFalse( dfAdiposity[[scSex]] == sSexCurr )
    vAdiposityThrCurr <- dfQuantile[[sSexCurr]]
    vTmp <- fnMapNumericToOrdinal( dfAdiposity[vbx,scAdiposity], vAdiposityThrCurr, vsAdiposityLevel )
    # comes back as a factor, but can't assemble factors piecemeal like this
    dfAdiposity[vbx,scAdiposityLevel] <- as.character(vTmp)
  }
  # convert to ordinal
  dfAdiposity[[scAdiposityLevel]] <- ordered( dfAdiposity[[scAdiposityLevel]], levels=vsAdiposityLevel )
  
  # report proportion per strata
  fnTable(dfAdiposity[[scAdiposityLevel]]) %>% print
  fnPercentage(fnTable(dfAdiposity[[scAdiposityLevel]])) %>% print
  # report proportion per strata by sex
  dfTmp <- dfAdiposity %>% group_by( !!!syms(c(scSex,scAdiposityLevel)) ) %>% summarise( n=n())
  dfTmp2 <- dfAdiposity %>% group_by( !!!syms(c(scSex)) ) %>% summarise( n.sex.sum=n())
  dfTmp <- left_join(dfTmp,dfTmp2)
  dfTmp$percentage <- 100*with( dfTmp, n/n.sex.sum )
  dfTmp %>% arrange( !!!syms(c(scSex,scAdiposityLevel))) %>% print
  
  # notate cut-offs details
  dfQuantile$quantile <- vProb
  dfQuantile$level <- vsAdiposityLevel
  dfQuantile$sourceVariable <- scAdiposity
  dfQuantile$categorical <- scAdiposityLevel
  dfQuantile <- dfQuantile %>% select( all_of( rev(colnames(dfQuantile))))
  
  # write cut-offs to file
  sFileAdiposityLevel <- paste("adiposityCutOffs",scAdiposityLevel,"csv", sep=".")
  sPathAdiposityLevel <- file.path( ".",sFileAdiposityLevel)
  fnRep("write cut-offs to file -", sPathAdiposityLevel)
  write.csv(dfQuantile,file=sPathAdiposityLevel,row.names=F)
  
  dfAdiposity
}



# record a base (old style) plot into a ggplot
# this was done for the cmf of a date
# see - https://cran.r-project.org/web/packages/ggplotify/vignettes/ggplotify.html
fnDateCmfPlotToGgplot <- function( dfDeath2, scEventDate )
{
  sCountryCurr <- unique( dfDeath2$country)
  # validate
  if(length(sCountryCurr)!=1) stop("expected a single country")
  
  sFilePlot <- paste0( paste("cmfDate",scEventDate,sCountryCurr,sep="_"),".pdf")
  pdf( file=sFilePlot, width=11, height=4 )
  fnRep("plot CMF for event date to file -", sFilePlot )
  dev.control(displaylist = "enable")
  
  scDecimalDate <- paste0(scEventDate,".decimal")
  dfDeath2[[scDecimalDate]] <- decimal_date(dfDeath2[[scEventDate]])
  vRangeDate <- range(dfDeath2[[scDecimalDate]],na.rm=T)
  
  # per country
  par(mfrow=c(1,1))
  sX <- paste( scEventDate, paste0("(",sCountryCurr,")") ) 
  fnPlotEmpiricalCmf( dfDeath2[[scDecimalDate]], 
                      pch=".", sX=sX, xlim=vRangeDate )
  abline(v=seq(1950,2050,by=1/12), col="grey", lty="dotted")
  abline(v=seq(1950,2050,by=1/4), col="grey", lty="dashed")
  abline(v=seq(1950,2050), col="grey")
  abline(v=seq(1950,2050,by=5))
  
  recording <- recordPlot()
  dev.off()
  ppp <- as.ggplot(recording)
  
  ppp
}



#### MMMM #########################################################################################################################
suppressWarnings(library(lubridate)) # for lubridate::origin and values of type Date
suppressWarnings(library(tidyverse))
suppressWarnings(library(data.table))
suppressWarnings(library(GGally) ) # for pairwise plot ggpairs()
suppressWarnings(library(haven) ) # for read_dta() for reading .dta file, for reading in TDI
suppressWarnings(library(ggplot2))
suppressWarnings(library(ggplotify)) # for recording base (old style) plot into ggplot



bCmdLine <- !interactive()
if( bCmdLine ) {
  sDirProject <- ".."
  
  vsArg <- commandArgs(TRUE)
  vsArgFull <- commandArgs(FALSE)
  
  options(width=170)
  options( warn=2)
  options( error=NULL) # error can't be set to recover when run from cmd line
  
} else {
  cat("WARNING: INPUTS ARE HARD CODED !!!!!!!!!\n", file=stderr() )
  
  sDirProject <- "Z:/Projects/Biobank Work Study S00101/Desmond/BmiSesHealth/BmiSepHealth"
  
  options(width=170)
  
  sWD <- file.path(sDirProject,"analyses")
  setwd(sWD)
  if( getwd() != sWD ) stop("Couldn't change working directory")
  
  vsArg <- c(
    "../auxiliary/Conditions.csv"
  )
}
sDirAuxiliary <- file.path( sDirProject, "auxiliary")
sDirCode <- file.path( sDirProject, "code")
sDirAnalyses <- file.path( sDirProject, "analyses")

source(file.path(sDirCode,"utilityFunctions.R"))



# report program arguments
if( bCmdLine ) {
  fnRep("program arguments =", vsArgFull)
} else {
  fnRep("interactive session")
  fnRep("program arguments =", vsArg)
}
fnRep("sessionInfo() ="); sessionInfo(); cat("\n")

aa <- 0
sFileConditionIcdCode <- vsArg[ aa <- aa + 1]



# UKB source dataset files
#XXXX DC>> this more recent version of the dataset lacks some fields including assessment centre 54
#sFileData <- "z:/Projects/Biobank Work Study S00101/Data/UKBProject71392/Download677965/ukb677965.tab.ukbtools.data.rds"
#sFileMeta <- "z:/Projects/Biobank Work Study S00101/Data/UKBProject71392/Download677965/ukb677965.tab.ukbtools.meta.rds"
sFileIn <- "z:/Projects/Biobank Work Study S00101/Data/UKBProject71392/Download671813/ukb671813.tab.ukbtools.rds"

# XXXX DC>> rebuild this data dict file
sFileDataDict <- "Data_Dictionary_Showcase.fixed.csv" # in this fixed file \" has been replaced by '

# XXXX DC>> rebuild this codings file
sFileDataCoding <- "Codings.fixed.csv"
#sFileMapAssessmentCentreId <- file.path(sDirAuxiliary,"mapAssessmentCentreId.csv")

# directory containing downloaded UKB files relating to HES
sDirDownloadedUkb <- "z:/Projects/Biobank Work Study S00101/Data/UKBProject71392/Downloaded_files"



fnRep("read mapping from conditions to regular expressions for icd codes, from file -", sFileConditionIcdCode)
dfConditionIcdCode <- read.csv(sFileConditionIcdCode, comment.char = "#")
#dfConditionIcdCode <- dfConditionIcdCode %>% filter(bKeep)
if(!nrow(dfConditionIcdCode)) stop("bad file - ", sFileConditionIcdCode)
fnStr(dfConditionIcdCode)
msParse <- fnParseStringVector(dfConditionIcdCode$condition_long, " |\\-")
vsParse <- as.vector(msParse)
substr(vsParse,1,1) <- toupper(substr(vsParse,1,1))
msParse <- matrix( vsParse, ncol=ncol(msParse) )
dfConditionIcdCode$condition_short <- apply(msParse,1, function(x) paste(x[!is.na(x)],collapse="") )
dfConditionIcdCode <- dfConditionIcdCode %>% select( condition_long, condition_short, everything())
fnStr(dfConditionIcdCode)




# read data dictionary from file
sPathDataDict <- file.path( sDirAuxiliary, sFileDataDict )
fnRep("read data dictionary from file -", sPathDataDict)
dfDataDict <- read.csv(sPathDataDict)
# validate - FieldID column is unique - if misread, e.g. due to \" then got multiple FieldId=""
if(sum( duplicated(dfDataDict$FieldID))) stop("found duplicated FieldID")
fnStr(dfDataDict)
fnSS(dfDataDict) # unique values in cols - FieldID, Link




# read data codings from file
sPathDataCoding <- file.path( sDirAuxiliary, sFileDataCoding )
fnRep("read data codings from file -", sPathDataCoding)
dfDataCoding <- read.csv(sPathDataCoding)
fnStr(dfDataCoding)
fnSS(dfDataCoding) # checked number of rows matches number of file lines (wc -l)
# column dfDataCoding$Coding <==> dfDataDict$Coding



fnRep("read withdrawn participants")
sDirWithdrawn <- "z:/Projects/Biobank Work Study S00101/Data/UKBProject71392/WithdrawnParticipants"
vsPathWithdrawn <- dir( path=sDirWithdrawn, pattern="^.*\\.csv$", full.names=T )
ldfWithdrawn <- list()
for( sPathWithdrawn in vsPathWithdrawn ){
  fnRep("read withdrawn participants from file -", sPathWithdrawn )
  ldfWithdrawn[[sPathWithdrawn]] <- read.csv(sPathWithdrawn, header=F)
}
dfWithdrawn <- do.call( rbind, ldfWithdrawn )
vsWithdrawnPersonId <- dfWithdrawn[[1]]
fnRep("remove duplicates")
vbxDuplicated <- duplicated(vsWithdrawnPersonId)
vsWithdrawnPersonId <- vsWithdrawnPersonId[!vbxDuplicated]
fnStr(vsWithdrawnPersonId)



fnRep("create map of assessment centre name and id" )
dfMapAssessmentCentreId <- dfDataCoding %>% filter(Coding==10)
dfMapAssessmentCentreId <- dfMapAssessmentCentreId[,-1]
colnames(dfMapAssessmentCentreId) <- c("uk_biobank_assessment_centre_f54_0_0","assessmentCentre")
# specify country
dfMapAssessmentCentreId$country <- "England"
dfMapAssessmentCentreId$country[ dfMapAssessmentCentreId$assessmentCentre %in% c("Cardiff","Swansea","Wrexham")] <- "Wales"
dfMapAssessmentCentreId$country[ dfMapAssessmentCentreId$assessmentCentre %in% c("Glasgow","Edinburgh")] <- "Scotland"
fnStr(dfMapAssessmentCentreId)




# specify some important column names
scPersonId <- "eid"
scSex <- "sex_f31_0_0"
scAssessmentCentre <- "uk_biobank_assessment_centre_f54_0_0"
scAttendDate <- "date_of_attending_assessment_centre_f53_0_0"
scAge <- "age_when_attended_assessment_centre_f21003_0_0"
scTdi <- "townsend_deprivation_index_22189_0_0"
vscBasicInfo <- c(scPersonId,scSex,scAge,scAssessmentCentre,scAttendDate)



#### baseline data #############################################################

sFileMeta <- "dfMeta.baseline.rds"
sFileData <- "dfData.baseline.rds"
sPathMeta <- file.path( sDirAnalyses, sFileMeta ) 
sPathData <- file.path( sDirAnalyses, sFileData ) 
vsPathBaseline <- c(sPathMeta,sPathData)

if(all(file.exists( vsPathBaseline ))){
  #### read baseline data  
  fnRep("read baseline metadata from file -", sPathMeta )
  dfUkbMeta <- readRDS( file=sPathMeta )
  fnRep("read baseline data to file -", sPathData )
  dfUkbData <- readRDS( file=sPathData ) # 12 mins
  
} else {
  #### create and save baseline data  

  if(F){
    # read the more recent version of UKB dataset
    fnRep("read UKB meta data from file -", sFileMeta )
    dfUkbMeta <- readRDS( sFileMeta )
    fnStr(dfUkbMeta)
    
    fnRep("read UKB data from file -", sFileData )
    dfUkbData <- readRDS( sFileData )
    date() # 10 mins
    fnStr(dim(dfUkbData))
  }
  
  fnRep("read UKB dataset from file -", sFileIn )
  lUkb <- readRDS( sFileIn )
  date() # 20 mins
  names(lUkb)
  dfUkbData <- lUkb$dfUkbData
  dfUkbMeta <- lUkb$dfUkbMeta
  dim(dfUkbMeta)
  dim(dfUkbData)
  # don't want two copies of everything so delete original
  rm("lUkb"); gc()

  
  
  #### check my dataset and Rona's Dataset match ########################################
  if(F){
    fnRep("read Rona Strawbridge 5% dataset")
    sDirDataRona <- "J:/HW/GPPC/Research/UKBProjects/UKB projects, data and publications/Application 71392 Strawbridge/Data"
    sFileUkbData5pc <- "71392_baseline_Feb24_5percentSample.dta"
    sPathUkbData5pc <- file.path( sDirDataRona, sFileUkbData5pc )
    fnRep("read 5% data file from -", sPathUkbData5pc )
    dfUkbData5pc <- NA; dfUkbData5pc <- read_dta( sPathUkbData5pc ) # 7 mins
    date()
    str(colnames(dfUkbData5pc))
    
    # show candidate columns of 5% dataset
    vscAttr5pc <- c(
      "n_eid"
      ,"n_31_0_0"
      ,"n_21000_0_0"
      ,"n_21003_0_0"
      ,"n_54_0_0"
    )
    head(dfUkbData5pc[,vscAttr5pc])
    
    # show candidate columns of my dataset
    vscAttr <- c(
      "eid"
      ,"sex_f31_0_0"
      ,"ethnic_background_f21000_0_0"
      ,"age_when_attended_assessment_centre_f21003_0_0"
      ,"uk_biobank_assessment_centre_f54_0_0"
    )
    head(dfUkbData[,vscAttr])
    
    
    fnRep("select random sample of person id")
    vPersonIdSample <- (dfUkbData5pc %>% slice_sample(n=15))$n_eid
    fnStr(vPersonIdSample)
    
    fnRep("compare 5% dataset to my dataset for person id sample")
    # the following two reports should contain the same values for each persons, 
    # only differences being whether factor value or integer reported
    dfSample5pc <- dfUkbData5pc %>% filter( n_eid %in% vPersonIdSample ) %>% select( all_of(vscAttr5pc)) %>% arrange(n_eid)
    dfSample <- dfUkbData %>% filter( eid %in% vPersonIdSample ) %>% select( all_of(vscAttr)) %>% arrange(eid)
    dfSample5pc
    dfSample
    if(!all(dfSample$age_when_attended_assessment_centre_f21003_0_0 == dfSample5pc$n_21003_0_0)) stop("expected identical")
    if(!all(dfSample$uk_biobank_assessment_centre_f54_0_0 == dfSample5pc$n_54_0_0)) stop("expected identical")
  }
  
  
  
  #### drop withdrawn participants #################################################
  fnRep("drop withdrawn participants")
  fnStr(vsWithdrawnPersonId)
  vbxWithdrawn <- dfUkbData[[scPersonId]] %in% vsWithdrawnPersonId
  fnStr(sum(vbxWithdrawn))
  fnStr(dim(dfUkbData))
  dfUkbData <- dfUkbData[!vbxWithdrawn,]
  fnStr(dim(dfUkbData))
  
  
  
  #### read and process metadata ################################################## 
  
  # calc field instance and array numbers
  msParse <- fnParseStringVector(dfUkbMeta$field.tab, "\\.")
  fnSS(msParse)
  # validate
  if(ncol(msParse)!=4) stop("expected 4 parts")
  if(!all(msParse[,1]=="f")) stop("expected first part = f")
  
  # calc field
  dfUkbMeta$iFieldId <- suppressWarnings( as.integer(dfUkbMeta$field.showcase) ) # suppressed warning - NAs introduced
  #validate
  if( !is.na(dfUkbMeta$iFieldId[1])) stop("unexpected field.showcase")
  if( any(is.na(dfUkbMeta$iFieldId[-1]))) stop("unexpected field.showcase")
  
  # calc instance (visit to UKB)
  dfUkbMeta$instance <- as.integer(msParse[,3])
  #validate
  if(!all(with(dfUkbMeta, is.na(instance)==is.na(msParse[,3])))) stop("expected instances to all be integers")
  
  # calc array (multiple answers to question)
  dfUkbMeta$array <- as.integer(msParse[,4])
  #validate
  if(!all(with(dfUkbMeta, is.na(array)==is.na(msParse[,4])))) stop("expected array to all be integers")
  
  # link field coding onto dfUkbMeta
  dfUkbMeta <- left_join( dfUkbMeta, dfDataDict %>% dplyr::select( FieldID, Coding ) %>% rename( iFieldId=FieldID) )
  fnStr(dfUkbMeta)
  fnSS(dfUkbMeta)
  
  
  
  # validate they match
  if( nrow(dfUkbMeta)!=ncol(dfUkbData)) stop( "dfUkbData and dfUkbMeta are mismatched in size")
  if(!all(dfUkbMeta$col.name==colnames(dfUkbData))) stop( "dfUkbData and dfUkbMeta are mismatched")
  


  #### get TDI #################################################################
  
  fnRep("get Townsend deprivation index from .dta file")
  sPathTdi <- file.path( sDirDownloadedUkb, "townsend.dta" )
  dfTdi <- NA; dfTdi <- read_dta( sPathTdi )
  dfTdi <- dfTdi %>% rename( eid=n_eid)
  dfTdi <- dfTdi %>% rename( townsend_deprivation_index_22189_0_0=n_22189_0_0)
  fnStr(dfTdi)
  # plot
  par(mfrow=c(1,1))
  hist(dfTdi$townsend_deprivation_index_22189_0_0)
  
  
  #### add TDI ############################################################################
  fnRep("add TDI")
  dfUkbData <- left_join(dfUkbData, dfTdi) # 3 mins
  date()
  
  
  
  #### only retain baseline data ##########################################################
  
  fnRep("only retain baseline data")
  print(fnTable(dfUkbMeta$instance))
  
  fnStr(dim(dfUkbMeta))
  dfUkbMeta <- dfUkbMeta %>% filter( is.na(instance) | instance==0 )
  fnStr(dim(dfUkbMeta))
  
  vscKeep <- unique( c( dfUkbMeta$col.name, vscBasicInfo, scTdi ) )
  fnStr(dim(dfUkbData))
  dfUkbData <- dfUkbData[ ,vscKeep ]
  fnStr(dim(dfUkbData))
  
  
  # write metadata info on baseline variables of our dataset to file
  vsc00 <- fnGetMatchingStrings( colnames(dfUkbData), "_0_0$" )
  fnStr(vsc00)
  dfMetaBaseline <- dfUkbMeta %>% filter(col.name %in% vsc00) %>% as.data.frame %>% dplyr::select( -c(instance,array))
  sFileMetaBaseline <- "dfMetaBaseline.csv"
  fnRep("write metadata info on baseline variables of our dataset to file -", sFileMetaBaseline )
  write.csv( dfMetaBaseline, file=sFileMetaBaseline, row.names=F)
  
  #### save baseline to file ##########################################################
  
  # save baseline to file
  fnRep("save baseline metadata to file -", sPathMeta )
  saveRDS( dfUkbMeta, file=sPathMeta )
  fnRep("save baseline data to file -", sPathData ) # 45 mins
  saveRDS( dfUkbData, file=sPathData )
  date()
}




#### set invalid values to NA ##########################################################

# use this section to see which codings codes we would want to set to NA
if(F) { # use this section to see which codings codes we would want to set to NA
  fnRep("see which codings have codes we would want to set to NA")
  
  vuCoding <- unique(dfDataDict$Coding); vuCoding <- vuCoding[!is.na(vuCoding)]
  dfCodingFreq <- as.data.frame( fnTable((dfDataCoding %>% filter( Coding %in% vuCoding ))$Meaning) %>% sort )
  tail(dfCodingFreq,59) 
  
  # we see lots of jobs
  dfDataCoding %>% filter( Meaning=="packer, wrapper, foreman")
  dfCodingFreq <- as.data.frame( fnTable((dfDataCoding %>% filter( Coding %in% vuCoding ) %>% filter( ! Coding %in% c(497))
                                          )$Meaning) %>% sort )
  tail(dfCodingFreq,59)
  
  dfDataCoding %>% filter( Meaning=="Preferred not to answer")
  dfDataDict %>% filter( Coding %in% c(13,14,37))
  dfCodingFreq <- as.data.frame( fnTable((dfDataCoding %>% filter( Coding %in% vuCoding ) %>% 
	filter( ! Coding %in% c(497,13,14,37))
	)$Meaning) %>% sort )
  tail(dfCodingFreq,59)

  dfDataCoding %>% filter( Meaning=="Reason not known")
  dfDataDict %>% filter( Coding %in% (dfDataCoding %>% filter( Meaning=="Reason not known"))$Coding )
  tail(dfCodingFreq,59) 
  
  dfUkbMeta %>% filter( Coding %in% (dfDataCoding %>% filter( grepl( "Null data", Meaning)))$Coding )
  dfDataDict %>% filter( Coding %in% (dfDataCoding %>% filter( grepl( "Null data", Meaning)))$Coding )
}

# specify set of invalids based on the investigation done in the above code block
# note "None of the above" is not an invalid answer
vsInvalidResponse <- c("Do not know","Prefer not to answer","Not known","Preferred not to answer"
  ,"Location could not be mapped","Postcode not linkable"
  ,"Not applicable"
  ,"Reason not known"
  ,"Prefer not to answer (group 1)","Prefer not to answer (group 2)" # coding 1010
  ,"Do not know (group 1)","Do not know (group 2)" # coding 1010
  ,"I don't know","Prefer not to answer" # coding 1222
  ,"Do not remember" # coding 1344
  ,"Cannot remember" # coding 2730
  ,"Question not asked due to previous answers"
  ,"Time uncertain/unknown" # coding 37 14
  ,"Date uncertain or unknown" # coding 13
  ,"Invalid timing recorded" # coding 485
  ,"Unknown, cannot remember" # coding 486
  ,"Participant excluded from kinship inference process" # coding 682
)
fnRep("codes we will set to NA are -")
print(vsInvalidResponse)

fnRep("report field types and the names of the fields of each type")
vsuType <- unique((dfUkbMeta %>% filter(!is.na(Coding)))$col.type)
for( sType in vsuType ){
	fnStr(sType)
	vscCurr <- (dfUkbMeta %>% filter(col.type==sType & array==0 & !is.na(Coding)))$col.name
	fnStr(vscCurr)
}

fnRep("replace invalid responses with NA")
vbx <- dfDataCoding$Meaning %in% vsInvalidResponse
# show what invalid codings look like
dfDataCodingInvalid <- dfDataCoding[vbx,]
fnStr(dfDataCodingInvalid)
# shows remaining negative value codings
dfDataCoding[!vbx,] %>% filter( grepl("^\\-", Value)) %>% fnStr

dfInvalidToNa <- NULL
fnRep("replace invalid responses with NA - numeric")
for( rr in seq_len(nrow(dfDataCodingInvalid))){
  if( ! rr %% 100 ) fnRep( "iteration", rr, "of", nrow(dfDataCodingInvalid) )
  dfDataCodingInvalidCurr <- dfDataCodingInvalid[rr,]
  
  dfMetaCurr <- dfUkbMeta %>% filter(Coding == dfDataCodingInvalidCurr$Coding & col.type %in% c("Integer","Continuous") )
  if(!nrow(dfMetaCurr)) next
  for( sColCurr in dfMetaCurr$col.name ){
    if( !sColCurr %in% colnames(dfUkbData)) next
    vbxInvalid <- dfUkbData[[sColCurr]] == dfDataCodingInvalidCurr$Value; vbxInvalid[is.na(vbxInvalid)] <- F
    if(!sum(vbxInvalid)) next
    dfTmp <- NA; dfTmp <- dfDataCodingInvalidCurr
    dfTmp$field <- sColCurr
    dfTmp$nOfInvalid <- sum(vbxInvalid)
    #print(dfTmp)
    dfInvalidToNa <- rbind(dfInvalidToNa,dfTmp)
    dfUkbData[vbxInvalid,sColCurr] <- NA
  }
}
  
fnRep("replace invalid responses with NA - Categorical")
for( rr in seq_len(nrow(dfDataCodingInvalid))){
  if( ! rr %% 100 ) fnRep( "iteration", rr, "of", nrow(dfDataCodingInvalid) )
  dfDataCodingInvalidCurr <- dfDataCodingInvalid[rr,]
  
  dfMetaCurr <- dfUkbMeta %>% filter(Coding == dfDataCodingInvalidCurr$Coding & col.type %in% c("Categorical (single)","Categorical (multiple)") )
  if(!nrow(dfMetaCurr)) next
  for( sColCurr in dfMetaCurr$col.name ){
    if( !sColCurr %in% colnames(dfUkbData)) next
    vbxInvalid <- dfUkbData[[sColCurr]] == dfDataCodingInvalidCurr$Meaning; vbxInvalid[is.na(vbxInvalid)] <- F
    if(!sum(vbxInvalid)) next
    dfTmp <- NA; dfTmp <- dfDataCodingInvalidCurr
    dfTmp$field <- sColCurr
    dfTmp$nOfInvalid <- sum(vbxInvalid)
    #print(dfTmp)
    dfInvalidToNa <- rbind(dfInvalidToNa,dfTmp)
    dfUkbData[vbxInvalid,sColCurr] <- NA
  }  
}
if(!is.null(dfInvalidToNa)) fnSS(dfInvalidToNa)
head(dfInvalidToNa)



dfPersonAssessmentCentre <- dfUkbData %>% dplyr::select( all_of( c(scPersonId, scAssessmentCentre)) )
dfPersonAssessmentCentre <- left_join( dfPersonAssessmentCentre, dfMapAssessmentCentreId ) # add nice names of assessment centres
fnStr(dfPersonAssessmentCentre)




#### read HES files ##############################################################

# hospital episode statistics for hospitalisations
sFileHesin <- file.path( sDirDownloadedUkb, "hesin.txt" )
sFileHesinDiag <- file.path( sDirDownloadedUkb, "hesin_diag.txt" )
sFileHesinOper <- file.path( sDirDownloadedUkb, "hesin_oper.txt" )

### hesin.txt

# this is only used to investigate right censoring via epistart and admidate

fnRep("read Hesin from file -", sFileHesin )
dtHesin <- fread( file=sFileHesin, header=T, sep="\t" )
fnStr(dtHesin)
dim(dtHesin)
dtHesin <- dtHesin[ eid %in% dfUkbData$eid, ]
dim(dtHesin)
vscDate <- fnGetMatchingStrings( colnames(dtHesin), "date|start|end" )
vscDate <- vscDate[ vscDate!="spelend"] # drop spelend col
dfHesin <- as.data.frame(dtHesin)
rm(dtHesin)

# convert date columns from type char to Date
# the following line was used to check the dates were well formatted
# for( sCol in vscDate ) str(fnTable(grepl( "(^([0-9]+/[0-9]+/[0-9]+)$)|^$", (dfHesin[[sCol]]))))
for( sCol in vscDate ) dfHesin[[sCol]] <- dmy(dfHesin[[sCol]])
dfHesin[, vscDate] %>% head
dfHesin[, vscDate] %>% str

fnRep("report coverage of observed date fields by country")
fnRep("this shows some low coverage in Scotland")
dfHesin <- left_join( dfHesin, dfPersonAssessmentCentre )
dfHesin %>% select( eid, epistart, epiend, elecdate, admidate,disdate, assessmentCentre,country) %>% 
  group_by( country ) %>% 
  summarise( n=n(), 
             epistart.prop=mean(!is.na(epistart)), epiend.prop=mean(!is.na(epiend)), 
             elecdate.prop=mean(!is.na(elecdate)), 
             admidate.prop=mean(!is.na(admidate)), disdate.prop=mean(!is.na(disdate)) ) %>% 
  arrange(country) %>% as.data.frame

fnRep("report missingness patterns in hesin")
vsMissing <- NULL
for(sCol in colnames(dfHesin)) vsMissing <- paste0( vsMissing, ifelse( is.na(dfHesin[[sCol]]), ".","O") )
dfHesin$sMissingPattern <- vsMissing
rm("vsMissing")
dfHesin %>% summarise(.by=c(country,sMissingPattern), n=n() ) %>% arrange( country,-n ) %>% filter(n>=300)



if(F){
  fnRep("read Hesin_diag from file -", sFileHesinDiag )
  dtHesinDiag <- fread( file=sFileHesinDiag, header=T, sep="\t" )
  fnStr(dtHesinDiag)
  
  fnRep("read Hesin_oper from file -", sFileHesinOper )
  dtHesinOper <- fread( file=sFileHesinOper, header=T, sep="\t" )
  fnStr(dtHesinOper)
}




#### read death files ##############################################################

# for file contents see - https://biobank.ndph.ox.ac.uk/showcase/refer.cgi?id=115559
sFileDeath <- file.path( sDirDownloadedUkb, "death.txt" )
sFileDeathCause <- file.path( sDirDownloadedUkb, "death_cause.txt" )

### death.txt 

fnRep("read death date from file -", sFileDeath )
dtDeath <- fread( file=sFileDeath, header=T, sep="\t" )
dim(dtDeath)
dtDeath <- dtDeath[ eid %in% dfUkbData$eid, ]
dim(dtDeath)
dfDeath <- as.data.frame(dtDeath)
rm(dtDeath)

# convert date columns from type char to Date
vscDate <- fnGetMatchingStrings( colnames(dfDeath), "date" )
# the following line was used to check the dates were well formatted
#for( sCol in vscDate ) str(fnTable(grepl( "(^([0-9]+/[0-9]+/[0-9]+)$)|^$", (dfDeath[[sCol]]))))
for( sCol in vscDate ) dfDeath[[sCol]] <- dmy(dfDeath[[sCol]])
dfDeath[, vscDate] %>% head
dfDeath[, vscDate] %>% str
fnStr(dfDeath)

dfDeathDate <- dfDeath %>% summarise( .by=eid, n=n(), date_of_death.min=min(date_of_death), date_of_death.max=max(date_of_death))
dfDeathDate$delta <- with( dfDeathDate, date_of_death.max - date_of_death.min )
# 60 people with 2 death records but no ambiguity in death date
fnTable(dfDeathDate$n, dfDeathDate$delta )
# create person, death date, one row per person
dfDeathDate$date_of_death <- dfDeathDate$date_of_death.min
dfDeathDate <- dfDeathDate %>% select( eid, date_of_death )
fnSS(dfDeathDate)



### death_cause.txt

# for meaning of columns see https://biobank.ndph.ox.ac.uk/showcase/refer.cgi?id=115559
# level = primary/secondary cause of death
sFileDeathCause <- file.path( sDirDownloadedUkb, "death_cause.txt" )
fnRep("read death causes from file -", sFileDeathCause )
dtDeathCause <- NA; dtDeathCause <- fread( file=sFileDeathCause, header=T, sep="\t" )
dim(dtDeathCause)
dfDeathCause <- as.data.frame(dtDeathCause)
rm(dtDeathCause)
fnStr(dfDeathCause)
fnSS(dfDeathCause)
fnTable(dfDeathCause$level)
# investigate number of death causes per person
dfDeathCausePerPerson <- dfDeathCause %>% group_by( !!sym(scPersonId)) %>% summarise(n=n(),n1=sum(level==1),n2=sum(level==2))
sort(fnTable(dfDeathCausePerPerson$n),decr=T) # number of death causes per person
sort(fnTable(dfDeathCausePerPerson$n1),decr=T) # number of primary death causes per person
sort(fnTable(dfDeathCausePerPerson$n2),decr=T) # number of secondary death causes per person


# join death and deathCause - a row per cause 
dfDeathInfo <- full_join( dfDeathDate, dfDeathCause ) %>% arrange(eid,level,cause_icd10)
# from below you can see that 302 people have dfDeathDate but no dfDeathCause
fnSS(dfDeathInfo)

# report on multiple death causes per person
dfDeathInfoCount <- dfDeathInfo %>% group_by(eid) %>% summarise(nofCause=n()) %>% arrange(-nofCause)
dfDeathInfoCount <- dfDeathInfoCount %>% summarise( .by=nofCause, count=n()) %>% arrange(nofCause)
dfDeathInfoCount
par(mfrow=c(1,1))
try( plot(x=dfDeathInfoCount$nofCause,y=dfDeathInfoCount$count, log="y", main="#death causes by count", ylab="count", xlab="#death causes") )



fnRep("add to death info, a boolean for each condition")
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(rr, "of", nrow(dfConditionIcdCode), ", condition=", dfConditionIcdCode$condition_long[rr])
  # get reg exp
  sreDiag <- NA; sreDiag <- dfConditionIcdCode$diagnosis_regExp_icd10[rr]
  if(is.na(sreDiag) || sreDiag=="") { fnRep("skipping as regular expression not defined"); next }
  sreDiag <- paste0( "(", sreDiag, ").*" ) # and any subcategory
  # get short condition name
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  fnRep( sCondition, "- icd10")
  # construct colname
  scAffected <- NA; scAffected <- paste("bDeathDiag",sCondition,"icd10", sep="_")
  # assign
  dfDeathInfo[[scAffected]] <- grepl( sreDiag, dfDeathInfo$cause_icd10 )
  fnStr(fnTable(!is.na(dfDeathInfo[[scAffected]])))
  cat("\n")
}
fnStr(dfDeathInfo)

fnRep("create a per person dataset including boolean of death by each condition")
dfDeathInfoGroup <- dfDeathInfo %>% group_by(!!sym(scPersonId))
vsCol <- fnGetMatchingStrings(colnames(dfDeathInfoGroup),"^bDeathDiag")
dfDeathCondition <- dfUkbData %>% select( all_of(scPersonId ))
for(sCol in vsCol){
  str(sCol)
  dfTmp <- NA; dfTmp <- dfDeathInfoGroup %>% summarise( aaa=any(!!sym(sCol)))
  dfTmp[[sCol]] <- dfTmp$aaa; dfTmp$aaa <- NULL
  dfDeathCondition <- left_join( dfDeathCondition, dfTmp )
}
dfDeathCondition <- full_join( dfDeathDate, dfDeathCondition )
dfDeathCondition <- dfDeathCondition %>% select( !!sym(scPersonId), date_of_death, everything())
fnSS(dfDeathCondition)



#### derived variables ##########################################################

fnRep("report the data types in the dataset")
lscClass <- sapply(dfUkbData,class)
vscClass <- sapply( lscClass, function(x) paste( x, collapse="," ) )
fnTable(vscClass)
# all the categorical variables are also ordinal, this does not reflect reality.
# e.g. ethnicity should not be ordinal
# it would be nice to cast many of the ordered factor variables to plain unordered factor variables
# but there are so many to sort out.
# simpler to wait until we have our analytical dataset before doing this.




# initialise kept fields
vscKeep <- c(vscBasicInfo)

# initialise derived dataset
dfDerived <- dfUkbData[ ,vscBasicInfo, drop=F ]
dfDerived <- left_join( dfDerived, dfMapAssessmentCentreId )



fnRep("basic person info")
viFieldId <- c(
   31 # sex -
  ,21003 # age - Age when attended assessment centre	Reception
  ,22000 # genotyping batch -
  ,21001 # bmi -
  ,23104 # bmi - impedance based
  ,21000 # ethnic background
  ,21022 # Age at recruitment
  # TDI was missing from this dataset, have to import it separately
  ,189 # Townsend deprivation index at recruitment
  ,22189 # Townsend deprivation index at recruitment
)
vscPersonAge <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscPersonAge])
vscKeep <- c( vscKeep, vscPersonAge )



fnRep("geography")
viFieldId <- c(
  1647 # Country of birth (UK/elsewhere)
  # Place of birth in UK east,north coordinate - 129, 130
  ,129 # Place of birth in UK - north co-ordinate
  ,130 # Place of birth in UK - east co-ordinate
  # home at assessment east,north coordinate - 20074, 20075
  ,20074 # Home location at assessment - east co-ordinate (rounded)
  ,20075 # Home location at assessment - north co-ordinate (rounded)
  ,22702 # Home location - east co-ordinate (rounded) home east,north coordinate
  ,22704 # Home location - north co-ordinate (rounded)
  ,20118 # Home area population density - urban or rural
)
vscGeography <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscGeography])
vscKeep <- c( vscKeep, vscGeography )

scCountryOfBirth <- "country_of_birth_ukelsewhere_f1647_0_0"
dfDerived$bCountryOfBirth_Elsewhere <- dfUkbData[[scCountryOfBirth]] == "Elsewhere" # other choices are all UK or Ireliand
fnTable( dfUkbData[[scCountryOfBirth]],dfDerived$bCountryOfBirth_Elsewhere )




#### Diabetes: self-report doc diagnosed #######################################

fnRep("calc whether self-reported doctor diagnosed diabetes at baseline")

#Data-Field 2443
#Description:	Diabetes diagnosed by doctor (self-report)
#Category:	Assessment centre > Touchscreen > Health and medical history > Medical conditions > Health outcomes + Self-reported medical conditions
viFieldId <- c(2443)
scSelfReportDocDiagnosed_Diabetes <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,scSelfReportDocDiagnosed_Diabetes])
fnPercentage(sort(fnTable(dfUkbData[,scSelfReportDocDiagnosed_Diabetes])))
vbxSelfReportDocDiagnosed <- fnNaToFalse( dfUkbData[[scSelfReportDocDiagnosed_Diabetes]] == "Yes" )
fnPercentage(fnTable(vbxSelfReportDocDiagnosed))

# add derived indicator
scSelfReportDocDiagnosed_Diabetes <- "bSelfReportDocDiagnosed_Diabetes"
dfDerived[[scSelfReportDocDiagnosed_Diabetes]] <- NULL
dfDerived[[scSelfReportDocDiagnosed_Diabetes]] <- vbxSelfReportDocDiagnosed
fnPercentage(fnTable(dfDerived[[scSelfReportDocDiagnosed_Diabetes]]))



#### Hypertension: self-report doc diagnosed #######################################

fnRep("calc whether self-reported doctor diagnosed high blood pressure at baseline")

#Data-Field 6150
#Description:	Vascular/heart problems diagnosed by doctor
#Category:	Assessment centre |> Touchscreen |> Health and medical history |> Medical conditions |> Health outcomes + Self-reported medical conditions
#ACE touchscreen question "Has a doctor ever told you that you have had any of the following conditions? (You can select more than one answer)"
viFieldId <- c(6150)
vscSelfReportDocDiagnosed_CVD <- fnGetMatchingFieldNames( viFieldId )
for( scSelfReportDocDiagnosed_CVD in vscSelfReportDocDiagnosed_CVD){
  fnStr(dfUkbData[,scSelfReportDocDiagnosed_CVD])
  print(fnPercentage(sort(fnTable(dfUkbData[,scSelfReportDocDiagnosed_CVD]))))
}
# calc boolean of self-reported doctor diagnosed high blood pressure at baseline
vbxSelfReportDocDiagnosed <- F
sHighBP <- "High blood pressure"
for( scSelfReportDocDiagnosed_CVD in vscSelfReportDocDiagnosed_CVD){
  vbxSelfReportDocDiagnosed <- vbxSelfReportDocDiagnosed | fnNaToFalse( dfUkbData[[scSelfReportDocDiagnosed_CVD]] == sHighBP )
  #print(fnPercentage(fnTable(vbxSelfReportDocDiagnosed)))
}
# add derived indicator
scSelfReportDocDiagnosed_EssentialHypertension <- "bSelfReportDocDiagnosed_EssentialHypertension"
dfDerived[[scSelfReportDocDiagnosed_EssentialHypertension]] <- NULL
dfDerived[[scSelfReportDocDiagnosed_EssentialHypertension]] <- vbxSelfReportDocDiagnosed
fnPercentage(fnTable(dfDerived[[scSelfReportDocDiagnosed_EssentialHypertension]]))



#### investigate code 6 #######################################

fnRep("following are investigations into coding 6 categories that match our disorders of interest")
fnRep("these were used to populate columns (diagnosis_regExp_coding6,exclusion_regExp_coding6) of the conditions file")

sRegExpMatchingDisorder <- "Diabetes|fatty|liver|Osteoarthritis|incontinence|apnoea|hypertension|pressure|Pancreat|Pancreas|Gout"
dfDataCoding %>% filter( Coding==6 ) |> filter( grepl( sRegExpMatchingDisorder, Meaning, ignore.case=T ) )
sRegExpMatchingDisorder <- "Diabetes|liver|Osteoarthritis|incontinence|sleep apnoea|hypertension|Pancreat|Pancreas|Gout"
#dfDataCoding %>% filter( Coding==6 ) |> filter( grepl( sRegExpMatchingDisorder, Meaning, ignore.case=T ) )

# the following were the basis for the coding6 columns in XXXX 
dfDataCoding %>% filter( Coding==6 ) |> 
  filter( grepl( sRegExpMatchingDisorder, Meaning, ignore.case=T ) ) |>
  filter( !grepl( "gestational", Meaning, ignore.case=T ) ) |> # gestational diabetes has a non-matching ICD10 code O25 and ICD9 code
  filter( !grepl( "insipidus", Meaning, ignore.case=T ) ) |> # diabetes insipidushas a non-matching ICD10 code E23.2
  filter( Value != -1 ) # root categories



#### self-reported doctor diagnosis at baseline #######################################

fnRep("calc whether for each condition there is a self-reported doctor diagnosis at baseline (from non cancer field)")

if(F){ # no specificity - this field is only a Y/N for further interrogation at time of assessment
  #Data-Field 2473
  #Description:	Other serious medical condition/disability diagnosed by doctor
  #Category:	Assessment centre |> Touchscreen |> Health and medical history |> Medical conditions |> Health outcomes + Self-reported medical conditions
  viFieldId <- c(2473)
  scSelfReportDocDiagnosed_Serious <- fnGetMatchingFieldNames( viFieldId )
}

#Data-Field 20002
#Description:	Non-cancer illness code, self-reported
#Category:	Assessment centre |> Verbal interview |> Medical conditions |> Health outcomes + Self-reported medical conditions
# this is effectively a leaf question from 2473
# self-reported health
viFieldId <- c(20002)
vscSelfReportDocDiagnosed_NonCancer <- fnGetMatchingFieldNames( viFieldId )
fnStr(vscSelfReportDocDiagnosed_NonCancer)

# calc boolean for whether self-report of doctor diagnosis non-cancer at baseline
for( rr in seq_len(nrow(dfConditionIcdCode))){
  #fnRep(dfConditionIcdCode$condition_short[rr])
  sRegExpCoding6Diagnosis <- dfConditionIcdCode$diagnosis_regExp_coding6[rr]
  # for each person calc boolean for prior diagnosis 
  vbxSelfReportDocDiagnosed <- F
  for( scSelfReportDocDiagnosed_NonCancer in vscSelfReportDocDiagnosed_NonCancer){
    vbxSelfReportDocDiagnosed <- vbxSelfReportDocDiagnosed | 
      fnNaToFalse( grepl( sRegExpCoding6Diagnosis, dfUkbData[[scSelfReportDocDiagnosed_NonCancer]] ) )
  }
  fnRep("Baseline prevalence (%)", dfConditionIcdCode$condition_short[rr],"=", 100*mean(vbxSelfReportDocDiagnosed))
  
  # add derived indicator
  scSelfReportDocDiagnosed_NonCancer <- paste0("bSelfReportNonCancer_",dfConditionIcdCode$condition_short[rr] )
  dfDerived[[scSelfReportDocDiagnosed_NonCancer]] <- NULL
  dfDerived[[scSelfReportDocDiagnosed_NonCancer]] <- vbxSelfReportDocDiagnosed
}



fnRep("calc whether self-reported doctor diagnosed non-cancer exclusion pheno at baseline")

# calc boolean of self-reported doctor diagnosed non-cancer exclusion pheno at baseline
for( rr in seq_len(nrow(dfConditionIcdCode))){
  #fnRep(dfConditionIcdCode$condition_short[rr])
  sRegExpCoding6Diagnosis <- dfConditionIcdCode$exclusion_regExp_coding6[rr]
  #if( is.na(sRegExpCoding6Diagnosis) | sRegExpCoding6Diagnosis =="" ) next # no exclusion pheno
  # for each person calc boolean for prior diagnosis 
  vbxSelfReportDocDiagnosed <- F
  for( scSelfReportDocDiagnosed_NonCancer in vscSelfReportDocDiagnosed_NonCancer){ # iterate over array of fields
    vbxSelfReportDocDiagnosed <- vbxSelfReportDocDiagnosed | 
      fnNaToFalse( grepl( sRegExpCoding6Diagnosis, dfUkbData[[scSelfReportDocDiagnosed_NonCancer]] ) )
  }
  fnRep("Baseline prevalence (%)", dfConditionIcdCode$condition_short[rr],"=", 100*mean(vbxSelfReportDocDiagnosed))
  
  # add derived indicator
  scSelfReportDocDiagnosed_NonCancer <- paste0("bSelfReportNonCancer_Excl_",dfConditionIcdCode$condition_short[rr] )
  dfDerived[[scSelfReportDocDiagnosed_NonCancer]] <- vbxSelfReportDocDiagnosed
}



  
#### TDI #######################################################################
scTdi <- "townsend_deprivation_index_22189_0_0"
fnStr(dfUkbData[,scTdi])
vscKeep <- c( vscKeep, scTdi )




#### ethnicity #################################################################

viFieldId <- c( 21000) # ethnic background
scEthnicity <- fnGetMatchingFieldNames( viFieldId )
if(length(scEthnicity)!=1) stop("expected single col") # validate
fnStr(dfUkbData[,scEthnicity])
sort(fnTable(dfUkbData[,scEthnicity]))
dfEthnicityFreq <- as.data.frame(fnTable(dfUkbData[[scEthnicity]])) 
colnames(dfEthnicityFreq) <- c("ethnicity","count")
dfEthnicityFreq$prop <- with( dfEthnicityFreq, count/sum(dfEthnicityFreq[["count"]]) )
dfEthnicityFreq %>% arrange( -count )


fnRep("create ethnicity categories")
#scEthnicityLabel <- "ethnicity_coarse"
scEthnicityLabel <- "ethnicity_fine"
sFileMapEthnicity <- file.path( sDirAuxiliary, "mapEthnicity.csv")
fnRep("read ethnicity mapping form file -", sFileMapEthnicity )
dfMapEthnicity <- fnGetMappingFromFile( sFileMapEthnicity )
fnStr(dfMapEthnicity)

# map self-reported ethnicity to our ethnicity categorisation
dfEthnicity <- dfUkbData[, c(scPersonId,scEthnicity)]
dfEthnicity[[scEthnicityLabel]] <- NA
vsuEthnicity <- as.character(unique(dfEthnicity[[scEthnicity]]))
vsuEthnicity <- vsuEthnicity[!is.na(vsuEthnicity)]
for( sEthnicity in vsuEthnicity ){
  # get our category for the current given ethnicity
  ix <- which(dfMapEthnicity$input==sEthnicity)
  if(!length(ix)) stop( "no mapping found for -",sEthnicity)
  if(length(ix)>1) stop( "multiple mappings found for -",sEthnicity)
  sEthnicity1 <- dfMapEthnicity$output[ix]
  # set our ethciity category for people with current given ethnicity
  vbx <- fnNaToFalse( dfEthnicity[[scEthnicity]]== sEthnicity )
  dfEthnicity[vbx,scEthnicityLabel] <- sEthnicity1
}
# replace NotApplicable with NA
fnTable(dfEthnicity[[scEthnicityLabel]])
vbx <- fnNaToFalse( dfEthnicity[[scEthnicityLabel]] %in% c("NotApplicable","NA") )
dfEthnicity[vbx,scEthnicityLabel] <- NA
fnTable(dfEthnicity[[scEthnicityLabel]])

# calc counts for our ethnicity
dfEthnicity[[scEthnicityLabel]] <- factor(dfEthnicity[[scEthnicityLabel]])
fnTable(dfEthnicity[[scEthnicityLabel]])
tblEthnicity <- fnTable(dfEthnicity %>% dplyr::select( all_of(c(scEthnicity,scEthnicityLabel))))
tblEthnicity
vCountPerEthCat <- apply(tblEthnicity,2,sum) # count per ethnicity category
sort(vCountPerEthCat, decr=T)
sort(fnPercentage(vCountPerEthCat), decr=T)

# write counts for our ethnicity to file
sFileOutEthnicity <- paste("freq",scEthnicityLabel,"csv",sep=".")
fnRep( "write ethnicity freq to file -", sFileOutEthnicity)
write.csv(tblEthnicity, file=sFileOutEthnicity)



# identify the ethnicities we will use
dfTmp <- read.csv( sFileOutEthnicity, header=F )
vsCol <- unlist(dfTmp[1,])
vsOrderedEthnicityCategory <- vsCol[!vsCol %in% c("Freq","sum","NA")][-1]
vsOrderedEthnicityCategory <- vsOrderedEthnicityCategory[!is.na(vsOrderedEthnicityCategory)]
vsOrderedEthnicityCategory # this is used later



# bmi
viFieldId <- c(21001)
scBmi <- fnGetMatchingFieldNames( viFieldId )
if(length(scBmi)!=1) stop("expected single col") # validate
fnStr(dfUkbData[,scBmi])
vscKeep <- c( vscKeep, scBmi )




#### diagnoses from death files ##################################################

# drop death file info from dfDerived
for( sCol in colnames(dfDeathCondition %>% select( -eid)) ) dfDerived[[sCol]] <- NULL
# join death file info to dfDerived
dfDerived <- full_join( dfDerived, dfDeathCondition )

fnRep("get diagnosis at death from death files")
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(dfConditionIcdCode$condition_long[rr])
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  # get boolean col
  scDeathDiag <- paste( "bDeathDiag", sCondition, "icd10", sep="_")
  if( !scDeathDiag %in% colnames(dfDerived)) stop( "expected field to exist - ",scDeathDiag)
  # create date col
  scAffectedAtDeath <- NA; scAffectedAtDeath <- paste("deathDiag",sCondition, sep="_")
  dfDerived[[scAffectedAtDeath]] <- NULL
  dfDerived[[scAffectedAtDeath]] <- ifelse( dfDerived[[scDeathDiag]], dfDerived[["date_of_death"]], NA ) 
  # above line creates number of epoch days - convert to Date
  dfDerived[[scAffectedAtDeath]] <- as.Date( dfDerived[[scAffectedAtDeath]] )
  fnStr( sum(!is.na(dfDerived[[scAffectedAtDeath]] )))
  
  # validate
  #fnStr(dfDerived %>% select( eid, matches(sCondition), "date_of_death" ) %>% filter( (!!sym(scDeathDiag))))
  #fnStr(dfDerived %>% select( eid, matches(sCondition), "date_of_death" ) %>% filter( !(!!sym(scDeathDiag))))
  #fnStr(dfDerived %>% select( eid, matches(sCondition), "date_of_death" ) %>% filter( is.na(!!sym(scDeathDiag))))
  
  # tidy up
  dfDerived[[scDeathDiag]] <- NULL
}
# report
fnStr(dfDerived %>% select( matches(sCondition), "date_of_death" ))



#### death fields (from baseline dataset) ###############################################################

fnRep("death")
viFieldId <- c(
   40000	# Date of death
  ,40001	# Underlying (primary) cause of death: ICD10
  ,40002	# Contributory (secondary) causes of death: ICD10
  ,40007	# Age at death
  ,40010	# Description of cause of death
  ,40018	# Death record format
  ,40023	# Records in death dataset
  ,40020	# Death record origin
)
vscDeath <- fnGetMatchingFieldNames( viFieldId )

fnProportion(fnTable(!is.na(dfUkbData[,vscDeath[1]]))) # prop dead
dfUkbData[,vscDeath] %>% filter(!is.na(date_of_death_f40000_0_0)) %>% fnStr

vscKeep <- c( vscKeep, vscDeath )



#### diagnoses from death 40000 field ##################################################

fnRep("using field 40000 get diagnosis at death for each condition")
# drop any existing cols for death 40000 diagnoses
dfDerived <- dfDerived %>% select(-matches("^death4kDiag_"))
# get cols for icd codes for diagnosis at death 
vscDiagnosisAtDeath <- fnGetMatchingStrings( vscDeath, "f4000(1|2)_" )
# get col for death date, replicate this to match length of icd codes for diagnosis at death vector
vscDiagnosisAtDeathDate <- rep( fnGetMatchingStrings( vscDeath, "f40000_" ), length(vscDiagnosisAtDeath ))
# get subset of participants who have died
dfUkbDataDeath <- dfUkbData %>% filter( !is.na(date_of_death_f40000_0_0))
# get matrices of diagnosis and date
lmDiagAndDate <- fnGetDiagnosisAndDateAsMatrices( dfUkbDataDeath, 
                                                  vscDiagnosisAtDeath, vscDiagnosisAtDeathDate, 
                                                  bValidateMatchInstance=F )
fnStr(lmDiagAndDate)

# iterate over disorders
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(rr, "of", nrow(dfConditionIcdCode), ", condition=", dfConditionIcdCode$condition_long[rr])
  sreDiag <- NA; sreDiag <- dfConditionIcdCode$diagnosis_regExp_icd10[rr]
  if(is.na(sreDiag) || sreDiag=="") { fnRep("skipping as regular expression not defined"); next }
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  #fnRep( sCondition, "- icd10")
  # find earliest date of matching diagnosis
  sreDiag <- paste0( "(", sreDiag, ").*" ) # and any subcategory
  scAffectedEarliest <- NA; scAffectedEarliest <- paste("death4kDiag",sCondition, sep="_")
  dfUkbDataDeath[[scAffectedEarliest]] <- fnGetEarliestDateMatchingDiagnosis( lmDiagAndDate, sreDiag )
  
  # append death diag date col
  dfDerived <- left_join( dfDerived, dfUkbDataDeath %>% select( !!!syms(c(scPersonId,scAffectedEarliest))) )
  
  # report
  fnRep("#affected =",sum(!is.na(dfDerived[[scAffectedEarliest]])))
  cat("\n")
}



#### cancer self-report ################################

viFieldId <- c(
	20001 # Cancer code, self-reported
	,134	# number_of_selfreported_cancers_f134_0_0
)
vscSelfReportCancer <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscSelfReportCancer])
vscKeep <- c( vscKeep, vscSelfReportCancer )

scNumberOfSelfReportCancer <- "number_of_selfreported_cancers_f134_0_0"
fnTable(dfUkbData[,scNumberOfSelfReportCancer])
dfDerived$bSelfReportCancer <- dfUkbData[[scNumberOfSelfReportCancer]] > 0



#### non-cancer self-report ################################

# self-reported health
viFieldId <- c(
  20002 # code, self-reported
  ,135	# number_of_selfreported_cancers_f134_0_0
)
vscSelfReportNonCancer <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscSelfReportNonCancer])
vscKeep <- c( vscKeep, vscSelfReportNonCancer )

scNumberOfSelfReportNonCancer <- "number_of_selfreported_noncancer_illnesses_f135_0_0"
fnTable(dfUkbData[,scNumberOfSelfReportNonCancer])
dfDerived$bSelfReportNonCancer <- dfUkbData[[scNumberOfSelfReportNonCancer]] > 0




#### mental disorder self-report #####################################################

# from - https://biobank.ctsu.ox.ac.uk/crystal/coding.cgi?id=6
# Coding	Meaning	Selectable	Node	Parent
# 1286	depression	Yes	1312	1269
# 1287	anxiety/panic attacks	Yes	1313	1269
# 1288	nervous breakdown	Yes	1314	1269
# 1289	schizophrenia	Yes	1315	1269
# 1290	deliberate self-harm/suicide attempt	Yes	1316	1269
# 1291	mania/bipolar disorder/manic depression	Yes	1317	1269
# dfDataCoding %>% filter(Coding==6)

viCodeDisorder <- c( depression=1286, 
                     anxietyPanic=1287,
                     breakdown=1288,
                     schizophrenia=1289, 
                     selfHarmSuicide=1290, 
                     bipolar=1291)
mbDisorder <- NULL
for( rr in seq_len(length(viCodeDisorder) ) ){
  fnStr(names(viCodeDisorder)[rr])
  vbDisorder <- apply( dfUkbData[,vscSelfReportNonCancer] == viCodeDisorder[rr], 1, any, na.rm=T )
  fnStr(mean(vbDisorder))
  mbDisorder <- cbind( mbDisorder, vbDisorder )
}
colnames(mbDisorder) <- paste( "bSelfReportNonCancer", names(viCodeDisorder), sep="_" )
fnStr(mbDisorder)
dfDerived <- dfDerived %>% select( -any_of(colnames(mbDisorder))) # drop any previously existing such fields
dfDerived <- cbind(dfDerived, mbDisorder)



#### health #######################################################

# Description:	Overall health rating
viFieldId <- c(2178)
scHealthSelfReport <- fnGetMatchingFieldNames( viFieldId )
if(length(scHealthSelfReport)!=1) stop("expected single col") # validate
fnStr(dfUkbData[,scHealthSelfReport])
vscKeep <- c( vscKeep, scHealthSelfReport)

# Long-standing illness, disability or infirmity
viFieldId <- c(2188)
scLongstandingIllness <- fnGetMatchingFieldNames( viFieldId )
if(length(scLongstandingIllness)!=1) stop("expected single col") # validate
fnStr(dfUkbData[,scLongstandingIllness])
vscKeep <- c( vscKeep, scLongstandingIllness )

scSelfRatedHealth <- "overall_health_rating_f2178_0_0"
dfDerived$bSelfRatedHealth_Poor <- dfUkbData[[scSelfRatedHealth]] == c("Poor")
fnTable(dfDerived$bSelfRatedHealth_Poor)
dfDerived$bSelfRatedHealth_FairPoor <- dfUkbData[[scSelfRatedHealth]] %in% c("Fair","Poor")
dfDerived$bSelfRatedHealth_FairPoor[ is.na(dfUkbData[[scSelfRatedHealth]]) ] <- NA
fnTable(dfDerived$bSelfRatedHealth_FairPoor)




#### smoking ############################################################
fnRep("smoking")
vix <- which(grepl( "smok", dfUkbMeta$col.name, ignore.case=T) & dfUkbMeta$instance==0 & dfUkbMeta$array==0 )
dfUkbMeta[vix,] %>% as.data.frame
viFieldId <- c(
  #Field ID	Description	Category
  #22507	# Age of stopping smoking	Medical information
  #3436	# Age started smoking in current smokers	Smoking
  #2867	# Age started smoking in former smokers	Smoking
  #3486	# Ever tried to stop smoking	Smoking
  #2936	# Likelihood of resuming smoking	Smoking
  #20641	# Liking for cigarette smoking	Food (and other) preferences
  #2926	# Number of unsuccessful stop-smoking attempts	Smoking
  #20162	# Pack years adult smoking as proportion of life span exposed to smoking	Smoking
  #20161	# Pack years of smoking	Smoking
  20116	# Smoking status	Smoking
  #,3476	# Difficulty not smoking for 1 day	Smoking # available but only asked of smokers
  ,1239 # Current tobacco smoking
)
vscSmoking <- fnGetMatchingFieldNames( viFieldId )
vscKeep <- c( vscKeep, vscSmoking )

for( scSmoking in vscSmoking ){
  vscLevel <- levels( dfUkbData[[scSmoking]])
  fnRep("levels for", scSmoking, "are")
  print(vscLevel) # current ordering doesn't make sense
}
fnTable(dfUkbData[,vscSmoking])

scSmoking1239 <- "current_tobacco_smoking_f1239_0_0"
fnRep("create reordered version of -", scSmoking1239)
vscLevel <- levels( dfUkbData[[scSmoking1239]])
vscLevel # current ordering doesn't make sense
vscReLevel <- c("Prefer not to answer", "No", "Only occasionally", "Yes, on most or all days" )
if( !all(sort(vscReLevel)==sort(vscLevel)) ) stop( "expected a reordering of current levels")
scSmoking1239Fixed <- paste0(scSmoking1239,"_fixed")
dfDerived[[scSmoking1239Fixed]] <- ordered( dfUkbData[[scSmoking1239]], levels=vscReLevel )
head(dfUkbData[[scSmoking1239]],30)
head(dfDerived[[scSmoking1239Fixed]],30)

fnRep("create dichotomous smoking status")
scSmokingStatus <- "smoking_status_f20116_0_0"
fnTable(dfUkbData[[scSmokingStatus]])
dfDerived$bSmoking_status_f20116_0_0_Current <- dfUkbData[[scSmokingStatus]] == "Current"
fnTable(dfDerived$bSmoking_status_f20116_0_0_Current)



#### physical activity ######################################
fnRep("physical activity")
viFieldId <- c(
  864 # Number of days per week walked 10+ minutes
  ,884 # Physical activity (Number of days per week of moderate physical activity 10+ minutes)
  ,904 # Physical activity (Number of days per week of vigorous physical activity 10+ minutes)
  ,22035	# At or above moderate/vigorous recommendation
  ,22036	# At or above moderate/vigorous/walking recommendation
  ,22032	# IPAQ activity group
  ,22038	# MET minutes per week for moderate activity	MET Scores  
  ,22039	# MET minutes per week for vigorous activity	MET Scores  
  ,22037	# MET minutes per week for walking	MET Scores  
  ,22040	# Summed MET minutes per week for all activity	MET Scores  
  ,22035	# At or above moderate/vigorous recommendation	MET Scores  
  ,22036	# At or above moderate/vigorous/walking recommendation	MET Scores  
)
vscDaysPerWeekActivity <- fnGetMatchingFieldNames(viFieldId)
fnStr(dfUkbData[, vscDaysPerWeekActivity])
vscKeep <- c( vscKeep, vscDaysPerWeekActivity )

scFourWeekPhysicalActivity <- "types_of_physical_activity_in_last_4_weeks_f6164_0_0"
fnTable(dfUkbData[[scFourWeekPhysicalActivity]])
dfDerived$bFourWeekPhysicalActivity_None <- dfUkbData[[scFourWeekPhysicalActivity]] == "None of the above"



# Sleep duration - 1160	
fnRep("Sleep")
viFieldId <- c(1160)
vscSleep <- fnGetMatchingFieldNames(viFieldId)
head(dfUkbData[, vscSleep])
vscKeep <- c( vscKeep, vscSleep )



# Length of mobile phone use
fnRep("Length of mobile phone use")
viFieldId <- c(1110) # Length of mobile phone use
vscMobile <- fnGetMatchingFieldNames(viFieldId)
head(dfUkbData[, vscMobile])
vscKeep <- c( vscKeep, vscMobile )







if(F){
fnRep("calc RDS-4") # Recent Depressive Symptoms (RDS-4) score
#RDS-4: 4-16 Frequency of depressed mood in last 2 weeks 2050
#Frequency of unenthusiasm/disinterest in last 2 weeks 2060
#Frequency of tenseness/restlessness in last 2 weeks 2070
#Frequency of tiredness/lethargy in last 2 weeks 2080
viFieldId <- c(2050, 2060, 2070, 2080)
vscRDS <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscRDS])
viMap <- c( "Not at all"=0, "Several days"=1, "More than half the days"=2, "Nearly every day"=3 )
msRDS <- apply(dfUkbData[,vscRDS],2, as.character)
head(msRDS)
miRDS <- fnInitMatrix( 1:nrow(msRDS), colnames(msRDS), NA)
for(sRDS in names(viMap)) miRDS[msRDS==sRDS] <- viMap[sRDS]
viRDS <- apply(miRDS, 1, sum,na.rm=T) # for each person, add their scores across questions
# set to NA if any questions unanswered
vNofNaRDS <- apply(is.na(miRDS), 1, sum)
viRDS[ vNofNaRDS!=0 ] <- NA
fnTable(viRDS)

dfDerived$rds4_fullyObs <- viRDS
}



#### Dutt et al 2021 ##############################################

# fields from Table 2 of Dutt, Hannon, ... 2021. Mental health in the UK Biobank: A roadmap to self-report measures and neuroimaging correlates
fnRep("investigate fields from Table 2 of Dutt, Hannon, ... 2021. Mental health in the UK Biobank: A roadmap to self-report measures and neuroimaging correlates")
# Recent Depressive Symptoms (RDS-4) (Dutt et al 2021)
# Generalized Anxiety Disorder (GAD-7) 
# Patient Health Questionnaire (PHQ-9) scores (Davis et al., 2020). 
# Using the Assessment center information, the Eysenck Neuroticism (N-12) score
# Compared to N-12, RDS-4 is a measure of recent (state) depressive symptoms, whereas
# N-12 is a more general measure of personality (trait). 
# Compared to GAD-7, the RDS-4 focuses on depression and the GAD-7 focuses on anxiety.

if(F){
fnRep("we don't have PHQ-9 fields")
sFileMapPhq9 <- "../data/mapPHQ-9.27oct22.csv"
fnRep("read PHQ-9 map from string to score from file -", sFileMapPhq9 )
dfMapPhq9 <- read.csv( sFileMapPhq9,comment.char = "#" )
fnStr(dfMapPhq9)
viFieldId <- dfMapPhq9$UKB_Field
vscPhq9 <- fnGetMatchingFieldNames(viFieldId) 
head(dfUkbData[, vscPhq9])

fnRep("we don't have GAD-7 fields")
viFieldId <- c(  20506, 20509  ,20520  ,20515  ,20516  ,20505  ,20512)
vscGad7 <- fnGetMatchingFieldNames(viFieldId) 
head(dfUkbData[, vscGad7])
}

fnRep("we have N-12 fields") # neuroticism measure, see also 20127 Neuroticism score
viFieldId <- c(1920,1930,1940,1950,1960,1970,1980,1990,2000,2010,2020,2030)
vscN12 <- fnGetMatchingFieldNames(viFieldId) 
head(dfUkbData[, vscN12])

fnRep("we have Probable depression status fields")
viFieldId <- c(4598,4631,4609,5375,2090,2100)
vscDepressionStatus <- fnGetMatchingFieldNames(viFieldId) 
head(dfUkbData[, vscDepressionStatus])





#### alcohol ###################################################################

# Alcohol intake frequency - 1558
fnRep("Alcohol")
viFieldId <- c(1558)
vscAlcohol <- fnGetMatchingFieldNames(viFieldId) 
head(dfUkbData[, vscAlcohol])
vscKeep <- c( vscKeep, vscAlcohol )



fnRep("AUDIT-C")
viFieldId <- c(20414) # stem question
vscAuditC <- fnGetMatchingFieldNames(viFieldId) 
viFieldId <- c(20403, 20416) # questions only asked if stem question high
vscAuditC <- c(vscAuditC, fnGetMatchingFieldNames(viFieldId))
head(dfUkbData[, vscAuditC])

sFileMapAuditC <- file.path( sDirAuxiliary, "mapAuditC.csv" )
fnRep("read audit-c map from string to score from file -", sFileMapAuditC )
dfMapAuditC <- read.csv( sFileMapAuditC, comment.char = "#" )
fnStr(dfMapAuditC)
if(F){ # this was used to make the map file
  for( scAuditC in vscAuditC) print( levels(dfUkbData[[scAuditC]] ))
  msAuditC <- matrix( 
    c( c("1 or 2","3 or 4","5 or 6","7, 8 or 9","10 or more")
       ,c("Never","Monthly or less","2 to 4 times a month","2 to 3 times a week","4 or more times a week")
       ,c("Never","Less than monthly","Monthly","Weekly","Daily or almost daily") )
    , ncol=length(vscAuditC))
  colnames(msAuditC) <- vscAuditC 
  msAuditC
}

fnRep("number of audit-c questions answered")
vNofAnswered <- apply( !is.na(dfUkbData[,vscAuditC]), 1, sum )
tbl <- fnTable(vNofAnswered)
tbl
tbl/sum(tbl) # only a third of persons answered these questions

miAuditCScore <- fnInitMatrix( 1:nrow(dfUkbData), vscAuditC )
for( scAuditC in vscAuditC ){
  fnStr(scAuditC)
  vsuData <- sort(as.character(unique(dfUkbData[[scAuditC]])))
  vsuMapAuditC <- sort(as.character(unique(dfMapAuditC[[scAuditC]])))
  if( !all(vsuData %in% vsuMapAuditC) ) stop( "not all strings in data are in map")
  vsuResponse <- sort(unique(dfUkbData[[scAuditC]])) # sort to drop NA
  for( sResponse in vsuResponse){
    vbxScore <- dfMapAuditC[[scAuditC]] == sResponse
    if(any(is.na(vbxScore))) stop("bad auditc map")
    if(sum(vbxScore)!=1) stop("bad auditc map")
  
    vbx <- dfUkbData[[scAuditC]] == sResponse; vbx[is.na(vbx)] <- F
    miAuditCScore[vbx,scAuditC] <- dfMapAuditC$score[vbxScore]
  }
}
# if stem question asked then other two not asked so get values of NA
scStem <- "frequency_of_drinking_alcohol_f20414_0_0"
vbxStemIsZero <- fnNaToFalse( miAuditCScore[,scStem] == 0 )
fnTable(vbxStemIsZero)

vAuditC <- apply(miAuditCScore,1, sum) # score assigned only if all 3 questions are answered, NA causes sum to be NA
vAuditC[vbxStemIsZero] <- 0
# validate
fnTable(vNofAnswered[vbxStemIsZero]) # expect all 1
fnTable(vNofAnswered[!vbxStemIsZero]) # expect most to be 3
fnTable(vAuditC ) # range from 0 to 12

dfDerived$auditC <- vAuditC
dfDerived$bAuditCGt8 <- dfDerived$auditC > 8
dfDerived$bAuditCGte3 <- dfDerived$auditC >= 3
fnTable(dfDerived$bAuditCGt8)
fnTable(dfDerived$bAuditCGte3)




#### Number in household ###############################################

#Data-Field 709 Number in household
#
#ACE touchscreen question "Including yourself, how many people are living together in your household? (Include those who usually live in the house such as students living away from home during term, partners in the armed forces or professions such as pilots)"
#The following checks were performed:
#If answer < 1 then rejected
#If answer > 100 then rejected
#If answer > 12 then participant asked to confirm
#If the participant activated the Help button they were shown the message:
#If you live alone, enter 1.
#Include those who usually live in the house such as students living away from home during term, partners in the armed forces or professions such as pilots.
#Field 709 was collected from all participants except those who indicated they were living in a sheltered accommodation or in a care home, as defined by their answers to Field 670
#Coding 100291 defines 2 special values:
#-1 represents "Do not know"
#-3 represents "Prefer not to answer"
viFieldId <- c(709)
scNumInHouse <- fnGetMatchingFieldNames( viFieldId )
if(length(scNumInHouse)!=1) stop("expected only 1 col") # validate
dfCount <- dfUkbData %>% group_by(!!sym(scNumInHouse)) %>% summarise( n=n()) %>% ungroup %>% arrange(n)
par(mfrow=c(1,2))
try({ # wrapped in a try() as when run from RStudio often fails saying margins too large
  plot(x=dfCount[[scNumInHouse]], y=dfCount$n); abline(v=seq(0,500,by=5), col="grey")
  plot(x=dfCount[[scNumInHouse]], y=dfCount$n,log="y"); abline(v=seq(0,500,by=5), col="grey")
})
# winsorise
quantile(dfUkbData[[scNumInHouse]],prob=c(0.99,0.999,0.9999),na.rm=T)
scNumInHouseWin <- "numberInHousehold_wins20"
dfDerived[[scNumInHouse]] <- dfUkbData[[scNumInHouse]]
dfDerived[[scNumInHouseWin]] <- ifelse( dfUkbData[[scNumInHouse]] > 20, 20, dfUkbData[[scNumInHouse]])
range(dfDerived[[scNumInHouseWin]],na.rm=T)

# show distribution of number of people in house, raw and winsorised
par(mfrow=c(2,2))
try({ # wrapped in a try() as when run from RStudio often fails saying margins too large
  dfCount <- dfDerived %>% group_by(!!sym(scNumInHouse)) %>% summarise( n=n()) %>% ungroup %>% arrange(n)
  plot(x=dfCount[[scNumInHouse]], y=dfCount$n); abline(v=seq(0,500,by=5), col="grey")
  plot(x=dfCount[[scNumInHouse]], y=dfCount$n,log="y"); abline(v=seq(0,500,by=5), col="grey")
  dfCount <- dfDerived %>% group_by(!!sym(scNumInHouseWin)) %>% summarise( n=n()) %>% ungroup %>% arrange(n)
  plot(x=dfCount[[scNumInHouseWin]], y=dfCount$n); abline(v=seq(0,500,by=5), col="grey")
  plot(x=dfCount[[scNumInHouseWin]], y=dfCount$n,log="y"); abline(v=seq(0,500,by=5), col="grey")
})



#### Length of working week ####################################################

fnRep("Length of working week for main job")
#Data-Field 767
#Description:	Length of working week for main job
#ACE touchscreen question "In a typical WEEK, how many hours do you spend at work? (Do not include hours travelling to and from work)"
#The following checks were performed:
#If answer > 160 then rejected
#If answer < 1 then participant asked to confirm
#If answer > 74 then participant asked to confirm
#If the participant activated the Help button they were shown the message:
#If you have more than one 'current job' then answer this question for your MAIN job only.
#Field 767 was collected from all the participants who indicated they were in paid employment or self-employed, as defined by their answers to Field 6142
#Coding 100291 defines 2 special values:
#-1 represents "Do not know"
#-3 represents "Prefer not to answer"
viFieldId <- c(767)
scEmpHrsWeek <- fnGetMatchingFieldNames( viFieldId )
if(length(scEmpHrsWeek)!=1) stop("expected only 1 col") # validate

# winsorise
quantile(dfUkbData[,scEmpHrsWeek],prob=c(0.99,0.999),na.rm=T)
dfDerived$workHoursWeekly_winsorised84 <- ifelse( dfUkbData[,scEmpHrsWeek] > 84, 84, dfUkbData[,scEmpHrsWeek])
quantile(dfDerived$workHoursWeekly_winsorised84, na.rm=T)
range(dfDerived$workHoursWeekly_winsorised84,na.rm=T)




#### household income ###############################################

fnRep("income")
#Data-Field 738
#Description:	Average total household income before tax
#ACE touchscreen question "What is the average total income before tax received by your HOUSEHOLD?"
#If the participant activated the Help button they were shown the message:
#If you are unsure of annual household income here are
#the weekly and monthly equivalents:
#Annual Monthly Weekly
#less than £18,000 less than £1,500 less than £346
#£18,000 to £29,999 £1,500 to £2,499 £346 to £576
#£30,000 to £51,999 £2,500 to £4,333 £577 to £999
#£52,000 to £100,000 £4,334 to £8,333 £1000 to £1,923
#greater than £100,000 greater than £8,333 greater than £1,923
#Field 738 was collected from participants except those who indicated they were living in a sheltered accommodation or in a care home as defined by their answers to Field 670
viFieldId <- 738
scIncome <- fnGetMatchingFieldNames( viFieldId )
if(length(scIncome)!=1) stop("expected only 1 col") # validate
vscKeep <- c( vscKeep, scIncome )



#### housing tenure ###################################################

# Description:	Own or rent accommodation lived in
viFieldId <- c(680) # Own or rent accommodation lived in	Household
scRentOwnHouse <- fnGetMatchingFieldNames( viFieldId )
if(length(scRentOwnHouse)!=1) stop("expected single col") # validate
fnStr(dfUkbData[,scRentOwnHouse])
vscKeep <- c( vscKeep, scRentOwnHouse)

# investigate
fnTable(dfUkbData %>% dplyr::select(all_of(c(scRentOwnHouse,scIncome))) )
levels(dfUkbData[[scRentOwnHouse]])

# create a new coarsened variable
sFileMapOwnRentHome <- file.path( sDirAuxiliary, "mapOwnRentHome.csv" )
fnRep("read map for own rent home from file -", sFileMapOwnRentHome)
dfMapOwnRentHome <- read.csv(sFileMapOwnRentHome)
fnStr(dfMapOwnRentHome)
vRentOwnHome <- rep(NA,nrow(dfUkbData))
for( sValue in levels(dfUkbData[[scRentOwnHouse]]) ){
  vbx <- dfUkbData[[scRentOwnHouse]] == sValue; vbx[is.na(vbx)] <- F
  dfMapOwnRentHomeCurr <- dfMapOwnRentHome %>% filter( input==sValue )
  if(nrow(dfMapOwnRentHomeCurr)!=1) stop( "expected a match in dfMapOwnRentHome for -", sValue)
  vRentOwnHome[vbx] <- dfMapOwnRentHomeCurr$output
}
fnTable( dfUkbData[[scRentOwnHouse]], vRentOwnHome )
fnTable( vRentOwnHome )
vRentOwnHome <- factor( vRentOwnHome, levels=unique(dfMapOwnRentHome$output), order=T )
dfDerived$rentMortgageOwnHome <- vRentOwnHome



#### Qualifications ##########################################################

fnRep("Qualifications")
#Data-Field 6138
#Description:	Qualifications
#ACE touchscreen question "Which of the following qualifications do you have? (You can select more than one)"
#The following checks were performed:
#If code -7 was selected, then no additional choices were allowed.
#If code -3 was selected, then no additional choices were allowed.
#If the participant activated the Help button they were shown the message:
#A levels/AS levels and equivalent includes the Higher School Certificate
#O levels/GCSEs and equivalent includes the School Certificate.
#
viFieldId <- c(6138)
vscQualification <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscQualification])

# verify all cols have same levels
vsLevel <- NULL; for(sCol in vscQualification ){
  if( is.null(vsLevel)) { vsLevel <- levels(dfUkbData[[sCol]]); next }
  if(!all(vsLevel == levels(dfUkbData[[sCol]]))) stop("expected same factor levels in all cols")
}
vsLevel

# XXXX levels are misordered in original data, specify correct order here
#dfUkbData[1,vscQualification][1,1]
vsOrderedLevel <- c(
  "College or University degree"
  ,"Other professional qualifications eg: nursing, teaching"
  ,"NVQ or HND or HNC or equivalent"
  ,"A levels/AS levels or equivalent"
  ,"O levels/GCSEs or equivalent"
  ,"CSEs or equivalent"
  ,"None of the above"
  ,"Prefer not to answer")
# validate
vsLevel <- NULL; for(sCol in vscQualification ) vsLevel <- unique( c(vsLevel, levels(dfUkbData[[sCol]]) ) )
if( !all( vsLevel %in% vsOrderedLevel )) stop( "not covering all old education levels")
if( !all( vsOrderedLevel %in% vsLevel )) stop( "extra new education levels")
# reorder
for( sCol in vscQualification ) dfUkbData[[sCol]] <- ordered( dfUkbData[[sCol]], levels=rev(vsOrderedLevel) )
# XXXX for( sCol in vscQualification ) levels(dfUkbData[[sCol]]) <- rev(vsOrderedLevel) # XXXX BUG BUG BUG !!!!
levels(dfUkbData[[vscQualification[1]]])



fnRep("determine person's max education level")
miLevel <- suppressWarnings( sapply(dfUkbData[,vscQualification], function(x) (as.integer(x)) ) )
fnStr(miLevel)
# find max educ
viLevel <- suppressWarnings( apply(miLevel,1,max,na.rm=T) )  # warnings are for max being -Inf when all are NA
viLevel[viLevel==-Inf] <- NA
str(viLevel)
# convert to string
vsHighestEducAttainment <- levels(dfUkbData[[ vscQualification[1] ]])[viLevel]
fnStr(vsHighestEducAttainment)
# convert to factor
dfDerived$highestEducAttainment <- factor( vsHighestEducAttainment, levels(dfUkbData[[ vscQualification[1] ]]), ordered=T )
# validate
dfDerived$highestEducAttainment[1]
head(dfDerived$highestEducAttainment)
head(dfUkbData[,vscQualification])




#### employment status #################################################

fnRep("employment status")
# current employment status - 6142
viFieldId <- 6142
vscEmploymentStatus <- fnGetMatchingFieldNames( viFieldId )
vscEmploymentStatus

# verify all cols have same levels
vsLevel <- NULL; for(sCol in vscEmploymentStatus ){
  if( is.null(vsLevel)) { vsLevel <- levels(dfUkbData[[sCol]]); next }
  if(!all(vsLevel == levels(dfUkbData[[sCol]]))) stop("expected same factor levels in all cols")
}

# replace invalids with NA, but also in rest of person's answers
vsMatch <- c("Prefer not to answer","None of the above")
if( !all(vsMatch %in% levels(dfUkbData[,vscEmploymentStatus][,1]))) stop( "bug in matches") # validate
# XXXX could not replace loop with %in% vsMatch here
msEmpStatus <- as.matrix(dfUkbData[,vscEmploymentStatus])
mbPNTA <- F; for( sMatch in vsMatch) mbPNTA <- mbPNTA | msEmpStatus == sMatch # creates bool matrix
fnStr(mbPNTA)
vbx <- apply(mbPNTA,1,any,na.rm=T)
vbx %>% fnTable
dfUkbData[vbx,vscEmploymentStatus] %>% distinct
msEmpStatus[vbx,]
# replace invalids with NA, but also in rest of person's answers
msEmpStatus[vbx,] <- NA
unique(as.vector(msEmpStatus))

#### create dichotomous indicator variables for contrast of employment with various occupations
msEmpStatus <- as.matrix(dfUkbData[,vscEmploymentStatus])
vsValidLevel <- levels(dfUkbData[,vscEmploymentStatus][,1])
vsValidLevel <- vsValidLevel[ !vsValidLevel %in% vsMatch ]
vsValidLevel
mbEmpStatus <- fnInitMatrix( 1:nrow(dfUkbData), vsValidLevel, NA )
for( sLevel in colnames(mbEmpStatus)){
  fnStr(sLevel)
  vbxCurr <- apply(msEmpStatus,1, function(x) sLevel %in% x )
  print(fnTable(vbxCurr))
  mbEmpStatus[,sLevel] <- vbxCurr
}
# restore invalids
vbxNa <- apply(is.na(msEmpStatus),1, all )
mbEmpStatus[vbxNa,] <- NA
colnames(mbEmpStatus) <- paste0("bEmpStatus_",gsub(" ","_",colnames(mbEmpStatus)))
colnames(mbEmpStatus) <- gsub("-","",colnames(mbEmpStatus) ) # regression disliked regressor name containing '-' char
colnames(mbEmpStatus) <- gsub("/","",colnames(mbEmpStatus) ) # regression disliked regressor name containing '/' char
colnames(mbEmpStatus)
fnTable(mbEmpStatus)
# add employment booleans to derived
for( sCol in fnGetMatchingStrings( colnames(dfDerived), "bEmpStatus_" )) dfDerived [[sCol]] <- NULL
dfDerived <- cbind(dfDerived, mbEmpStatus)



#### blood pressure ####################################################

fnRep("blood pressure")
vix <- which(grepl( "systolic", dfUkbMeta$col.name, ignore.case=T) & dfUkbMeta$instance==0 )# & dfUkbMeta$array==0 )
dfUkbMeta[vix,] %>% as.data.frame
viFieldId <- c(
	# Field ID	Description	Category
	# 12677	# Central systolic blood pressure during PWA	Pulse wave analysis
	# 12683	# End systolic pressure during PWA	Pulse wave analysis
	# 12684	# End systolic pressure index during PWA	Pulse wave analysis
	# 22422	# LV end systolic volume	Left ventricular size and function
	# 24101	# LV end systolic volume	Cardiac and aortic function
	# 24107	# RV end systolic volume	Cardiac and aortic function
	# 12697	# Systolic brachial blood pressure	Pulse wave analysis
	# 12674	# Systolic brachial blood pressure during PWA	Pulse wave analysis
	4080	# Systolic blood pressure, automated reading	Blood pressure
	,93	# Systolic blood pressure, manual reading	Blood pressure
)
vscSystolic <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscSystolic])
# calc missingness
vsMissingness <- NULL; for( sCol in vscSystolic ) vsMissingness <- paste0( vsMissingness, ifelse( !is.na(dfUkbData[[sCol]]),"N","." ) )
fnTable(vsMissingness)

vNofReading <- apply(!is.na(dfUkbData[,vscSystolic]),1, sum)
fnTable(vNofReading) # 2 readings at most
vSystolicBP.mean <- apply(dfUkbData[,vscSystolic],1, mean, na.rm=T)
dfDerived$systolicBP <- vSystolicBP.mean

vix <- which(grepl( "diastolic", dfUkbMeta$col.name, ignore.case=T) & dfUkbMeta$instance==0 )# & dfUkbMeta$array==0 )
dfUkbMeta[vix,] %>% as.data.frame
viFieldId <- c(
	# Field ID	Description	Category
	4079	# Diastolic blood pressure, automated reading	Blood pressure  
	,94		# Diastolic blood pressure, manual reading	Blood pressure  
)
vscDiastolic <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscDiastolic])
# calc missingness
vsMissingness <- NULL; for( sCol in vscDiastolic ) vsMissingness <- paste0( vsMissingness, ifelse( !is.na(dfUkbData[[sCol]]),"N","." ) )
fnTable(vsMissingness)

vNofReading <- apply(!is.na(dfUkbData[,vscDiastolic]),1, sum)
fnTable(vNofReading) # 2 readings at most
vDiastolicBP.mean <- apply(dfUkbData[,vscDiastolic],1, mean, na.rm=T)
dfDerived$diastolicBP <- vDiastolicBP.mean



if(F){
fnRep("HDL cholesterol")
viFieldId <- c(
  # Field ID	Description	Category
  30690	# Cholesterol	Blood biochemistry
  ,30760	# HDL cholesterol	Blood biochemistry
)
vscCholHdl <- fnGetMatchingFieldNames( viFieldId, 0:99 )
head(dfUkbData[,vscCholHdl])

# Body fat percentage 
fnRep("Body fat percentage")
viFieldId <- c(23099) # Body fat percentage
vscBodyfat <- fnGetMatchingFieldNames(viFieldId, 0:99)
head(dfUkbData[, vscBodyfat])
}



if(F){
fnRep("family history")
viFieldId <- c(
  # Field ID	Description	Category
  20107	# Illnesses of father	Family history
  ,20110	# Illnesses of mother	Family history
  ,20111	# Illnesses of siblings	Family history
)
#Coding used is 1010 e.g.
# 13	Prostate cancer
# ...
# 1	Stroke
# -13	Prefer not to answer (group 1)
# -11	Do not know (group 1)
# -17	None of the above (group 1)
# -21	Do not know (group 2)
# -23	Prefer not to answer (group 2)
# -27	None of the above (group 2)
# Group 1 : Heart disease, Stroke, High blood pressure, Chronic bronchitis/emphysema, Alzheimer's disease/dementia, Diabetes.
# Group 2 : Parkinson's disease, Severe Depression, Lung cancer, Bowel cancer, Prostate cancer.

sreDontKnow <- "(Prefer not to answer \\(group 1\\))|(Do not know \\(group 1\\))"
sreDiag <- "Stroke"

# dad
vscFamilyHistory.dad <- fnGetMatchingFieldNames( viFieldId[1] )
fnStr(vscFamilyHistory.dad)
vbAffected.dad <- fnGetFamilyHistory( dfUkbData, vscFamilyHistory.dad, sreDontKnow, sreDiag )
# mum
vscFamilyHistory.mum <- fnGetMatchingFieldNames( viFieldId[2] )
fnStr(vscFamilyHistory.mum)
vbAffected.mum <- fnGetFamilyHistory( dfUkbData, vscFamilyHistory.mum, sreDontKnow, sreDiag )
# sib
vscFamilyHistory.sib <- fnGetMatchingFieldNames( viFieldId[3] )
fnStr(vscFamilyHistory.sib)
vbAffected.sib <- fnGetFamilyHistory( dfUkbData, vscFamilyHistory.sib, sreDontKnow, sreDiag )

# collate
dfFamilyHistory <- data.frame( bStroke.dad=vbAffected.dad, bStroke.mum=vbAffected.mum, bStroke.sib=vbAffected.sib )

# this will be used for dont knows
vNofObs <- apply( !is.na(dfFamilyHistory), 1, sum )
fnTable(vNofObs)

dfFamilyHistory$bFamilyHistoryOfStroke <- apply( dfFamilyHistory, 1, any, na.rm=T )
dfFamilyHistory$bFamilyHistoryOfStroke[ vNofObs==0 ] <- NA # correct for dont know
fnTable(dfFamilyHistory$bFamilyHistoryOfStroke)
head(dfFamilyHistory)

dfDerived <- cbind( dfDerived, dfFamilyHistory )
}




#### medication ############################################################

fnRep("prescriptions/treatments")
#### prescriptions/treatments
viFieldId <- c(
	# Field ID	Description	Category
	20003	# Treatment/medication code	Medications
	,137	# Number of treatments/medications taken	Field 137 is a count of the number of items for Current Field (20003)
)
vscTreatment <- fnGetMatchingFieldNames( viFieldId )
fnStr(vscTreatment)
fnStr(dfUkbData[, vscTreatment])



fnRep("regular medication self-report")
#Data-Field 6177
#Description:	Medication for cholesterol, blood pressure or diabetes
#Category:	Medication |> Health and medical history |> Touchscreen |> Assessment Centre
#Participants	227,364	 	Value Type	Categorical (multiple)	 	Sexed	Males only
#Data-Field 6153
#Description:	Medication for cholesterol, blood pressure, diabetes, or take exogenous hormones
#Category:	Medication |> Health and medical history |> Touchscreen |> Assessment Centre
#Participants	271,319	 	Value Type	Categorical (multiple)	 	Sexed	Females only
viFieldId <- c(
  6177 # males only
  ,6153 # females only
)
vscMedication <- fnGetMatchingFieldNames( viFieldId )
fnStr(dfUkbData[,vscMedication])
# put cols in matrix
msMedication <- as.matrix(dfUkbData[,vscMedication])
fnStr(msMedication)
vsuMedication <- sort(unique(as.vector(msMedication))) # sort() to get rid of NA
# convert into boolean matrix
mbTakingMed <- fnInitMatrix( dfUkbData[[scPersonId]], vsuMedication, NA)
for( sMed in vsuMedication ) mbTakingMed[,sMed] <- apply( msMedication==sMed, 1, any, na.rm=T )
# validate
apply(mbTakingMed,2,sum)
fnTable(msMedication=="Blood pressure medication")
fnTable(msMedication=="Oral contraceptive pill or minipill")

# identify persons who gave invalid response
vscInvalidResponse <- c("Do not know","Prefer not to answer")
vbInvalidResponse <- F
for( scInvalidResponse in intersect(vscInvalidResponse, colnames(mbTakingMed)) ) vbInvalidResponse <- vbInvalidResponse | mbTakingMed[,scInvalidResponse]
fnTable(vbInvalidResponse)
# identify persons who never answered question
vbxUnanswered <- ! apply( mbTakingMed, 1, any, na.rm=T )
fnTable(vbxUnanswered)
# see what these no response but not answered invalid look like
vbx <- (!vbInvalidResponse) & vbxUnanswered
fnTable(vbx)
msMedication[vbx,] %>% head(2)

# drop invalid response columns 
mbTakingMed <- mbTakingMed[, ! colnames(mbTakingMed) %in% vscInvalidResponse]

# add to dfDerived
colnames(mbTakingMed) <- paste0( "bRegularMed_", gsub(" ","_",colnames(mbTakingMed)) )
head(mbTakingMed)
dfDerived <- dfDerived %>% select( -matches("bRegularMed_"))
dfDerived <- cbind( dfDerived, mbTakingMed )



#### hospital inpatient ####################################################

# hospital diagnoses
# Category 2002
# Summary Diagnoses |> Hospital inpatient |> Health-related outcomes
viFieldId <- c(
   41270	# Diagnoses - ICD10
  ,41280	# Date of first in-patient diagnosis - ICD10
  ,41271	# Diagnoses - ICD9
  ,41281	# Date of first in-patient diagnosis - ICD9
  
  ,41202	# Diagnoses - main ICD10
  ,41262	# Date of first in-patient diagnosis - main ICD10
  ,41203	# Diagnoses - main ICD9
  ,41263	# Date of first in-patient diagnosis - main ICD9
  
  ,41204	# Diagnoses - secondary ICD10
  ,41205	# Diagnoses - secondary ICD9
  ,41201	# External causes
)
vscDiagnosis <- fnGetMatchingFieldNames( viFieldId )
fnStr(vscDiagnosis)
sort(fnGetMatchingStrings(vscDiagnosis, "0_0$"))

fnRep("get icd 10 diagnosis fields")
viFieldId <- c(41270) # icd10 diagnosis
vscDiagnosis_Icd10 <- fnGetMatchingFieldNames( viFieldId )
viFieldId <- c(41280) # icd10 diagnosis date
vscDiagnosisDate_Icd10 <- fnGetMatchingFieldNames( viFieldId )
fnStr(vscDiagnosis_Icd10)
fnStr(vscDiagnosisDate_Icd10)
if( ! fnSameInstanceArray( vscDiagnosis_Icd10, vscDiagnosisDate_Icd10 ) ) stop("incompatible col name vectors") # validate

fnRep("get icd 9 diagnosis fields")
viFieldId <- c(41271) # icd9 diagnosis
vscDiagnosis_Icd9 <- fnGetMatchingFieldNames( viFieldId )
viFieldId <- c(41281) # icd9 diagnosis date
vscDiagnosisDate_Icd9 <- fnGetMatchingFieldNames( viFieldId )
fnStr(vscDiagnosis_Icd9)
fnStr(vscDiagnosisDate_Icd9)
if( ! fnSameInstanceArray( vscDiagnosis_Icd9, vscDiagnosisDate_Icd9 ) ) stop("incompatible col name vectors") # validate



# investigate hospital diagnosis date range as part of finding censor date

fnRep("find min and max date for diagnosis - icd 9" ) # 6 mins
mDiagDateIcd9Range  <- suppressWarnings( dfUkbData[,vscDiagnosisDate_Icd9 ] %>% apply( 1, range, na.rm=T) )
mDiagDateIcd9Range  <- t(mDiagDateIcd9Range)
colnames(mDiagDateIcd9Range)  <- paste0("diagDateIcd9.", c("min","max"))
range(mDiagDateIcd9Range, na.rm=T) # "1980-12-02" "1996-03-30"
fnRep("find min and max date for diagnosis - icd 10") # 6 mins
mDiagDateIcd10Range <- suppressWarnings( dfUkbData[,vscDiagnosisDate_Icd10] %>% apply( 1, range, na.rm=T) )
mDiagDateIcd10Range <- t(mDiagDateIcd10Range)
colnames(mDiagDateIcd10Range) <- paste0("diagDateIcd10.",c("min","max"))
range(mDiagDateIcd10Range,na.rm=T) #

# find per centre min and max date of any diagnosis
# shows that reasonable right censoring date is 2022-10-20 across centres
# turns out this is misleading
dfDiagDateRange <- cbind( dfUkbData[,c(scPersonId,scAssessmentCentre)], cbind(mDiagDateIcd9Range,mDiagDateIcd10Range) )
dfTmp <- dfDiagDateRange %>% group_by( !!sym(scAssessmentCentre) ) %>% 
		summarise( n=n(), 
		           diagDate.min=min(c(diagDateIcd9.min,diagDateIcd10.min),na.rm=T), 
		           diagDate.max=max(c(diagDateIcd9.max,diagDateIcd10.max),na.rm=T) 
		           ) %>% as.data.frame
left_join( dfTmp, dfMapAssessmentCentreId ) %>% arrange( diagDate.max)




#### problematic alcohol phenotype ###################################

# determine prior problematic alcohol phenotype
fnRep("get icd10 exclusion for each condition")
lmDiagAndDate <- fnGetDiagnosisAndDateAsMatrices( dfUkbData, vscDiagnosis_Icd10, vscDiagnosisDate_Icd10 )
fnStr(lmDiagAndDate)
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(rr, "of", nrow(dfConditionIcdCode), ", condition=", dfConditionIcdCode$condition_long[rr])
  sreDiag <- NA; sreDiag <- dfConditionIcdCode$exclusion_regExp_icd10[rr]
  if(is.na(sreDiag) || sreDiag=="") { fnRep("skipping as regular expression not defined"); next }
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  fnRep( sCondition, "- icd10")
  
  # calculate whether the exclusion criteria are met
  sreDiag <- paste0( "(", sreDiag, ").*" ) # and any subcategory
  scExclusion <- NA; scExclusion <- paste("bExclusion",sCondition,"icd10", sep="_")
  vEarliestDate <- fnGetEarliestDateMatchingDiagnosis( lmDiagAndDate, sreDiag )
  # we exclude if they had the problematic alcohol phenotype prior/at assessment
  dfDerived[[scExclusion]] <- fnNaToFalse( vEarliestDate <= dfUkbData[[scAttendDate]] )
  # report
  fnRep("count for", scExclusion, "= TRUE is",sum(dfDerived[[scExclusion]]))
  cat("\n")
}

fnRep("get icd9 exclusion for each condition")
lmDiagAndDate <- fnGetDiagnosisAndDateAsMatrices( dfUkbData, vscDiagnosis_Icd9, vscDiagnosisDate_Icd9 )
fnStr(lmDiagAndDate)
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(rr, "of", nrow(dfConditionIcdCode), ", condition=", dfConditionIcdCode$condition_long[rr])
  sreDiag <- NA; sreDiag <- dfConditionIcdCode$exclusion_regExp_icd9[rr]
  if(is.na(sreDiag) || sreDiag=="") { fnRep("skipping as regular expression not defined"); next }
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  fnRep( sCondition, "- icd9")
  
  # calculate whether the exclusion criteria are met
  sreDiag <- paste0( "(", sreDiag, ").*" ) # and any subcategory
  scExclusion <- NA; scExclusion <- paste("bExclusion",sCondition,"icd9", sep="_")
  vEarliestDate <- fnGetEarliestDateMatchingDiagnosis( lmDiagAndDate, sreDiag )
  # we exclude if they had the problematic alcohol phenotype prior/at assessment
  dfDerived[[scExclusion]] <- fnNaToFalse( vEarliestDate <= dfUkbData[[scAttendDate]] )
  # report
  fnRep("count for", scExclusion, "= TRUE is",sum(dfDerived[[scExclusion]]))
  cat("\n")
}

fnRep("get exclusion for each condition")
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(dfConditionIcdCode$condition_long[rr])
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  vscExclusion <- NA; vscExclusion <- paste("bExclusion",sCondition,paste0("icd",9:10), sep="_")
  scExclusion <- NA; scExclusion <- paste("bExclusion",sCondition, sep="_")
  dfDerived[[scExclusion]] <- apply( dfDerived %>% dplyr::select( any_of(vscExclusion)), 1, any, na.rm=T)
  # report
  fnRep("count for", scExclusion, "= TRUE is",sum(dfDerived[[scExclusion]]))
}




#### hospital diagnosis #################################

fnRep("get earliest icd10 diagnosis for each condition")
lmDiagAndDate <- fnGetDiagnosisAndDateAsMatrices( dfUkbData, vscDiagnosis_Icd10, vscDiagnosisDate_Icd10 )
fnStr(lmDiagAndDate)
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(rr, "of", nrow(dfConditionIcdCode), ", condition=", dfConditionIcdCode$condition_long[rr])
  sreDiag <- NA; sreDiag <- dfConditionIcdCode$diagnosis_regExp_icd10[rr]
  if(is.na(sreDiag) || sreDiag=="") { fnRep("skipping as regular expression not defined"); next }
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  fnRep( sCondition, "- icd10")
  # find earliest date of matching diagnosis
  sreDiag <- paste0( "(", sreDiag, ").*" ) # and any subcategory
  scAffectedEarliest <- NA; scAffectedEarliest <- paste("hospDiag",sCondition,"icd10", sep="_")
  dfDerived[[scAffectedEarliest]] <- fnGetEarliestDateMatchingDiagnosis( lmDiagAndDate, sreDiag )

  # report
  fnRep("#affected =",sum(!is.na(dfDerived[[scAffectedEarliest]])))
  cat("\n")
}

fnRep("get earliest icd9 diagnosis for each condition")
lmDiagAndDate <- fnGetDiagnosisAndDateAsMatrices( dfUkbData, vscDiagnosis_Icd9, vscDiagnosisDate_Icd9 )
fnStr(lmDiagAndDate)
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(rr, "of", nrow(dfConditionIcdCode), ", condition=", dfConditionIcdCode$condition_long[rr])
  sreDiag <- NA; sreDiag <- dfConditionIcdCode$diagnosis_regExp_icd9[rr]
  if(is.na(sreDiag) || sreDiag=="") { fnRep("skipping as regular expression not defined"); next }
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  fnRep( sCondition, "- icd9")
  # find earliest date of matching diagnosis
  sreDiag <- paste0( "(", sreDiag, ").*" ) # and any subcategory
  scAffectedEarliest <- NA; scAffectedEarliest <- paste("hospDiag",sCondition,"icd9", sep="_")
  dfDerived[[scAffectedEarliest]] <- fnGetEarliestDateMatchingDiagnosis( lmDiagAndDate, sreDiag )
  
  # report
  fnRep("#affected =",sum(!is.na(dfDerived[[scAffectedEarliest]])))
  cat("\n")
}



# algorithm generated disorder onset date
if(F){ # not in dataset
c(
	# Category ID	Description	Items
	 45	# Asthma outcomes	2
	,46	# COPD outcomes	2
	,47	# Dementia outcomes	8
	,48	# End stage renal disease outcomes	2
	,49	# Motor neurone disease outcomes	2
	,44	# Myocardial infarction outcomes	6
	,50	# Parkinson's disease outcomes	8
	,43	# Stroke outcomes	8
)
}
if(F){
  viFieldId <- c(
	# Field ID	Description
	 42000	# Date of myocardial infarction
	,42001	# Source of myocardial infarction report
	,42002	# Date of STEMI
	,42003	# Source of STEMI report
	,42004	# Date of NSTEMI
	,42005	# Source of NSTEMI report
)
vscMyoInf <- fnGetMatchingFieldNames( viFieldId )
fnStr(vscMyoInf)
}



dfDerived <- left_join( dfDerived, dfUkbData[,c(scPersonId,scAttendDate)] )

# the following block of code is a simulation study
# it shows that the right censoring time minus the time of the last event on average = (1/probEvent) - 1
if(F) for(ii in 1:20){
	probEvent <- 0.05
	mbEvent <- matrix( rbernoulli( n=1e7, probEvent), ncol=1000 )
	fnStr(mean(1000 - apply( mbEvent, 1, function(x) max(c(0,which(x))))))
}




#### earliest diagnosis date #####################################################

fnRep("get earliest diagnosis for each condition")
for( rr in seq_len(nrow(dfConditionIcdCode))){
  fnRep(dfConditionIcdCode$condition_long[rr])
  sCondition <- dfConditionIcdCode$condition_short[rr]
  
  # get vector of diagnosis date fields
  scAffectedAtDeath <- paste("deathDiag",sCondition, sep="_")
  scAffectedAtDeath4k <- paste("death4kDiag",sCondition, sep="_")
  vscAffectedEarliest <- paste("hospDiag",sCondition,paste0("icd",9:10), sep="_")
  vscAffectedEarliest <- c( vscAffectedEarliest,scAffectedAtDeath,scAffectedAtDeath4k)
  
  # find earliest diagnosis date
  scAffectedEarliest <- paste("earliestDiag",sCondition, sep="_")
  dfDerived[[scAffectedEarliest]] <- NA
  for(sCol in vscAffectedEarliest ) {
    dfDerived[[scAffectedEarliest]] <- pmin( dfDerived[[scAffectedEarliest]], dfDerived[[sCol]], na.rm=T )
  }
  # above line creates number of epoch days so convert to Date
  dfDerived[[scAffectedEarliest]] <- as.Date( dfDerived[[scAffectedEarliest]] )
  
  # report
  fnRep("#affected =",sum(!is.na(dfDerived[[scAffectedEarliest]])))
}




#### investigate event dates to determine right censoring date for survival analysis ##############################

fnRep("investigate event dates to determine right censoring date for survival analysis")



fnRep("create a plot of UKB baseline attendance date")
# each assessment centre recruits over a short interval, e.g. a year
fnPlotCmfEventDate( left_join( dfUkbData[,vscBasicInfo], dfMapAssessmentCentreId), scAttendDate )


fnRep("set right censoring for death 40k baseline dataset")

# plots of cum mass fns of event date by assessment centre
scEventDate <- "date_of_death_f40000_0_0"
fnPlotCmfEventDate( left_join( dfUkbData[,c(vscBasicInfo,scEventDate)], dfMapAssessmentCentreId ), scEventDate )
# looking through the plots we see no problematic distributions and similar latest death date across centres
# this matches with - https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates
# we will take the right censoring from - https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates

# create right censor criteria
dfRightCensorCurr <- dfMapAssessmentCentreId %>% select( country) %>% distinct()
dfRightCensorCurr$scEventDate <- scEventDate
dfRightCensorCurr$rightCensoringDate <- "2022-11-30"

sFileRightCensoring <- paste("rightCensoringDate",scEventDate,"csv", sep=".")
fnRep("write right censoring date to file -", sFileRightCensoring)
write.csv(dfRightCensorCurr, file=sFileRightCensoring, row.names=F )



fnRep("set right censoring for death field from death file")

# plots of cum mass fns of event date by assessment centre
scEventDate <- "date_of_death"
fnPlotCmfEventDate( dfDerived, scEventDate )
# looking through the plots seems identical to death40k
# looking through the plots we see no problematic distributions and similar latest death date across centres
# this matches with - https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates
# we will take the right censoring from - https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates

# create right censor criteria
dfRightCensorCurr <- dfMapAssessmentCentreId %>% select( country) %>% distinct()
dfRightCensorCurr$scEventDate <- scEventDate
dfRightCensorCurr$rightCensoringDate <- "2022-11-30"

sFileRightCensoring <- paste("rightCensoringDate",scEventDate,"csv", sep=".")
fnRep("write right censoring date to file -", sFileRightCensoring)
write.csv(dfRightCensorCurr, file=sFileRightCensoring, row.names=F )



fnRep("set right censoring for hospitalisation dates from hesin")
for( scEventDate in c("epistart","admidate") ){
  fnStr(scEventDate)

  # however the cmfs show problems for Scotland and Wales
  # truncated version shows tails more clearly
  #fnPlotCmfEventDate( dfHesin %>% filter( !!sym(scEventDate)>="2006-01-01"), scEventDate )
  fnPlotCmfEventDate( dfHesin %>% filter( !!sym(scEventDate)>="2020-01-01"), scEventDate )
  
  # looking through plots we see problematic distributions at tail for Scotland and Wales
  # this matches with - https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates
  # we will take the right censoring from - https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates
  dfRightCensorCurr <- dfMapAssessmentCentreId %>% select( country) %>% distinct()
  dfRightCensorCurr$scEventDate <- scEventDate
  dfRightCensorCurr$rightCensoringDate <- NA
  dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="England" ] <- "2022/09/30"
  dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="Scotland"] <- "2022/08/31"
  dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="Wales"   ] <- "2022/05/31"
  dfRightCensorCurr
  
  sFileRightCensoring <- paste("rightCensoringDate",scEventDate,"csv", sep=".")
  fnRep("write right censoring date to file -", sFileRightCensoring)
  write.csv(dfRightCensorCurr, file=sFileRightCensoring, row.names=F )
}



fnRep("set right censoring for earliest diagnoses fields in baseline dataset")
vscEventDate <- paste0( "earliestDiag_",dfConditionIcdCode$condition_short )
for( scEventDate in vscEventDate ){
  fnStr(scEventDate)
  
  fnRep( "create empirical cmf plot for date -", scEventDate )
  # truncated to after start of recruitment
  #fnPlotCmfEventDate( left_join( dfDerived %>% filter( !!sym(scEventDate)>="2006-01-01"), dfMapAssessmentCentreId), scEventDate )
  # shows cut-off better
  fnPlotCmfEventDate( left_join( dfDerived %>% filter( !!sym(scEventDate)>="2015-01-01"), dfMapAssessmentCentreId), scEventDate )
  
  # looking through plots we see problematic distributions (i) at tail for Scotland, and (ii) very early for Wales
  dfRightCensorCurr <- dfMapAssessmentCentreId %>% select( country) %>% distinct()
  dfRightCensorCurr$scEventDate <- scEventDate
  dfRightCensorCurr$rightCensoringDate <- NA
  dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="England" ] <- "2022/09/30"
  dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="Scotland"] <- "2021/07/31" # !!!!
  dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="Wales"   ] <- "2016/04/30" # !!!!
  dfRightCensorCurr
  
  sFileRightCensoring <- paste("rightCensoringDate",scEventDate,"csv", sep=".")
  fnRep("write right censoring date to file -", sFileRightCensoring)
  write.csv(dfRightCensorCurr, file=sFileRightCensoring, row.names=F )
}

# plot date cmfs for appendix
fnRep("plot date cmfs for appendix - evidence for end of followup dates")
vscEventDate <- paste0( "earliestDiag_",dfConditionIcdCode$condition_short )
vscEventDate <- "earliestDiag_EssentialHypertension"
for( scEventDate in vscEventDate ){
  dfDerivedCurr <- left_join( dfDerived %>% filter( !!sym(scEventDate)>="2015-01-01"), 
                              dfMapAssessmentCentreId )
  for( sCountryCurr in unique(dfDerived$country) ){
    fnRep( "plot empirical cmf for -", scEventDate, sCountryCurr)
    
    ppp <- fnDateCmfPlotToGgplot( dfDerivedCurr %>% filter( country==sCountryCurr ), scEventDate )
    
    # plot to file
    sPathPlotPrefix <- file.path( ".", paste("dateCmf",scEventDate,sCountryCurr, sep="." ) )
    fnPlotToFileMultiFormat( ppp, sPathPlotPrefix, width=11, height=4 )
  }
}




#### this event date is the baseline field(s) for any ICD 9 diag
scEventDate <- "diagDateIcd9"
# this was previously done and doesn't impact on right censoring

#### this event date is the baseline field(s) for any ICD 10 diag
scEventDate <- "diagDateIcd10"
ldfDiagDate <- list()
for( scDiagDate in rev(vscDiagnosisDate_Icd10) ){ 
  dfTmp <- dfUkbData %>% select( all_of( c(scPersonId, scAssessmentCentre, scDiagDate) ) ) %>% 
    filter(!is.na(!!sym(scDiagDate)))
  vsRename <- scDiagDate
  names(vsRename) <- scEventDate
  dfTmp <- dfTmp %>% rename( all_of(vsRename) )
  # collate
  ldfDiagDate[[scDiagDate]] <- dfTmp
}
#sapply(ldfDiagDate,nrow)
dfDiagDate <- do.call( rbind, ldfDiagDate )

# however the cmfs show problems for Scotland
# truncated to after start of recruitment
#fnPlotCmfEventDate( left_join(dfDiagDate  %>% filter( !!sym(scEventDate)>="2006-01-01"), dfMapAssessmentCentreId), scEventDate )
# this version for identifying cut off for Wales
#fnPlotCmfEventDate( left_join(dfDiagDate  %>% filter( !!sym(scEventDate)>="2016-01-01" & !!sym(scEventDate)<"2018-01-01"), dfMapAssessmentCentreId), scEventDate )
fnPlotCmfEventDate( left_join(dfDiagDate  %>% filter( !!sym(scEventDate)>="2016-01-01"), dfMapAssessmentCentreId), scEventDate )

# looking through plots we see problematic distributions at tail for Scotland, and very early for Wales
dfRightCensorCurr <- dfMapAssessmentCentreId %>% select( country) %>% distinct()
dfRightCensorCurr$scEventDate <- scEventDate
dfRightCensorCurr$rightCensoringDate <- NA
dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="England" ] <- "2022/10/31"
dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="Scotland"] <- "2021/08/31" # !!!!
dfRightCensorCurr$rightCensoringDate[dfRightCensorCurr$country=="Wales"   ] <- "2016/05/31" # !!!!
dfRightCensorCurr

sFileRightCensoring <- paste("rightCensoringDate",scEventDate,"csv", sep=".")
fnRep("write right censoring date to file -", sFileRightCensoring)
write.csv( dfRightCensorCurr, file=sFileRightCensoring, row.names=F )





#### exclude - prior to baseline diagnosis #####################################

fnRep("calc for each condition whether earliest diagnosis is prior or at (ie zero survial time) UKB assessment")
for( rr in 1:nrow(dfConditionIcdCode)){
  fnRep(dfConditionIcdCode$condition_long[rr])
  sCondition <- NA; sCondition <- dfConditionIcdCode$condition_short[rr]
  scAffectedEarliest <- NA; scAffectedEarliest <- paste("earliestDiag",sCondition, sep="_")
  scPriorCondition <- NA; scPriorCondition <- paste("bPriorCondition",sCondition, sep="_")
  dfDerived[[scPriorCondition]] <- dfDerived[[scAffectedEarliest]] <= dfUkbData[,scAttendDate]
  dfDerived[ is.na(dfDerived[[scPriorCondition]]), scPriorCondition ] <- F # false in those who have no event
  #fnStr(fnTable(dfDerived[[scPriorCondition]]))
  fnRep("#prior =",sum((dfDerived[[scPriorCondition]])))
}

# validate
dfDerived %>% dplyr::select( all_of(scAttendDate), starts_with("earliest")) %>% head
dfDerived %>% dplyr::select( starts_with("bPriorCondition")) %>% head

# report
for(sCondition in dfConditionIcdCode$condition_short ){
  fnStr(sCondition)
  dfTmp <- dfDerived %>% select( matches(sCondition))
  print(fnSS(dfTmp))
}



#### exclude - mismatched diagnosis date and code #####################################

fnRep("get diagnosis and date mismatches for icd10")
lmDiagAndDate <- fnGetDiagnosisAndDateAsMatrices( dfUkbData, vscDiagnosis_Icd10, vscDiagnosisDate_Icd10 )
# another GOTCHA - with() searches from variables msDiag, miDate before looking for lmDiagAndDate$miDate
#mbMatch <- with( lmDiagAndDate, is.na(msDiag)==is.na(miDate) )
vbxR <- apply( !lmDiagAndDate$mbMatch, 1, any)
vbxC <- apply( !lmDiagAndDate$mbMatch, 2, any)
fnRep( "number of mismatches between diag and date =", sum(as.vector(!lmDiagAndDate$mbMatch)) )
fnRep( "number of rows with a mismatch =",sum(vbxR))
fnRep( "number of cols with a mismatch =",sum(vbxC))
scDiagAndDateMismatch <- paste("bDiagAndDateMismatch",paste0("icd10"), sep="_")
dfDerived[[scDiagAndDateMismatch]] <- vbxR
fnRep("#mismatches =",sum((dfDerived[[scDiagAndDateMismatch]])))

fnRep("get diagnosis and date mismatches for icd9")
lmDiagAndDate <- fnGetDiagnosisAndDateAsMatrices( dfUkbData, vscDiagnosis_Icd9, vscDiagnosisDate_Icd9 )
vbxR <- apply( !lmDiagAndDate$mbMatch, 1, any)
vbxC <- apply( !lmDiagAndDate$mbMatch, 2, any)
fnRep( "number of mismatches between diag and date =", sum(as.vector(!lmDiagAndDate$mbMatch)) )
fnRep( "number of rows with a mismatch =",sum(vbxR))
fnRep( "number of cols with a mismatch =",sum(vbxC))
scDiagAndDateMismatch <- paste("bDiagAndDateMismatch",paste0("icd9"), sep="_")
dfDerived[[scDiagAndDateMismatch]] <- vbxR
fnRep("#mismatches =",sum((dfDerived[[scDiagAndDateMismatch]])))

fnRep("calc global mismatches")
vscDiagAndDateMismatch <- paste("bDiagAndDateMismatch",paste0("icd",9:10), sep="_")
scDiagAndDateMismatch <- "bDiagAndDateMismatch"
dfDerived[[scDiagAndDateMismatch]] <- F
for(sCol in vscDiagAndDateMismatch ) dfDerived[[scDiagAndDateMismatch]] <- dfDerived[[scDiagAndDateMismatch]] | dfDerived[[sCol]]
# report
fnRep("#diag and date mismatched =",sum(dfDerived[[scDiagAndDateMismatch]]))




#### create survival analysis regressands ################################################

fnRep("create survival analysis regressands")
for( scCondition in dfConditionIcdCode$condition_short ){
  scEventDate <- paste0( "earliestDiag_", scCondition )
  fnStr(scEventDate)
  
  sFileRightCensoring <- paste( "rightCensoringDate",scEventDate,"csv", sep=".")
  if(!file.exists(sFileRightCensoring)) stop("missing file - ",sFileRightCensoring)
  dfRightCensoringDate <- read.csv( file=sFileRightCensoring )
  # cast strings to Date  
  dfRightCensoringDate$rightCensoringDate <- as.Date(dfRightCensoringDate$rightCensoringDate, format="%Y/%m/%d")
  fnStr(dfRightCensoringDate)
  
  dfDerived <- fnAddSurvivalRegressandToDerived( dfUkbData, dfDerived, scEventDate, dfRightCensoringDate )
}
  


fnRep("identify participants with zero followup time")
for( scConditionShort in dfConditionIcdCode$condition_short ){
  fnStr(scConditionShort)
  scDaysToDiag <- paste("iDaysTo_earliestDiag",scConditionShort, sep="_")
  vbxZeroFollowupTime <- fnNaToFalse( dfDerived[[scDaysToDiag]]==0 )
  fnRep( "#ZeroFollowupTime =", sum(vbxZeroFollowupTime))
  # add criterion to dfDerived
  scZeroFollowupTime <- paste("bZeroFollowupTime",scConditionShort, sep="_")
  dfDerived[[scZeroFollowupTime]] <- NULL
  dfDerived[[scZeroFollowupTime]] <- vbxZeroFollowupTime
}



fnRep("show how icd10 and icd 9 codes are distributed by assessment centre")
dfTmp <- dfUkbData %>% dplyr::select( all_of( c(scPersonId, scAssessmentCentre)) )
dfTmp <- left_join( dfTmp, dfMapAssessmentCentreId ) # add nice names of assessment centres
dfTmp$nofDiagnosis_Icd10 <- apply( !is.na(dfUkbData[,vscDiagnosis_Icd10]), 1, sum )
dfTmp$nofDiagnosis_Icd9  <- apply( !is.na(dfUkbData[,vscDiagnosis_Icd9 ]), 1, sum )
dfTmp$bAnyDiagnosis_Icd10 <- dfTmp$nofDiagnosis_Icd10 > 0
dfTmp$bAnyDiagnosis_Icd9  <- dfTmp$nofDiagnosis_Icd9  > 0
dfTmp$bAnyDiagnosis  <- with( dfTmp, bAnyDiagnosis_Icd10 | bAnyDiagnosis_Icd9 )
dfIcdByAssessmentCentre <- dfTmp %>% group_by( assessmentCentre ) %>% summarise(n=n(), any.prev.icd10=mean(bAnyDiagnosis_Icd10), any.prev.icd9=mean(bAnyDiagnosis_Icd9), any.prev=mean(bAnyDiagnosis))
dfIcdByAssessmentCentre$prop_icd10 <- with( dfIcdByAssessmentCentre, any.prev.icd10/ any.prev )
dfIcdByAssessmentCentre$prop_icd9  <- with( dfIcdByAssessmentCentre, any.prev.icd9 / any.prev )
# report
# Glasgow and Edinburgh have 62% icd 9, the others have <1%, typically 0.2%, Wrexham 0.73%
dfIcdByAssessmentCentre %>% arrange( -any.prev.icd9) %>% as.data.frame



if(F){
# we do not have ICD9 codes for some of the comorbidity regressors
# therefore we will exclude centres where ICD9 codes was used more and retain only ICD10 assessment centres
fnRep("determine exclusions based on icd 9 being used in assessment centre")
vsExcludedAssessmentCentre <- c("Glasgow","Edinburgh","Wrexham")
vsExcludedAssessmentCentreId <- (dfMapAssessmentCentreId %>% filter( assessmentCentre %in% vsExcludedAssessmentCentre ))$id
dfDerived$bExcludeByIcd9AssessmentCentre <- dfUkbData[[scAssessmentCentre]] %in% vsExcludedAssessmentCentreId
fnTable(dfDerived$bExcludeByIcd9AssessmentCentre)
}


if(F){
fnRep("calc prior condition exclusions")
# See https://qrisk.org/three
# - This calculator is only valid if you do not already have a diagnosis of coronary heart disease (including angina or heart attack) or stroke/transient ischaemic attack
vscPriorCondition <- fnGetMatchingStrings( colnames(dfDerived), "^bPriorCondition")
#vscPriorCondition
vscExcludeByPriorCondition <- c("bPriorCondition_HeartAttack","bPriorCondition_Angina" , "bPriorCondition_Stroke","bPriorCondition_TransIscAtt")
vNofPriorCondition <- apply( dfDerived[, vscExcludeByPriorCondition], 1, sum, na.rm=T)
dfDerived$bExcludeByPriorCondition <- vNofPriorCondition > 0
fnTable(dfDerived$bExcludeByPriorCondition)
}

if(F){
##Exclusion
# bExcludeByIcd9AssessmentCentre
sum((dfDerived %>% group_by( !!!syms(c(vscExcludeByPriorCondition, vscExclude)) ) %>% summarise(n=n()) %>% arrange(-n) %>% filter(bExcludeByIcd9AssessmentCentre) %>% as.data.frame())$n)

#bPriorCondition_HeartAttack
sum((dfDerived %>% group_by( !!!syms(c(vscExcludeByPriorCondition, vscExclude)) ) %>% summarise(n=n()) %>% arrange(-n) %>% filter(bPriorCondition_HeartAttack) %>% as.data.frame())$n)

#bPriorCondition_Angina
sum((dfDerived %>% group_by( !!!syms(c(vscExcludeByPriorCondition, vscExclude)) ) %>% summarise(n=n()) %>% arrange(-n) %>% filter(bPriorCondition_Angina) %>% as.data.frame())$n)

#bPriorCondition_Stroke
sum((dfDerived %>% group_by( !!!syms(c(vscExcludeByPriorCondition, vscExclude)) ) %>% summarise(n=n()) %>% arrange(-n) %>% filter(bPriorCondition_Stroke) %>% as.data.frame())$n)

#bPriorCondition_TransIscAtt
sum((dfDerived %>% group_by( !!!syms(c(vscExcludeByPriorCondition, vscExclude)) ) %>% summarise(n=n()) %>% arrange(-n) %>% filter(bPriorCondition_TransIscAtt) %>% as.data.frame())$n)



dfDerived$bExclude <- with( dfDerived, bExcludeByPriorCondition | bExcludeByIcd9AssessmentCentre )
fnTable(dfDerived$bExclude)
#fnTable((dfDerived %>% dplyr::select(bExcludeByIcd9AssessmentCentre, bExcludeByPriorCondition)))
}


if(F){
  sFileDerivedEtc <- "dfDerivedEtc.rds"
  fnRep("save dfDerived etc to file -", sFileDerivedEtc)
  saveRDS( list(dfDerived=dfDerived, dfAdiposity=dfAdiposity, vscKeep=vscKeep), file=sFileDerivedEtc )
  date()
}



#### anthropomorphic measures #######################################

fnRep("anthropomorphic measures")
scWeight <- "weight_f21002_0_0"
scHeight <- "standing_height_f50_0_0"
scWaist <- "waist_circumference_f48_0_0"
scHip <- "hip_circumference_f49_0_0"
vscAnthropomorphic <- c(scWeight,scHeight,scWaist,scHip)
names(vscAnthropomorphic) <- c("weight","height","waist","hip")

fnRep("reasons for skipping anthropomorphic measures")
scWeight_skipReason <- "reason_for_skipping_weight_f20041_0_0"
scHeight_skipReason <- "reason_for_skipping_standing_height_f20047_0_0"
scWaist_skipReason <- "reason_for_skipping_waist_f20045_0_0"
scHip_skipReason <- "reason_for_skipping_hip_measurement_f20046_0_0"
vscAnthropomorphicSkipReason <- c(scWeight_skipReason,scHeight_skipReason,scWaist_skipReason,scHip_skipReason)
names(vscAnthropomorphicSkipReason) <- names(vscAnthropomorphic)[1:length(vscAnthropomorphicSkipReason)]

fnRep("compare missingness of physical and their corresponding skipping reason variable")
# compare missingness of measure and skipping reason we see that 
# - if the variable is observed there is no skip reason (tick)
# - a skip reason is not supplied for every missing value
for( sAnthropomorphic in unique(names(vscAnthropomorphic)) ){
  fnRep("missingness for -",sAnthropomorphic)
  dfbTmp <- as.data.frame(!is.na(dfUkbData[,fnGetMatchingStrings(c(vscAnthropomorphic,vscAnthropomorphicSkipReason), sAnthropomorphic)]))
  print(fnTable(dfbTmp))
}

fnRep("investigate skipping reasons")
# strange that the skipping reason fields are strings rather than factors
# however the values match those in the appropriate coding
# - https://biobank.ndph.ox.ac.uk/showcase/coding.cgi?id=47
# so I don't see a problem 
vbxObs <- F; for(sCol in vscAnthropomorphicSkipReason) vbxObs <- vbxObs | !is.na(dfUkbData[[sCol]])
dfTmp <- dfUkbData[vbxObs,] %>% select( all_of(as.vector(c(vscAnthropomorphic,vscAnthropomorphicSkipReason)))) # as.vector needed to strip away duplicate names
fnStr(dfTmp)
head(dfTmp)
for(sCol in vscAnthropomorphicSkipReason){
  fnRep("freq of values for -", sCol)
  print( fnTable(dfUkbData[[sCol]]) )
}




#### ADIOPOSITY #####################################################

scMachineBmi <- "body_mass_index_bmi_f23104_0_0"
scBmi <- "body_mass_index_bmi_f21001_0_0"
scBodyFat <- "body_fat_percentage_f23099_0_0"

# create adiposity dataset
# the as.vector() was required or else columns renamed to names()
dfAdiposity <- dfUkbData %>% 
  select( all_of( c(scPersonId, scSex, as.vector(vscAnthropomorphic), scBmi, scMachineBmi, scBodyFat )))

# calc waist height and waist hip ratios
scWHtRatio <- "WHtRatio"
scWHpRatio <- "WHpRatio"
dfAdiposity[[scWHtRatio]] <- dfAdiposity[[scWaist]] / dfAdiposity[[scHeight]]
dfAdiposity[[scWHpRatio]] <- dfAdiposity[[scWaist]] / dfAdiposity[[scHip]]
head(dfAdiposity)
vscAdiposity <- c(scBmi,scBodyFat,scWHpRatio,scWHtRatio)
#fnSS(dfAdiposity)


# beautiful plot
dfAdiposity2 <- dfAdiposity
#dfAdiposity2 <- dfAdiposity2 %>% filter( !bExclude_outlier )
dfAdiposity2 <- dfAdiposity2 %>% slice_sample(n=1e4)
#dfAdiposity2 <- rbind( dfAdiposity2, dfAdiposityMinMax )
#dfAdiposity2 <- rbind( dfAdiposity2, dfAdipositySansOutlierMinMax )
dfAdiposity2 <- dfAdiposity2 %>% select( all_of(c(scSex, vscAdiposity))) %>% as.data.frame
names(vscAdiposity) <- c("BMI","Body Fat %", "Waist Hip Ratio", "Waist Height Ratio")
vsColour <- fnMakeColourVector( dfAdiposity2[[scSex]])
vsColour <- fnMakeColourTransparent(unique(head(vsColour)), alpha=128)
vsRename <- c( sex=scSex, vscAdiposity )
dfAdiposity2 <- dfAdiposity2 %>% rename( all_of(vsRename) )
fnStr(dfAdiposity2)
fnSS(dfAdiposity2)

# Create a scatterplot matrix using ggpairs()
# warning promoted to error so suppress
p <- suppressWarnings( # missingness in the adiposity measures causes warnings
        ggpairs( dfAdiposity2, aes(colour = sex ),
           title = "Scatterplot matrix of adiposity data",
           upper = list(continuous = wrap(ggally_cor, digits=2, stars = F)),
           lower = list(continuous = wrap("points", pch=".", alpha=0.3) ) ) +
        scale_colour_manual(values = vsColour ) +
        scale_fill_manual(values = vsColour ) 
        )
p <- p + labs( caption=paste("#samples =",nrow(dfAdiposity2)))

# plot to file
sPathPlotPrefix <- file.path( ".", paste("pairsPlot","adiposity", sep="." ) )
suppressWarnings( # missingness in the adiposity measures causes warnings
  fnPlotToFileMultiFormat( p, sPathPlotPrefix, width=9, height=7.5 )
)



#sPathAdiposityCategories <- "../auxiliary/AdiposityCategories.csv"
#read.csv( file=sPathAdiposityCategories)

vscAdiposityLevel <- NULL

fnRep("create an adiposity ordinal by coarsening BMI")
# https://en.wikipedia.org/wiki/Body_mass_index
vAdiposityThr <- c(0,18.5,25,30)
vsAdiposityLevel <- c("underweight","normal","overweight","obese")
scAdiposityLevel <- "bmi_level"
dfAdiposity[[scAdiposityLevel]] <- fnMapNumericToOrdinal( dfUkbData[[scBmi]], vAdiposityThr, vsAdiposityLevel )
# report proportion per strata
fnTable(dfAdiposity[[scAdiposityLevel]])
fnProportion(fnTable(dfAdiposity[[scAdiposityLevel]]))
# report proportion per strata by sex
dfTmp <- dfAdiposity %>% group_by( !!!syms(c(scSex,scAdiposityLevel)) ) %>% summarise( n=n())
dfTmp2 <- dfAdiposity %>% group_by( !!!syms(c(scSex)) ) %>% summarise( n.sex.sum=n())
dfTmp <- left_join(dfTmp,dfTmp2)
dfTmp$percentage <- 100*with( dfTmp, n/n.sex.sum )
dfTmp %>% arrange( !!sym(scAdiposityLevel))

dfCutOff <- data.frame( categroical=scAdiposityLevel, sourceVariable=scBmi, cutOff=vAdiposityThr, level=vsAdiposityLevel)

# write cut-offs to file
sFileAdiposityLevel <- paste("adiposityCutOffs",scAdiposityLevel,"csv", sep=".")
sPathAdiposityLevel <- file.path( ".",sFileAdiposityLevel)
fnRep("write cut-offs to file -", sPathAdiposityLevel)
write.csv(dfCutOff,file=sPathAdiposityLevel,row.names=F)

# collate
vscAdiposityLevel <- c( vscAdiposityLevel, scAdiposityLevel )



fnRep("create an adiposity ordinal by percentage body fat")
scAdiposity <- scBodyFat
scAdiposityLevel <- "bodyFat_level"
vProb <- c(0, 0.01, 0.26, 0.75)
vsAdiposityLevel <- c("underweight","normal","overweight","obese")
dfAdiposity <- fnCreateCategoricalAdiposity( dfAdiposity, scAdiposityLevel, scAdiposity, vProb, vsAdiposityLevel )

# collate
vscAdiposityLevel <- c( vscAdiposityLevel, scAdiposityLevel )



fnRep("create an adiposity ordinal by coarsening WHtRatio")
# thresholds are from - October 2022 NICE guidelines recommend boundary values for WHtR
# https://en.wikipedia.org/wiki/Waist-to-height_ratio
scAdiposity <- scWHtRatio
scAdiposityLevel <- "WHtRatio_level"
vProb <- c(0, 0.01, 0.26, 0.75)
vsAdiposityLevel <- c("underweight","normal","overweight","obese")
dfAdiposity <- fnCreateCategoricalAdiposity( dfAdiposity, scAdiposityLevel, scAdiposity, vProb, vsAdiposityLevel )

# collate
vscAdiposityLevel <- c( vscAdiposityLevel, scAdiposityLevel )



fnRep("create an adiposity ordinal by coarsening WHpRatio")
scAdiposity <- scWHpRatio
scAdiposityLevel <- "WHpRatio_level"
vProb <- c(0, 0.01, 0.26, 0.75)
vsAdiposityLevel <- c("underweight","normal","overweight","obese")
dfAdiposity <- fnCreateCategoricalAdiposity( dfAdiposity, scAdiposityLevel, scAdiposity, vProb, vsAdiposityLevel )

# collate
vscAdiposityLevel <- c( vscAdiposityLevel, scAdiposityLevel )
vscAdiposityLevel



# compare categorised adiposity measures
dfAdiposity %>% select(bmi_level,WHtRatio_level) %>% fnTable
dfAdiposity %>% select(bmi_level,WHpRatio_level) %>% fnTable
dfAdiposity %>% select(WHtRatio_level,WHpRatio_level) %>% fnTable
dfAdiposity %>% filter(WHpRatio_level=="obese" & bmi_level=="underweight") %>% str
dfAdiposity %>% filter(WHpRatio_level=="underweight" & bmi_level=="obese") %>% str

vscAdiposityLevel <- c("bmi_level","bodyFat_level","WHpRatio_level","WHtRatio_level")

fnRep("report contingency tables for pairs of adiposity level measures")
#vscAdiposityLevel <- c(fnGetMatchingStrings( colnames(dfAdiposity), "_level$"))
for(i1 in seq_along(vscAdiposityLevel)) for(i2 in seq_along(vscAdiposityLevel)){
  if(i2 <= i1) next
  tbl <- dfAdiposity %>% select(all_of(vscAdiposityLevel[c(i1,i2)])) %>% fnTable
  print(fnPercentage(tbl))
}



fnRep("report rows containing the most extreme values")

vbxMinMax <- F
for(sCol in colnames(dfAdiposity)){
  if(!is.numeric(dfAdiposity[[sCol]])) next
  vbxMinMax <- vbxMinMax | fnNaToFalse( dfAdiposity[[sCol]] %in% range(dfAdiposity[[sCol]],na.rm=T) )
}
fnTable(vbxMinMax)
dfAdiposityMinMax <- dfAdiposity[vbxMinMax,]
fnSS(dfAdiposityMinMax)

fnRep("report quantiles for physical measures")
# quantiles for height, waist, hip
# some implausible values especially at the low end
vThr <- c(0,1e-5,1e-4,1e-3, 1e-2,1e-1, 0.5, 0.9,0.99,0.999,0.9999,0.99999,1)
for(scAnthropomorphic in c(vscAnthropomorphic,scWHtRatio,scWHpRatio) ){
  fnRep("quantiles for -", scAnthropomorphic)
  print( quantile(dfAdiposity[,c(scAnthropomorphic)], prob=vThr, na.rm=T ) )
}

# bmi has quite a few NAs
# it doesn't look as if extreme weight or height was used to invalidate BMI, i.e. set to NA
if(F){
  par(mfrow=c(1,1))
  fnPlotEmpiricalCmf( dfAdiposity[[scBmi]], pch=".")
  fnPlotEmpiricalCmf( (dfAdiposity %>% filter(is.na(!!sym(scBmi))))[[scWeight]], pch=".")
  fnPlotEmpiricalCmf( (dfAdiposity %>% filter(is.na(!!sym(scBmi))))[[scHeight]], pch=".")
}



fnRep("on the basis of the above decided to exclude outliers for each adiposity related variable")
vscExclude <- fnGetMatchingStrings( colnames(dfAdiposity), "^bExclude")
for( sCol in vscExclude ) dfAdiposity[[sCol]] <- NULL
thrProbOutlier <- 1e-5
vProbOutlier <- c(thrProbOutlier,1-thrProbOutlier)
#vscOutlierCandidate <- c( fnGetMatchingStrings( vscAnthropomorphic, "bmi", bKeep=F), scWHtRatio,"WHpRatio" )
vscOutlierCandidate <- c( vscAnthropomorphic, scBmi, scMachineBmi, scWHtRatio,"WHpRatio" )
for(scPhysical in vscOutlierCandidate ){
  fnRep("quantiles for -", scPhysical)
  vThrOutlier <- quantile(dfAdiposity[[scPhysical]], prob=vProbOutlier, na.rm=T )
  scExclude <- paste("bExclude", scPhysical, "outlier", sep="_")
  dfAdiposity[[scExclude]] <- fnNaToFalse( dfAdiposity[[scPhysical]] < vThrOutlier[1] | dfAdiposity[[scPhysical]] > vThrOutlier[2] )
}

# calc outlier pattern
dfAdiposity$sPatternOutlier <- ""
vscExclude <- fnGetMatchingStrings( colnames(dfAdiposity), "^bExclude")
for( sCol in vscExclude ) dfAdiposity$sPatternOutlier <- paste0( dfAdiposity$sPatternOutlier, ifelse( dfAdiposity[[sCol]], "O",".") )
fnTable(dfAdiposity$sPatternOutlier)

vscExclude <- fnGetMatchingStrings( colnames(dfAdiposity), "^bExclude")
dfAdiposity %>% summarise( .by=c(all_of(vscExclude),sPatternOutlier), n=n()) %>% arrange(-n)

# calc exclude based on outlier
dfAdiposity$bExclude_outlier <- NULL
vscExclude <- fnGetMatchingStrings( colnames(dfAdiposity), "^bExclude")
dfAdiposity$bExclude_outlier <- F
for( sCol in vscExclude ) dfAdiposity$bExclude_outlier <- dfAdiposity$bExclude_outlier | dfAdiposity[[sCol]]
fnTable(dfAdiposity$bExclude_outlier)

dfAdiposityOutlier <- dfAdiposity %>% filter(bExclude_outlier)
#dfAdiposity <- dfAdiposity %>% filter(!bExclude_outlier)



fnGetRowsWithMinMaxValue <- function( dfAdiposity )
{
  vbxMinMax <- F
  for(sCol in colnames(dfAdiposity)){
    if(!is.numeric(dfAdiposity[[sCol]])) next
    vbxMinMax <- vbxMinMax | fnNaToFalse( dfAdiposity[[sCol]] %in% range(dfAdiposity[[sCol]],na.rm=T) )
  }
  fnTable(vbxMinMax)
  dfAdiposityMinMax <- dfAdiposity[vbxMinMax,]
  dfAdiposityMinMax
}
fnRep("report rows containing the most extreme values")
dfAdiposityMinMax <- fnGetRowsWithMinMaxValue( dfAdiposity )
fnStr(dfAdiposityMinMax)
dfAdipositySansOutlierMinMax <- fnGetRowsWithMinMaxValue( dfAdiposity %>% filter( !bExclude_outlier) )
fnStr(dfAdipositySansOutlierMinMax)




fnRep("create boolean drop indicator for each disorder")

vscDropCriterionPrefix <-  c("bDiagAndDateMismatch" # invalid HES data
                             ,"bExclusion","bSelfReportNonCancer_Excl" # prior problematic alcohol behaviour
                             ,"bPriorCondition","bSelfReportNonCancer","bSelfReportDocDiagnosed" # prior disorder of interest
                             ) 
miDrop <- fnInitMatrix( dfConditionIcdCode$condition_short, vscDropCriterionPrefix )
for( scConditionShort in rownames(miDrop) ){
  for( scDropCriterionPrefix in colnames(miDrop) ){
    scDropCriterion <- paste( scDropCriterionPrefix, scConditionShort, sep="_")
    miDrop[scConditionShort,scDropCriterionPrefix] <- sum(dfDerived[[scDropCriterion]])
  }
}
miDrop



fnRep("create boolean drop indicator for each disorder")
dfAgg <- NULL
for( scConditionShort in dfConditionIcdCode$condition_short ){
  fnStr(scConditionShort)
  #dfDerived %>% select( matches(scConditionShort)) %>% str
  vscDropCriterion <- paste( vscDropCriterionPrefix, scConditionShort, sep="_")
  vscDropCriterion <- vscDropCriterion[vscDropCriterion %in% colnames(dfDerived)] # some criteria are absent for some disorders
  vbxDrop <- F; for( scDropCriterion in c(vscDropCriterion)) vbxDrop <- fnNaToFalse( vbxDrop | dfDerived[[scDropCriterion]] )
  scDrop <- paste( c("bDrop"), scConditionShort, sep="_")
  dfDerived[[scDrop]] <- vbxDrop
  fnRep("#drop =",sum(dfDerived[[scDrop]]))
  dfTmp <-NA; dfTmp <- dfDerived %>% summarise(.by=all_of(c(vscDropCriterion,scDrop)), n=n() ) %>% arrange(-n)
  dfTmp$condition_short <- scConditionShort
  vsRename <- c(vscDropCriterion,scDrop)
  names(vsRename) <- sub( paste0("_",scConditionShort),"",vsRename)
  dfTmp <- dfTmp %>% select( condition_short, everything() ) %>% rename( all_of(vsRename) )
  #dfAgg <- rbind( dfAgg, dfTmp )
  dfAgg <- fnRowBindRobust( dfAgg, dfTmp )
}
dfAgg <- dfAgg |> select( condition_short, bExclusion, bSelfReportNonCancer_Excl, everything() ) 

sFileExclusionsPerCondition <- "exclusionsPerCondition.csv"
fnRep("write exclusions per condition to file -", sFileExclusionsPerCondition )
write.csv( dfAgg, file=sFileExclusionsPerCondition, row.names=F )





#### create analysis dataset #####################################################################

fnRep("check derived dataset has same number and order of subjects as main dataset")
if(nrow(dfDerived)!=nrow(dfUkbData)) stop("dfDerived not correct length")
if(!all(dfDerived[[scPersonId]]==dfUkbData[[scPersonId]])) stop("dfDerived and dfUkbData order diffrent")


#fnRep("original dataset variables to keep are -")
#vscKeep <- unique( c( vscKeep, scPersonId, vscPersonAge, vscQualification, vscGeography, scIncome, scAttendDate, vscSmoking, vscBodyfat, vscMobile, vscDaysPerWeekActivity, vscSleep, vscAlcohol )) 
vscKeep <- unique(vscKeep)

scTdi <- "townsend_deprivation_index_22189_0_0"
vscKeep <- c( vscKeep, scTdi )

fnRep("make dataset by merging with derived")
dfPheno <- NA; dfPheno <- merge( dfUkbData[,vscKeep], dfDerived, all.x=T, sort=F)
dfPheno <- merge( dfPheno, dfEthnicity, all.x=T, sort=F)
dfPheno <- merge( dfPheno, dfAdiposity, all.x=T, sort=F)
fnStr(dim(dfPheno))

fnRep("the two death date sources agree")
fnTable(is.na(dfPheno$date_of_death),is.na(dfPheno$date_of_death_f40000_0_0))
fnTable(with( dfPheno, date_of_death - date_of_death_f40000_0_0 ))

fnRep("report the data types in the dataset")
lscClass <- sapply(dfPheno,class)
vscClass <- sapply( lscClass, function(x) paste( x, collapse="," ) )
fnTable(vscClass)

# all factors in dataset are ordered, for some variables this doesn't make sense - fixing that here
fnRep("convert some of the ordered factors to unordered")
vRegExpChangeToUnorderedFactor <- c("sex_f31_0_0", "country_of_birth_ukelsewhere_f1647_0_[0-9]+"
                                    ,"current_employment_status_f6142_0_0"
                                    ,"home_area_population_density_urban_or_rural_f20118_0_0"
                                    ,"ethnic_background_f21000_0_0"
                                    )
for( sRegExp in vRegExpChangeToUnorderedFactor ){
  fnRep(sRegExp)
  vsCol <- fnGetMatchingStrings( colnames(dfPheno), paste0("^",sRegExp,"$")  )
  for( scCurr in vsCol) {
    fnRep(scCurr)
    # convert from factor to unordered factor
    if( ! "factor" %in% class(dfPheno[[scCurr]])) stop("expected field to be a factor")
    dfPheno[[scCurr]] <- factor( dfPheno[[scCurr]], levels=levels( dfPheno[[scCurr]]), ordered=F )
    print(dfPheno[1,scCurr])
  }
}

fnRep("report the ordered factor variables")
lscClass <- sapply(dfPheno,class)
vscClass <- sapply( lscClass, function(x) paste( x, collapse="," ) )
#fnTable(vscClass)
vbxOrderedFactor <- vscClass %in% "ordered,factor"
colnames(dfPheno)[vbxOrderedFactor]

fnRep("create reverse order versions of a few ordinal variables")
vscCandidateForReversal <- c("alcohol_intake_frequency_f1558_0_0")
for( scCandidateForReversal in vscCandidateForReversal ){
  fnStr(scCandidateForReversal)
  if(!is.ordered(dfPheno[[scCandidateForReversal]])) stop("bad candidate for order reversal -", scCandidateForReversal )
  vsLevelCurr <- levels(dfPheno[[scCandidateForReversal]])
  scReversed <- paste0(scCandidateForReversal,"_reversed")
  dfPheno[[scReversed]] <- factor( dfPheno[[scCandidateForReversal]], levels=rev(vsLevelCurr), ordered=T)
}

fnRep("create reordered versions of a few ordinal variables")
scCandidateForReorder <- "current_tobacco_smoking_f1239_0_0"
vsLevelOriginal <- levels(dfPheno[[scCandidateForReorder]])
vsLevelReorder <- c("Prefer not to answer","No","Only occasionally","Yes, on most or all days")
if(! (all(vsLevelReorder %in% vsLevelOriginal) & all(vsLevelOriginal %in% vsLevelReorder)) ) stop("badly specified reordering of factor -", scCandidateForReorder)
scReordered <- paste0(scCandidateForReorder,"_reordered")
dfPheno[[scReordered]] <- factor( dfPheno[[scCandidateForReorder]], levels=vsLevelReorder, ordered=T)

fnRep("report on ordered factors")
vsClass <- sapply( dfPheno, function(x) paste(class(x), collapse=","))
fnTable(vsClass)
fnRep("report ordered factors")
for( sCol in sort(colnames(dfPheno)[vsClass=="ordered,factor"])){
  fnRep(sCol)
  print(as.data.frame(fnTable(dfPheno[,sCol]))) # levels in order
  cat("\n")
}






if(F) {
  fnRep("investigate for codes that we would want to replace with NA")
  #dfDataCoding %>% filter(Meaning %in% vsInvalidResponse)
  for(sCol in colnames(dfPheno)){
    dfMetaTmp <- NA; dfMetaTmp <- dfUkbMeta %>% filter(dfUkbMeta$col.name==sCol)
    if(!nrow(dfMetaTmp)) next # derived field
    if(nrow(dfMetaTmp)!=1) stop("expected only one match")
    if(is.na(dfMetaTmp$Coding)) next
    fnRep(sCol)
    fnStr(dfMetaTmp)
    iCoding <- dfMetaTmp$Coding
    print(dfDataCoding %>% filter(Coding==iCoding))
    cat("\n")
    scan() # wait until human presses ENTER
  }
}

fnRep("replace the invalid codes with NA")
for(sCol in colnames(dfPheno)){
  if( !any( class(dfPheno[[sCol]]) %in% c("factor","character","ordered,factor") ) ) next
  fnRep(sCol)
  vbx <- dfPheno[[sCol]] %in% vsInvalidResponse
  if(!sum(vbx)) next
  # report if any invalid responses exist
  print(class(dfPheno[[sCol]]))
  print(fnTable(vbx))
  #dfPheno[vbx,sCol] <- NA
}

fnRep("discard levels that occur with zero frequency - ordered factors")
vsClass <- sapply( dfPheno, function(x) paste(class(x), collapse=","))
fnTable(vsClass)
for( sCol in colnames(dfPheno)[vsClass=="ordered,factor"]){
  fnRep(sCol)
  dfPheno[[sCol]] <- fnDiscardZeroFreqLevelsFromFactor( dfPheno[[sCol]], bOrdered=T )
  print(as.data.frame(fnTable(dfPheno[,sCol]))) # levels in order
}
fnRep("discard levels that occur with zero frequency - unordered factors")
vsClass <- sapply( dfPheno, function(x) paste(class(x), collapse=","))
fnTable(vsClass)
for( sCol in colnames(dfPheno)[vsClass=="factor"]){
  fnRep(sCol)
  dfPheno[[sCol]] <- fnDiscardZeroFreqLevelsFromFactor( dfPheno[[sCol]], bOrdered=F )
  print(as.data.frame(fnTable(dfPheno[,sCol]))) # levels in order
}



fnRep("set reference stratum")
dfPheno[["assessmentCentre"]] <- as.factor(dfPheno[["assessmentCentre"]])%>% relevel("Leeds")
dfPheno[["sex_f31_0_0"]] <- relevel( dfPheno[["sex_f31_0_0"]], "Male")
dfPheno[[scEthnicityLabel]] <- factor( dfPheno[[scEthnicityLabel]] )
dfPheno[[scEthnicityLabel]] <- relevel( dfPheno[[scEthnicityLabel]], "White")




#### show direction of SEP measures ####################################################################

# verify TDI by correlating against other SEP measures
dfPheno %>% group_by(highestEducAttainment) %>% 
  summarise(n=n(), tdi.median=median(!!sym(scTdi),na.rm=T), tdi.mean=mean(!!sym(scTdi),na.rm=T) )
dfPheno %>% group_by(rentMortgageOwnHome) %>% 
  summarise(n=n(), tdi.median=median(!!sym(scTdi),na.rm=T), tdi.mean=mean(!!sym(scTdi),na.rm=T) )
dfPheno %>% group_by(!!sym(scIncome)) %>% 
  summarise(n=n(), tdi.median=median(!!sym(scTdi),na.rm=T), tdi.mean=mean(!!sym(scTdi),na.rm=T) )

# employment status
dfPheno %>% group_by(bEmpStatus_In_paid_employment_or_selfemployed) %>% 
  summarise(n=n(), tdi.median=median(!!sym(scTdi),na.rm=T), tdi.mean=mean(!!sym(scTdi),na.rm=T) )
dfPheno %>% group_by(bEmpStatus_Unemployed) %>% 
  summarise(n=n(), tdi.median=median(!!sym(scTdi),na.rm=T), tdi.mean=mean(!!sym(scTdi),na.rm=T) )
dfPheno %>% group_by(bEmpStatus_Unable_to_work_because_of_sickness_or_disability) %>% 
  summarise(n=n(), tdi.median=median(!!sym(scTdi),na.rm=T), tdi.mean=mean(!!sym(scTdi),na.rm=T) )
dfPheno %>% group_by(bEmpStatus_Retired) %>% 
  summarise(n=n(), tdi.median=median(!!sym(scTdi),na.rm=T), tdi.mean=mean(!!sym(scTdi),na.rm=T) )




#### construct exposures ##################################################

# create TDI quartile variable
vQuantile <- seq(0,1,length=5)
vQuantile <- vQuantile[-length(vQuantile)]
vCutOff <- quantile( dfPheno[[scTdi]], probs=vQuantile, na.rm=T )
vsLevel <- paste0( "TdiQuartile_",seq_along(vQuantile))
dfPheno$fTdiQuartile <- NULL
dfPheno$fTdiQuartile <- fnMapNumericToOrdinal( dfPheno[[scTdi]], vCutOff, vsLevel )
#dfPheno$fTdiQuartile <- factor( dfPheno$fTdiQuartile, ordered = FALSE ) # remove ordering
# validate
fnStr(dfPheno$fTdiQuartile)
dfPheno %>% summarise( .by=fTdiQuartile, n=n(), 
                       tdi.min=min(!!sym(scTdi)), tdi.max=max(!!sym(scTdi)), 
                       tdi.mean=mean(!!sym(scTdi),na.rm=T) ) %>% arrange(tdi.min) %>% ungroup
# show min value also gets a category
dfPheno %>% filter( !!sym(scTdi) %in% min( !!sym(scTdi),na.rm=T) ) %>% select( all_of(vscBasicInfo), all_of(scTdi), matches("Tdi")) %>% select( -matches("earliestDiag")) %>% arrange( !!sym(scTdi)) %>% head(2)
# show max value also gets a category
dfPheno %>% filter( !!sym(scTdi) %in% max( !!sym(scTdi),na.rm=T) ) %>% select( all_of(vscBasicInfo), all_of(scTdi), matches("Tdi")) %>% select( -matches("earliestDiag")) %>% arrange( !!sym(scTdi)) %>% head(2)




# home ownership
dfPheno$fHome <- dfPheno$rentMortgageOwnHome
fnTable(dfPheno$fHome)
dfPheno$fHome[dfPheno$fHome=="None of the above"] <- NA
levels(dfPheno$fHome) <- list(Owner="Own outright", Mortgage="Morgage", Renter="Rent" )
# validate
fnStr(dfPheno$fHome)
fnTable(dfPheno$fHome)
fnTable(dfPheno %>% select( rentMortgageOwnHome, fHome ))



# highest educational attainment
fnTable(dfPheno$highestEducAttainment)
dfPheno$fEducAttain1 <- fct_collapse( dfPheno$highestEducAttainment,
                                      degreePlus =c("College or University degree","Other professional qualifications eg: nursing, teaching"),
                                      upToNVQ =c("NVQ or HND or HNC or equivalent","A levels/AS levels or equivalent","O levels/GCSEs or equivalent"),
                                      upToCSE =c("CSEs or equivalent","None of the above")
                                      )
dfPheno$fEducAttain2 <- fct_collapse( dfPheno$highestEducAttainment,
                                      degree =c("College or University degree"),
                                      further =c("Other professional qualifications eg: nursing, teaching","NVQ or HND or HNC or equivalent"),
                                      upToALevel =c("A levels/AS levels or equivalent","O levels/GCSEs or equivalent"),
                                      upToCSE =c("CSEs or equivalent","None of the above")
                                      )
dfPheno$fEducAttain <- NULL
dfPheno$fEducAttain <- dfPheno$fEducAttain2
vsOrdered <- rev(levels(dfPheno$fEducAttain))
dfPheno$fEducAttain <- factor( dfPheno$fEducAttain, levels=vsOrdered, ordered=T)
dfPheno$fEducAttain1 <- NULL
dfPheno$fEducAttain2 <- NULL
# validate
fnStr(dfPheno$fEducAttain)
fnTable(dfPheno$fEducAttain)
fnTable(dfPheno %>% select( highestEducAttainment, fEducAttain ))



# household income
dfPheno$fHouseholdIncome1 <- fct_collapse( dfPheno[[scIncome]],
                                          gte52k =c("52,000 to 100,000","Greater than 100,000"),
                                          gte31k_lt52k =c("31,000 to 51,999"),
                                          lessThan31k =c("Less than 18,000","18,000 to 30,999")
                                          )
dfPheno$fHouseholdIncome2 <- fct_collapse( dfPheno[[scIncome]],
                                          gte52k =c("52,000 to 100,000","Greater than 100,000"),
                                          gte31k_lt52k =c("31,000 to 51,999"),
                                          gte18k_lt31k =c("18,000 to 30,999"),
                                          lessThan18k =c("Less than 18,000")
                                          )
dfPheno$fHouseholdIncome <- NULL
dfPheno$fHouseholdIncome <- dfPheno$fHouseholdIncome2
vsOrdered <- rev(levels(dfPheno$fHouseholdIncome))
dfPheno$fHouseholdIncome <- factor( dfPheno$fHouseholdIncome, levels=vsOrdered, ordered=T)
dfPheno$fHouseholdIncome1 <- NULL
dfPheno$fHouseholdIncome2 <- NULL
#validate
fnStr(dfPheno$fHouseholdIncome)
fnTable(dfPheno$fHouseholdIncome)
fnTable(dfPheno %>% select( all_of(scIncome), fHouseholdIncome ))
# a problem with this is it is confounded with number in household, so we add that as a covariate
fnTable(dfPheno %>% select( fHouseholdIncome, numberInHousehold_wins20 ))



#### covariates ################################################

# create unordered categorical for alcohol
dfPheno$alcohol_intake_frequency_f1558_0_0_categorical <- factor( dfPheno$alcohol_intake_frequency_f1558_0_0_reversed , ordered = FALSE )
fnStr(dfPheno$alcohol_intake_frequency_f1558_0_0_categorical)

fnTable(dfPheno$ethnicity_fine)
fnTable(dfPheno$ethnic_background_f21000_0_0)
dfPheno$fEthnic <- NULL
dfPheno$fEthnic <- dfPheno$ethnic_background_f21000_0_0
dfPheno$fEthnic <- plyr::revalue( dfPheno$fEthnic, c("British" = "White British", "Irish" = "White Irish") )
dfPheno$fEthnic <- dfPheno$fEthnic %>% relevel("White British")
# report
fnStr(dfPheno$fEthnic)
sort(fnTable(dfPheno$fEthnic))



#### write dfPheno ##########################################################

sFilePheno <- "dfPheno.rds"
sPathPheno <- file.path(".",sFilePheno)
fnRep("write dfPheno to file -", sPathPheno )
saveRDS( dfPheno, file=sPathPheno )



fnRep("completed successfully")
