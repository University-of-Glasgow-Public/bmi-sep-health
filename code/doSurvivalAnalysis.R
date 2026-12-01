#!/usr/bin/env Rscript

rm(list=ls())

# set how warnings are handled
myOption_warn <- 2 # 2+ promotes warnings to errors
options( warn=myOption_warn )

# set how errors are handled
myOption_error <- recover
myOption_error <- NULL
options( error=myOption_error)

options(stringsAsFactors = FALSE) # hurray!!!



fnDecorateRegressionResult <- function( dfResult, sRegressand, sFormula){
  dfResult$regressand <- sRegressand
  dfResult$formula <- sFormula
  dfResult %>% dplyr::select( regressand, everything() )
}



fnDoRegressionSurvival <- function( sFormula, dfRegressionData)
{
  # verify data contains all regression variables
  vscMissing <- setdiff(all.vars(as.formula(sFormula)), colnames(dfRegressionData))
  vscMissing <- vscMissing[ !vscMissing %in% c("knots") ] # drop var indicating splines
  if(length(vscMissing)) {
    fnStr(vscMissing)
    stop("can't do regression as above columns are missing from the dfRegressionData")
  }
  # verify no person has event pre baseline
  vsFormulaVariable <- all.vars(as.formula(sFormula))
  scTimeToEvent <- vsFormulaVariable[1]
  if( any( fnNaToFalse(dfRegressionData[[scTimeToEvent]] < 0) ) ) stop("data contained persons with event pre baseline")
  # verify no person has NA time to event
  vsFormulaVariable <- all.vars(as.formula(sFormula))
  scTimeToEvent <- vsFormulaVariable[1]
  if( any( is.na(dfRegressionData[[scTimeToEvent]]) ) ) stop("data contained persons with NA time to event")
  
  # fit survival model
  lFit <- coxph( as.formula(sFormula), data=dfRegressionData, 
                 x=T ) # x=T for running prop haz test cox.zph()
  
  # coxph() returns successfully for at least one pathological case
  # here identify that case and throw an error instead
  if(lFit$nevent==0) stop("coxph() returned successfully but regression dataset contained no cases") # definite pathological case
  summary(lFit)
  date()
  
  # do prop hazard test
  lPropHazTest <- cox.zph(lFit)
  
  # calc person years
  # survival::pyears() also calculates person-years but fails with the current regression formula
  # seems to be because of the cubic spline on age, as when age is removed from the regressors then pyears() works
  survivalPersonYears <- as.numeric(sum(dfRegressionData[[all.vars(as.formula(sFormula))[1]]]))/365.25
  
  dfGlance <- glance(lFit)
  if( !"df" %in% colnames(dfGlance)) dfGlance$df <- length(coef(lFit))
  dfGlance$survivalPersonYears <- survivalPersonYears
  sRegressand <- sub( " *~.*","",sFormula)
  dfGlance <- fnDecorateRegressionResult( dfGlance, sRegressand, sFormula)
  
  dfTidy <- tidy(lFit )
  dfTidy$testStatDist <- "z"
  dfTidy$conf.low  <- with( dfTidy, estimate - qnorm(p=1-0.05/2)*std.error )
  dfTidy$conf.high <- with( dfTidy, estimate + qnorm(p=1-0.05/2)*std.error )
  dfTidy <- fnDecorateRegressionResult( dfTidy, sRegressand, sFormula)
  
  list( lFit=lFit, 
        dfTidy=dfTidy, dfGlance=dfGlance, 
        lPropHazTest=lPropHazTest, 
        dfRegressionData=dfRegressionData,
        formula=sFormula
  )
}



# construsts regressor and contrast columns from term
# requires term, formula
fnAddRegressorContrastColumns <- function( dfTidy )
{
  dfTidy$regressor <- NA
  dfTidy$contrast <- NA
  for( sRegressor in all.vars(as.formula(dfTidy$formula[1])) ){
    #fnStr(sRegressor)
    vbx <- grepl( paste0("^",sRegressor), dfTidy$term )
    vbx <- vbx | grepl( paste0("^bs\\(",sRegressor), dfTidy$term ) # for splined regressors
    if( any(vbx & !is.na(dfTidy$regressor) ) ) stop("conflict constructing regressor for - ", sRegressor)
    dfTidy$regressor[vbx] <- sRegressor
    vsContrast <- sub( paste0("^",sRegressor), "", dfTidy$term )
    vsContrast[vsContrast == dfTidy$term] <- NA # no substitution made
    vsContrast[vsContrast == ""] <- NA # complete substitution made
    #print(vsContrast)
    vbx <- !is.na(vsContrast)
    if( any(vbx & !is.na(dfTidy$contrast) ) ) stop("conflict constructing contrast for - ", sRegressor)
    dfTidy$contrast[vbx] <- vsContrast[vbx]
  }
  dfTidy
}




fnCalcStatsOnHrSample <- function( dfDeltaHRComponents )
{
  # calc the std dev of log HR, i.e. the std dev of the linear predictor
  # results from this function are used for later validation purposes 
  fnLinearPredictorSd <- function( x ) {
    if(any(x<=0)) return(NA)
    sd(log(x))
  }
  
  # 95% conf interval
  fnCI95_hi <- function( x) quantile(x, probs= 1-0.05/2)
  fnCI95_lo <- function( x) quantile(x, probs= 0+0.05/2)
  
  # functions to be applied
  vsFnStat <- c( "length", "mean", "sd", "fnCI95_lo", "fnCI95_hi", "median","mad","fnLinearPredictorSd" )
  
  # apply functions
  mStat <- NULL
  for( sFnCurr in vsFnStat ){
    mStat <- rbind( mStat, apply(dfDeltaHRComponents,2, function(x) get(sFnCurr)(x) ) )
  }
  # format
  mStat <- t(mStat)
  colnames(mStat) <- vsFnStat
  dfStat <- data.frame( component=rownames(mStat) )
  dfStat <- cbind( dfStat, mStat )
  vsRename <- c( n="length", CI95_lo="fnCI95_lo", CI95_hi="fnCI95_hi" )
  dfStat <- dfStat %>% rename(all_of(vsRename))
  colnames(dfStat) <- paste0( "sample.",colnames(dfStat))
  vsRename <- c( component="sample.component")
  dfStat <- dfStat %>% rename(all_of(vsRename))
  
  dfStat
}



# converts Date to numeric year
fnConvertDateToNumericYear <- function( vDate )
{
  zeroYear <- 1970
  zeroMonth <- 1
  zeroDay <- 1
  zeroDate <- as.Date( paste(zeroYear,zeroMonth,zeroDay, sep="-"))
  
  # create numeric year, i.e year followed after decimal point by the fractional part of the year
  vYear <- zeroYear + (vDate - zeroDate)/365.25
  
  # get rid of - attr(*, "units")= chr "days"
  vYear <- as.numeric(vYear)
  
  vYear
}



# calculate multiplicative model components
fnCalcRelHRComponents <- function( dfHRSample, sLevel.adi1, sLevel.sep1, sLevel.adi2, sLevel.sep2 )
{
  vbxAdi1 <- dfHRSample$term.bmi==sLevel.adi1
  vbxAdi2 <- dfHRSample$term.bmi==sLevel.adi2
  vbxSep1 <- dfHRSample$term.sep==sLevel.sep1 
  vbxSep2 <- dfHRSample$term.sep==sLevel.sep2
  # validate
  if(!any(vbxAdi1)) stop("sample missing level -", sLevel.adi1)
  if(!any(vbxAdi2)) stop("sample missing level -", sLevel.adi2)
  if(!any(vbxSep1)) stop("sample missing level -", sLevel.sep1)
  if(!any(vbxSep2)) stop("sample missing level -", sLevel.sep2)
  
  # calc multiplicative components
  vPropHRDueToSep <- dfHRSample$HR[vbxAdi1 & vbxSep2] / dfHRSample$HR[vbxAdi1 & vbxSep1]
  vPropHRDueToAdi <- dfHRSample$HR[vbxAdi2 & vbxSep1] / dfHRSample$HR[vbxAdi1 & vbxSep1]
  vPropHRDueToAdiSep <- dfHRSample$HR[vbxAdi2 & vbxSep2]
  vPropHRDueToAdiSepInter <- vPropHRDueToAdiSep / (vPropHRDueToSep*vPropHRDueToAdi)
  
  dfRelHRComponents <- data.frame( reference=dfHRSample$HR[vbxAdi1 & vbxSep1], 
                                   obese=vPropHRDueToAdi, 
                                   sep=vPropHRDueToSep, 
                                   interaction=vPropHRDueToAdiSepInter )
  dfRelHRComponents
}

# calculate additive model components
fnCalcAddHRComponents <- function( dfHRSample, sLevel.adi1, sLevel.sep1, sLevel.adi2, sLevel.sep2 )
{
  vbxAdi1 <- dfHRSample$term.bmi==sLevel.adi1
  vbxAdi2 <- dfHRSample$term.bmi==sLevel.adi2
  vbxSep1 <- dfHRSample$term.sep==sLevel.sep1 
  vbxSep2 <- dfHRSample$term.sep==sLevel.sep2
  # validate
  if(!any(vbxAdi1)) stop("sample missing level -", sLevel.adi1)
  if(!any(vbxAdi2)) stop("sample missing level -", sLevel.adi2)
  if(!any(vbxSep1)) stop("sample missing level -", sLevel.sep1)
  if(!any(vbxSep2)) stop("sample missing level -", sLevel.sep2)
  
  # calc additive components
  vDeltaHRDueToSep <- dfHRSample$HR[vbxAdi1 & vbxSep2] - dfHRSample$HR[vbxAdi1 & vbxSep1]
  vDeltaHRDueToAdi <- dfHRSample$HR[vbxAdi2 & vbxSep1] - dfHRSample$HR[vbxAdi1 & vbxSep1]
  vDeltaHRDueToAdiSep <- dfHRSample$HR[vbxAdi2 & vbxSep2] - dfHRSample$HR[vbxAdi1 & vbxSep1]
  vDeltaHRDueToAdiSepInter <- vDeltaHRDueToAdiSep - (vDeltaHRDueToSep + vDeltaHRDueToAdi)

  dfAddHRComponents <- data.frame( reference=dfHRSample$HR[vbxAdi1 & vbxSep1], 
                                   obese=vDeltaHRDueToAdi, 
                                   sep=vDeltaHRDueToSep, 
                                   interaction=vDeltaHRDueToAdiSepInter )

  dfAddHRComponents
}




#### MMMM #####################################################

suppressWarnings(library(forcats))
suppressWarnings(library(MASS)) # for mvrnorm()
suppressWarnings(library(tidyverse))
suppressWarnings(library(survival))
suppressWarnings(library(splines))
suppressWarnings(library(broom))
suppressWarnings(library(tableone))

# to enforce select meaning dplyr::select rather than MASS::select
#detach("package:dplyr", character.only = TRUE)
#suppressWarnings( library(dplyr))



sDirProject <- "Z:/Projects/Biobank Work Study S00101/Desmond/BmiSesHealth/BmiSepHealth"
sDirData <- file.path( sDirProject, "auxiliary")
sDirCode <- file.path( sDirProject, "code")

bCmdLine <- !interactive()
if( bCmdLine ) {
  vsArg <- commandArgs(TRUE)
  vsArgFull <- commandArgs(FALSE)
  
  options(width=170)
  
  options( warn=2) # promote warnings to error
  options( error=NULL) # error can't be set to recover when run from cmd line
  
} else {
  options(width=170)
  cat("WARNING: INPUTS ARE HARD CODED !!!!!!!!!\n", file=stderr() )
  
  sWD <- file.path(sDirProject,"analyses")
  setwd(sWD)
  if( getwd() != sWD ) stop("Couldn't change working directory")
  
  vsArg <- c(
    "All/dfPheno.rds",
    "All/implicated/survival/adjusted",
    "age_when_attended_assessment_centre_f21003_0_0,assessmentCentre,fEthnic,year_of_attending_assessment_centre","sex_f31_0_0",
    #"All/survival/unadjusted","",""
    "../auxiliary/Conditions.csv","implicated"
  )
}

source(file.path(sDirCode,"utilityFunctions.R"))

fnRep("program arguments =", vsArg); 

# read arguments
aa <- 0
sPathPheno <- vsArg[ aa <- aa + 1 ]
sDirRegressionRoot <- vsArg[ aa <- aa + 1 ]
sArg_CovarBase <- vsArg[ aa <- aa + 1 ]
sArg_CoxPhStrata <- vsArg[ aa <- aa + 1 ]
sFileConditionIcdCode <- vsArg[ aa <- aa + 1 ]
sArg_DisorderType <- vsArg[ aa <- aa + 1 ]



# this script does survival analyses - setting the seed makes them repoducible
set.seed(0)

# convert disorder type argument into a string vector
vsDisorderType <- fnParseStringVector( sArg_DisorderType, ",")[1,]

fnRep("read conditions from file -", sFileConditionIcdCode)
dfConditionIcdCode <- read.csv(sFileConditionIcdCode, comment.char = "#")
dfConditionIcdCode <- dfConditionIcdCode %>% filter( disorderType %in% vsDisorderType )
if(!nrow(dfConditionIcdCode)) {
  fnStr(vsDisorderType)
  stop("no conditions of specified disorderType")
}
msParse <- fnParseStringVector(dfConditionIcdCode$condition_long, " |\\-")
vsParse <- as.vector(msParse)
substr(vsParse,1,1) <- toupper(substr(vsParse,1,1))
msParse <- matrix( vsParse, ncol=ncol(msParse) )
dfConditionIcdCode$condition_short <- apply(msParse,1, function(x) paste(x[!is.na(x)],collapse="") )
dfConditionIcdCode <- dfConditionIcdCode %>% select( condition_long, condition_short, everything())
fnStr(dfConditionIcdCode)



# create results dir if not already existing
if(!dir.exists(sDirRegressionRoot)){
  fnRep("create results dir -", sDirRegressionRoot)
  dir.create(sDirRegressionRoot, recursive=T )
}



sFileMapShortLong <- file.path( sDirData, "mapShortLong.csv")
fnRep("read mapping from file -", sFileMapShortLong)
dfMapShortLong <- read.csv( sFileMapShortLong )

fnRep("read dfPheno from file -", sPathPheno )
dfPheno <- readRDS( file=sPathPheno )

# XXXX should move to dataset creation
# create a decimal year variable
# the purpose of this is to make the scale of this variable more compatible with the scale of other variables
# regressions can run into trouble if their covariates are on wildly different scales
# this creates a version with compatible scale
scAssessmentCentreDate <- "date_of_attending_assessment_centre_f53_0_0" 
scAssessmentCentreYear <- "year_of_attending_assessment_centre"
fnRep("construct numeric year field -", scAssessmentCentreYear )
dfPheno[[scAssessmentCentreYear]] <- fnConvertDateToNumericYear( dfPheno[[scAssessmentCentreDate]] )
dfPheno[, c(scAssessmentCentreDate,scAssessmentCentreYear)] %>% head(3)





#### specify analyses ######################################
vscAdiposityLevel <- c(
   "bmi_level"
  ,"bodyFat_level"
  ,"WHpRatio_level"
  ,"WHtRatio_level"
)
if(!all(vscAdiposityLevel %in% colnames(dfPheno))) stop("dataset does not contain all adiposity measures")

vscSep <- c(
  "fEducAttain"
  ,"fHome"
  ,"fHouseholdIncome"
  ,"fTdiQuartile"
)
if(!all(vscSep %in% colnames(dfPheno))) stop("dataset does not contain all SEP measures")

vscOutcome <- paste0("earliestDiag_",dfConditionIcdCode$condition_short)
if(!all(vscOutcome %in% colnames(dfPheno))) stop("dataset does not contain all outcomes")

dfAdipositySepOutcome <- expand.grid(vscAdiposityLevel, vscSep, vscOutcome, stringsAsFactors=F)
colnames(dfAdipositySepOutcome) <- c("scAdiposityLevel","scSep", "scOutcome")
fnStr(dfAdipositySepOutcome)



scPersonId <- "eid"

# exclusion criteria for all disorders
vscDropCriterionPrefix1 <- c(
  # prior problematic alcoholic behaviour pheno
  "bExclusion", "bSelfReportNonCancer_Excl"
  # prior disorder of interest
  ,"bPriorCondition"
  #,"bPreBaselineEvent_earliestDiag","bZeroFollowupTime" # bPriorCondition is the union of these
  ,"bSelfReportNonCancer"
  )
# exclusion criteria that only to diabetes and hypertension
vscDropCriterionPrefix2 <- c(
  "bSelfReportDocDiagnosed"
  )


# covariates
scSex <- "sex_f31_0_0"
scAge <- "age_when_attended_assessment_centre_f21003_0_0"
scAssessmentCentre <- "assessmentCentre"
scNumberInHousehold <- "numberInHousehold_wins20"



# extract regression rhs variables from command line args

fnRep("specify Cox PH regression strata")
vscCoxPhStrata <- fnParseStringVector( sArg_CoxPhStrata,",")[1,]
fnStr(vscCoxPhStrata)
# validate cox prop haz strata variables are fields of the dataset
if( !all(vscCoxPhStrata %in% colnames(dfPheno))){
  stop( "not all cox prop haz strata variables are fields of the dataset")
}

fnRep("specify Cox PH regression covar base")
vscCovarBase <- fnParseStringVector( sArg_CovarBase,",")[1,]
fnStr(vscCovarBase)
# validate cox prop haz covariate variables are fields of the dataset
if( !all(vscCovarBase %in% colnames(dfPheno))){
  stop( "not all cox prop haz covariate variables are fields of the dataset")
}



#### demographics table 1 ##########################################################

# to make final table, copy the overall summary stats to same row as by sex summary stats
vscOutcomeEvent <- paste0("iEvent_",vscOutcome)
vscOutcomeDaysTo <- paste0("iDaysTo_",vscOutcome)
vscTable1Row <- c(vscOutcomeEvent,vscAdiposityLevel,vscSep,
                  unique( c( scSex, # need to ensure this is present as later CreateTableOne(strata=scSex,...)
                             vscCoxPhStrata, vscCovarBase, scNumberInHousehold ) )
                  )
tableOne <- suppressWarnings(
  CreateTableOne( data=dfPheno %>% dplyr::select( all_of(vscTable1Row)), 
                  strata=scSex, includeNA=T, addOverall=T, test=F )
  )
#summary(tableOne)

# create table 1 filename
sFileDemographics <- "table1.txt"
sPathDemographics <- file.path( sDirRegressionRoot, sFileDemographics )
fnRep("write demographics table to file -", sPathDemographics )

iWidthOriginal <- options("width")
options(width=2000)
capture.output(
  print( tableOne, quote=T, noSpaces=T, contDigits=3)
  , file=sPathDemographics
  )
)
options(width=iWidthOriginal$width)



#### do cox regressions ##########################################################

sFileRegression <- "lRegression.rds"
for( rr in seq_len(nrow(dfAdipositySepOutcome))){
  
  fnRep("analysis", rr, "of", nrow(dfAdipositySepOutcome) )
  
  scSep <- dfAdipositySepOutcome$scSep[rr]
  scAdiposityLevel <- dfAdipositySepOutcome$scAdiposityLevel[rr]
  scOutcome <- dfAdipositySepOutcome$scOutcome[rr]
  fnRep("survival analysis for -", scOutcome,scAdiposityLevel,scSep)

  scConditionShort <- sub( "^earliestDiag_", "", scOutcome )
  
  # create results dir if required
  sDirRegression <- file.path( sDirRegressionRoot, scConditionShort,scSep,scAdiposityLevel)
  if(!dir.exists(sDirRegression)){
    fnRep("create results dir -", sDirRegression)
    dir.create( path=sDirRegression, recursive=TRUE )
  }
  
  sPathRegression <- file.path( sDirRegression, sFileRegression)
  
  if( file.exists(sPathRegression)){
    
    fnRep("results already exists -", sPathRegression )
    #fnRep("read results from file -", sPathRegression )
    #lRegression <- readRDS(sPathRegression)
    
  } else { # try to do regression
    
    dfPheno4 <- dfPheno
    
    # calc regressand
    vscRegressand <- paste0(c("iDaysTo_","iEvent_"),scOutcome)
    vscRegressand
    scEvent <- vscRegressand[2]
    
    # specify covariates to adjust for
    vscCovar <- vscCovarBase
    if( !length(vscCovar) ){
      # if zero length (i.e. unadjusted regression) then we don't add number_In_Household as a covariate
    } else {
      if( scSep=="fHouseholdIncome") vscCovar <- c(vscCovar,scNumberInHousehold)
    }

    
        
    #### calc exclusions #################
    
    # exclusion criteria - adiposity related 
    dfPheno4$bExclude_Underweight <- fnNaToFalse(dfPheno4[[scAdiposityLevel]]=="underweight")
    dfPheno4$bExclude_adiposityNa <- is.na(dfPheno4[[scAdiposityLevel]])
    vscDropCriterionAdiposity <- c("bExclude_Underweight","bExclude_adiposityNa")
    
    # exclusion criteria - sep related 
    dfPheno4$bExclude_SepNa <- is.na(dfPheno4[[scSep]])
    vscDropCriterionSep <- c("bExclude_SepNa")
    
    # exclusion criteria - covar related
    vbCovarNa  <- F
    for( scCovar in c(vscCovar,vscCoxPhStrata) ) vbCovarNa  <- vbCovarNa | is.na(dfPheno4[[scCovar]])
    dfPheno4$bExclude_CovarNa <- vbCovarNa
    vscDropCriterionCovar <- c("bExclude_CovarNa")
    
    # exclusion criteria - outcome related
    vscDropCriterionPrefix <- vscDropCriterionPrefix1
    if( scConditionShort %in% c( "Diabetes", "EssentialHypertension") ) {
      vscDropCriterionPrefix <- c( vscDropCriterionPrefix,vscDropCriterionPrefix2)
    }
    vscDropCriterionDisorder <- paste( vscDropCriterionPrefix, scConditionShort, sep="_")
    
    # exclusion criteria - mismatch of diagnosis code and date
    vscDropCriterionDiagAndDateMismatch <- "bDiagAndDateMismatch"
    
    vscDropCriterion <- c( vscDropCriterionAdiposity, vscDropCriterionSep, 
                           vscDropCriterionDisorder, vscDropCriterionDiagAndDateMismatch, vscDropCriterionCovar )
    if(!all(vscDropCriterion %in% colnames(dfPheno4))) {
      fnRep("cannot apply exclusion criteria as some fields missing")
      next
    }
    vbx <- F; for( scCurr in vscDropCriterion ) vbx <- vbx | fnNaToFalse(dfPheno4[[scCurr]])
    scDrop <- "bDrop"
    dfPheno4[[scDrop]] <- vbx
    
    
    
    #### write exclusion counts to file ##################
    
    # count the number satisfying each exclusion criteria combo
    dfExclusionCount <- suppressMessages( 
      dfPheno4 %>% group_by( !!!syms(c(scDrop,vscDropCriterion))) %>% summarise(n=n()) %>% arrange(-n) %>% as.data.frame
    )
    dfExclusionCount$proportion <- dfExclusionCount$n/sum(dfExclusionCount$n)
    dfExclusionCount$scAdiposityLevel <- scAdiposityLevel
    dfExclusionCount$scSep <- scSep
    dfExclusionCount$scOutcome <- scOutcome
    dfExclusionCount <- dfExclusionCount %>% select( scOutcome,scAdiposityLevel,scSep, everything() )
    
    sFileExclusionCount <- "dfExclusionCount.csv"
    sPathExclusionCount <- file.path( sDirRegression, sFileExclusionCount )
    fnRep("write exclusion count to file -", sPathExclusionCount)
    write.csv( dfExclusionCount, file=sPathExclusionCount, row.names=F)
    
    
    
    # make a copy of the dropped rows
    dfPheno4Dropped <- dfPheno4[dfPheno4[[scDrop]],]
    
    # drop rows not meeting inclusion criteria
    fnRep("drop the excluded")
    fnStr(dim(dfPheno4))
    dfPheno4 <- dfPheno4[!dfPheno4[[scDrop]],]
    # drop fields we don't need
    dfPheno4 <- dfPheno4[,c(scPersonId,scAdiposityLevel,scSep,vscRegressand,vscCovar,vscCoxPhStrata)]
    fnStr(dim(dfPheno4))
    fnRep("drop rows with NAs")
    dfPheno4 <- na.omit( dfPheno4 )
    fnStr(dim(dfPheno4))
    
    fnRep("drop unused levels from factor columns")
    for(scCurr in c(scAdiposityLevel,scSep,vscCovar,vscCoxPhStrata)){
      if( !is.factor(dfPheno4[[scCurr]])) next
      dfPheno4[[scCurr]] <- fct_drop(dfPheno4[[scCurr]])
    }
    
    
    
    fnRep("create stratum column")
    scStratum <- "adiSep"
    dfPheno4[[scStratum]] <- NA
    dfPheno4[[scStratum]] <- paste( dfPheno4[[scAdiposityLevel]], dfPheno4[[scSep]] )
    dfPheno4[[scStratum]][ is.na(dfPheno4[[scAdiposityLevel]]) ] <- NA
    dfPheno4[[scStratum]][ is.na(dfPheno4[[scSep]]) ] <- NA
    
    dfTmp <- expand.grid( levels(dfPheno4[[scSep]]), levels(dfPheno4[[scAdiposityLevel]]) ) %>% select(Var2, everything())
    vsOrdered <- apply(dfTmp, 1, paste, collapse=" " )
    dfPheno4[[scStratum]] <- factor( dfPheno4[[scStratum]], vsOrdered )

    
    
    # specify regressors
    vscRegressor <- c(scStratum, vscCovar)
    
    # calc strata term of cox regression
    sTermStrata <- NULL
    if(length(vscCoxPhStrata)) sTermStrata <- paste0( "strata(", paste( vscCoxPhStrata, collapse=","), ")" )
    
    # specify spline on age with knots at 50 and 60
    vscCoxPhSpline <- scAge
    sKnots <- "c(50,60)"
    vsTermSpline <- paste0( "bs(", vscCoxPhSpline, ",knots=", sKnots, ")" )
    # change it
    vscRegressor[vscRegressor==scAge] <- vsTermSpline
    
    # get plain regressors
    #vscRegressor2 <- vscRegressor[ !vscRegressor %in% c(vscCoxPhSpline,vscCoxPhStrata) ]
    vscRegressor2 <- vscRegressor
    
    # calc regressand
    sRegressand <- paste0( "Surv( ", paste( vscRegressand, collapse=", ")," )" )
    
    # find variables of the regression
    #sFormula <-  paste( sRegressand, "~", paste( c(vscRegressor2,vsTermSpline,sTermStrata), collapse=" + "))
    sFormula <-  paste( sRegressand, "~", paste( c(vscRegressor2,sTermStrata), collapse=" + "))
    print(sFormula)
    vsRegressionVariable <- all.vars(as.formula(sFormula))

    
    
    #### fit regression ###########
    
    # A contingency table min count of 0 means a stratum with a prevalence of 0.
    # That stratum's HR would then be 0, and so its log HR would be -Inf
    # This would not estimatable by maximum likelihood and so the regression would fail, in fact it throws a warning.
    # Coalescing stratum levels to ensure the contingency table min count is 1 or more guards against this.
    # However I got regressions failing even when min count >= 1, if the cox regression equation included a strata() term.
    # Presumably this was another form of the likelihood having no maximum (e.g. min count of 0 in a stratum).
    # I found it was fixed by doing more coalescing of stratum levels.
    #
    # The below code construct the contingency table, and finds the min cell count.
    # If below a certain threshold it coalesces levels until the threshold is met. 
    # It then attempts the regression.
    # If the regression fails, the threshold is increased and the process attempted again.
    # The threshold is gradually raised until the regression succeeds or we give up. 
    bRegressionAttempted <- F
    iCoalesce <- 0 # used in construction of unique level names
    for( iMinCount in 1:10 ){
      
      fnRep( "ensure contingency table min count >=", iMinCount )
      bDatasetUpdated <- F
      for(scRegressor in vscRegressor ){
        
        # only need coalesce for factors
        if( !"factor" %in% class(dfPheno4[[scRegressor]]) ) next
        # don't know what to do for ordered factors so don't coalese
        if( "ordered" %in% class(dfPheno4[[scRegressor]]) ) next
        # don't want to touch our regressor of interest
        if( scRegressor == scStratum ) next
        fnStr(scRegressor)

        while(T) {
          
          # create contingency table for event-regressor
          dfStat <- suppressMessages( dfPheno4 %>% 
                                        group_by( !!!syms( c(unique(c(scEvent,scRegressor))) ), .drop=F ) %>% 
                                        summarise( n=n() ) %>% arrange(n)
                                      )
          print(head(dfStat))
          
          if( all(dfStat$n >= iMinCount )) break # no need to coalesce
          
          if( length(unique(dfStat[[scRegressor]]))<=2 ) {
            # check we are not going to coalesce to just one level
            # if only a single level then the variable could not alter the regressand value
            fnRep("have exhausted coalescing levels of this variables as number of levels <= 2, -", scRegressor )
            break # only 2 levels, no point coalescing two levels to one
          }
          
          # get the two levels to be coalesced
          eventLevelSubjectToCoalesce <- dfStat[[scEvent]][1]
          dfStat <- dfStat %>% filter( !!sym(scEvent) == eventLevelSubjectToCoalesce )
          dfStatCoalesce <- dfStat[1:2,]
          
          # coalesce the two rarest levels
          vNewRegressor <- fct_collapse( dfPheno4[[scRegressor]], "COALESCED" = dfStatCoalesce[[scRegressor]] )
          # need to give the coalesced level a new name
          vsNewLevel <- levels(vNewRegressor)
          iCoalesce <- iCoalesce + 1
          vsNewLevel[ vsNewLevel=="COALESCED" ] <- paste0( "COALESCED.", iCoalesce )
          levels(vNewRegressor) <- vsNewLevel
          
          # replace exising regressor field with the updated one
          dfPheno4[[scRegressor]] <- vNewRegressor
          bDatasetUpdated <- T
        }
      }
      
      if( bRegressionAttempted & !bDatasetUpdated ) next # already tried fitting regression on current dataset
      
      # do regression
      fnRep("report on dataset to which the model will be fitted")
      fnStr(dfPheno4)
      fnRep("report rarest event-factor strata")
      for(sCol in vscRegressor) {
        if(!is.factor(dfPheno4[[sCol]])) next
        print( head( dfPheno4 %>% summarise(.by=all_of(c(scEvent,sCol)), n=n()) %>% arrange(n), 5) )
      }
      fnRep("fit survival model")
      lRegression <- NA; lRegression <- tryCatch( 
        fnDoRegressionSurvival( sFormula, dfPheno4 ), 
        error=function(e) { print(e); NULL }, 
        warning=function(w) { print(w); NULL } )
      
      bRegressionAttempted <- T
      
      if( !is.null(lRegression) ) { # regression succeeded
        # record min contingency table count
        lRegression$regressorEventContingencyTableMinCount <- iMinCount
        break
      }
    } # end of iter over iMinCount
    
    if(is.null(lRegression)) { # regression failed
      fnRep("regression failed")
      next
    }

    
        
    #### post-processing of fitted regression ############
    
    # regression successful
    summary(lRegression$lFit)
    
    # decorate
    lRegression$scOutcome <- scOutcome
    lRegression$scSep <- scSep
    lRegression$scAdiposityLevel <- scAdiposityLevel
    lRegression$vscCovar <- vscCovar

    # record levels of exposure and moderator
    lRegression$vsLevel_Sep <- levels(dfPheno4[[scSep]])
    lRegression$vsLevel_AdiposityLevel <- levels(dfPheno4[[scAdiposityLevel]])
    
    lRegression$estimateImprecicion <- vcov(lRegression$lFit)
    
    # calc HR and CI
    lRegression$dfTidy$HR <- exp( lRegression$dfTidy$estimate)
    lRegression$dfTidy$HR_CI_lo <- exp( lRegression$dfTidy$conf.low)
    lRegression$dfTidy$HR_CI_hi <- exp( lRegression$dfTidy$conf.high)
    
    # calc contrast col
    lRegression$dfTidy <- fnAddRegressorContrastColumns(lRegression$dfTidy)
    
    # record number of coalescence
    lRegression$dfGlance$nofRegressionAttempts <- iMinCount
    lRegression$dfGlance$nofCoalesces <- iCoalesce
    
    # counts of event and non-event per stratum
    dfTmp <- suppressMessages(
      dfPheno4 %>% group_by( !!!syms(c(scStratum, scEvent)), .drop=F ) %>% 
        summarise( n=n() ) %>% arrange( !!!syms(c(scStratum, scEvent)))
    )
    dfCountAdiSepStratumEvent <- suppressMessages(
      left_join( dfTmp, dfPheno4 %>% select( any_of( c(scStratum,scAdiposityLevel,scSep))) %>% distinct )
    )
    # rename col (needed to allow rbind across regressions later on)
    vsRename <- c( iEvent=scEvent, 
                   adiLevel=scAdiposityLevel,
                   sepLevel=scSep )
    dfCountAdiSepStratumEvent <- dfCountAdiSepStratumEvent %>% rename( all_of(vsRename))
    
    # decorate
    dfCountAdiSepStratumEvent$scOutcome <- scOutcome
    dfCountAdiSepStratumEvent$scAdiposityLevel <- scAdiposityLevel
    dfCountAdiSepStratumEvent$scSep <- scSep
    dfCountAdiSepStratumEvent <- dfCountAdiSepStratumEvent %>% 
      select( scOutcome,scAdiposityLevel,scSep,adiSep,adiLevel,sepLevel, everything() )
    lRegression$dfCountAdiSepStratumEvent <- dfCountAdiSepStratumEvent
    

    
    #### create a sample of the HRs ########################
    
    fnRep("create a sample of the HRs for the sep and obesity strata from the HR distribution reported by the regression model")
    iSampleSize <- 10000
    vsLevels.adi <- levels(dfPheno4[[lRegression$scAdiposityLevel]])
    vsLevels.sep <- levels(dfPheno4[[lRegression$scSep]])
    
    # get the results for the 3 non-reference strata
    dfTidyHrBmiSep <- lRegression$dfTidy %>% filter( grepl(scStratum,term) )
    msParse <- fnParseStringVector( sub( paste0("^",scStratum), "", dfTidyHrBmiSep$term), " ")
    dfTidyHrBmiSep$term.bmi <- msParse[,1]
    dfTidyHrBmiSep$term.sep <- msParse[,2]

    # draw a sample of HR vectors from the distribution reported by the regression model
    mHRSample <- mvrnorm(n=iSampleSize, #number of iterations
                         mu = dfTidyHrBmiSep$estimate, #estimates
                         Sigma = lRegression$estimateImprecicion[dfTidyHrBmiSep$term,dfTidyHrBmiSep$term]) #vcov matrix
    mHRSample <- mHRSample %>% exp() # exponentiate values (note, this is done after drawing from the mv norm)
    #mHR <- fnInitMatrix( vsLevels.adi, vsLevels.sep, NA )
    
    # construct reference stratum info
    dfHrBmiSep <- dfTidyHrBmiSep %>% select(term,term.bmi,term.sep)
    #for( sCol in colnames(dfHrBmiSep)) dfHrBmiSep[[sCol]] <- as.factor(dfHrBmiSep[[sCol]])
    dfHrBmiSepRef <- dfHrBmiSep[1,,drop=F]
    dfHrBmiSepRef[,] <- NA
    dfHrBmiSepRef$term.bmi <- vsLevels.adi[1]
    dfHrBmiSepRef$term.sep <- vsLevels.sep[1]
    dfHrBmiSepRef$term <- paste0(scStratum, with( dfHrBmiSepRef, paste( term.bmi, term.sep) ) )
    dfHrBmiSepRef
    # prepend reference stratum info
    dfHrBmiSep <- rbind( dfHrBmiSepRef, dfHrBmiSep)
    dfHrBmiSep
    
    # construct in long format the HR sample
    dfSampleId <- data.frame( sampleId=1:iSampleSize)
    dfHrBmiSepSample <- expand_grid( dfHrBmiSep %>% select(term,term.bmi,term.sep), dfSampleId )
    dfHrBmiSepSample$HR <- NA; for( sTerm in colnames(mHRSample) ) dfHrBmiSepSample$HR[ dfHrBmiSepSample$term==sTerm] <- mHRSample[,sTerm]
    dfHrBmiSepSample$HR[ dfHrBmiSepSample$term==dfHrBmiSepRef$term] <- 1
    # validate
    vSpecimen <- sort(head(sample(dfHrBmiSepSample$sampleId),3))
    dfHrBmiSepSample %>% filter( sampleId %in% vSpecimen )
    mHRSample[vSpecimen,]
    
    #XXXX DEADWOOD?
    lHR <- list()
    lHR$sample <- dfHrBmiSepSample
    lHR$scSep <- lRegression$scSep
    lHR$scOutcome <- lRegression$scOutcome

    lRegression$lHR <- lHR
    
    vscHRSample <- sub(paste0("^",scStratum),"",colnames(mHRSample))
    msParse <- fnParseStringVector( vscHRSample, " ")
    msParse[,2] <- sub( vsLevels.sep[1], "", msParse[,2] )
    msParse[,2] <- sub( vsLevels.sep[length(vsLevels.sep)], "sep", msParse[,2] )
    msParse[,1] <- sub( vsLevels.adi[1], "", msParse[,1] )
    msParse[,1] <- sub( vsLevels.adi[length(vsLevels.adi)], "bmi", msParse[,1] )
    vscHRSampleNew <- apply( msParse, 1, function(x) paste(x,collapse="") )
    mHRSample2 <- mHRSample
    colnames(mHRSample2) <- vscHRSampleNew
    
    
    lRegression$mHRSample2 <- mHRSample2
    
    fnRep("convert to data.frame sep and obesity strata HRs")
    lRegression$dfHRByStratum <- data.frame( 
      # normalised hazards
      reference=1,
      obese=lRegression$mHRSample2[,"bmi"], 
      sep=lRegression$mHRSample2[,"sep"], 
      interaction=lRegression$mHRSample2[,"bmisep"]
    )
    fnRep("convert to data.frame marginal effects")
    lRegression$dfMarginalHR <- data.frame( 
      # marginal effects
      obese.1 = lRegression$mHRSample2[,"bmi"]/1, # effect of obesity in high sep stratum
      sep.1   = lRegression$mHRSample2[,"sep"]/1, # effect of sep in low adi stratum
      obese.2 = lRegression$mHRSample2[,"bmisep"]/lRegression$mHRSample2[,"sep"], # effect of obesity in low sep stratum
      sep.2   = lRegression$mHRSample2[,"bmisep"]/lRegression$mHRSample2[,"bmi"] # effect of sep in high adi stratum
    )

    lRegression$dfStatsHRByStratum <- fnCalcStatsOnHrSample( lRegression$dfHRByStratum )
    lRegression$dfStatsMarginalHR <- fnCalcStatsOnHrSample( lRegression$dfMarginalHR )
    
    

    
    
    #### calc all contrast strata pairs ################################
    
    fnRep("calc all contrast strata pairs")
    vsLevels.adi <- levels(dfPheno4[[lRegression$scAdiposityLevel]])
    vsLevels.sep <- levels(dfPheno4[[lRegression$scSep]])
    dfContrastStratum <- NULL
    for( rr1 in seq_along(vsLevels.sep) ) {
      sLevel.sep1 <- vsLevels.sep[rr1]
      for( cc1 in seq_along(vsLevels.adi) ) {
        sLevel.adi1 <- vsLevels.adi[cc1]
        for( rr2 in seq_along(vsLevels.sep) ) {
          if(rr2<=rr1) next
          sLevel.sep2 <- vsLevels.sep[rr2]
          for( cc2 in seq_along(vsLevels.adi) ) {
            if(cc2<=cc1) next
            sLevel.adi2 <- vsLevels.adi[cc2]
            # add contrast strata pair
            dfContrastStratum <- rbind( dfContrastStratum, 
                                        data.frame( adi1=sLevel.adi1, sep1=sLevel.sep1, 
                                                    adi2=sLevel.adi2, sep2=sLevel.sep2 ))
          }
        }
      }
    }
    fnStr(dfContrastStratum)
    
    
    
    #### calc multiplicative components from sep and obesity strata HRs ############################
    
    fnRep("calc multiplicative components from sep and obesity strata HRs")
    ldfRelHRComponents <- list()
    for( rr in seq_len(nrow(dfContrastStratum))){
      sLevel.adi1 <- dfContrastStratum$adi1[rr]
      sLevel.sep1 <- dfContrastStratum$sep1[rr]
      sLevel.adi2 <- dfContrastStratum$adi2[rr]
      sLevel.sep2 <- dfContrastStratum$sep2[rr]
      dfRelHRComponents <- fnCalcRelHRComponents( lRegression$lHR$sample, 
                                                  sLevel.adi1, sLevel.sep1, 
                                                  sLevel.adi2, sLevel.sep2 )
      # collate
      sContrastStratum <- paste(sLevel.adi1, sLevel.sep1, sLevel.adi2, sLevel.sep2)
      ldfRelHRComponents[[sContrastStratum]] <- dfRelHRComponents
    }
    lRegression$ldfRelHRComponents <- ldfRelHRComponents

    
    
    # calc stats on multiplicative components
    lRegression$ldfStatsComponentsMul <- lapply( lRegression$ldfRelHRComponents, fnCalcStatsOnHrSample )
    
    # recreate the data member for now
    #lRegression$dfStatsComponentsMul <- fnCalcStatsOnHrSample( lRegression$dfRelHRComponents )
    sLevel.adi1 <- lRegression$vsLevel_AdiposityLevel[1]
    sLevel.sep1 <- lRegression$vsLevel_Sep[1]
    sLevel.adi2 <- rev(lRegression$vsLevel_AdiposityLevel)[1]
    sLevel.sep2 <- rev(lRegression$vsLevel_Sep)[1]
    sContrastStratum <- paste(sLevel.adi1, sLevel.sep1, sLevel.adi2, sLevel.sep2)
    lRegression$dfStatsComponentsMul <- fnCalcStatsOnHrSample( ldfRelHRComponents[[sContrastStratum]] )

    
        
    #### calc additive components from sep and obesity strata HRs ##################
    
    fnRep("calc additive components from sep and obesity strata HRs")
    ldfAddHRComponents <- list()
    for( rr in seq_len(nrow(dfContrastStratum))){
      sLevel.adi1 <- dfContrastStratum$adi1[rr]
      sLevel.sep1 <- dfContrastStratum$sep1[rr]
      sLevel.adi2 <- dfContrastStratum$adi2[rr]
      sLevel.sep2 <- dfContrastStratum$sep2[rr]
      dfAddHRComponents <- fnCalcAddHRComponents( lRegression$lHR$sample, 
                                                  sLevel.adi1, sLevel.sep1, 
                                                  sLevel.adi2, sLevel.sep2 )
      # collate
      sContrastStratum <- paste(sLevel.adi1, sLevel.sep1, sLevel.adi2, sLevel.sep2)
      ldfAddHRComponents[[sContrastStratum]] <- dfAddHRComponents
    }
    lRegression$ldfAddHRComponents <- ldfAddHRComponents
    

    
    # calc stats on additive components
    lRegression$ldfStatsComponentsAdd <- lapply( lRegression$ldfAddHRComponents, fnCalcStatsOnHrSample )
    
    # recreate the data member for now
    #lRegression$dfStatsComponentsAdd <- fnCalcStatsOnHrSample( lRegression$dfRelHRComponents )
    sLevel.adi1 <- lRegression$vsLevel_AdiposityLevel[1]
    sLevel.sep1 <- lRegression$vsLevel_Sep[1]
    sLevel.adi2 <- rev(lRegression$vsLevel_AdiposityLevel)[1]
    sLevel.sep2 <- rev(lRegression$vsLevel_Sep)[1]
    sContrastStratum <- paste(sLevel.adi1, sLevel.sep1, sLevel.adi2, sLevel.sep2)
    lRegression$dfStatsComponentsAdd <- fnCalcStatsOnHrSample( ldfAddHRComponents[[sContrastStratum]] )

    
    
    
    #### calc stats for validation ###################################
    
    # validate
    vsTmp <- levels(lRegression$dfRegressionData[[scAdiposityLevel]])
    vsAdiposityExtreme <- vsTmp[c(1,length(vsTmp))]
    vsTmp <- levels(lRegression$dfRegressionData[[scSep]])
    vsSepExtreme <- vsTmp[c(1,length(vsTmp))]
    dfTmp <- (lRegression$dfTidy %>% filter(regressor==scStratum) %>% 
                filter( grepl( paste(vsAdiposityExtreme,collapse="|"), contrast)) %>% 
                filter( grepl( paste(vsSepExtreme,collapse="|"), contrast))) %>% 
                select( term,matches("HR"),contrast ) %>% as.data.frame()
    
    # the following data frames should contain very similar HRs
    # regression results
    dfTmp 
    # derived from sample
    lRegression$dfStatsHRByStratum %>% select( component,sample.mean,sample.CI95_lo,sample.CI95_hi)
    
    # the following data frames should contain very similar sds
    # regression results
    sqrt(diag(lRegression$estimateImprecicion)[ dfTmp$term])
    # derived from sample
    lRegression$dfStatsHRByStratum %>% select( component,sample.fnLinearPredictorSd)
    
    
    
    # drop members that we no longer need
    vsDropMember <- c("ldfAddHRComponents","ldfRelHRComponents","mHRSample2","lHR","dfHRByStratum","dfMarginalHR")
    for( sDropMember in vsDropMember ) lRegression[vsDropMember] <- NULL
    
    
  
    fnRep("save survival analysis results to file -", sPathRegression )
    saveRDS( lRegression, file=sPathRegression )
  }
  
  cat("\n")
}

fnRep("completed successfully")
