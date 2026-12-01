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
  if(is.null(vsTarget)) stop("NULL target supplied")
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



# generate Knol style results table for a single survival analysis
fnGenerateCsvKnol <- function( dfKnolCurr )
{
  if(nrow(dfKnolCurr)!=1) stop("expected 1 row dataframe")

  # specify sprintf() format for fixed number of decimal places
  sFormat <- paste0( "%.",nofDigitsAfterDecimalPoint,"f" )
  
  vsCsvKnol <- capture.output({
    nofDigitsAfterDecimalPoint <- 2
    vsCol <- c("normal","obese")
    vsRow1 <- c("SEP","","")
    vsRow2 <- c("high_SEP","low_SEP","marginal")
    
    # line
    cat( dfKnolCurr[1,"shOutcome"])
    cat("\n")
    # line
    cat( "","","Count with / without outcome","","Hazard Ratio (95% CI)", sep=",")
    cat("\n")
    # line
    cat("Adiposity","", sep=",")
    cat(","); cat( vsCol, sep=",")
    cat(","); cat( vsCol, sep=",")
    cat(","); cat( "marginal", sep=",")
    cat("\n")
    
    # line
    for( ii in seq_along(vsRow1) ){
      cat( vsRow1[ii])
      cat( ","); cat( vsRow2[ii])
      sRowCurr <- vsRow2[ii]
      if(ii ==length(vsRow1)) next
      cat(",")
      # n / n
      for(sColCurr in vsCol ){
        scCurr1 <- paste0("stratum_n_aff.",sColCurr,"-",sRowCurr)
        scCurr2 <- paste0("stratum_n_una.",sColCurr,"-",sRowCurr)
        cat( dfKnolCurr[1,scCurr1], "/", dfKnolCurr[1,scCurr2] )
        cat(", ")
      }
      # HR
      for(sColCurr in vsCol ){
        if( sRowCurr==vsRow2[1] & sColCurr==vsCol[1]){
          cat("1")
        } else {
          scCurr1 <- paste0("stratum_HR.",sColCurr,"-",sRowCurr)
          scCurr2 <- paste0("stratum_HR_CI_lo.",sColCurr,"-",sRowCurr)
          scCurr3 <- paste0("stratum_HR_CI_hi.",sColCurr,"-",sRowCurr)
          cat( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
               sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
               sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
        }
        cat(", ")
      }
      # marginal HR
      sEffect <- NA
      if( ii == 1 ) sEffect <- "obese"
      if( ii == 2 ) sEffect <- "obese.atRisk"
      if( ii == 3 ) { cat("\n"); next }
      
      scCurr1 <- paste0("mult_HR.",sEffect)
      scCurr2 <- paste0("mult_HR_CI_lo.",sEffect)
      scCurr3 <- paste0("mult_HR_CI_hi.",sEffect)
      cat( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
           sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
           sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
      cat("\n")
    }
    
    # line - marginal
    # marginal HR
    cat(",")
    cat(",,")
    for(sColCurr in vsCol ){
      sEffect <- NA
      if( sColCurr == vsCol[1] ) sEffect <- "low_SEP"
      if( sColCurr == vsCol[2] ) sEffect <- "sep.atRisk"
      
      scCurr1 <- paste0("mult_HR.",sEffect)
      scCurr2 <- paste0("mult_HR_CI_lo.",sEffect)
      scCurr3 <- paste0("mult_HR_CI_hi.",sEffect)
      cat( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
           sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
           sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
      cat(", ")
    }
    cat("\n")
    
    # line - multiplicative interaction
    sEffect <- "RERI"
    scCurr1 <- paste0("mult_HR.",sEffect)
    scCurr2 <- paste0("mult_HR_CI_lo.",sEffect)
    scCurr3 <- paste0("mult_HR_CI_hi.",sEffect)
    cat("Measure of effect modification on multiplicative scale:,,")
    cat( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
         sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
         sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
    cat("\n")
    # line - addtive RERI
    sEffect <- "RERI"
    scCurr1 <- paste0("add_HR.",sEffect)
    scCurr2 <- paste0("add_HR_CI_lo.",sEffect)
    scCurr3 <- paste0("add_HR_CI_hi.",sEffect)
    cat("Measure of effect modification on additive scale (RERI):,,")
    cat( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
         sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
         sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
    cat("\n")
  })
  vsCsvKnol
}

# generate Knol style results table for a single survival analysis
fnGetCellKnolEffectsTable <- function( dfKnolCurr, nofDigitsAfterDecimalPoint=2 )
{

  if(nrow(dfKnolCurr)!=1) stop("expected 1 row dataframe")
  
  dfCell <- NULL
  dfCell <- rbind( dfCell, data.frame( row=1, col=1, text=dfKnolCurr[1,"shOutcome"] ))
  dfCell <- rbind( dfCell, data.frame( row=2, col=2, text="Normalised Hazard (95% CI)" ))
  dfCell <- rbind( dfCell, data.frame( row=3, col=4, text="Hazard Ratio" ))
  dfCell <- rbind( dfCell, data.frame( row=6, col=1, text="Hazard Ratio" ))
  dfCell <- rbind( dfCell, data.frame( row=7, col=1, text="Interaction on multiplicative scale:" ))
  dfCell <- rbind( dfCell, data.frame( row=8, col=1, text="Interaction on additive scale (RERI):" ))

  # HR
  iOffsetRow <- 3
  iOffsetCol <- 1
  vsCol <- c( `Normal adiposity`="normal",`Living with obesity`="obese")
  vsRow <- c(`High SEP`="high_SEP",`Low SEP`="low_SEP")
  
  # headings top 
  for( cc in seq_along(vsCol) ){
    dfCell <- rbind( dfCell, data.frame( row=iOffsetRow, col=iOffsetCol+cc, text=names(vsCol)[cc] ))
  }
  # headings lhs 
  for( rr in seq_along(vsRow) ){
    dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+rr, col=iOffsetCol, text=names(vsRow)[rr] ))
  }
  
  # specify sprintf() format for fixed number of decimal places
  sFormat <- paste0( "%.",nofDigitsAfterDecimalPoint,"f" )
  
  for( rr in seq_along(vsRow) ){
    sRowCurr <- vsRow[rr]
    for( cc in seq_along(vsCol) ){
      sColCurr <- vsCol[cc]
      if( sRowCurr=="high_SEP" & sColCurr=="normal" ) {
        sText <- "1"
      } else {
        scCurr1 <- paste0("stratum_HR.",sColCurr,"-",sRowCurr)
        scCurr2 <- paste0("stratum_HR_CI_lo.",sColCurr,"-",sRowCurr)
        scCurr3 <- paste0("stratum_HR_CI_hi.",sColCurr,"-",sRowCurr)
        sText <- paste( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
                        sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
                        sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
      }
      dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+rr, col=iOffsetCol+cc, text=sText ))
    }
  }
  
  # marginal HR for adiposity contrast
  for( rr in seq_along(vsRow) ){
    sRowCurr <- vsRow[rr]
    sEffect <- NA
    if( sRowCurr == "high_SEP" ) sEffect <- "obese"
    if( sRowCurr == "low_SEP" ) sEffect <- "obese.atRisk"
    scCurr1 <- paste0("mult_HR.",sEffect)
    scCurr2 <- paste0("mult_HR_CI_lo.",sEffect)
    scCurr3 <- paste0("mult_HR_CI_hi.",sEffect)
    sText <- paste( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
                    sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
                    sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
    dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+rr, col=iOffsetCol+3, text=sText ))
  }
  
  # marginal HR for SEP contrast
  for( cc in seq_along(vsCol) ){
    sColCurr <- vsCol[cc]
    sEffect <- NA
    if( sColCurr == "normal" ) sEffect <- "low_SEP"
    if( sColCurr == "obese" ) sEffect <- "sep.atRisk"
    
    scCurr1 <- paste0("mult_HR.",sEffect)
    scCurr2 <- paste0("mult_HR_CI_lo.",sEffect)
    scCurr3 <- paste0("mult_HR_CI_hi.",sEffect)
    sText <- paste( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
                    sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
                    sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
    dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+3, col=iOffsetCol+cc, text=sText ))
  }
  
  # multiplicative interaction
  sEffect <- "RERI"
  scCurr1 <- paste0("mult_HR.",sEffect)
  scCurr2 <- paste0("mult_HR_CI_lo.",sEffect)
  scCurr3 <- paste0("mult_HR_CI_hi.",sEffect)
  sText <- paste( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
                  sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
                  sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
  dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+4, col=iOffsetCol+3, text=sText ))
  
  # additive interaction
  sEffect <- "RERI"
  scCurr1 <- paste0("add_HR.",sEffect)
  scCurr2 <- paste0("add_HR_CI_lo.",sEffect)
  scCurr3 <- paste0("add_HR_CI_hi.",sEffect)
  sText <- paste( sprintf( sFormat, dfKnolCurr[1,scCurr1] ), " (", 
                  sprintf( sFormat, dfKnolCurr[1,scCurr2] ), "; ", 
                  sprintf( sFormat, dfKnolCurr[1,scCurr3] ), ")", sep="" )
  dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+5, col=iOffsetCol+3, text=sText ))
  
  dfCell <- dfCell %>% arrange(row,col)
  
  # validate
  vbxDup <- duplicated(paste(dfCell$row,dfCell$col))
  if( any(vbxDup)) {
    print(  dfCell[vbxDup,] )
    stop("badly formed dfCell")
  }
  
  # create text matrix
  msText <- matrix( NA, nrow=max(dfCell$row), ncol=max(dfCell$col) )
  for( ii in seq_len(nrow(dfCell))) msText[ dfCell$row[ii], dfCell$col[ii] ] <- dfCell$text[ii]
  msText

  dfCell
}

fnRbindCell <- function( dfCell1, dfCell2, nofRowGap=0 )
{
  # if one of the inputs is null return the other
  if(is.null(dfCell1)) return(dfCell2)
  if(is.null(dfCell2)) return(dfCell1)
  
  # offset the rows of dfCell2
  nofRowCell1 <- max(dfCell1$row)
  dfCell2$row <- dfCell2$row + nofRowCell1 + nofRowGap
  
  # rbind
  dfCell <- rbind( dfCell1, dfCell2 )
  
  # validate
  vbxDup <- duplicated(paste(dfCell$row,dfCell$col))
  if( any(vbxDup)) {
    print(  dfCell[vbxDup,] )
    stop("badly formed dfCell")
  }
  
  dfCell
}

fnGetCellKnolEffectsByAdiSep <- function( dfKnol, scAdiposityLevelCurr, scSepCurr )
{
  dfKnol2 <- dfKnol |> filter( scAdiposityLevel==scAdiposityLevelCurr & scSep==scSepCurr ) %>% as.data.frame
  
  # get dfCell for each outcome
  ldfCell <- list()
  for( scOutcomeCurr in unique(dfKnol2$scOutcome) ){
    dfKnolCurr <- dfKnol2 %>% filter( scOutcome==scOutcomeCurr ) %>% as.data.frame
    ldfCell[[scOutcomeCurr]] <- fnGetCellKnolEffectsTable( dfKnolCurr )
  }
  
  # rbind the list of dfCells
  dfCell <- NULL
  for( scOutcomeCurr in names(ldfCell)) dfCell <- fnRbindCell( dfCell, ldfCell[[scOutcomeCurr]], nofRowGap=1 )

  dfCell
}

# generate Knol style counts table for a single survival analysis
fnGetCellKnolCountsTable <- function( dfKnolCurr )
{
  if(nrow(dfKnolCurr)!=1) stop("expected 1 row dataframe")
  
  dfCell <- NULL
  dfCell <- rbind( dfCell, data.frame( row=1, col=1, text=dfKnolCurr[1,"shOutcome"] ))
  dfCell <- rbind( dfCell, data.frame( row=2, col=2, text="Count with / without outcome" ))
  
  # HR
  iOffsetRow <- 3
  iOffsetCol <- 1
  vsCol <- c( `Normal adiposity`="normal",`Living with obesity`="obese")
  vsRow <- c(`High SEP`="high_SEP",`Low SEP`="low_SEP")
  
  # headings top 
  for( cc in seq_along(vsCol) ){
    dfCell <- rbind( dfCell, data.frame( row=iOffsetRow, col=iOffsetCol+cc, text=names(vsCol)[cc] ))
  }
  # headings lhs 
  for( rr in seq_along(vsRow) ){
    dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+rr, col=iOffsetCol, text=names(vsRow)[rr] ))
  }
  
  for( rr in seq_along(vsRow) ){
    sRowCurr <- vsRow[rr]
    for( cc in seq_along(vsCol) ){
      sColCurr <- vsCol[cc]
      scCurr1 <- paste0("stratum_n_aff.",sColCurr,"-",sRowCurr)
      scCurr2 <- paste0("stratum_n_una.",sColCurr,"-",sRowCurr)
      sText <- paste( dfKnolCurr[1,scCurr1], "/", dfKnolCurr[1,scCurr2] )
      
      dfCell <- rbind( dfCell, data.frame( row=iOffsetRow+rr, col=iOffsetCol+cc, text=sText ))
    }
  }
  
  dfCell <- dfCell %>% arrange(row,col)
  
  # validate
  vbxDup <- duplicated(paste(dfCell$row,dfCell$col))
  if( any(vbxDup)) {
    print(  dfCell[vbxDup,] )
    stop("badly formed dfCell")
  }
  
  # create text matrix
  msText <- matrix( NA, nrow=max(dfCell$row), ncol=max(dfCell$col) )
  for( ii in seq_len(nrow(dfCell))) msText[ dfCell$row[ii], dfCell$col[ii] ] <- dfCell$text[ii]
  msText
  
  dfCell
}

fnGetCellKnolCountsByAdiSep <- function( dfKnol, scAdiposityLevelCurr, scSepCurr )
{
  dfKnol2 <- dfKnol |> filter( scAdiposityLevel==scAdiposityLevelCurr & scSep==scSepCurr ) %>% as.data.frame
  
  # get dfCell for each outcome
  ldfCell <- list()
  for( scOutcomeCurr in unique(dfKnol2$scOutcome) ){
    dfKnolCurr <- dfKnol2 %>% filter( scOutcome==scOutcomeCurr ) %>% as.data.frame
    ldfCell[[scOutcomeCurr]] <- fnGetCellKnolCountsTable( dfKnolCurr )
  }
  
  # rbind the list of dfCells
  dfCell <- NULL
  for( scOutcomeCurr in names(ldfCell)) dfCell <- fnRbindCell( dfCell, ldfCell[[scOutcomeCurr]], nofRowGap=1 )
  
  dfCell
}



# add basic styling to an Excel workbook
fnStyleWorkbook <- function( wb )
{
  # set font and font size
  for( sSheet in wb |> wb_get_sheet_names() ){
    vDim <- dim(wb |> wb_to_df(sheet=sSheet))
    wbDims <- wb_dims(rows = seq_len(vDim[1]), cols = seq_len(vDim[2]))
    wb$add_font( sheet=sSheet, dims = wbDims, name = "Calibri", size = 11)
  }
  # make header bold
  for( sSheet in wb |> wb_get_sheet_names() ){
    vDim <- dim(wb |> wb_to_df(sheet=sSheet))
    wbDims <- wb_dims(rows = 1, cols = seq_len(vDim[2]))
    wb$add_font( sheet=sSheet, dims=wbDims, bold = TRUE, name = "Calibri" )
  }
  # set column widths
  for( sSheet in wb |> wb_get_sheet_names() ){
    vix <- seq_len(nofCol <- dim(wb |> wb_to_df(sheet=sSheet))[2])
    wb$set_col_widths( sheet=sSheet, cols=vix, width="auto")
  }
  
  wb
}




#### MMMM #####################################################

suppressWarnings(library(ggplot2))
suppressWarnings(library(tidyverse))

suppressWarnings(library(gridExtra)) # for grid.arrange()

suppressWarnings(library(patchwork)) # for plot_layout()

#suppressWarnings( library(writexl) )
suppressWarnings( library(openxlsx2) ) # for writing xlsx files




sDirProject <- "Z:/Projects/Biobank Work Study S00101/Desmond/BmiSesHealth/BmiSepHealth"
sDirData <- file.path( sDirProject, "auxiliary")
sDirCode <- file.path( sDirProject, "code")

bCmdLine <- !interactive()
if( bCmdLine ) {
  vsArg <- commandArgs(TRUE)
  vsArgFull <- commandArgs(FALSE)
  
  options(width=150)
  
  options( warn=2)
  options( error=NULL) # error can't be set to recover when run from cmd line
  
} else {
  options(width=150)
  cat("WARNING: INPUTS ARE HARD CODED !!!!!!!!!\n", file=stderr() )
  
  sWD <- file.path(sDirProject,"analyses")
  setwd(sWD)
  if( getwd() != sWD ) stop("Couldn't change working directory")
  
  vsArg <- c(
    "All/implicated/survival/adjusted"
  )
}
source(file.path(sDirCode,"utilityFunctions.R"))



fnRep("program arguments =", vsArg); 

# read arguments
aa <- 0
sDirRegressionRoot <- vsArg[ aa <- aa + 1 ]



scStratum <- "adiSep"


sFileMapShortLong <- file.path( sDirData, "mapShortLong.csv")
fnRep("read mapping from file -", sFileMapShortLong)
dfMapShortLong <- read.csv( sFileMapShortLong )




#### create list of regression objects ####################################################

sFileRegression <- "lRegression.rds"
sDirOutput <- "."


fnRep("read all regression objects from file") # 15 mins
llRegression <- fnReadListOfRegressionObjectsFromFile( sDirRegressionRoot )
date()



fnRep("calc stats on follow up time")
# should have been added to dfGlance rather than calculated post hoc
ldfFollowUpStat <- lapply( llRegression, 
                  function(x) {
                    dfSS <- fnSS( x$dfRegressionData |> select(starts_with("iDaysTo_earliestDiag_"))/365.25, 
                                  vsFn=c('min','max','mean','sd'), bColVariableId=T)
                    dfSS$outcome <- x$scOutcome
                    dfSS$sep <- x$scSep
                    dfSS$adiposity <- x$scAdiposityLevel
                    dfSS <- dfSS |> select( outcome,adiposity,sep, everything())
                    dfSS
                  })
date()
dfFollowUpStat <- do.call( rbind, ldfFollowUpStat)
rownames(dfFollowUpStat) <- NULL
dfFollowUpStat$variableId <- NULL
dfFollowUpStat |> arrange( mean ) %>% filter(mean %in% range(mean))

# another way - faster
ldfFollowUpStat2 <- lapply( llRegression, 
                           function(x) {
                             dfSS <- fnSS( unclass(x$lFit$y[,1,drop=T])/365.25, 
                                           vsFn=c('mean','median'), bColVariableId=T)
                             dfSS$outcome <- x$scOutcome
                             dfSS$sep <- x$scSep
                             dfSS$adiposity <- x$scAdiposityLevel
                             dfSS <- dfSS |> select( outcome,adiposity,sep, everything())
                             dfSS
                           })
date()
dfFollowUpStat2 <- do.call( rbind, ldfFollowUpStat2)
rownames(dfFollowUpStat2) <- NULL
dfFollowUpStat2$variableId <- NULL
dfFollowUpStat2 %>% filter(mean %in% range(mean)) |> arrange( mean )
dfFollowUpStat2 %>% filter(median %in% range(median)) |> arrange( median )


# another way - faster
ldfFollowUpStat3 <- lapply( llRegression, 
                            function(x) {
                              dfSS <- fnSS( unclass(x$lFit$y)[,"status",drop=T], 
                                            vsFn=c('sum','mean'), bColVariableId=T)
                              dfSS$outcome <- x$scOutcome
                              dfSS$sep <- x$scSep
                              dfSS$adiposity <- x$scAdiposityLevel
                              dfSS <- dfSS |> select( outcome,adiposity,sep, everything())
                              dfSS
                            })
date()
dfFollowUpStat3 <- do.call( rbind, ldfFollowUpStat3)
rownames(dfFollowUpStat3) <- NULL
dfFollowUpStat3$variableId <- NULL
dfFollowUpStat3 %>% filter(mean %in% range(mean)) |> arrange( mean )
dfFollowUpStat3 %>% filter(sum %in% range(sum)) |> arrange( sum )



#### collate dfGlance ######################################

fnRep("collate dfGlance")
ldfGlance <- fnExtractDataFrameListFromRegressionList( llRegression, "dfGlance" )

# convert into dataframe
dfGlance <- do.call( rbind, ldfGlance)

# map to human readable
dfGlance$shOutcome <- fnMapShortToLong( dfMapShortLong, dfGlance$scOutcome )
dfGlance$shSep <- fnMapShortToLong( dfMapShortLong, dfGlance$scSep )
dfGlance$shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, dfGlance$scAdiposityLevel )

# calc events per df
dfGlance$eventsPerDf <- with( dfGlance, nevent / df )

dfGlance <- dfGlance %>% select( shOutcome, shSep, shAdiposityLevel, n, nevent, nobs, df, survivalPersonYears, eventsPerDf, concordance, std.error.concordance, everything() )
if( all(with( dfGlance, nevent==nobs )) ) dfGlance[["nobs"]] <- NULL
rownames(dfGlance) <- NULL
for(scDrop in c( "regressand", "formula") ) dfGlance[[scDrop]] <- NULL
fnStr(dfGlance)
# report max/mins
dfGlance %>% filter( n %in% range(n))
dfGlance %>% filter( nevent %in% range(nevent))
dfGlance %>% filter( df %in% range(df))
dfGlance %>% filter( eventsPerDf %in% range(eventsPerDf))
dfGlance %>% filter( survivalPersonYears  %in% range(survivalPersonYears))

# report min/max
for( sCol in c("n","nevent","df","eventsPerDf","survivalPersonYears")) cat( sCol, paste(range(dfGlance[[sCol]]), collapse=" to "), "\n" )




#### collate dfTidy ######################################

fnRep("add adiLevelCoarse cols to all dfTidy s")
llRegression <- lapply(llRegression, function(lRegression){
  #lRegression <- llRegression[[1]]
  
  msParse <- fnParseStringVector(lRegression$dfTidy$contrast, " ")
  #if(ncol(msParse)!=2) stop("bad contrast")
  
  # create a coarsened version of adiposity level
  vsLevel <- levels(lRegression$dfRegressionData[[lRegression$scAdiposityLevel]])
  if( length(vsLevel)<2 ) stop("following code doesn't make sense if <2 levels")
  names(vsLevel) <- rep("mid",length(vsLevel))
  names(vsLevel)[1] <- "first"
  names(vsLevel)[length(vsLevel)] <- "last"
  
  vsAdiposity <- msParse[,1]
  vsAdiposityCoarse <- rep(NA,length(vsAdiposity))
  for( ii in seq_along(vsLevel)) vsAdiposityCoarse[ vsAdiposity %in% vsLevel[ii] ] <- names(vsLevel)[ii]
  fnTable(vsAdiposityCoarse)
  
  lRegression$dfTidy$adiLevelCoarse <- vsAdiposityCoarse
  vbx <- lRegression$dfTidy$regressor %in% scStratum
  lRegression$dfTidy$adiLevelCoarse[!vbx] <- NA
  
  lRegression
})

fnRep("add sepLevel and sepLevelCoarse cols to all dfTidy s")
llRegression <- lapply(llRegression, function(lRegression){
  #lRegression <- llRegression[[1]]
  
  msParse <- fnParseStringVector(lRegression$dfTidy$contrast, " ")
  #if(ncol(msParse)!=2) stop("bad contrast")
  
  # create a coarsened version of sep level
  vsLevel <- levels(lRegression$dfRegressionData[[lRegression$scSep]])
  if( length(vsLevel)<2 ) stop("following code doesn't make sense if <2 levels")
  names(vsLevel) <- rep("mid",length(vsLevel))
  names(vsLevel)[1] <- "first"
  names(vsLevel)[length(vsLevel)] <- "last"
  
  vsSep <- msParse[,2]
  vsSepCoarse <- rep(NA,length(vsSep))
  for( ii in seq_along(vsLevel)) vsSepCoarse[ vsSep %in% vsLevel[ii] ] <- names(vsLevel)[ii]
  fnTable(vsSepCoarse)
  
  lRegression$dfTidy$sepLevel <- vsSep
  lRegression$dfTidy$sepLevelCoarse <- vsSepCoarse
  vbx <- lRegression$dfTidy$regressor %in% scStratum
  lRegression$dfTidy$sepLevel[!vbx] <- NA
  lRegression$dfTidy$sepLevelCoarse[!vbx] <- NA
  
  lRegression
})

fnRep("collate dfTidy")
ldfTidy <- fnExtractDataFrameListFromRegressionList( llRegression, "dfTidy" )

# convert into dataframe
dfTidy <- do.call( rbind, ldfTidy)

# map to human readable
dfTidy$shOutcome <- fnMapShortToLong( dfMapShortLong, dfTidy$scOutcome )
dfTidy$shSep <- fnMapShortToLong( dfMapShortLong, dfTidy$scSep )
dfTidy$shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, dfTidy$scAdiposityLevel )

dfTidy <- dfTidy %>% select( shOutcome, shSep, shAdiposityLevel, term, regressor, contrast, HR, HR_CI_lo, HR_CI_hi, everything() )
rownames(dfTidy) <- NULL
for(scDrop in c( "regressand", "formula") ) dfTidy[[scDrop]] <- NULL



#### collate dfStatsMarginalHR ######################################

fnRep("collate dfStatsMarginalHR")
ldfStatsMarginalHR <- fnExtractDataFrameListFromRegressionList( llRegression, "dfStatsMarginalHR" )
# convert into dataframe
dfStatsMarginalHR <- do.call( rbind, ldfStatsMarginalHR)

# map to human readable
dfStatsMarginalHR$shOutcome <- fnMapShortToLong( dfMapShortLong, dfStatsMarginalHR$scOutcome )
dfStatsMarginalHR$shSep <- fnMapShortToLong( dfMapShortLong, dfStatsMarginalHR$scSep )
dfStatsMarginalHR$shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, dfStatsMarginalHR$scAdiposityLevel )

dfStatsMarginalHR <- dfStatsMarginalHR %>% select( shOutcome, shSep, shAdiposityLevel, everything() )
rownames(dfStatsMarginalHR) <- NULL

fnStr(dfStatsMarginalHR)



#### collate dfStatsComponentsAdd ######################################

fnRep("collate dfStatsComponentsAdd")
ldfModelComponentAdd <- fnExtractDataFrameListFromRegressionList( llRegression, "dfStatsComponentsAdd" )
# convert into dataframe
dfModelComponentAdd <- do.call( rbind, ldfModelComponentAdd)

# map to human readable
dfModelComponentAdd$shOutcome <- fnMapShortToLong( dfMapShortLong, dfModelComponentAdd$scOutcome )
dfModelComponentAdd$shSep <- fnMapShortToLong( dfMapShortLong, dfModelComponentAdd$scSep )
dfModelComponentAdd$shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, dfModelComponentAdd$scAdiposityLevel )

dfModelComponentAdd <- dfModelComponentAdd %>% select( shOutcome, shSep, shAdiposityLevel, everything() )
rownames(dfModelComponentAdd) <- NULL

fnStr(dfModelComponentAdd)




#### collate dfStatsComponentsMul ######################################

fnRep("collate dfStatsComponentsMul")
ldfModelComponentMul <- fnExtractDataFrameListFromRegressionList( llRegression, "dfStatsComponentsMul" )
# convert into dataframe
dfModelComponentMul <- do.call( rbind, ldfModelComponentMul)

# map to human readable
dfModelComponentMul$shOutcome <- fnMapShortToLong( dfMapShortLong, dfModelComponentMul$scOutcome )
dfModelComponentMul$shSep <- fnMapShortToLong( dfMapShortLong, dfModelComponentMul$scSep )
dfModelComponentMul$shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, dfModelComponentMul$scAdiposityLevel )

dfModelComponentMul <- dfModelComponentMul %>% select( shOutcome, shSep, shAdiposityLevel, everything() )
rownames(dfModelComponentMul) <- NULL

fnStr(dfModelComponentMul)



#### collate dfCountAdiSepStratumEvent ######################################

fnRep("add adiLevelCoarse cols to all dfCountAdiSepStratumEvent s")
llRegression <- lapply(llRegression, function(lRegression){
  #lRegression <- llRegression[[1]]
  
  # create a coarsened version of adiposity level
  vsLevel <- lRegression$vsLevel_AdiposityLevel
  if( length(vsLevel)<2 ) stop("following code doesn't make sense if <2 levels")
  names(vsLevel) <- rep("mid",length(vsLevel))
  names(vsLevel)[1] <- "first"
  names(vsLevel)[length(vsLevel)] <- "last"
  
  lRegression$dfCountAdiSepStratumEvent$adiLevelCoarse <- NA
  for( ii in seq_along(vsLevel)) {
    lRegression$dfCountAdiSepStratumEvent$adiLevelCoarse[ 
      lRegression$dfCountAdiSepStratumEvent$adiLevel %in% vsLevel[ii] ] <- names(vsLevel)[ii]
  }

  lRegression
})

fnRep("add sepLevel and sepLevelCoarse cols to all dfCountAdiSepStratumEvent s")
llRegression <- lapply(llRegression, function(lRegression){
  #lRegression <- llRegression[[1]]

  # create a coarsened version of sep level
  vsLevel <- levels(lRegression$dfRegressionData[[lRegression$scSep]])
  if( length(vsLevel)<2 ) stop("following code doesn't make sense if <2 levels")
  names(vsLevel) <- rep("mid",length(vsLevel))
  names(vsLevel)[1] <- "first"
  names(vsLevel)[length(vsLevel)] <- "last"

  lRegression$dfCountAdiSepStratumEvent$sepLevelCoarse <- NA
  for( ii in seq_along(vsLevel)) {
    lRegression$dfCountAdiSepStratumEvent$sepLevelCoarse[ 
      lRegression$dfCountAdiSepStratumEvent$sepLevel %in% vsLevel[ii] ] <- names(vsLevel)[ii]
  }

  lRegression
})

fnRep("collate dfCountAdiSepStratumEvent")
ldfCountAdiSepStratumEvent <- fnExtractDataFrameListFromRegressionList( llRegression, "dfCountAdiSepStratumEvent" )
ldfCountAdiSepStratumEvent <- lapply( ldfCountAdiSepStratumEvent, ungroup ) #XXXX shouldn't be grouped

# convert into dataframe
ldfCountAdiSepStratumEvent <- lapply( ldfCountAdiSepStratumEvent, fnFactorToChar )
dfCountAdiSepStratumEvent <- do.call( rbind, ldfCountAdiSepStratumEvent)

# map to human readable
dfCountAdiSepStratumEvent$shOutcome <- fnMapShortToLong( dfMapShortLong, dfCountAdiSepStratumEvent$scOutcome )
dfCountAdiSepStratumEvent$shSep <- fnMapShortToLong( dfMapShortLong, dfCountAdiSepStratumEvent$scSep )
dfCountAdiSepStratumEvent$shAdiposityLevel <- fnMapShortToLong( dfMapShortLong, dfCountAdiSepStratumEvent$scAdiposityLevel )

dfCountAdiSepStratumEvent <- dfCountAdiSepStratumEvent %>% select( shOutcome, shSep, shAdiposityLevel, everything() )
rownames(dfCountAdiSepStratumEvent) <- NULL

fnStr(dfCountAdiSepStratumEvent)




#### collate dfKnol ######################################

fnRep("collate dfKnol")

vscId <- c( "shOutcome","shAdiposityLevel","shSep", "scOutcome","scAdiposityLevel","scSep" )

dfTmp <- dfTidy

# calc sep extremes
dfTmp$sep <- NA
dfTmp$sep[ dfTmp$sepLevelCoarse %in% "first" ] <- "high_SEP"
dfTmp$sep[ dfTmp$sepLevelCoarse %in% "last" ] <- "low_SEP"
fnTable(dfTmp$sep)

# calc adiposity extremes
dfTmp$adiposity <- NA
dfTmp$adiposity[ dfTmp$adiLevelCoarse %in% "first" ] <- "normal"
dfTmp$adiposity[ dfTmp$adiLevelCoarse %in% "last" ] <- "obese"
fnTable(dfTmp$adiposity)

dfTmp <- dfTmp %>% filter( !is.na(sep) & !is.na(adiposity) )
dfTmp$extreme <- with( dfTmp, paste( adiposity,sep,sep="-"))

vscValueFrom <- c("HR","HR_CI_lo","HR_CI_hi")
ldfKnolStratumHR <- list()
for( scValueFrom in vscValueFrom ){
  ldfKnolStratumHR[[scValueFrom]] <- dfTmp %>% pivot_wider( id_cols=all_of(vscId), 
                                                            names_from=extreme, 
                                                            names_prefix=paste0(scValueFrom,"."), 
                                                            values_from=!!sym(scValueFrom) )
}
# pivot wider
# do.call() did not work
dfKnolStratumHR <- ldfKnolStratumHR[[1]]
for( sLabel in names(ldfKnolStratumHR)[-1] ) dfKnolStratumHR <- left_join( dfKnolStratumHR, ldfKnolStratumHR[[sLabel]] )
# prefix results cols
vscNotId <- setdiff( colnames(dfKnolStratumHR), vscId )
vsRename <- vscNotId
names(vsRename) <- paste0("stratum_",vsRename)
dfKnolStratumHR <- dfKnolStratumHR %>% rename(all_of(vsRename))
fnStr(dfKnolStratumHR)




# counts per stratum

scEvent <-"iEvent"
# create a string version of event column
scPersonType <- "personType"
dfCountAdiSepStratumEvent[[scPersonType]] <- NA
vbx <- fnNaToFalse( dfCountAdiSepStratumEvent[[scEvent]] == 0 )
dfCountAdiSepStratumEvent[vbx,scPersonType] <- "una"
vbx <- fnNaToFalse( dfCountAdiSepStratumEvent[[scEvent]] == 1 )
dfCountAdiSepStratumEvent[vbx,scPersonType] <- "aff"
fnTable(dfCountAdiSepStratumEvent[[scPersonType]])

vscIdCount <- colnames(dfCountAdiSepStratumEvent)
vscIdCount <- vscIdCount[ ! vscIdCount %in% c("iEvent","n","personType")]
dfCountAdiSepStratumEventWide <- dfCountAdiSepStratumEvent %>% 
  pivot_wider( id_cols=c( !!!syms(vscIdCount) ),
               values_from=n, 
               names_from=!!sym(scPersonType), names_prefix="n_" )

dfTmp <- dfCountAdiSepStratumEventWide

# calc sep extremes
dfTmp$sep <- NA
dfTmp$sep[ dfTmp$sepLevelCoarse %in% "first" ] <- "high_SEP"
dfTmp$sep[ dfTmp$sepLevelCoarse %in% "last" ] <- "low_SEP"
fnTable(dfTmp$sep)

# calc adiposity extremes
dfTmp$adiposity <- NA
dfTmp$adiposity[ dfTmp$adiLevelCoarse %in% "first" ] <- "normal"
dfTmp$adiposity[ dfTmp$adiLevelCoarse %in% "last" ] <- "obese"
fnTable(dfTmp$adiposity)

dfTmp <- dfTmp %>% filter( !is.na(sep) & !is.na(adiposity) )

dfTmp <- dfTmp %>% arrange( !!!syms(vscId), adiLevelCoarse, sepLevelCoarse )

dfTmp$extreme <- with( dfTmp, paste( adiposity,sep,sep="-"))
# pivot wider
vscValueFrom <- c("n_aff","n_una")
ldfStratumCount <- list()
for( scValueFrom in vscValueFrom ){
  ldfStratumCount[[scValueFrom]] <- dfTmp %>% pivot_wider( id_cols=all_of(vscId), 
                                                      names_from=extreme,
                                                      names_prefix=paste0(scValueFrom,"."), 
                                                      values_from=!!sym(scValueFrom) )
}
# cbind
dfStratumCount <- ldfStratumCount[[1]]
for( sLabel in names(ldfStratumCount)[-1] ) dfStratumCount <- left_join( dfStratumCount, ldfStratumCount[[sLabel]] )
fnStr(dfStratumCount)
# prefix results cols
vscNotId <- setdiff( colnames(dfStratumCount), vscId )
vsRename <- vscNotId
names(vsRename) <- paste0("stratum_",vsRename)
dfStratumCount <- dfStratumCount %>% rename(all_of(vsRename))
fnStr(dfStratumCount)




# muultiplicative model
dfTmp <- dfModelComponentMul
# add in marginal effects for the at risk stratum, i.e.
# obese.2 is the HR for obesity in the low SEP stratum
# sep.2 is the HR for low SEP in the obese stratum
dfTmp <- rbind( dfTmp, 
       dfStatsMarginalHR %>% filter( component %in% c("obese.2","sep.2"))) %>% 
  arrange(scOutcome,scAdiposityLevel,scSep,component)
# drop rows relating to reference strata
dfTmp <- dfTmp %>% filter( component != "reference" )
# rename some cols
vsRename <- c(HR="sample.mean",HR_CI_lo="sample.CI95_lo",HR_CI_hi="sample.CI95_hi")
dfTmp <- dfTmp %>% rename( all_of(vsRename))
# create revalued copy of component col 
vsRevalue <- c( RERI="interaction",obese="obese",ref="reference",low_SEP="sep")
vsRevalue <- c( vsRevalue, obese.atRisk="obese.2", sep.atRisk="sep.2" )
dfTmp$component2 <- NA
for( ii in seq_along(vsRevalue) ){
  dfTmp$component2[dfTmp$component==vsRevalue[ii]] <- names(vsRevalue[ii])
}
# pivot wider
vscValueFrom <- names(vsRename)
ldfKnolMul <- list()
for( scValueFrom in vscValueFrom ){
  ldfKnolMul[[scValueFrom]] <- dfTmp %>% pivot_wider( id_cols=all_of(vscId), 
                                                      names_from=component2, 
                                                      names_prefix=paste0(scValueFrom,"."), 
                                                      values_from=!!sym(scValueFrom) )
}
# cbind
dfKnolMul <- ldfKnolMul[[1]]
for( sLabel in names(ldfKnolMul)[-1] ) dfKnolMul <- left_join( dfKnolMul, ldfKnolMul[[sLabel]] )
fnStr(dfKnolMul)
# prefix results cols
vscNotId <- setdiff( colnames(dfKnolMul), vscId )
vsRename <- vscNotId
names(vsRename) <- paste0("mult_",vsRename)
dfKnolMul <- dfKnolMul %>% rename(all_of(vsRename))
fnStr(dfKnolMul)





dfTmp <- dfModelComponentAdd
# drop rows relating to reference strata
dfTmp <- dfTmp %>% filter( component != "reference" )
# rename some cols
vsRename <- c(HR="sample.mean",HR_CI_lo="sample.CI95_lo",HR_CI_hi="sample.CI95_hi")
dfTmp <- dfTmp %>% rename( all_of(vsRename))
# create revalued copy of component col 
vsRevalue <- c( RERI="interaction",obese="obese",ref="reference",low_SEP="sep")
dfTmp$component2 <- NA
for( ii in seq_along(vsRevalue) ){
  dfTmp$component2[dfTmp$component==vsRevalue[ii]] <- names(vsRevalue[ii])
}
# pivot wider
vscValueFrom <- names(vsRename)
ldfKnolAdd <- list()
for( scValueFrom in vscValueFrom ){
  ldfKnolAdd[[scValueFrom]] <- dfTmp %>% pivot_wider( id_cols=all_of(vscId), 
                                                      names_from=component2, 
                                                      names_prefix=paste0(scValueFrom,"."), 
                                                      values_from=!!sym(scValueFrom) )
}
# cbind
dfKnolAdd <- ldfKnolAdd[[1]]
for( sLabel in names(ldfKnolAdd)[-1] ) dfKnolAdd <- left_join( dfKnolAdd, ldfKnolAdd[[sLabel]] )
fnStr(dfKnolAdd)
# prefix results cols
vscNotId <- setdiff( colnames(dfKnolAdd), vscId )
vsRename <- vscNotId
names(vsRename) <- paste0("add_",vsRename)
dfKnolAdd <- dfKnolAdd %>% rename(all_of(vsRename))
str(dfKnolAdd)



# Knol dfGlance
vscValueFrom <- c("n","nevent","survivalPersonYears","concordance","df","eventsPerDf")
dfKnolGlance <- dfGlance %>% select( all_of( c(vscId, vscValueFrom ) ))
fnStr(dfKnolGlance)


# construct complete dfKnol
dfKnol <- left_join( dfKnolGlance, dfStratumCount )
dfKnol <- left_join( dfKnol, dfKnolStratumHR )
dfKnol <- left_join( dfKnol, dfKnolAdd )
dfKnol <- left_join( dfKnol, dfKnolMul )
#dfKnol <- dfKnol %>% select( -c(scOutcome,scAdiposityLevel,scSep))
fnStr(dfKnol)




#### get dfPropHazTest ########################################

sFilePropHazTest <- "dfPropHazTest.csv"
sPathPropHazTest <- file.path( sDirRegressionRoot, sFilePropHazTest )
dfPropHazTest <- NULL
if( file.exists(sPathPropHazTest)){
  fnRep("read dfPropHazTest info from file -", sPathPropHazTest )
  dfPropHazTest <- read.csv( file=sPathPropHazTest, header=T )
}



#### get dfStrobe ########################################

sFileStrobe <- "dfStrobe.csv"
sPathStrobe <- file.path( sDirRegressionRoot, sFileStrobe )
dfStrobe <- NULL
if( file.exists(sPathStrobe)){
  fnRep("read dfStrobe info from file -", sPathStrobe )
  dfStrobe <- read.csv( file=sPathStrobe, header=T )
}




#### write survival analyses results to file ############################################


# had a problem with p-value columns of the generated spreadsheets being extremely wide eg 100+ units
# this option limits the width of columns
options( "openxlsx2.maxWidth" = 50 )

# overwrite american default
options("openxlsx2.dateFormat" = "dd/mm/yyyy")



# collate data
lDataSheet <- list( summary=dfKnol,
                    glance=dfGlance, tidy=dfTidy, 
                    Additive_Model=dfModelComponentAdd, 
                    Multiplicative_Model=dfModelComponentMul )

if(!is.null(dfPropHazTest)) lDataSheet[["propHazTest"]] <- dfPropHazTest

if(!is.null(dfStrobe)) lDataSheet[["strobe"]] <- dfStrobe

sFileSurvivalAnalyses <- "survivalAnalyses.xlsx"
sPathSurvivalAnalyses <- file.path( sDirOutput, sFileSurvivalAnalyses)
#fnRep("write collated to file -", sPathSurvivalAnalyses )
#write_xlsx( x=lDataSheet, path=sPathSurvivalAnalyses )

# create workbook with collated data
wb <- wb_workbook()
for( sName in names(lDataSheet) ) wb <- wb$add_worksheet( sName )$add_data( x=lDataSheet[[sName]] )
# report
#for( sSheet in wb |> wb_get_sheet_names() ) wb |> wb_to_df(sheet = sSheet) |> str()

# basic styling for workbook
wb <- fnStyleWorkbook( wb )
  
# replace the existing file
fnRep("write collated to file -", sPathSurvivalAnalyses )
wb$save( sPathSurvivalAnalyses )




sComponent <- "sep"
sComponent <- "obese"
sComponent <- "interaction"
dfModelComponentAdd %>% filter( component==sComponent) %>% 
  summarise( .by=scOutcome, n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt0=mean(sample.CI95_hi<0), propGt0=mean(sample.CI95_lo>0))
dfModelComponentAdd %>% filter( component==sComponent) %>% 
  summarise( .by=scSep, n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt0=mean(sample.CI95_hi<0), propGt0=mean(sample.CI95_lo>0))
dfModelComponentAdd %>% filter( component==sComponent) %>% 
  summarise( .by=scAdiposityLevel, n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt0=mean(sample.CI95_hi<0), propGt0=mean(sample.CI95_lo>0))
dfModelComponentAdd %>% filter( component==sComponent) %>% 
  summarise( .by=c(scSep,scAdiposityLevel), n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt0=mean(sample.CI95_hi<0), propGt0=mean(sample.CI95_lo>0))

#dfModelComponentAdd %>% filter( scOutcome=="earliestDiag_Pancreatitis")

sComponent <- "obese"
sComponent <- "sep"
sComponent <- "interaction"
dfStatModelComponentMulByOutcome <- 
  dfModelComponentMul %>% filter( component==sComponent) %>% 
  summarise( .by=scOutcome, n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt1=mean(sample.CI95_hi<1), propGt1=mean(sample.CI95_lo>1))
dfStatModelComponentMulBySep <- 
  dfModelComponentMul %>% filter( component==sComponent) %>% 
  summarise( .by=scSep, n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt1=mean(sample.CI95_hi<1), propGt1=mean(sample.CI95_lo>1))
dfStatModelComponentMulByAdi <- 
  dfModelComponentMul %>% filter( component==sComponent) %>% 
  summarise( .by=scAdiposityLevel, n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt1=mean(sample.CI95_hi<1), propGt1=mean(sample.CI95_lo>1))
dfStatModelComponentMulBySepAdi <- 
  dfModelComponentMul %>% filter( component==sComponent) %>% 
  summarise( .by=c(scSep,scAdiposityLevel), n=n(), mean=mean(sample.mean), min=min(sample.mean), max=max(sample.mean), 
             propLt1=mean(sample.CI95_hi<1), propGt1=mean(sample.CI95_lo>1))
dfStatModelComponentMulByOutcome %>% arrange( mean)
dfStatModelComponentMulBySep %>% arrange( mean)
dfStatModelComponentMulByAdi %>% arrange( mean)




#### write Knol effects table to spreadsheet file ############################################

vscuSep <- unique(dfKnol$scSep)
vscuAdiposity <- unique(dfKnol$scAdiposityLevel)
lmsText <- list()
for( scAdiposityLevelCurr in vscuAdiposity ) for( scSepCurr in vscuSep ){
  
  # create header
  dfCell <- NULL
  dfCell <- rbind( dfCell, data.frame( row=1, col=1, text="Effects"))
  dfCell <- rbind( dfCell, data.frame( row=3, col=1, text=paste("Adiposity assessed by")))
  dfCell <- rbind( dfCell, data.frame( row=3, col=2, text=paste(scAdiposityLevelCurr)))
  dfCell <- rbind( dfCell, data.frame( row=4, col=1, text=paste("SEP assessed by")))
  dfCell <- rbind( dfCell, data.frame( row=4, col=2, text=paste(scSepCurr)))
  
  # add effects
  dfCell <- fnRbindCell( dfCell, 
                         fnGetCellKnolEffectsByAdiSep( dfKnol, scAdiposityLevelCurr, scSepCurr ), 
                         nofRowGap=1 )
  
  # create text matrix
  msText <- matrix( NA, nrow=max(dfCell$row), ncol=max(dfCell$col) )
  for( ii in seq_len(nrow(dfCell))) msText[ dfCell$row[ii], dfCell$col[ii] ] <- dfCell$text[ii]
  msText[is.na(msText)] <- "" # needed to get nice output file
  
  # collate
  sAnalysis <- paste( scAdiposityLevelCurr, scSepCurr )
  lmsText[[sAnalysis]] <- msText
}

ldfText <- lapply( lmsText, as.data.frame)
fnStr(ldfText)

sFileKnolEffects <- "knolEffects.xlsx"
sPathKnolEffects <- file.path( sDirOutput, sFileKnolEffects)
#fnRep("write dfTidy to file -", sPathKnolEffects )
#write_xlsx( x=ldfText, file=sPathKnolEffects, col_names=F )

# create workbook with collated data
wb <- wb_workbook()
for( sName in names(ldfText) ) wb <- wb$add_worksheet( sName )$add_data( x=ldfText[[sName]] )
# report
#for( sSheet in wb |> wb_get_sheet_names() ) wb |> wb_to_df(sheet = sSheet) |> str()

# basic styling for workbook
wb <- fnStyleWorkbook( wb )

# TABLE 2
fnRep("write knol effects table to file -", sPathKnolEffects )
wb$save( sPathKnolEffects )





if(F){
  fnRep( "report Knol style table results for a given adiposity-SEP combo")
  scAdiposityLevelCurr <- "bmi_level"
  scSepCurr <- "fTdiQuartile"
  dfCell <- fnGetCellKnolEffectsByAdiSep( dfKnol, scAdiposityLevelCurr, scSepCurr )
  # create text matrix
  msText <- matrix( NA, nrow=max(dfCell$row), ncol=max(dfCell$col) )
  for( ii in seq_len(nrow(dfCell))) msText[ dfCell$row[ii], dfCell$col[ii] ] <- dfCell$text[ii]
  fnStr(msText)
  
  sFileCsvKnol <- paste0( paste( "knolEffects",scAdiposityLevelCurr,scSepCurr,sep="."), ".csv")
  sPathCsvKnol <- file.path( sDirOutput, sFileCsvKnol )
  fnRep( "write Knol style results table to file -",sPathCsvKnol )
  write.csv( msText, file=sPathCsvKnol, row.names=F, na='' )
}
if(F){
  fnRep( "report Knol style table results for a given adiposity-SEP combo")
  scAdiposityLevelCurr <- "bmi_level"
  scSepCurr <- "fTdiQuartile"
  vscuOutcome <- unique(dfKnol$scOutcome)
  lvsCsvKnol <- list()
  for( scOutcomeCurr in vscuOutcome ){
    fnStr(scOutcomeCurr)
    dfKnolCurr <- dfKnol %>% filter( scOutcome==scOutcomeCurr & scAdiposityLevel==scAdiposityLevelCurr & scSep==scSepCurr ) %>% as.data.frame
    vsCsvKnol <- fnGenerateCsvKnol( dfKnolCurr )
    vsCsvKnol <- c(vsCsvKnol,"\n")
    lvsCsvKnol[[scOutcomeCurr]] <- vsCsvKnol
  }
  vsCsvKnol <- do.call( c, lvsCsvKnol )
  
  sFileCsvKnol <- "knol.csv"
  sPathCsvKnol <- file.path( sDirOutput, sFileCsvKnol )
  fnRep( "write Knol style results table to file -",sPathCsvKnol )
  writeLines( vsCsvKnol, con=sPathCsvKnol )
}




#### write Knol counts table to spreadsheet file ############################################

vscuSep <- unique(dfKnol$scSep)
vscuAdiposity <- unique(dfKnol$scAdiposityLevel)
lmsText <- list()
for( scAdiposityLevelCurr in vscuAdiposity ) for( scSepCurr in vscuSep ){
  
  # create header
  dfCell <- NULL
  dfCell <- rbind( dfCell, data.frame( row=1, col=1, text="Counts"))
  dfCell <- rbind( dfCell, data.frame( row=3, col=1, text=paste("Adiposity assessed by")))
  dfCell <- rbind( dfCell, data.frame( row=3, col=2, text=paste(scAdiposityLevelCurr)))
  dfCell <- rbind( dfCell, data.frame( row=4, col=1, text=paste("SEP assessed by")))
  dfCell <- rbind( dfCell, data.frame( row=4, col=2, text=paste(scSepCurr)))
  
  # add effects
  dfCell <- fnRbindCell( dfCell, 
                         fnGetCellKnolCountsByAdiSep( dfKnol, scAdiposityLevelCurr, scSepCurr ), 
                         nofRowGap=1 )
  
  # create text matrix
  msText <- matrix( NA, nrow=max(dfCell$row), ncol=max(dfCell$col) )
  for( ii in seq_len(nrow(dfCell))) msText[ dfCell$row[ii], dfCell$col[ii] ] <- dfCell$text[ii]
  msText[is.na(msText)] <- "" # needed to get nice output file
  # collate
  sAnalysis <- paste( scAdiposityLevelCurr, scSepCurr )
  lmsText[[sAnalysis]] <- msText
}

ldfText <- lapply( lmsText, as.data.frame)
fnStr(ldfText)

sFileKnolCounts <- "knolCounts.xlsx"
sPathKnolCounts <- file.path( sDirOutput, sFileKnolCounts)
#fnRep("write dfTidy to file -", sPathKnolCounts )
#write_xlsx( x=ldfText, path=sPathKnolCounts, col_names=F )

# create workbook with collated data
wb <- wb_workbook()
for( sName in names(ldfText) ) wb <- wb$add_worksheet( sName )$add_data( x=ldfText[[sName]] )
# report
#for( sSheet in wb |> wb_get_sheet_names() ) wb |> wb_to_df(sheet = sSheet) |> str()

# basic styling for workbook
wb <- fnStyleWorkbook( wb )

fnRep("write knol effects table to file -", sPathKnolCounts )
wb$save( sPathKnolCounts )



fnRep("completed successfully")
