#!/usr/bin/env Rscript

rm(list=ls())

# set how warnings are handled
myOption_warn <- 1 # +ve promotes warnings to errors
options( warn=myOption_warn )

# set how errors are handled
myOption_error <- recover
myOption_error <- NULL
options( error=myOption_error)

options(stringsAsFactors = FALSE) # hurray!!!




#### MMMM #####################################################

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
    "../auxiliary/Conditions.csv"
  )
}
source(file.path(sDirCode,"utilityFunctions.R"))




fnRep("read source dataset" )
sFilePheno <- "dfPheno.rds"
sPathPheno <- file.path(".",sFilePheno)
fnRep("read dfPheno from file -", sPathPheno )
dfPheno <- readRDS( file=sPathPheno )



fnRep("create sex specific datasets")
scSex <- "sex_f31_0_0"
vsuSex <- unique(dfPheno[[scSex]])
for( sSexCurr in vsuSex ){
  fnStr(sSexCurr)
  dfPhenoCurr <- dfPheno %>% filter( !!sym(scSex) == sSexCurr )
  sPathPhenoCurr <- paste0( paste( sub( ".rds$", "", sPathPheno ), sSexCurr, sep="_" ), ".rds" )
  fnRep( "write dataset to file -", sPathPhenoCurr)
  saveRDS( dfPhenoCurr, file= sPathPhenoCurr )
}




fnRep("completed successfully")
