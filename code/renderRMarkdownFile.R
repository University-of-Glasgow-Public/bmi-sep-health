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

suppressWarnings(library(rmarkdown))
#suppressWarnings(library(pandoc))
#suppressWarnings(library(pandocfilters))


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
    #"../code/appendixFigures_parent.Rmd"
    #"../code/lmlPlotsAcrossDisorders_parent.Rmd"
    "../code/stackedBarPlotsAllContrasts_parent.Rmd"
    ,"."
  )
}
source(file.path(sDirCode,"utilityFunctions.R"))

fnRep("sessionInfo() ="); sessionInfo(); cat("\n")



fnRep("program arguments =", vsArg); 
# read arguments
aa <- 0
sPathRMarkdown <- vsArg[ aa <- aa + 1 ]
sDirOutput <- vsArg[ aa <- aa + 1 ]

# validate program arguments
if(!file.exists(sPathRMarkdown)) stop("bad input file path -", sPathRMarkdown )
if(!dir.exists(sDirOutput)) stop("bad output dir -", sDirOutput )

fnRep( "render input file -", sPathRMarkdown )
fnRep( "write output to dir -", sDirOutput )
render( input=sPathRMarkdown, output_dir=sDirOutput )



fnRep("completed successfully")
