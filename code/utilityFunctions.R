#### utility functions
#
# D Campbell


options(stringsAsFactors = FALSE)

# reporting
fnStr <- function( x ) { cat( "VALUE: ", deparse(substitute(x))," = ", sep=""); str(x); flush.console() }
fnRep <- function( ... ) { cat( "REPORT:", date(), ":", ..., "\n" ); flush.console() }

# runs the fix() on expressions
fnFix <- function( dfData ) fix( dfData )


# table related
fnTable <- function( ...) table( ..., useNA='if' )
fnProportion <- function( tbl ) tbl/sum(tbl)
fnPercentage <- function( tbl,iRound=1 ) round(100*(fnProportion(tbl)), iRound)


# replace NAs with appropriate boolean
fnNaToFalse <- function( vbx ) vbx & ! is.na(vbx)
fnNaToTrue <- function( vbx ) vbx | is.na(vbx)



# fixes feature/bug of base::sample()
fnSample <- function( x, ... ){
  if( (is.numeric(x) & length(x)==1) ){
    #handle sample() behaviour when x is an INTEGER
    vix <- sample( length(x), ... )
    return(x[vix])
  }
  # otherwise just run sample()
  sample(x, ...)
}



# reports stats on any table like object
suppressPackageStartupMessages( library(moments) ) # for skewness()
fnSS <- function( dfData, vsFn=c( 'min', 'max', 'mean',  'var', 'sd' ), bColVariableId=F )
{
	if(is.matrix(dfData)) dfData <- as.data.frame(dfData)
	if(is.vector(dfData)) dfData <- as.data.frame(dfData)

	dfStats <- data.frame( stringsAsFactors=F,
		variableId= colnames(dfData),
		n=nrow( dfData ),
		n.obs=apply( dfData, 2, function(x){sum(!is.na(x))} ),
		n.na=apply( dfData, 2, function(x){sum(is.na(x))} ),
		n.uniq=apply( dfData, 2, function(x) length(unique(x)) )
		)
	if(!bColVariableId) dfStats$variableId <- NULL
	
	#for( sFn in c('class','mode','typeof' ) ){
	for( sFn in 'typeof' ){
    vStat <- NULL; for( cc in 1:ncol(dfData)) vStat <- c(vStat, tryCatch( paste( do.call( sFn, list(dfData[,cc])), collapse=","), error=function(e)NA, warning=function(w)NA ) )
    dfStats[,sFn] <- vStat
	}
	#vsFn <- c( 'min', 'max', 'mean', 'median', 'var', 'sd', 'mad', 'skewness' )
	#vsFn <- c( 'min', 'max', 'mean', 'median', 'var', 'sd', 'mad' )
	#vsFn <- c( 'min', 'max', 'mean',  'var', 'sd' )
	for( sFn in vsFn ){
		vStat <- NULL; for( cc in 1:ncol(dfData)) {
			vData <- dfData[[cc]]; if( is.factor(vData)) vData <- as.character(vData)
			vStat <- c(vStat, tryCatch( do.call( sFn, list(vData, na.rm=T)), error=function(e)NA, warning=function(w)NA ) )
		}
		dfStats[,sFn] <- vStat
	}
	dfStats
}


fnCharToFactor <- function( dfBulky )
{
	vix <- which(sapply(dfBulky,is.character))
	# [,ix] behaviour differs for data.frame and tibble
	# for tibble returns a 1 col tibble, for data.frame returns a vector
	# [[ix]] returns a vector in both cases
	if(length(vix)) for(ix in vix) dfBulky[[ix]] <- as.factor(dfBulky[[ix]])
	dfBulky
}
fnFactorToChar <- function( dfBulky )
{
  vix <- which(sapply(dfBulky,is.factor))
  # [,ix] has different behaviour for data.frame and for tibble
  # for tibble returns a 1 col tibble, for data.frame returns a vector
  # [[ix]] returns a vector in both cases
  if(length(vix)) for(ix in vix) dfBulky[[ix]] <- as.character(dfBulky[[ix]])
  dfBulky
}

fnMemoryUsed <- function( vsVar )
{
	dfMemoryUsed <- data.frame( variable=vsVar, used=NA, stringsAsFactors=F)
	for(rr in 1:nrow(dfMemoryUsed)) dfMemoryUsed$used[rr] <- object.size(get(dfMemoryUsed$variable[rr]))
	vox <- order(dfMemoryUsed$used)
	dfMemoryUsed[vox,]
}

# creates a matrix
fnInitMatrix <- function( vsRow, vsCol, fillValue=NA)
{
	mMatrix <- matrix(fillValue,nrow=length(vsRow),ncol=length(vsCol))
	rownames(mMatrix) <- vsRow
	colnames(mMatrix) <- vsCol
	mMatrix
}

# return matching strings from string vector
fnGetMatchingStrings <- function( vsData, sRegExp, bKeep=T, ... ) { vbx <- grepl( sRegExp, vsData, ... ); if(bKeep) vsData[vbx] else vsData[!vbx] }

# assigns values to data.frame column(s)
# if column(s) doesn't exist initialises it with NA
fnUpdateDataFrame <- function( dfData, rowIndex, vsCol, value )
{
	if(!is.character(vsCol)) stop( "vsCol type must be character")
	for(ii in 1:length(vsCol)) if( ! vsCol[ii] %in% colnames(dfData) ) dfData[, vsCol[ii] ] <- NA
	dfData[ rowIndex, vsCol ] <- value
	dfData
}

# returns a matrix of the parsed string vector
fnParseStringVector <- function(vsData, sSplit, ... )
{
	lParse <- strsplit( x=vsData, split=sSplit, ... )
	mParse <- matrix( NA, 
	                  nrow=base::length(lParse), 
	                  ncol=base::max( base::sapply(lParse, base::length, simplify=TRUE) )
	                  )
	for(rr in 1:nrow(mParse)) if(length(lParse[[rr]])) mParse[rr,1:length(lParse[[rr]])] <- lParse[[rr]]
	
	mParse
}



fnMakeColourVector <- function( vsLabel, bScramble=F, ... )
{
	vsLabel2 <- vsLabel
	vbx <- is.na(vsLabel2)
	if(any(vbx)){
		if( 'NA' %in% vsLabel2 ) stop("Encountered both 'NA' and NA")
		vsLabel2[vbx] <- 'NA'
	}
	vsuLabel <- sort( unique(vsLabel), na.last=T)
	vsuColour <- rainbow( length(vsuLabel), ... )
	if( length(vsuLabel) ==1) vsuColour <- c('black')
	if( length(vsuLabel) ==2) vsuColour <- c('blue','red')
	if( length(vsuLabel) ==3) vsuColour <- c('red','green','blue')
	if(bScramble) vsuColour <- sample(vsuColour)
	vsColour <- rep(NA,length(vsLabel))
	names(vsColour) <- vsLabel2
	for( pp in 1:length(vsuLabel) ) vsColour[ vsLabel == vsuLabel[pp] | (is.na(vsLabel) & is.na(vsuLabel[pp])) ] <- vsuColour[pp]
	vsColour
}



fnMakeColourTransparent <- function( someColour, alpha=128 )
{
  vRGB <- col2rgb( someColour )
  newColour <- rgb( vRGB[1,],vRGB[2,],vRGB[3,], alpha=alpha, maxColorValue=255 )
  names(newColour) <- names(someColour)
  newColour
}



# returns boolean of whether file needs updating
# returns true if the test file is older than any of the (supposedly) older files
fnFileNeedsUpdating <- function( sFile, vsOlderFile )
{
	# check all the (supposedly) older files exist
	vbx <- !file.exists(vsOlderFile)
	if(any(vbx)) stop( "expected older files to exist, but can't find file(s) - ", paste(vsOlderFile[vbx], collapse=", ") )

	# returns true if the test file is older than any of the (supposedly) older files
	!file.exists(sFile) | file.info(sFile)$mtime < max(file.info(vsOlderFile)$mtime)
}



fnPlotEmpiricalCmf <- function( vData, sX=NULL, bLabel=F, ... )
{
	if( is.null(sX)) sX <- deparse(substitute(vData))
	vX <- sort(vData)
	vY <- (1:length(vX))/length(vX)
	sMain <- 'Empirical Cum Mass Function'
	sMain <- paste( sMain, '\n', 'for X =', sX, '\n#obs =', sum(!is.na(vData)), ', #NA =', sum(is.na(vData)) )
	plot( x=vX, y=vY, main=sMain, xlab=sX, ylab='Prob(X>x)', ... )
	abline(h=c(0,0.5,1),col='grey')
	if(bLabel) text( x=vX, y=vY, names(vX))
}

fnQQPlotPValue <- function( vPValue, sLabel=NULL, ... )
{
  # qq plot -10log p-value
  vX <- -log10((1:length(vPValue)-0.5)/length(vPValue))
  vY <- -log10(vPValue)
  
  # deal with zero p-values
  vbx <- is.infinite(vY)
  if( all(vbx)) stop('all p-values are zero')
  vY[vbx] <- 2*max(vY[!vbx],na.rm=T) # replace zero p-values with half the min p-value
  
  sMain <- paste('QQ Plot for P-Value', sLabel, sep='\n' )
  if(any(vbx)) sMain <- paste('QQ Plot for P-Value (INCLUDES ZEROS)', sLabel, sep='\n' )
  
  sX <- '-log10(Theoretical U(0,1))'
  sY <- '-log10(P-Value)'
  qqplot( vX, vY, xlab=sX, ylab=sY, main=sMain, ... ); abline(a=0,b=1, lty='dashed'); abline(h=0,v=0, lty='dashed')
}



#### this function replaces append implemented via merge()
# merge() has a feature/bug, despite specifying no sort it does sort
# this function overcomes that
fnAppend <- function( dfData1, dfAppend, vsKey )
{
	repeat{
		sColOrder <- paste0('iOrigOrder_', paste0(base::sample(LETTERS, size=10, TRUE), collapse=''))
		if(! sColOrder %in% colnames(dfData1) ) break
	}
	vOrigOrder <- 1:nrow(dfData1)
	dfData1[,sColOrder] <- vOrigOrder

	# deal with factors
	for( sKey in vsKey ) if( is.factor(dfData1[,sKey])) dfData1[,sKey] <- as.character(dfData1[,sKey])
	for( sKey in vsKey ) if( is.factor(dfAppend[,sKey])) dfAppend[,sKey] <- as.character(dfAppend[,sKey])

	dfData1 <- merge( dfData1, dfAppend, by=vsKey, all.x=T, sort=F )
	if( nrow(dfData1) != length(vOrigOrder) ) stop('Expected only one match for each row of first data.frame')

	# reorder if necessary
	vox <- order(dfData1[,sColOrder])
	dfData1[,sColOrder] <- NULL
	if(any(vOrigOrder!=vox)) dfData1 <- dfData1[vox,]

	dfData1
}



# robust row bind of two dataframes
# adds columns where necessary to allow two dataframes to be row binded
# column order not maintained
fnRowBindRobust <- function( dfAssoc, dfCurr)
{
  if(is.null(dfAssoc)) return(dfCurr)
  if(is.null(dfCurr)) return(dfAssoc)
  
  # row bind data frames that may have differing columns
  vscAll <- union(colnames(dfAssoc),colnames(dfCurr))
  for( sc in setdiff(vscAll,colnames(dfCurr))) dfCurr[[sc]] <- NA
  for( sc in setdiff(vscAll,colnames(dfAssoc))) dfAssoc[[sc]] <- NA
  dfCurr <- dfCurr[,vscAll]
  dfAssoc <- dfAssoc[,vscAll]
  dfAssoc <- rbind( dfAssoc, dfCurr )
  dfAssoc
}



fnConvertUsing1to1Mapping <- function( vIn, mMap1to1 )
{
	vOut <- vIn
	for( rr in 1:nrow(mMap1to1)) vOut[ mMap1to1[rr,1]==vOut ] <- mMap1to1[rr,2]
	vOut
}



fnGetRanking <- function( vsToRank, vsRanking )
{
  viRank <- rep(NA, length(vsToRank))
  for( sToRank in unique(vsToRank)){
    ix <- which( sToRank == vsRanking)
    if(length(ix)!=1) stop("expected all strings to have a ranking including - ", sToRank)
    viRank[ vsToRank==sToRank] <- ix
  }
  viRank
}




# creates the band definition object used by fnCoarsenVector()
fnSpecifyBands <- function( vLowerBound )
{
  dfHoursWorked <- data.frame( min=vLowerBound )
  dfHoursWorked$label <- paste0(dfHoursWorked$min,"+")
  dfHoursWorked <- dfHoursWorked %>% arrange( -min)
  # pad labels with whitespace so that they sort nicely
  vNofChar <- nchar(dfHoursWorked$label)
  dfHoursWorked$label <- str_pad( dfHoursWorked$label, width=max(vNofChar), side="left")
  dfHoursWorked <- dfHoursWorked %>% arrange(label)
  
  dfHoursWorked
}

# coarsens a vector of ordinal values
# input
# vAge - vector to be coarsened
# dfAgeBand - coarsening definition
# output
# vAgeBand - coarsened vector
fnCoarsenVector <- function( vAge, dfAgeBand )
{
  dfAgeBand <- dfAgeBand %>% arrange(-min)
  vAgeBand <- rep( NA, length(vAge))
  for(rr in seq_len(nrow(dfAgeBand))){
    vbx <- vAge >= dfAgeBand$min[rr] & is.na(vAgeBand)
    vAgeBand[vbx] <- dfAgeBand$label[rr]
  }
  factor( vAgeBand, ordered=T, levels=rev(dfAgeBand$label))
}



# This returns a balanced draw of iCountCurr items from candidate set vix.
# To get the most balanced sample of 12 items from a,b,c,d,e
# you want 2 of 3 of them and 3 of the remaining 2
# whereas sampling with replacement might return 12 of just one item
fnBalancedSampleWithReplacement <- function( vix, iCountCurr, bRound=F )
{
  if(iCountCurr<0){
    stop( "fnBalancedSampleWithReplacement(iCountCurr) must be positive")
  }
  if( !length(vix) | iCountCurr==0 ){
    vixDraw <- c(1)[F] # init to an empty vector
    return(vixDraw)
  }
  vixDraw <- rep( vix, floor(iCountCurr/length(vix)) )
  iSize <- iCountCurr %% length(vix)
  # iSize can be a non-integer, the sample(size) parameter will round down
  # here we offer choice of round or ceiling
  iSize <- ifelse( bRound, round(iSize), ceiling(iSize) )
  vixDraw <- c( vixDraw, fnSample( x=vix, size=iSize, replace=F ) )
  vixDraw
}



# This is a function factory, that returns a function factory, that returns a function 
# that returns a vector that indexes which rows of a given dataframe column equals a given value.
# The point of the inner function factory is to more efficiently get the same index multiple times.
# A cache holds previously calculated indexes. The function will remember if the index asked for was previously calculated. 
# If so it will retrieve it from a cache, otherwise it will calculate the new index and add it to the cache. However the index is obtained it is then returned.
# So indexes only get calculated once.
# The outer function factory is for the purposes of resetting the cache.
# When the outer function factory is invoked the returned object is the inner function factory with an empty cache.
#
# How to use
# 1) create a function factory with an empty cache
# 2) use that function factory as many times as you want to get indexes
# e.g.
#
# # 1) get a function factory with an empty cache
# fnGetBooleanIndex <- fnFactoryFactoryGetBooleanIndex()
#
# # 2) get a boolean vector that indexes the rows of the sCol column of dfData equal to valueCurr
# vbx <- fnGetBooleanIndex( dfData, sCol, valueCurr )
#
# For the function factory pattern that emulates C 'static' object see
#  - https://stackoverflow.com/questions/59126349/emulating-static-variable-within-r-functions
#
fnFactoryFactoryGetBooleanIndex <- function()
{
  fnGetBooleanIndex <- local({
    lStore <- list() # local static cache
    function( dfData, sCol, valueCurr, verbose=FALSE )
    {
      if( any(class(valueCurr) %in% c("tbl_df","tbl","data.frame")) ) stop("expected value to be of an atomic type, rather than be a 1x1 matrix or similar")
      if( ! sCol %in% colnames(dfData) ) stop( "data frame does not have a column -", sCol)
      # semi-check using the same dataset as previously
      if( length(lStore) ) if( nrow(dfData) != length(lStore[[1]] ) ) stop( "the input dataframe contains a different number of rows to the length of indexes already cached!")
      
      sIndex <- paste( sCol, "=", valueCurr )
      itemCurr <- lStore[[sIndex]]
      if( !is.null(itemCurr)) return( itemCurr) # return cached item
      
      # get item, cache it, return it
      itemCurr <- dfData[[sCol]] == valueCurr
      lStore[[sIndex]] <<- itemCurr # note the <<-, this is crucial to refer to the local 'static' cache
      if(verbose) fnRep("added index to cache -",sIndex)
      itemCurr
    }
  })
  fnGetBooleanIndex
}



# write a ggplot to file using ggsave, using various formats
# inputs
# plotCurr - a ggplot object well anything that ggsave can take as input plot
# sPathPlotPrefix - plot file path minus the file extension
# widthCurr, heightCurr - plot size in inches
# XXXX don't believe the eps is in vector format
fnPlotToFileMultiFormat <- function( plotCurr, sPathPlotPrefix, 
                                     widthCurr, heightCurr, 
                                     vsFileFormat = c("tiff","svg","pdf","eps","png")
                                     )
{
  for( sFileFormat in vsFileFormat ){
    sPathPlot <- paste( sPathPlotPrefix, sFileFormat, sep=".")
    fnRep("plot to file -", sPathPlot )
    ggplot2::ggsave( plot=plotCurr, filename=sPathPlot, device=sFileFormat, 
                     units="in", width=widthCurr, height=heightCurr, dpi=320)
  }
}
