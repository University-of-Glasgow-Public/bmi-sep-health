---
title: README
author: Desmond Campbell
date: 30 Nov 2026
output:
  html_document:
    number_sections: true
    toc: true
    toc_depth: 1
    toc_float: true
---

# Obesity SEP Health Study

This project contains the code that was used for the analyses reported in the paper

- Evidence from a cohort study on whether socio-economic position moderates health risks for those living with obesity
- Desmond D Campbell, Rachel M Thomson, Jana J Anderson, Anna Pearce, Naveed Sattar, S Vittal Katikireddi
- JAMA Network Open
- 2026 or 2027 (not published at time of writing this)

The study investigated whether the effects of living with obesity on health were modified by socio-economic position (SEP).
Survival analyses for obesity related disorders were conducted using a population cohort (UK Biobank).
The survival analyses estimated hazard ratios for each stratum defined by an adiposity and SEP value pair.
Equivalent additive hazard and multiplicative hazard models were derived from these survival analyses.
The additive and multiplicative models each had an interaction term, the interaction term was the main way in which effect modification was assessed.


## Getting Started

### Installation

The resposity can be installed from github via the command line

- Go to the directory above where you want the repository installed
- Enter the following command: 
  - `git clone https://github.com/University-of-Glasgow-Public/bmi-sep-health.git`
- This will create a directory `bmi-sep-health` containing a local copy of the respository.

### Prerequisites

To conduct these analyses you will need a computer with the following installed on it

- a linux-like command line interface (CLI)
- command line R
- pandoc (probably)
- rsvg-convert (possibly)

The analyses can be conducted on any machine as long as it has a linux-like CLI.
My computer is a Windows machine, but I have cygwin installed which provides a linux-like CLI. 
Other linux-like CLIs are available for Windows machines - google 'cygwin alternatives'.

R, pandoc and rsvg-convert must be directly invocable from the command line. 
So their paths may have to be added to the PATH environmental variable.
You can check for this using the 'which' command, for instance run the following in the CLI
```
which R
```

#### R packages
The R scripts make use of a set of R packages. 
The following bash command gives a list of the R packages used.
These should be installed in R prior to conducting the analyses.
```
$ grep library code/*R | cut -d: -f2 | sort | uniq | egrep -v "^#suppress"
suppressPackageStartupMessages( library(moments) ) # for skewness()
suppressWarnings( library(openxlsx2) ) # for writing xlsx files
suppressWarnings(library(GGally) ) # for pairwise plot ggpairs()
suppressWarnings(library(MASS)) # for mvrnorm()
suppressWarnings(library(broom))
suppressWarnings(library(data.table))
suppressWarnings(library(dplyr))
suppressWarnings(library(forcats))
suppressWarnings(library(ggplot2))
suppressWarnings(library(ggplotify)) # for as.ggplot()
suppressWarnings(library(gridExtra)) # for grid.arrange()
suppressWarnings(library(haven) ) # for read_dta() for reading .dta file, for reading in TDI
suppressWarnings(library(lubridate)) # for lubridate
suppressWarnings(library(openxlsx2))
suppressWarnings(library(patchwork)) # for plot_annotation()
suppressWarnings(library(rmarkdown))
suppressWarnings(library(splines))
suppressWarnings(library(survival))
suppressWarnings(library(survminer)) # for ggcoxzph()
suppressWarnings(library(tableone))
suppressWarnings(library(tidyverse))
```
To detail the version of R and the various packages used, here is sessionInfo output after having run the above code to load the packages.
```
> sessionInfo()
R version 4.5.2 (2025-10-31 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows Server 2016 x64 (build 14393)

Matrix products: default
  LAPACK version 3.12.1

locale:
[1] LC_COLLATE=English_United Kingdom.1252  LC_CTYPE=English_United Kingdom.1252    LC_MONETARY=English_United Kingdom.1252 LC_NUMERIC=C                           
[5] LC_TIME=English_United Kingdom.1252    

time zone: Europe/London
tzcode source: internal

attached base packages:
[1] splines   stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] stringr_1.6.0       purrr_1.2.2         readr_2.2.0         tidyr_1.3.2         tibble_3.3.1        tidyverse_2.0.0     tableone_0.13.2     survminer_0.5.2    
 [9] ggpubr_1.0.0        survival_3.8-12     patchwork_1.3.2     lubridate_1.9.5     haven_2.5.5         gridExtra_2.3.1     ggplotify_0.1.4     forcats_1.0.1      
[17] dplyr_1.2.1         data.table_1.18.6.1 broom_1.0.13        MASS_7.3-66         GGally_2.5.0        ggplot2_4.0.4       openxlsx2_1.31      knitr_1.52         
[25] moments_0.14.1      rmarkdown_2.32     

loaded via a namespace (and not attached):
 [1] gtable_0.3.6       xfun_0.62          rstatix_1.1.0      lattice_0.23-1     tzdb_0.5.0         vctrs_0.7.3        tools_4.5.2        generics_0.1.4    
 [9] yulab.utils_0.2.6  pkgconfig_2.0.3    Matrix_1.7-6       RColorBrewer_1.1-3 S7_1.0.0           lifecycle_1.0.5    compiler_4.5.2     farver_2.1.2      
[17] mitools_2.7        survey_4.5         carData_3.0-6      htmltools_0.5.9    yaml_2.3.12        Formula_1.2-6      pillar_1.11.1      car_3.1-5         
[25] abind_1.4-8        ggstats_0.14.0     tidyselect_1.2.1   digest_0.6.39      stringi_1.8.9      rprojroot_2.1.1    fastmap_1.2.0      grid_4.5.2        
[33] here_1.0.2         cli_3.6.6          magrittr_2.0.5     withr_3.0.3        scales_1.4.0       backports_1.5.1    rappdirs_0.3.4     timechange_0.4.0  
[41] otel_0.3.0         ggsignif_0.6.4     hms_1.1.4          evaluate_1.0.5     gridGraphics_0.5-1 rlang_1.3.0        Rcpp_1.1.2         DBI_1.3.0         
[49] glue_1.8.1         rstudioapi_0.19.0  R6_2.6.1           plyr_1.8.9         fs_2.1.0          
>
```


#### pandoc
Pandoc is only needed if one needs to execute the last code block ('Word documents' section) of INSTRUCTIONS.txt (see later). 
In that code block, pandoc is used to render R markdown files into Word documents containing images. 
The Word documents created are used in the construction of the paper's appendix (Supplement 1).
Installing pandoc is easy so I recommend that route. However if you have RStudio installed you might not need to. 
Very probably pandoc will have been installed along with the RStudio installation. If so, it may be invocable from the CLI.
If not, then the last code block ('Word documents' section) should still be runnable from within RStudio.
To run it this way, you would (i) load renderRMarkdownFile.R into RStudio, 
(ii) alter it by changing how the vsArg variable is initialised so as to match the R script command line invocation, 
then (iii) execute the R script from within RStudio.
However that is a faff, installing pandoc should be simpler.

#### rsvg-convert
Rsvg-convert is invoked by pandoc when it tries to insert a .svg image file into a Word document.
There should no longer be any need to install rsvg-convert.
This is because the Word documents that are created, are now created containing .png files rather than .svg files.
To install rsvg-convert under Windows I first installed Chocolatey, a Windows software package manager. 
Via Chocolately I then installed rsvg-convert.


## Description

The tech stack (if you can call it that) consists of a set of R scripts that are invoked on the command line using a bash script.
The project was not originally conceived under RStudio so its structure may differ from that of a typical RStudio project.
The project has the following directory structure under the root project directory

- analyses - the output of all the analyses are written here in a nested directory structure
- auxiliary - configuration files
- code - a set of R scripts, and a text file of bash commands for invoking those R scripts


## Execution

The analyses are performed by running R scripts.
The necessary R script invocations and accompanying bash commands are contained in file

* code/INSTRUCTIONS.txt

The bash commands contained are organised in blocks

- create baseline datasets - creates the baseline datasets used as input by all subsequent analyses
- AAAA 1 - the main analyses
- AAAA 2-6 - sensitivity analyses
- comparisons - compares the main analyses results to sensitivity analyses results
- Word documents - generates Word documents incorporating previously generated image files

After a little configuration, the analyses are performed by sequentially copying and pasting from this file to the bash CLI. 
The procedure for this follows

1. Open the following file of bash commands in a text editor

    * code/INSTRUCTIONS.txt 

2. Modify the text in the 'root project directory' section so that PROJECT_ROOT is set to whatever directory you intend to use as your root project directory. 
This would normally be the directory created when the git repository was installed. 

3. Copy and paste the bash commands from the modified 'root project directory' section to the CLI.
Check that it worked correctly.

4. Copy and paste the 'create baseline datasets' code block from INSTRUCTIONS.txt to the CLI. 
This will create the baseline datasets used in subsequent analyses and put them in the relevant directories under the analyses directory.
The last bash command in this code block reports whether R script invocations completed successfully.

5. Copy and paste the AAAA 1-N code blocks from INSTRUCTIONS.txt to the CLI. 
The code block sections AAAA 1-N can be run in parallel, i.e. you can copy each of these code blocks to a separate CLI. 
You will need to set the PROJECT_ROOT environmental variable in each CLI (see step 3).
The last few bash commands in each code block report on whether the commands run completed successfully and whether there were any problems.

6. Copy and paste the 'comparisons' set of code blocks from INSTRUCTIONS.txt to the CLI. 
The last bash command in each code block reports whether R script invocations completed successfully.

7. Copy and paste the 'Word documents' code block from INSTRUCTIONS.txt to the CLI. 
The last bash command reports whether R script invocations completed successfully.


## Results

All outputs of the procedure above are written into the `analyses` directory under a nested directory structure with levels

- baseline dataset type - All = men and women, Male = men only, Female = women only
- disorder type - implicated = obesity related disorders, neutral = disorders not associated with obesity
- disorder - the name of the disorder
- analyses type - survival = Cox regression, logistic = logistic regression
- covariates type - adjusted = regression adjusted for covariates, unadjusted = regression without covariates
- SEP - the name of the SEP measure
- adiposity - the name of the adiposity measure

The first four levels of this directory structure look like this
```
analyses
├── All
│   ├── implicated
│   │   ├── logistic
│   │   │   └── adjusted    # sensitivity analyses
│   │   └── survival
│   │       ├── adjusted    #### main analyses ####
│   │       └── unadjusted  # sensitivity analyses
│   └── neutral
│       └── survival
│           └── adjusted    # sensitivity analyses
├── Female
│   └── implicated
│       └── survival
│           └── adjusted    # sensitivity analyses
└── Male
    └── implicated
        └── survival
            └── adjusted    # sensitivity analyses
```


## Authors

The authors of the study paper are listed above.
The author of this project is 

- Desmond Campbell
- desmond.campbell'at'glasgow.ac.uk


## Version History

- 2026.11.30
    - Initial Release


## License

This project is licensed under the MIT License.


## Copyright

2026, University of Glasgow
