# Title: Warming temperatures lead to a faster pace-of-life strategy and reduced heritability in early life stages of a coral reef damselfish





# Summary

Understanding species responses to climate change is inherently complex as organisms are constantly responding to changes in their environment via natural selection. However, for species to retain their capacity to respond to climate via natural selection, heritability of traits as well as phenotypic variation in fitness-related traits must be retained. By investigating shifts in heritability and phenotypic variation under elevated temperatures, an understanding of species ability to respond to climate change can be understood. Yet, for many species, shifts in adaptive potential and phenotypic variance are not incorporated into models that aim to predict species responses to climate change. Within this study a coral reef fish, *Acanthochromis polyacanthus*, was used to elucidate how heritability and phenotypic variation may influence species responses to warming. Adult breeding pairs and offspring were exposed to temperatures of **27 °C, 28.5 °C, and 30 °C**. Reproductive metrics were measured throughout the breeding period and included egg size, egg count, hatching success, yolk sac area, and hatching time. Offspring has morphometric measurements (i.e., standard length and mass) recorded for a subset of individuals at hatching, 1-month, 2-months, and 2.5-months of age. At 2.5 months of age juveniles also had resting and maximum oxygen uptake rates measured. Morphological and oxygen uptake traits were then measured among adults.



**NOTE: In the data analysis scripts the 'low latitude' populations are referred to as 'core' populations, and the 'high latitude' populations are referred to as 'leading' (edge) populations.**



# Repo outline

This repository contains several folders related to the data analysis involved in the manuscript titled "Warming temperatures lead to a faster pace-of-life strategy and reduced heritability in early life stages of a coral reef damselfish". 



**Note: Raw data files for oxygen uptake are not included in this repository, however, they are available upon request (Elliott Schmidt: elliott.schmidt@my.jcu.edu.au).** 



**01.Data\_cleaning**. This data file contains an app that was used to visualise oxygen uptake values for outliers among offspring used in this experiment. If a data point was suspected of being an outlier, the processed used for the extraction of oxygen uptake data point from the raw data was examined and doubled checked for potential errors. 



**02.Data\_analysis.** This file contains all data analysis. Scripts are provided for all metrics in .html and .Rmd formats. The Repository is structured as: 

02.Data\_analysis 

&#x20; |

&#x20; |\_02A.MaternalEffectsAndReproduction 

&#x20; |\_02B.StandardLength 

&#x20; |\_02C.GrowthRate 

&#x20; |\_02D.Mass 

&#x20; |\_02E.OxygenUptake 



**Figure\_files.** Contains files for figures used within the manuscript. 



**Markdown\_files\_adults.** Contains .html files for the extraction of oxygen uptakes rates from raw data for all adult individuals. 



**markdown\_files\_juveniles.** Contains .html files for the extraction of oxygen uptake rates from raw data for all adult individuals. 



**Table\_files.** Contains files for all tables using in the manuscript.  



**import\_data.** Contains all data files necessary to run .Rmd scripts contained in the 02.Data\_analysis folder. 



**Resp\_results\_adults.csv.** Contains final oxygen uptake output for all adults \[uncleaned]. Note in the import\_data folder there is a file called resp\_results\_adults2.csv <-- this file has been cleaned where individuals with poor oxygen uptake results had values replaced with 'NA".  



**resp\_results\_juveniles.csv**. Contains final oxygen uptake output for all juveniles \[cleaned]. This final has a copy in the import\_data folder. 



**NOTE:** All .Rmd and .html should be void of identifying information. 



# Excerpt from manuscript

#### 

#### Statistical analysis



Maternal effects, morphology, oxygen uptake, and growth metrics were modelled using generalized linear mixed effect models (Supplemental table 2). Unless otherwise stated, models were run using a gaussian distribution with an identity link function. Maternal traits including egg area, egg count (clutch size), hatching success, and yolk sac were modelled via an interaction term between covariates maternal mass (scaled) and temperature. Hatching time was modelled using only temperature as a covariate. For maternal traits where multiple individuals were measured within the same clutch (i.e., egg area and yolk sac area) random effects included a hierarchical structure with clutch number (unique numeric code for each clutch) nest within female id. For maternal traits where only one measurement existed per clutch (i.e., egg count, hatching success, and hatching time) the only random effect included was female id. Egg count (scaled) was included as an additional covariate when modelling egg area, and vice versa. Hatching success was modelled using a beta distribution, due to numeric values all existing between 0 and 1.



Standard length at hatching, 1-month, 2-month, and 2.5-months was modelled via an interaction term between paternal standard length and temperature. Density was included as a covariate within all models except for hatching. Random effects were included in a hierarchical structure with clutch number nested within male id. All fish at 1-month and 2-months were measured at exactly, 30 and 60 days, respectively. Fish at 2.5 months were measured across a range of days, ranging from day 73 – 88 days, therefore an additional covariate of age (d-1) was included within models for standard length and mass at fish measured at 2.5 months. Mass was modelled similarly to standard length; however, mass at 1-month was modelled with a Gamma distribution (with a log link).



Growth rates for standard length and mass were modelled via an interaction between age (measured in days; second order polynomial) and temperature. Density was included as an addition covariate. Random effects included a triarchy hierarchical structure with tank nested in clutch id nest in male id. To account for the heterogeneity of variance between life stages, a dispersion formula accounting for age was included into growth rate models. Lastly, growth rate of mass was modelled using a log-link function. Oxygen uptake measurements were modelled via an interaction between associated paternal oxygen uptake and temperature, as well as mass of tested offspring. Random effects were included using a hierarchical structure with clutch number nested within male id.



#### Phenotypic variation



Dispersion formula arguments were used to test for variance within and among clutches. To determine if variance within clutches was significant, model comparisons (AIC score comparison) were conducted, comparing the same model with and without a dispersion formula that included the variable temperature as a dispersion parameter. If the model with the dispersion parameter produced an AIC score that differed by the defined k value (k =2), the model including the dispersion parameter was selected, and differences in variance among different temperature treatments were examined post-hoc using ‘emmeans’, lnCV ratios and lnSD ratios (O’Dea et al. 2019). For lnCV, within clutch variation was measured by calculating coefficient of variation (CV = standard deviation/mean) values per clutch. CV values were then modelling using the ln of CV values as the response variable and temperature treatment as a fixed factor, retaining the variable female parentage as a random factor. lnSD ratios were used as an alternative measurement. The logged standard deviation of each clutch was used as the response variable, logged mean was used as a fixed effect and female parentage as a random factor (O’Dea et al. 2019). Post-hoc analysis was completed using ‘emmeans’ (Lenth 2023) to look for differences between temperatures. To measure between clutch variance the same method was applied, data was summarised so that the median of the response value for each female was used rather than individual values, reporting the logged CV ratios of the different temperature treatments.



#### Statistical software



All statistical analysis was completed using the statistical software R (v. 4.5.3; R Core Team 2026). The function ‘glmmTMB’ from the package glmmTMB (Brooks et al. 2017) was used to run linear mixed effect models. Model select was performed via the ‘AIC’ function from the stats package (v. 4.2.2; R Core Team 2022). Within the DHARMa package (Hartig 2022) both ‘simulatedResiduals’ and ‘testResiduals’ were used to test model validations. Additionally, mode validations were also checked via the ‘check\_model’ function within the performance package (Ludecke et al. 2021). The ‘Anova’ function within the car package (Fox \& Weisburg, 2019) was used to determine the statistical significance of independent covariates and interactions within linear mixed effect models via  type-II analysis of variance table. Significant differences within this study were further analyzed via ‘emmeans’ or ‘emtrends’ from the emmeans package (Lenth 2023).



# R session info:

R version 4.5.3 (2026-03-11 ucrt)

Platform: x86\_64-w64-mingw32/x64

Running under: Windows 11 x64 (build 26100)



attached base packages:

\[1] stats     graphics  grDevices utils     datasets  methods   base



other attached packages:

&#x20;\[1] patchwork\_1.3.2    MuMIn\_1.48.11      emmeans\_2.0.2

&#x20;\[4] car\_3.1-5          carData\_3.0-6      ggeffects\_2.3.2

&#x20;\[7] performance\_0.16.0 DHARMa\_0.4.7       glmmTMB\_1.1.14

\[10] modelsummary\_2.6.0 ggpubr\_0.6.3       lubridate\_1.9.5

\[13] forcats\_1.0.1      stringr\_1.6.0      dplyr\_1.2.0

\[16] purrr\_1.2.1        readr\_2.2.0        tidyr\_1.3.2

\[19] tibble\_3.3.1       ggplot2\_4.0.2      tidyverse\_2.0.0



loaded via a namespace (and not attached):

&#x20;\[1] tidyselect\_1.2.1    farver\_2.1.2        S7\_0.2.1

&#x20;\[4] fastmap\_1.2.0       digest\_0.6.39       timechange\_0.4.0

&#x20;\[7] estimability\_1.5.1  lifecycle\_1.0.5     magrittr\_2.0.4

\[10] compiler\_4.5.3      rlang\_1.1.7         tools\_4.5.3

\[13] yaml\_2.3.12         data.table\_1.18.2.1 knitr\_1.51

\[16] ggsignif\_0.6.4      RColorBrewer\_1.1-3  abind\_1.4-8

\[19] withr\_3.0.2         numDeriv\_2016.8-1.1 grid\_4.5.3

\[22] stats4\_4.5.3        xtable\_1.8-8        scales\_1.4.0

\[25] MASS\_7.3-65         insight\_1.4.6       cli\_3.6.5

\[28] mvtnorm\_1.3-6       rmarkdown\_2.30      reformulas\_0.4.4

\[31] generics\_0.1.4      otel\_0.2.0          rstudioapi\_0.18.0

\[34] tzdb\_0.5.0          minqa\_1.2.8         splines\_4.5.3

\[37] vctrs\_0.7.1         boot\_1.3-32         Matrix\_1.7-4

\[40] sandwich\_3.1-1      hms\_1.1.4           rstatix\_0.7.3

\[43] Formula\_1.2-5       glue\_1.8.0          nloptr\_2.2.1

\[46] stringi\_1.8.7       gtable\_0.3.6        tables\_0.9.33

\[49] lme4\_2.0-1          pillar\_1.11.1       htmltools\_0.5.9

\[52] R6\_2.6.1            TMB\_1.9.21          Rdpack\_2.6.6

\[55] evaluate\_1.0.5      lattice\_0.22-9      rbibutils\_2.4.1

\[58] backports\_1.5.0     broom\_1.0.12        Rcpp\_1.1.1

\[61] coda\_0.19-4.1       nlme\_3.1-168        mgcv\_1.9-4

\[64] xfun\_0.56           zoo\_1.8-15          pkgconfig\_2.0.3

