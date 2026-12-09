# BEECH-pesticides-in-honey-trend-analysis-2019-to-2024
Code and supporting data from a post-regulatory approval monitoring scheme assessing pesticide residue exposure to honeybees in England from 2019 to 2024.  Code describes the derivation of number of active ingredients and risk quotients in samples.  Trend analysis of those metrics from 2019 to 2024 is also presented.

Analysis as presented in the paper is from L1012. This considers risk quotients derived
for all bees in a hive, including hive (e.g. nurse bees), pollen foragers and nectar foragers.
These different bees have different consumption rates of stored sugars (e.g. honey) 

Analysis presented from L29 is for the derivation of risk quotients at either a sample,
pesticide type in sample (herbicide, fungicide, insecticide) or individual pesticide in
a honey sample.  These step do not need to be repeated, as files containing the derived
RQ and number of active ingredients based on code form L29-L1012 are included in the 
GitHUb repository as:

**FINAL_SITE_DATA.csv** = combined site level risk quotients and pesticide numbers used for main trend analysis.
**FINAL_TYPE_DATA.csv** = combined pestiide type (herbicde, fungicide adn insecticide) within a honey sample risk quotients and pesticide numbers used for main trend analysis.
**FINAL_PESTICIDE_DATA.csv**   = pesticide within a honey sample level level risk quotients used for main trend analysis.

**Code from L1810** focuses on analyses presented in the supplementary material
which consider risk quotients for nectar foraging bees which have a higher than average
exposure to pesticides in honey due to their higher consumption rate of sugars.

**Code from L2032** provides the National plot of sample locations

**Code from L2054** provides the power analysis


**2024 Analysis_BEECH_paper_V3.R** =  R code to repeat analysis presented in paper
**residue.csv** =  residues reported from individual honey samples in ng g-1 w/w
**Site_data.csv** = Each honey sample is collected from a hive at a single site.  Data on those
sites including data of sample collection, location (deresolved to comply with UK General Data
Protection regulations  -  these represent locations to the nearest 10 km and are not exact locations of hives) and cover or arable/horticultural crops within 2 km of hives.
**Chemical_property.csv** = chemical properties of the pesticides quantified form the honey samples.
**TOXICITY data for DP and UFs 2023.xlsx** =  source of toxicity measures used in the derivation of risk quotients.
**DP_acute.csv**  = Acute oral toxicity LD50 values for each of the pesticides from various data sources as described in TOXICITY data for DP and UFs 2023.xlsx.  These are used as inputs for the functions rmore.r and  do.pssd.r (see below) used to derive distributions of toxicity endpoints.
**DP_chronic.csv**  = Chronic oral toxicity values for each of the pesticides from various data sources as described in TOXICITY data for DP and UFs 2023.xlsx.   These are used as inputs for the functions rmore.r and  do.pssd.r (see below) used to derive distributions of toxicity endpoints.
**UFdd_chronic** and **UFt_chronic**= All chronic toxicity points were converted into chronic NOECs by applying 2 UFs  (Wigger et al 2020 -  see below). The first uncertainty factor (UFt) considered the duration of the experiment and was used to convert acute measurements to chronic estimations. Uncertainty factor (UFdd) was used to convert a specific dose descriptor to an NOED. These are used as inputs for the functions rmore.r and  do.pssd.r (see below) used to derive distributions of toxicity endpoints.

**Note on calculation of distributions to NOEC and LD50 values**
The functions **rmore.r** and  **do.pssd.r** are the intellectual property and have been produced
by Wigger et al and Delphine et al (see below for citations).  They are integral to the anlaysis
and sued to derive distributions of toxicity endpoints  -  and so ahve been included in this repository so that the code can be repeated without having to source those funciotns from the 
soruce repositort.  These functions have not been altered as part of this analysis.
The  functions rmore.r adn do.pssd.r code were orignaly presetned in:
Wigger et al 2020 Systematic Consideration of Parameter Uncertainty and Variability in Probabilistic Species Sensitivity Distributions.  Integrated Environmental Assessment and Management — Volume 16, Number 2—pp. 211–222
Wigger, H., Kawecki, D., Nowack, B. & Adam, V. (2020) Systematic Consideration of Parameter Uncertainty and Variability in Probabilistic Species Sensitivity Distributions. Integrated environmental assessment and management, 16, 211-222.
Delphine Kawecki, Henning Wigger, Bernd Nowack, & Adam Veronique. (2019). PSSD+: Systematic consideration of parameter uncertainty and variability in probabilistic species sensitivity distributions (Version v2). Zenodo. https://doi.org/10.5281/zenodo.3516566
https://zenodo.org/record/3516566#.Y_nZynbP1PY
