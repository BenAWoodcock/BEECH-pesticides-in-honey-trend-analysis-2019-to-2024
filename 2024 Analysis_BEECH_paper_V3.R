
# NHMS projects 09589.
# Analysis of 2019-2024 samples -  Excluding new 45 actives as added from  to 2023-2024
# Analysis for 2026 Overview paper of post regulatory monitoring of pesticides using honeybees

# Analysis as presented in the paper is from L1012. This considers risk quotients derived
# for all bees in a hive, including hive (e.g. nurse bees), pollen foragers and nectar foragers.
#  These different bees have different consumption rates of stored sugars (e.g. honey) 

# Analysis presented from L29 is for the derivation of risk quotients at either a sample,
# pesticide type in sample (herbicide, fungicide, insecticide) or individual pesticide in
# a honey sample.  These step do not need to be repeated, as files containing the derived
# RQ and number of active ingredients based on code form L29-L1012 are included in the 
# GitHUb repository as:
# FINAL_SITE_DATA.csv
# FINAL_TYPE_DATA.csv
# FINAL_PESTICIDE_DATA.csv

# Code from L1810 focuses on analyses presented in the supplementary material
# which consider risk quotients for nectar foraging bees which have a higher than average
# exposure to pesticides in honey due to their higher consumption rate of sugars.

# code from L2032 provides the National plot of sample locations

# Code from L2054 provides the power analysis

########################################################################################################################
# Set your working directory for which the CSV files included in the github repository 
# should be uploaded.

setwd("N:\\PAPER BEECH network\\Excluding_new45actives\\")  # or as appropriate

####################################################################################################################################################

library(tidyverse)
library(sf)
library(foreign) 
library(dplyr)
library(magrittr)
library(tidyr) 
library(ggplot2)
library(gridExtra) # to arrange grid plots
library(trapezoid)   #  for toxicity distributions
library(mc2d)   #  for toxicity distributions

#Analysis
library(lme4)
library(pbkrtest)
library(glmmTMB) 
library(DHARMa)
library(MASS)
library(lmerTest)
library(nlme)
library(tidyverse)
library(car) 


residue <- as.matrix(read.csv(file = "residue.csv", header = TRUE, row.names=1))
chemical_properties<-read.csv("Chemical_property.csv")   #  chemical property data e.g. type, DT50 and solubility
site_data<-read.csv("Site_data.csv")

# convert matrix residue data to long format
residue[is.na(residue)] <- 0    #  replace NA values with zero
residue_long <- as.data.frame(as.table(residue))
colnames(residue_long ) <- c("Sample.ID", "Pesticide", "ng_g_honey")
nrow(residue_long)
# remove rows with zero values
residue_long_nozero <- residue_long[apply(residue_long!=0, 1, all),]
nrow(residue_long_nozero)


combined_data_long_format<-merge(site_data, residue_long_nozero, by.y="Sample.ID", all.y=TRUE)  #  combine long format residue data with site data
nrow(combined_data_long_format)
combined_data_long_format<-merge(combined_data_long_format, chemical_properties, by.x="Pesticide", all.x=TRUE) # combine long format residue data with pesticide product data
unique(combined_data_long_format$Pesticide)

#######################################################################


# Distributions to NOEC and LD50 values

#  Adapted from  from Wigger et al 2020 Systematic Consideration of Parameter Uncertainty and Variability
# in Probabilistic Species Sensitivity Distributions.  Integrated Environmental Assessment and Management — Volume 16, Number 2—pp. 211–222
# Function for generating probability distributions of toxicity endpoints
# Wigger, H., Kawecki, D., Nowack, B. & Adam, V. (2020) Systematic Consideration of Parameter Uncertainty and Variability in Probabilistic Species Sensitivity Distributions. Integrated environmental assessment and management, 16, 211-222.
# Delphine Kawecki, Henning Wigger, Bernd Nowack, & Adam Veronique. (2019). PSSD+: Systematic consideration of parameter uncertainty and variability in probabilistic species sensitivity distributions (Version v2). Zenodo. https://doi.org/10.5281/zenodo.3516566
# https://zenodo.org/record/3516566#.Y_nZynbP1PY

source("rmore.r")
source("do.pSSD.r") 

# Note I have included these two functions with the code, however, these are the intellectual property of of the above 
# and can be founf https://zenodo.org/record/3516566#.Y_nZynbP1PY



#######################################################################

# Distributions LD50 values

#  Adapted from  from Wigger et al 2020 Systematic Consideration of Parameter Uncertainty and Variability
# in Probabilistic Species Sensitivity Distributions.  Integrated Environmental Assessment and Management — Volume 16, Number 2—pp. 211–222
# Function for generating probability distributions of toxicity endpoints
# Wigger, H., Kawecki, D., Nowack, B. & Adam, V. (2020) Systematic Consideration of Parameter Uncertainty and Variability in Probabilistic Species Sensitivity Distributions. Integrated environmental assessment and management, 16, 211-222.
# Delphine Kawecki, Henning Wigger, Bernd Nowack, & Adam Veronique. (2019). PSSD+: Systematic consideration of parameter uncertainty and variability in probabilistic species sensitivity distributions (Version v2). Zenodo. https://doi.org/10.5281/zenodo.3516566
# https://zenodo.org/record/3516566#.Y_nZynbP1PY

#Dp on toxicity from the literature -  e.g. NOED (or LD50)
DP<-read.csv("DP_acute.csv")
#  NOTE NO DATA FOR Propetamphos
# WE HAVE REMOVED THIS ACTIVE INGREDIENT
DP <- DP[,!names(DP) %in% c("Propetamphos")]  #   no toxicity values

#Propoxur -  Only contact toxicity data available. This has been used so some measure of toxicity can be allocatged to this product
#Triazaphos -  Only contact toxicity data available. This has been used so some measure of toxicity can be allocatged to this product


# number of simulations for the triangular distributions of the data points and uncertainty factors
SIM <- 10000

# coefficient of variation for the data point distributions
CV.DP <- 0.3

# coefficient of variation for the uncertainty factor distributions
CV.UF <- 0.5

# The first uncertainty factor (UFt) considered the duration of the experiment and
# was used to convert acute measurements to chronic estimations.
# All data used here is chonic, so this is set to 1
UFt  <- 1    #   We are not converting these to chronic data  -  default to 1
# The second uncertainty factor (UFdd) was used to convert a specific dose descriptor to an NOEC.
# i.e. its  used to convert various different toxicity endpoints to a consistent NOEC, e.g. 
# EC50 to be converted to a  NOEC the UTdd is 10, to convert adn EC20 to a NOEC its divided by 2
# For the NHMS analysis This can be specified to be 1 where all values are NOED given in μg a.i. bee⁻¹ day⁻¹
UFdd <-1 # We are not converting these from LD50s to NOEC - default to 1


# estimate the LD50 oral distributions for each species
LD50_distribution_sims <-as.data.frame( t(do.pSSD(DP, UFt, UFdd, SIM, CV.DP, CV.UF)))

par(mfrow = c(1, 2))

hist(LD50_distribution_sims$Oxamyl, 
     probability = TRUE,
     main = "Oxamyl LD50",
     xlab = "LD50 oral (μg a.i.bee)",
     ylab = "Frequency",
     col = "skyblue",
     border = "black",
     breaks = 50) 

hist(LD50_distribution_sims$Desmedipham, 
     probability = TRUE,
     main = "Desmedipham LD50",
     xlab = "LD50 oral (μg a.i.bee)",
     ylab = "Frequency",
     col = "skyblue",
     border = "black",
     breaks = 50) 


################################################################################
#  NOED distributions

#Dp on toxicity from the literature -  e.g. NOED (or LD50)
DP<-read.csv("DP_Chronic.csv")
#  NOTE NO DATA FOR Propetamphos
# WE HAVE REMOVED THIS ACTIVE INGREDIENT
DP <- DP[,!names(DP) %in% c("Propetamphos")]   #  no avaliable honeybee toxicity data
#Propoxur -  Only contact toxicity data available. This has been used so some measure of toxicity can be allocatged to this product
#Triazaphos -  Only contact toxicity data available. This has been used so some measure of toxicity can be allocatged to this product

# number of simulations for the triangular distributions of the data points and uncertainty factors
SIM <- 10000

# coefficient of variation for the data point distributions
CV.DP <- 0.3

# coefficient of variation for the uncertainty factor distributions
CV.UF <- 0.5

# The first uncertainty factor (UFt) considered the duration of the experiment and
# was used to convert acute measurements to chronic estimations.
# Where data in the DP file is chonic this is set to 1, where this is is acute this is set to 10 (e.g. converting
# an acute toxicity measure to a chronic toxicity measure).
UFt  <-  read.csv("UFt_chronic.csv")
UFt <- UFt[,!names(UFt) %in% c("Propetamphos")]   # no toxicity data

# The second uncertainty factor (UFdd) was used to convert a specific dose descriptor to an NOEC.
# i.e. its  used to convert various different toxicity endpoints to a consistent NOEC, e.g. 
# EC50 to be converted to a  NOEC the UTdd is 10, to convert and EC20 to a NOEC its divided by 2
# For the NHMS analysis This can be specified to be 1 where all values are NOED given in μg a.i. bee⁻¹ day⁻¹
UFdd <- read.csv("UFdd_chronic.csv")
UFdd <- UFdd[,!names(UFdd) %in% c("Propetamphos")]   # no toxicity data


# estimate the NOED oral distributions for each species
NOED_distribution_sims <-as.data.frame( t(do.pSSD(DP, UFt, UFdd, SIM, CV.DP, CV.UF)))


# plot example LD50 and NOED distributions
par(mfrow = c(1, 2))
hist(NOED_distribution_sims$Oxamyl, 
     probability = TRUE,
     main = "Oxamyl NOED",
     xlab = "NOED (μg a.i.bee day⁻",
     ylab = "Frequency",
     col = "skyblue",
     border = "black",
     breaks = 50) 

hist(NOED_distribution_sims$Desmedipham, 
     probability = TRUE,
     main = "Desmedipham NOED",
     xlab = "NOED (μg a.i.bee day⁻",
     ylab = "Frequency",
     col = "skyblue",
     border = "black",
     breaks = 50) 

#--------------------------------------------------------------------------
#  USED MODEL FOR HONEY CONSUMPTION

# Honey consumption rates

# We have value for honey consumption (based on known sugar requirements per day) for different casts of worker bees
# these are taken from Rortais A., Arnold G., Halm M.-P., Touffet-Briens F. 2005 Modes of honeybees exposure to systemic 
# insecticides: estimated amounts of contaminated pollen and nectar consumed by different categories of bees. 
# Apidologie 36, 71-83. (doi:10.1051/apido:2004071  ).   These valuse are all provided in mg day-1.

# Following Fukuda (1983) we have assumed the distribution of hive and forager bees to be approximately ~70% (reported at 69.2%)
# in the hive and 30% foraging (reported as 30.8%).  These proportions arise for workers from a transition from hive-based 
# activity to foraging as they age, a characteristic referred to as temporal polyethism.  It is assumed that of the 
# foraging bees ~20% (reported as 21.9%) are foraging for pollen, with the assumption that the remaining ~80% are 
# nectar forager (Hendriksma, Toth & Shafir 2019)  For hive bees we were not able to find consistent information 
# on the relative proportions of individuals acting as nurse bees or producing wax.   
# 1.	Fukuda H. 1983 The relationship between work efficiency and population size in a honeybee colony. Population Ecology 25(2), 249-263. (doi:https://doi.org/10.1007/BF02515602).
# 2.	Hendriksma H.P., Toth A.L., Shafir S. 2019 Individual and Colony Level Foraging Decisions of Bumble Bees and Honey Bees in Relation to Balancing of Nutrient Needs. Frontiers in Ecology and Evolution Volume 7 - 2019. (doi:10.3389/fevo.2019.00177).


# We can fit a triangular distribution about the ranges of the honey consumption rates

# Hive bees parameter estimates for honey consumption rates based on Rortais 2005 published values
# Approximately 70 % of all adult bees are hive bees.  
# Values in mg day-1
min_hive <-22.5
max_hive <-62.5
mode_hive <- (62.5 + 22.5) / 2


# Pollen foraging bees parameter estimates for honey consumption rates based on Rortais 2005 published values
# Approximately 6 % of all adult bees are pollen foraging bees
# Values in mg day-1
min_pollen <-13
max_pollen <-19.5
mode_pollen_50perc <-(19.5+13)/2


# Nectar foraging bees parameter estimates for honey consumption rates based on Rortais 2005 published values
# Approximately 24 % of all adult bees are nectar foraging  bees
# Values in mg day-1
min_nectar <-40
max_nectar <-160.5
mode_nectar_50perc <- (160.5 + 40 ) /2


# generate an estimate of individual consumption rates for 10000 bees (7000 hive, 2400 nectar foraging and
# 600 pollen foraging) across these cast distributions
set.seed(123)

honey_mg_bee_day_triangular_50perc <- c(
  
  # hive bees
  rtriang(
    n = 7000,
    min = min_hive,
    mode = mode_hive,
    max = max_hive
  ),
  
  # nectar foraging bees
  rtriang(
    n = 2400,
    min = min_nectar,
    mode = mode_nectar_50perc,
    max = max_nectar
  ),
  
  # pollen foraging bees
  rtriang(
    n = 600,
    min = min_pollen,
    mode = mode_pollen_50perc,
    max = max_pollen
  ))

honey_mg_bee_day_50perc <- sample(honey_mg_bee_day_triangular_50perc)# shuffle their order
length(honey_mg_bee_day_triangular_50perc)# 10000
head(honey_mg_bee_day_triangular_50perc)

honey_g_bee_day_triangular_50perc<-honey_mg_bee_day_triangular_50perc/1000   #  convert to consumption rate in grams per day

par(mfrow = c(1, 1))
hist(honey_g_bee_day_triangular_50perc,
     probability = TRUE,
     xlim = c(0.01, 0.17),
     main = "Honey consumption (triangular dist. Mode 50% above mid point of range)",
     xlab = expression("Honey consumption (" * g~bee^{-1}~day^{-1} * ")"),
     ylab = "Proportion",
     col = "skyblue",
     border = "black",
     breaks = 100)

# The following will be used to randomly select a honey consumption rate for a bee in the hive
# This will be used below to estimate the exposure to pesticides in honey for a single random bee
# This will be used to develop a probability distribution of exposure from which risk can be calculated
# as expuser /  hazard (where hazard is either a LD50 or NOED)
sample(honey_g_bee_day_triangular_50perc, 1)

#--------------------------------------------------------------------------------

# Honey consumption rates focusing on Nectar foraging bees only.

# I the above derivation of a distribution of hive consumption rates for stored honey we have included
# all main casts within the hive, including hive bees, nectar foragers and pollen foragers.  These have 
#  different exposure rates as due to their activity some consume more stored sugars from the hive.
#  Nectar foraging bees have the highest consumption rates of stored hive sugar (Rortais et al 2026).
# this places nectar foraging bees at the highest risk.  We derive a probability distribution of
# honey consumption rates for nectar foraging bees only.

# 1.	Rortais A., Arnold G., Halm M.-P., Touffet-Briens F. 2005 Modes of honeybees exposure to systemic insecticides: estimated amounts of contaminated pollen and nectar consumed by different categories of bees. Apidologie 36, 71-83. (doi:10.1051/apido:2004071  ).

# We can fit a nominal distribution about the ranges of the honey consumption rates of the 
# necctar foragign bees assuming the range = 4 SD, and  the mean in the mid point.

# Nectar foraging bees parameter estimates for honey consumption rates based on Rortais 2005 published values
# Approximately 24 % of all adult bees are nectar foraging  bees
# mg day-1

min_nectar<-40
mode_nectar <-(40 + 160.5) / 2
max_nectar <- 160.5 


# generate an estimate of individual consumption rates for 10000 bees
set.seed(123)

honey_mg_bee_day_nectar <- c(
  # nectar foraging bees
  rtriang(
    n = 10000,
    min = min_nectar,
    mode = mode_nectar,
    max = max_nectar
  ))

honey_mg_bee_day_nectar <- sample(honey_mg_bee_day_nectar)# shuffle their order
length(honey_mg_bee_day_nectar)# 10000
head(honey_mg_bee_day_nectar)

honey_g_bee_day_nectar<-honey_mg_bee_day_nectar/1000   # convert to g day-1

hist(honey_g_bee_day_nectar,
     probability = TRUE,
     main = "Honey consumption (normal distribution arround castes)",
     xlab = expression("Honey consumption (" * g~bee^{-1}~day^{-1} * ")"),
     ylab = "Proportion",
     col = "skyblue",
     border = "black",
     breaks = 100)

# The following will be used to randomly select a honey consumption rate for a bee in the hive
sample(honey_g_bee_day_nectar, 1)





################################################################################
# PREPARE HONEY RESIDUE DATA FOR MAIN ANLAYSIS
################################################################################

# Propetamphos is removed as their are no toxicity endpoints (LD50) for this PPP.

combined_data_long_format_noPropetamphos <-
  subset(
    combined_data_long_format,
    Pesticide != "Propetamphos"
  )

combined_data_long_format_noPropetamphos <-
  combined_data_long_format_noPropetamphos[
    order(combined_data_long_format_noPropetamphos$Sample.ID),
  ]

combined_data_long_format_noPropetamphos$Sample_no <-
  c(
    1,
    cumsum(
      diff(
        combined_data_long_format_noPropetamphos$Sample.ID
      ) != 0
    ) + 1
  )

SIM <- 5000

sample_list <- split(
  combined_data_long_format_noPropetamphos,
  combined_data_long_format_noPropetamphos$Sample_no
)

################################################################################
# FUNCTION 1 - deriving pesticide level risk using Monte-Carlo simulations

# The following function calculates distributions of risk quotient (exposure 
# to pesticides for a bee though the consumption of stored hive honey /  toxicity) 
# for 2500 simulations (SIM).  This is done for each pesticide within each honey
# sample, wit a single honey sample from each site.   Exposure is the product of
# a daily consumption of sugar (drawn from the distribution of honey consumption
# defined above, in g day-1) X reported residue in honey sample (ng g-1 w/w).  
# For each estimate of risk (from 2500 simulations) the hazard (either LD50 or 
# NOED originates from the distribution of these values as defined above).
#  from this we produce for each honey sample and each pesticide in that honey
# sample the mean, median and 90th percentile RQs.
################################################################################

run_pesticide_RQ <- function(
    sample_list,
    toxicity_distribution,
    exposure_distribution,
    SIM = 2500,
    progress_title = "Running"
){
  
  results_list <- vector(
    "list",
    length(sample_list)
  )
  
  pb <- txtProgressBar(
    min = 0,
    max = length(sample_list),
    style = 3
  )
  
  for(sample in seq_along(sample_list)){
    
    setTxtProgressBar(pb, sample)
    
    sample_subset <- sample_list[[sample]]
    
    n_pesticides <- nrow(sample_subset)
    
    tmp <- matrix(
      NA,
      nrow = n_pesticides,
      ncol = SIM + 7
    )
    
    sample_id <- sample_subset$Sample.ID[1]
    sample_no <- sample_subset$Sample_no[1]
    
    for(i in seq_len(n_pesticides)){
      
      pesticide <-
        as.character(sample_subset$Pesticide[i])
      
      pesticide_type <-
        as.character(sample_subset$Type[i])
      
      residue_honey <-
        sample_subset$ng_g_honey[i] / 1000
      
      toxicity <-
        sample(
          toxicity_distribution[[pesticide]],
          SIM,
          replace = TRUE
        )
      
      exposure <-
        residue_honey *
        sample(
          exposure_distribution,
          SIM,
          replace = TRUE
        )
      
      pesticide_RQ <- exposure / toxicity
      
      tmp[i,1] <- sample_id
      tmp[i,2] <- sample_no
      tmp[i,3] <- pesticide
      tmp[i,4] <- pesticide_type
      tmp[i,5] <- mean(pesticide_RQ)
      tmp[i,6] <- median(pesticide_RQ)
      tmp[i,7] <- quantile(pesticide_RQ,0.9)
      
      tmp[i,8:(SIM+7)] <- pesticide_RQ
    }
    
    results_list[[sample]] <- tmp
  }
  
  close(pb)
  
  as.data.frame(
    do.call(
      rbind,
      results_list
    )
  )
}

################################################################################
# FUNCTION 2 -  deriving summary sample level risk and numebr of active ingredients

# This function is used to take the data derived from function run_pesticide_RQ
# above  which produces distributions or Risk quotient (RQ) for each pesticide in each honey 
#  sample and combined those under an assumption of additive toxicity to derive
# an overall RQ distribution across all pesticides in a honey samples as well as 
# the total number of pesticides active ingredients from either
# fungicides, herbicides or insecticides.  For the overall distribution  of RQs
# again a mean, median and  90th percentile value is derived.   These represent
# the aggregate risk accorss all pesticides foudn within a honey sample to which
# the bees within a hive are exposed to.
################################################################################

aggregate_sample_RQ <- function(
    pesticide_df,
    SIM,
    loc_threshold,
    include_ai_counts = FALSE
){
  
  sample_list <- split(
    pesticide_df,
    pesticide_df$Sample_no
  )
  
  out_list <- lapply(
    sample_list,
    function(sample_subset){
      
      sim_matrix <-
        as.matrix(
          sample_subset[,8:(SIM+7)]
        )
      
      storage.mode(sim_matrix) <- "numeric"
      
      rq_dist <- colSums(sim_matrix)
      
      out <- data.frame(
        Sample.ID =
          sample_subset$Sample.ID[1],
        
        Sample_no =
          sample_subset$Sample_no[1],
        
        Mean_RQ =
          mean(rq_dist),
        
        Median_RQ =
          median(rq_dist),
        
        P90_RQ =
          quantile(
            rq_dist,
            0.9
          ),
        
        Over_LOC =
          mean(
            rq_dist > loc_threshold
          )
      )
      
      if(include_ai_counts){
        
        out$Insecticide_N_a.i. <-
          sum(sample_subset$type == "Insecticide")
        
        out$Herbicide_N_a.i. <-
          sum(sample_subset$type == "Herbicide")
        
        out$Fungicide_N_a.i. <-
          sum(sample_subset$type == "Fungicide")
        
        out$Pesticide_N_a.i. <-
          nrow(sample_subset)
      }
      
      out
    }
  )
  
  do.call(
    rbind,
    out_list
  )
}

################################################################################
# Acute risk based on a LD50 oral values

# the following derives  risk quotients based on the LD50 acute toxicity metrics

#  Honey consumption is based on bees within the whole hive, including nest
# (e.g. nurse bees), pollen foragers and nectar foragers.  Of these nectar 
# foragers consume the most stored hive sugars for energy when foraging at
# distance from the hive.
################################################################################

acuteRQ_siteXpesticide_dist <-
  run_pesticide_RQ(
    sample_list,
    LD50_distribution_sims,
    honey_g_bee_day_triangular_50perc,
    SIM
  )

colnames(acuteRQ_siteXpesticide_dist)[1:7] <-
  c(
    "Sample.ID",
    "Sample_no",
    "Pesticide",
    "type",
    "RQ_mean_acute",
    "RQ_median_acute",
    "RQ_90thPercentile_acute"
  )

acuteRQ_site_dist <-
  aggregate_sample_RQ(
    acuteRQ_siteXpesticide_dist,
    SIM,
    loc_threshold = 0.4,
    include_ai_counts = TRUE
  )

################################################################################

# chronic  risk based on a NOED oral values

# the following derives  risk quotients based on the NOED  toxicity metrics

#  Honey consumption is based on bees within the whole hive, including nest
# (e.g. nurse bees), pollen foragers and nectar foragers.  Of these nectar 
# foragers consume the most stored hive sugars for energy when foraging at
# distance from the hive.
################################################################################

chronicRQ_siteXpesticide_dist <-
  run_pesticide_RQ(
    sample_list,
    NOED_distribution_sims,
    honey_g_bee_day_triangular_50perc,
    SIM
  )

colnames(chronicRQ_siteXpesticide_dist)[1:7] <-
  c(
    "Sample.ID",
    "Sample_no",
    "Pesticide",
    "type",
    "RQ_mean_chronic",
    "RQ_median_chronic",
    "RQ_90thPercentile_chronic"
  )

chronicRQ_site_dist <-
  aggregate_sample_RQ(
    chronicRQ_siteXpesticide_dist,
    SIM,
    loc_threshold = 1
  )

################################################################################
# ACUTE NECTAR FORAGER

#  As above this is the derivation of risk quotients using acute toxicity 
# measures of LD50 oral. However, exposure is determined based on the stored 
# hive sugar (e.g. honey) consumption rates for nectar foraging bees.  While this
# class of bees represent only a proportion of the hive, they have the greatest
# consumption rates of stored hive sugars (e.g. honey) and so have the highest 
# exposure rates to pesticides in that honey.


################################################################################

acuteRQ_siteXpesticide_dist_NectarForager <-
  run_pesticide_RQ(
    sample_list,
    LD50_distribution_sims,
    honey_g_bee_day_nectar,
    SIM
  )

colnames(
  acuteRQ_siteXpesticide_dist_NectarForager
)[1:7] <-
  c(
    "Sample.ID",
    "Sample_no",
    "Pesticide",
    "type",
    "RQ_mean_acute_Nect_For",
    "RQ_median_acute_Nect_For",
    "RQ_90thPercentile_acute_Nect_For"
  )

acuteRQ_site_dist_NectarForager <-
  aggregate_sample_RQ(
    acuteRQ_siteXpesticide_dist_NectarForager,
    SIM,
    loc_threshold = 0.4
  )

################################################################################
# CHRONIC NECTAR FORAGER

#  As above this is the derivation of risk quotients using chronic toxicity 
# measures of NOED oral. However, exposure is determined based on the stored 
# hive sugar (e.g. honey) consumption rates for nectar foraging bees.  While this
# class of bees represent only a proportion of the hive, they have the greatest
# consumption rates of stored hive sugars (e.g. honey) and so have the highest 
# exposure rates to pesticides in that honey.


################################################################################

chronicRQ_siteXpesticide_dist_NectarForager <-
  run_pesticide_RQ(
    sample_list,
    NOED_distribution_sims,
    honey_g_bee_day_nectar,
    SIM
  )

colnames(
  chronicRQ_siteXpesticide_dist_NectarForager
)[1:7] <-
  c(
    "Sample.ID",
    "Sample_no",
    "Pesticide",
    "type",
    "RQ_mean_chronic_Nect_For",
    "RQ_median_chronic_Nect_For",
    "RQ_90thPercentile_chronic_Nect_For"
  )

chronicRQ_site_dist_NectarForager <-
  aggregate_sample_RQ(
    chronicRQ_siteXpesticide_dist_NectarForager,
    SIM,
    loc_threshold = 1
  )

################################################################################
# OVERALL SITE 9single honey sample) RESULTS

#  The following code aggregates the outputs above for subsequent analysis at a
# site resolution from which a single honey sample is derived.  This is based
# on an assumption of additive toxicity whereby the RQs of multiple pesticides in
# a honey sample are combined.
################################################################################

OVERALLRESULTS_site <- data.frame(
  
  Sample.ID =
    acuteRQ_site_dist$Sample.ID,
  
  Sample_no =
    acuteRQ_site_dist$Sample_no,
  
  RQ_mean_acute =
    acuteRQ_site_dist$Mean_RQ,
  
  RQ_median_acute =
    acuteRQ_site_dist$Median_RQ,
  
  RQ_90thPercentile_acute =
    acuteRQ_site_dist$P90_RQ,
  
  Over_LOC_0.4_acute =
    acuteRQ_site_dist$Over_LOC,
  
  Insecticide_N_a.i. =
    acuteRQ_site_dist$Insecticide_N_a.i.,
  
  Herbicide_N_a.i. =
    acuteRQ_site_dist$Herbicide_N_a.i.,
  
  Fungicide_N_a.i. =
    acuteRQ_site_dist$Fungicide_N_a.i.,
  
  Pesticide_N_a.i. =
    acuteRQ_site_dist$Pesticide_N_a.i.,
  
  RQ_mean_chronic =
    chronicRQ_site_dist$Mean_RQ,
  
  RQ_median_chronic =
    chronicRQ_site_dist$Median_RQ,
  
  RQ_90thPercentile_chronic =
    chronicRQ_site_dist$P90_RQ,
  
  Over_LOC_1_chronic =
    chronicRQ_site_dist$Over_LOC,
  
  RQ_mean_acute_Nect_For =
    acuteRQ_site_dist_NectarForager$Mean_RQ,
  
  RQ_median_acute_Nect_For =
    acuteRQ_site_dist_NectarForager$Median_RQ,
  
  RQ_90thPercentile_acute_Nect_For =
    acuteRQ_site_dist_NectarForager$P90_RQ,
  
  Over_LOC_0.4_acute_Nect_For =
    acuteRQ_site_dist_NectarForager$Over_LOC,
  
  RQ_mean_chronic_Nect_For =
    chronicRQ_site_dist_NectarForager$Mean_RQ,
  
  RQ_median_chronic_Nect_For =
    chronicRQ_site_dist_NectarForager$Median_RQ,
  
  RQ_90thPercentile_chronic_Nect_For =
    chronicRQ_site_dist_NectarForager$P90_RQ,
  
  Over_LOC_1_chronic_Nect_For =
    chronicRQ_site_dist_NectarForager$Over_LOC
)

################################################################################
# OVERALL PESTICIDE LEVEL RESULTS

# The following code aggregates above RQ results for the individual pesticides within
# each of the honey samples 
################################################################################

OVERALLRESULTS_pesticideXsite <-
  cbind(
    acuteRQ_siteXpesticide_dist[,1:7],
    chronicRQ_siteXpesticide_dist[,5:7],
    acuteRQ_siteXpesticide_dist_NectarForager[,5:7],
    chronicRQ_siteXpesticide_dist_NectarForager[,5:7]
  )

################################################################################
# SAVE RESULTS
################################################################################

write.csv(
  OVERALLRESULTS_site,
  "OVERALLRESULTS_site.csv",
  row.names = FALSE
)

write.csv(
  OVERALLRESULTS_pesticideXsite,
  "OVERALLRESULTS_pesticideXsite.csv",
  row.names = FALSE
)

################################################################################
# QUICK CHECK
################################################################################

head(OVERALLRESULTS_site)
head(OVERALLRESULTS_pesticideXsite)


#########################################################################################################################
#  Outputting overall  data for analysis
#  these are the outputted data files that are used in subsequent analysis
# from the initial RQ derivation phase of the analysis. The following are used in assessments
# of temporal trends in risk either at the level of the site across all pesticides within
# a sample, or for individual pesticides within a sample.


write.csv(OVERALLRESULTS_site,"overall_site_RQouput.csv")
write.csv(OVERALLRESULTS_pesticideXsite,"overall_siteXpesticide_RQoutput.csv")

OVERALLRESULTS_site<-read.csv("overall_site_RQouput.csv")
OVERALLRESULTS_pesticideXsite<-read.csv("overall_siteXpesticide_RQoutput.csv")

head(OVERALLRESULTS_site)
head(OVERALLRESULTS_pesticideXsite)




library(data.table)
#convert data frame to data table
dt <- setDT(OVERALLRESULTS_pesticideXsite)
head(dt)
OVERALLRESULTS_typeXsite <- dcast(dt,
                Sample.ID +	Sample_no	+	type
                ~ .,
                fun.aggregate = sum, 
                value.var = c('RQ_mean_acute', 'RQ_median_acute',	'RQ_90thPercentile_acute',	'RQ_mean_chronic',
                              'RQ_median_chronic',	'RQ_90thPercentile_chronic', 'RQ_mean_acute_Nect_For',
                              'RQ_median_acute_Nect_For', 'RQ_90thPercentile_acute_Nect_For', 'RQ_mean_chronic_Nect_For',
                              'RQ_median_chronic_Nect_For', 'RQ_90thPercentile_chronic_Nect_For' ))





write.csv(OVERALLRESULTS_typeXsite,"overall_typeXpesticide_RQouput.csv")


#########################################################################################################################
# READ IN DATA FRO TREND ANALYSIS OVER TIME 

# Format and combine results for final analysis

OVERALLRESULTS_site<-read.csv("overall_site_RQouput.csv")
OVERALLRESULTS_pesticideXsite<-read.csv("overall_siteXpesticide_RQoutput.csv")
OVERALLRESULTS_typeXsite<-read.csv("overall_typeXpesticide_RQouput.csv")
Site_data<-read.csv("Site_data.csv")

#  Merge risk data with site data information, e.g. arable  land cover surrounding samples, date, etc  
# theis reintroduces any site that 
OVERALLRESULTS_site_combined <- merge(Site_data,OVERALLRESULTS_site,by="Sample.ID", all=TRUE)
OVERALLRESULTS_pesticideXsite_combined <- merge(Site_data,OVERALLRESULTS_pesticideXsite,by="Sample.ID", all=TRUE)
OVERALLRESULTS_typeXsite_combined<- merge(Site_data,OVERALLRESULTS_typeXsite,by="Sample.ID", all=TRUE) 


# Replace NA with zero in residue columns
# Not every pestiide is dofound in every sampel. NA values for this to be replaced with zeros
# for subsequencet analysis.

library(dplyr)
# replacing missing values (NA) with 0 in a set of specified columns.
OVERALLRESULTS_site_combined <- OVERALLRESULTS_site_combined %>%
  mutate_at(vars('RQ_mean_acute',
                 'RQ_median_acute',
                 'RQ_90thPercentile_acute',
                 'Over_LOC_0.4_acute',
                 'Insecticide_N_a.i.',
                 'Herbicide_N_a.i.',
                 'Fungicide_N_a.i.',
                 'Pesticide_N_a.i.',
                 'RQ_mean_chronic',
                 'RQ_median_chronic',
                 'RQ_90thPercentile_chronic',
                 'Over_LOC_1_chronic',
                 'RQ_mean_acute_Nect_For',
                 'RQ_median_acute_Nect_For', 
                 'RQ_90thPercentile_acute_Nect_For', 
                 'Over_LOC_0.4_acute_Nect_For',
                 'RQ_mean_chronic_Nect_For',
                 'RQ_median_chronic_Nect_For', 
                 'RQ_90thPercentile_chronic_Nect_For',
                 "Over_LOC_1_chronic_Nect_For"
                 ), ~coalesce(., 0))



# replacing missing values (NA) with 0 in a set of specified columns.
OVERALLRESULTS_pesticideXsite_combined <- OVERALLRESULTS_pesticideXsite_combined %>%
  mutate_at(vars('RQ_mean_acute',
                 'RQ_median_acute',
                 'RQ_90thPercentile_acute',
                 'RQ_mean_chronic',
                 'RQ_median_chronic',
                 'RQ_90thPercentile_chronic',
                 'RQ_mean_acute_Nect_For',
                 'RQ_median_acute_Nect_For', 
                 'RQ_90thPercentile_acute_Nect_For', 
                 'RQ_mean_chronic_Nect_For',
                 'RQ_median_chronic_Nect_For', 
                 'RQ_90thPercentile_chronic_Nect_For'), ~coalesce(., 0))



# replacing missing values (NA) with 0 in a set of specified columns.
OVERALLRESULTS_typeXsite_combined <- OVERALLRESULTS_typeXsite_combined %>%
  mutate_at(vars('RQ_mean_acute',
                 'RQ_median_acute',
                 'RQ_90thPercentile_acute',
                 'RQ_mean_chronic',
                 'RQ_median_chronic',
                 'RQ_90thPercentile_chronic',
                 'RQ_mean_acute_Nect_For',
                 'RQ_median_acute_Nect_For', 
                 'RQ_90thPercentile_acute_Nect_For', 
                 'RQ_mean_chronic_Nect_For',
                 'RQ_median_chronic_Nect_For', 
                 'RQ_90thPercentile_chronic_Nect_For'), ~coalesce(., 0))


# these data of combined RQs (site level, type level, and individual pesticide level)
# are written to the following files. These will be read in for final anlaysis.

write.csv(OVERALLRESULTS_site_combined, "FINAL_SITE_DATA.csv")
write.csv(OVERALLRESULTS_typeXsite_combined, "FINAL_TYPE_DATA.csv")
write.csv(OVERALLRESULTS_pesticideXsite_combined, "FINAL_PESTICIDE_DATA.csv")


# NOTE -  not all samples will have pesticide residues
# $Pesticide =  NA =  sample with no pesticide
#  $Type   =  NA  = sample with no fungicide, Herbicide or Insecticide




################################################################################

#  Analysis presented in the main paper

################################################################################
#  READ DATA FOR RQ trend analysis as presented in the paper

#  These data files are derived above.  The ones used are provided as part of the
#  GitHub repository and can be uploaded directly.

OVERALLRESULTS_site_combined<- read.csv("FINAL_SITE_DATA.csv")
OVERALLRESULTS_typeXsite_combined<- read.csv("FINAL_TYPE_DATA.csv")
OVERALLRESULTS_pesticideXsite_combined<-read.csv( "FINAL_PESTICIDE_DATA.csv")
Site_data<-read.csv("Site_data.csv")
Site_data_condensed<-Site_data[,c("Region", "Lab_number", "Sample.ID", "Treatment", "ArableHort" , "X", "Y")]
Site_data_condensed$ArableHort_zscale<-scale(Site_data_condensed$ArableHor)
head(Site_data_condensed)
library(ggplot2)
library(dplyr)
library(tidyverse)


##################################################################################
# average arable cover

head(OVERALLRESULTS_site_combined)
nrow(OVERALLRESULTS_site_combined)
mean_value <- mean(OVERALLRESULTS_site_combined$ArableHort, na.rm = TRUE)
median_value <- median(OVERALLRESULTS_site_combined$ArableHort, na.rm = TRUE)
std_error <- sd(OVERALLRESULTS_site_combined$ArableHort, na.rm = TRUE) / sqrt(length(na.omit(OVERALLRESULTS_site_combined$ArableHort)))
quantiles <- quantile(OVERALLRESULTS_site_combined$ArableHort, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)  # 25th, 50th (median), and 75th percentile

list(
  Mean = mean_value,
  Median = median_value,
  Standard_Error = std_error,
  Quantiles = quantiles
)
################################################################################
################################################################################

#  Main graphs and analysis as presented in paper

################################################################################
#    Number of active ingredients in arable situations

library(ggplot2)
library(dplyr)

#  Select data from arable sites only - not required for this data set, but useful if non-arable data 
# is to be included in sample data as has been done for previous iterations of the report.

head(OVERALLRESULTS_pesticideXsite_combined)


Arable_overal<-OVERALLRESULTS_pesticideXsite_combined
Arable_overal$YEAR<-as.factor(Arable_overal$YEAR)

nrow(Arable_overal)

Arable_overal$ones<-1    #  add a column of 1 values for the pivot table to work off to calculate the number of pesticides in a sample
#convert any sample with no pesticides to have a value of zero
unique(Arable_overal$ones)
Arable_overal$ones[is.na(Arable_overal$type)] <- 0
unique(Arable_overal$ones)


head(Arable_overal, 20  )
unique(Arable_overal$Lab_number)
unique(Arable_overal$type)
#conver


pivot_data<- Arable_overal %>%
  group_by(Lab_number, YEAR, Treatment) %>% 
  summarize(actives_count = sum(ones))

log(1)

pivot_data$data_to_plot<-log((pivot_data$actives_count+1),2)   #  data to plot -  in this case log 2 transformed

nrow(pivot_data)

graph_means<- pivot_data%>%
  group_by(YEAR, Treatment) %>%
  summarise(mean_value = mean(data_to_plot),
            se_value = sd(data_to_plot) / sqrt(length(data_to_plot)),
            lower_ci = mean(data_to_plot) - 1.96 * sd(data_to_plot) / sqrt(n()),
            upper_ci = mean(data_to_plot) + 1.96 * sd(data_to_plot) / sqrt(n())
  )


ggplot(  pivot_data,  aes(x = YEAR,  y = data_to_plot  )) +
  # Raw data points (lighter colours)
  geom_point(    aes(colour = Treatment),  position = position_jitter(width = 0.2, height = 0),     size = 3,    alpha = 0.6  ) +
  # Mean trend lines (darker colours)
  geom_line(    data = graph_means,    aes(  x = YEAR,  y = mean_value,group = Treatment,colour = Treatment),     linewidth = 2  ) +
  # Error bars (same darker colours as lines)
  geom_errorbar(    data = graph_means,    aes(   x = YEAR,      y = mean_value,
                                                  ymin = mean_value - se_value,      ymax = mean_value + se_value,      colour = Treatment    ),
                    width = 0.4,    linewidth = 2  ) +
  scale_color_manual(values = c(  "May" = "coral4", "Aug"= "grey15")  ) +
  geom_hline(    yintercept = 0,    linetype = "solid",    color = "gray20"  ) +
  geom_vline(    xintercept = 0.5,    linetype = "solid",    color = "gray20"  ) +
  labs(    x = "Year",    y = expression("Number of pesticides (1+ " * log[2] * ")") ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(      size = 20,      face = "bold"    ),
    axis.title.y = element_text(      size = 20,      face = "bold"    ),
    legend.text = element_text(size = 18),    legend.title = element_text(size = 20)  ) +
  guides(
    colour = guide_legend(title = NULL)
  )




#  Analysis pesticide active ingredient number.

OVERALLRESULTS_site_combined$YEAR<-as.factor(OVERALLRESULTS_site_combined$YEAR)
OVERALLRESULTS_site_combined$ArableHort_Zscalled <- scale(OVERALLRESULTS_site_combined$ArableHort)   # arable cover scales mean 0, SD =1

OVERALLRESULTS_site_combined$Insecticide_N_a.i.
OVERALLRESULTS_site_combined$ArableHort_Zscalled
OVERALLRESULTS_site_combined$ArableHort
OVERALLRESULTS_site_combined$YEAR
unique(OVERALLRESULTS_site_combined$Region)


m_full<-glmer(Pesticide_N_a.i.~ ArableHort_Zscalled + YEAR + Treatment +
                  (1|Region), data=OVERALLRESULTS_site_combined, family=poisson)
 # model suggests rescalling  - use z score rescaled arable cover
simulationOutput<-simulateResiduals(fittedModel=m_full, plot=F)
plot(simulationOutput) # not perfect but acceptable

#Residuals look poor -  trying a direct log transformation

m_month<-glmer(Pesticide_N_a.i.~ ArableHort_Zscalled +YEAR + 
                  (1|Region), data=OVERALLRESULTS_site_combined, family=poisson)

m_arable<-glmer(Pesticide_N_a.i.~ YEAR + Treatment +
                  (1|Region), data=OVERALLRESULTS_site_combined, family=poisson)

m_year<-glmer(Pesticide_N_a.i.~ ArableHort_Zscalled +Treatment +
                (1|Region), data=OVERALLRESULTS_site_combined, family=poisson)


m_int<-glmer(Pesticide_N_a.i.~ 1 +
               (1|Region), data=OVERALLRESULTS_site_combined, family=poisson)

anova(m_full, m_month)

anova(m_full, m_year)
anova(m_full, m_arable)
anova(m_year, m_int)

summary(m_full)




###########################################################################################
#   Total mass of active ingredients 


residue <- as.matrix(read.csv(file = "residue.csv", header = TRUE, row.names=1))
head(residue)
chemical_properties<-read.csv("Chemical_property.csv")   #  chemical property data e.g. type, DT50 and solubility
site_data<-read.csv("Site_data.csv")

# conver matrix residue data to long format
residue[is.na(residue)] <- 0    #  replace NA values with zero
residue_long <- as.data.frame(as.table(residue))
colnames(residue_long ) <- c("Sample.ID", "Pesticide", "ng_g_honey")
nrow(residue_long)
# remove rows with zero values
#residue_long_nozero <- residue_long[apply(residue_long!=0, 1, all),]
#nrow(residue_long_nozero)
#unique(residue_long_nozero$Pesticide)
#head(residue_long_nozero )
# We use LoD and LoQ as derived for each year of sampling.

combined_data_long_format<-merge(site_data, residue_long, by.y="Sample.ID", all.y=TRUE)  #  combine long format residue data with site data
nrow(combined_data_long_format)
unique(combined_data_long_format$Pesticide)
head(combined_data_long_format,10)
combined_data_long_format[!complete.cases(combined_data_long_format), ]  # checking for rows with missing values

#unique(chemical_properties$Pesticide)
#combined_data_long_format<-merge(combined_data_long_format, chemical_properties, by.x="Pesticide", all.x=TRUE) # combine long format residue data with pesticide product data
#head(combined_data_long_format)
#unique(combined_data_long_format$Type)

Arable_overal_pesticide_mass_PIVOT<- combined_data_long_format %>%
  group_by(Sample.ID, YEAR, Treatment) %>%
  summarise( ng_g_honey = sum(ng_g_honey))

Arable_overal_pesticide_mass_PIVOT$log2_ng_g_honey<-log((1+Arable_overal_pesticide_mass_PIVOT$ng_g_honey),2)
head(Arable_overal_pesticide_mass_PIVOT)
nrow(Arable_overal_pesticide_mass_PIVOT)


#-----------------------------------------------------------------------------------
# graph  for pesticide mass split by fungicides, herbicides and insecticides
graph_means<- Arable_overal_pesticide_mass_PIVOT %>%
  group_by(YEAR, Treatment) %>%
  summarise(mean_value = mean(log2_ng_g_honey ),
            se_value = sd(log2_ng_g_honey ) / sqrt(length(log2_ng_g_honey )),
            lower_ci = mean(log2_ng_g_honey ) - 1.96 * sd(log2_ng_g_honey ) / sqrt(n()),
            upper_ci = mean(log2_ng_g_honey ) + 1.96 * sd(log2_ng_g_honey ) / sqrt(n())
  )

graph_means$YEAR<-as.factor(graph_means$YEAR)

head(Arable_overal_pesticide_mass_PIVOT)
Arable_overal_pesticide_mass_PIVOT$YEAR<-as.factor(Arable_overal_pesticide_mass_PIVOT$YEAR)
unique(Arable_overal_pesticide_mass_PIVOT$YEAR)
unique(Arable_overal_pesticide_mass_PIVOT$Treatment)


ggplot(  Arable_overal_pesticide_mass_PIVOT,  aes(x = YEAR,  y = log2_ng_g_honey  )) +
  # Raw data points (lighter colours)
  geom_point(    aes(colour = Treatment),  position = position_jitter(width = 0.2, height = 0),     size = 2.5,    alpha = 0.6  ) +
  # Mean trend lines (darker colours)
  geom_line(    data = graph_means,    aes(  x = YEAR,  y = mean_value,group = Treatment,colour = Treatment),     linewidth = 2  ) +
  # Error bars (same darker colours as lines)
  geom_errorbar(    data = graph_means,    aes(   x = YEAR,      y = mean_value,
                   ymin = mean_value - se_value,      ymax = mean_value + se_value,      colour = Treatment    ),
                    width = 0.4,    linewidth = 2  ) +
  scale_color_manual(values = c(  "Aug" = "coral4", "May"= "grey15")  ) +
  geom_hline(    yintercept = 0,    linetype = "solid",    color = "gray20"  ) +
  geom_vline(    xintercept = 0.5,    linetype = "solid",    color = "gray20"  ) +
  labs(    x = "Year",    y = expression(      "Mass of pesticides (" *  log[2] *    " ng g"^{-1} *        ")"    )  ) +

  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(      size = 20,      face = "bold"    ),
    axis.title.y = element_text(      size = 20,      face = "bold"    ),
    legend.text = element_text(size = 18),    legend.title = element_text(size = 20)  ) +
  guides(
    colour = guide_legend(title = NULL)
  )


mass_of_actives<- merge(Site_data_condensed,Arable_overal_pesticide_mass_PIVOT,by="Sample.ID", all=TRUE)
nrow(mass_of_actives)
head(mass_of_actives)
unique(mass_of_actives$ng_g_honey)  



pivot_data_overall<- Arable_overal_pesticide_mass_PIVOT %>%
  group_by( Sample.ID, YEAR) %>% 
  summarize(mass = sum(ng_g_honey))   # summed mass in ng g 

# analysis 
mass_of_actives[!complete.cases(mass_of_actives), ] #  The merge has not included year for sample with zero mass of actives
mass_of_actives[424, "YEAR"] <- 2024
mass_of_actives[325, "YEAR"] <- 2023
mass_of_actives[380, "YEAR"] <- 2023

mass_of_actives$YEAR<-as.factor(mass_of_actives$YEAR)


m_full<-lmer(log(mass+1) ~ YEAR + ArableHort_zscale + Treatment +
               (1|Region), data=mass_of_actives)
simulationOutput<-simulateResiduals(fittedModel=m_full, plot=F)
plot(simulationOutput) # OK

m_arable<-lmer(log(mass+1) ~ YEAR  + Treatment +
               (1|Region), data=mass_of_actives)

m_month<-lmer(log(mass+1) ~ YEAR  +ArableHort_zscale +
                 (1|Region), data=mass_of_actives)

m_year<-lmer(log(mass+1) ~ ArableHort_zscale + Treatment +
                 (1|Region), data=mass_of_actives)

m_int<-lmer(log(mass+1) ~ 1+
              (1|Region), data=mass_of_actives)

anova(m_full, m_year)
anova(m_full, m_month)
anova(m_full, m_arable)


summary(m_full)




#########################################################################################################
# Plotting annual overall trend line in RQ (actue and chronic)

#  Select data from arable sites only
Arable_overal<-OVERALLRESULTS_site_combined
head(Arable_overal)
Arable_overal$YEAR<-as.factor(Arable_overal$YEAR)
Arable_overal$ArableHort_Zscalled<-scale(Arable_overal$ArableHort)

sum(Arable_overal$RQ_90thPercentile_acute == 0, na.rm = TRUE) # three values that are 0

Arable_overal_no_zero <- Arable_overal[Arable_overal$RQ_90thPercentile_acute != 0, ]   #  rmeove the three sites with zero values
sum(Arable_overal_no_zero$RQ_90thPercentile_acute == 0, na.rm = TRUE) # three values that are 0

head(Arable_overal_no_zero)
# YEar overal acute 90th pecentile

Arable_overal_no_zero$data_to_plot<-log(Arable_overal_no_zero$RQ_90thPercentile_acute,2)   #  plotting data
head(Arable_overal_no_zero)
graph_means<- Arable_overal_no_zero %>%
  group_by(YEAR, Treatment ) %>%
  summarise(mean_value = mean(data_to_plot),
            se_value = sd(data_to_plot) / sqrt(length(data_to_plot)),
            lower_ci = mean(data_to_plot) - 1.96 * sd(data_to_plot) / sqrt(n()),
            upper_ci = mean(data_to_plot) + 1.96 * sd(data_to_plot) / sqrt(n())
  )


ggplot(  Arable_overal_no_zero,  aes(    x = YEAR,    y = data_to_plot  )) +
    # Raw data points
  geom_point(    aes(colour = Treatment),    position = position_jitter(width = 0.2, height = 0),
    size = 3,    alpha = 0.6  ) +
    # Mean trend lines
  geom_line(data = graph_means,  aes(x = YEAR,y = mean_value, group = Treatment,
      colour = Treatment),linewidth = 2  ) +
    # Mean points
  geom_point(data = graph_means,  aes(x = YEAR,  y = mean_value,colour = Treatment),
    size = 4) +
    # Standard error bars
  geom_errorbar(data = graph_means,   aes(x = YEAR,  y = mean_value,  ymin = mean_value - se_value,
      ymax = mean_value + se_value,  colour = Treatment   ),  width = 0.4,linewidth = 2  ) +
    # Colours
  scale_color_manual( values = c(  "Aug" = "coral4",    "May" = "grey15"  )  ) +
    # Reference lines
  geom_hline( yintercept = 0,linetype = "solid",color = "gray20") +
    geom_vline(    xintercept = 0.5,  linetype = "solid",   color = "gray20"  ) +
    #  Level of Concern
  geom_hline(    yintercept = log(0.4, 2),    linetype = "dashed",    color = "firebrick",  linewidth = 1.5  ) +
    # Labels
  labs(    x = "Year",    y = expression(      "Acute RQ 90th Percentile (" *  log[2] * " RQ)"    )  ) +
  coord_cartesian(ylim = c(-23, 2.5)) +
    # Theme
  theme_minimal() +
    theme(    axis.text.x = element_text(size = 18),    axis.text.y = element_text(size = 18),
        axis.title.x = element_text(      size = 20,      face = "bold"    ),
        axis.title.y = element_text(      size = 22,      face = "bold",      colour = "black"    ),
        legend.text = element_text(size = 18),    legend.title = element_text(size = 20)  ) +
    guides(    colour = guide_legend(title = NULL)  )


library(glmmTMB)

# trying a 10x transformation to stabalise convergence -  reflecting the very small values of some RQs
tweedie_full <- glmmTMB((RQ_90thPercentile_acute*10) ~ YEAR + Treatment  + ArableHort_Zscalled +
                            (1|Region),                # Mean structure
                          tweedie(link = "log"), # Tweedie family with log link
                          data = Arable_overal)
simulationOutput<-simulateResiduals(fittedModel=tweedie_full, plot=F)
plot(simulationOutput)  # This is acceptable

summary(tweedie_full)



tweedie_year <- glmmTMB((RQ_90thPercentile_acute*10) ~ Treatment  + ArableHort_Zscalled +
                                 (1|Region),                # Mean structure
                               tweedie(link = "log"), # Tweedie family with log link
                               data = Arable_overal)

tweedie_arable <- glmmTMB((RQ_90thPercentile_acute*10) ~ YEAR + Treatment  +
                                 (1|Region),                # Mean structure
                               tweedie(link = "log"), # Tweedie family with log link
                               data = Arable_overal)

tweedie_month <- glmmTMB((RQ_90thPercentile_acute*10) ~ ArableHort_Zscalled + YEAR +
                            (1|Region),                # Mean structure
                          tweedie(link = "log"), # Tweedie family with log link
                          data = Arable_overal)



tweedie_int <- glmmTMB((RQ_90thPercentile_acute*10) ~ 1 +
                                   (1|Region),                # Mean structure
                                 tweedie(link = "log"), # Tweedie family with log link
                                 data = Arable_overal)

anova(tweedie_full, tweedie_year)
anova(tweedie_full,tweedie_arable)
anova(tweedie_full,tweedie_month)

summary(tweedie_full)



#--------------------------------------------------------------------------------------------   
#90th percentile chronic year overall

Arable_overal<-OVERALLRESULTS_site_combined
Arable_overal$YEAR<-as.factor(Arable_overal$YEAR)
Arable_overal$ArableHort_Zscalled<-scale(Arable_overal$ArableHort)

sum(Arable_overal$RQ_90thPercentile_chronic == 0, na.rm = TRUE) # three values that are 0

Arable_overal_no_zero <- Arable_overal[Arable_overal$RQ_90thPercentile_chronic != 0, ]
sum(Arable_overal_no_zero$RQ_90thPercentile_chronic == 0, na.rm = TRUE) # three values that are 0

Arable_overal_no_zero$data_to_plot<-log(Arable_overal_no_zero$RQ_90thPercentile_chronic,2)   #  plotting data

graph_means<- Arable_overal_no_zero %>%
  group_by(YEAR, Treatment) %>%
  summarise(mean_value = mean(data_to_plot),
            se_value = sd(data_to_plot) / sqrt(length(data_to_plot)),
            lower_ci = mean(data_to_plot) - 1.96 * sd(data_to_plot) / sqrt(n()),
            upper_ci = mean(data_to_plot) + 1.96 * sd(data_to_plot) / sqrt(n())
  )

ggplot(  Arable_overal_no_zero,  aes(    x = YEAR,    y = data_to_plot  )) +
  # Raw data points
  geom_point(    aes(colour = Treatment),    position = position_jitter(width = 0.2, height = 0),
                 size = 3,    alpha = 0.6  ) +
  # Mean trend lines
  geom_line(data = graph_means,  aes(x = YEAR,y = mean_value, group = Treatment,
                                     colour = Treatment),linewidth = 2  ) +
  # Mean points
  geom_point(data = graph_means,  aes(x = YEAR,  y = mean_value,colour = Treatment),
             size = 4) +
  # Standard error bars
  geom_errorbar(data = graph_means,   aes(x = YEAR,  y = mean_value,  ymin = mean_value - se_value,
                                          ymax = mean_value + se_value,  colour = Treatment   ),  width = 0.4,linewidth = 2  ) +
  # Colours
  scale_color_manual( values = c(  "Aug" = "coral4",    "May" = "grey15"  )  ) +
  # Reference lines
  geom_hline( yintercept = 0,linetype = "solid",color = "gray20") +
  geom_vline(    xintercept = 0.5,  linetype = "solid",   color = "gray20"  ) +
  #  Level of Concern
  geom_hline(    yintercept = log(1, 2),    linetype = "dashed",    color = "firebrick",  linewidth = 1.5  ) +
  # Labels
  labs(    x = "Year",    y = expression(      "Chronic RQ 90th Percentile (" *  log[2] * " RQ)"    )  ) +
  coord_cartesian(ylim = c(-17, 2.5)) +
  # Theme
  theme_minimal() +
  theme(    axis.text.x = element_text(size = 18),    axis.text.y = element_text(size = 18),
            axis.title.x = element_text(      size = 20,      face = "bold"    ),
            axis.title.y = element_text(      size = 22,      face = "bold",      colour = "black"    ),
            legend.text = element_text(size = 18),    legend.title = element_text(size = 20)  ) +
  guides(    colour = guide_legend(title = NULL)  )


# samples that exceed the level of concern of 1 for chronic riks

library(dplyr)

exceedance_LoC_chronic <- Arable_overal_no_zero %>%
  filter(RQ_90thPercentile_chronic > 1) %>%
  group_by(YEAR, Treatment) %>%
  summarise(
    n_exceedances = n(),
    .groups = "drop"
  )

exceedance_LoC_chronic 


# analysis
 head(Arable_overal_no_zero)


library(glmmTMB)
tweedie_full <- glmmTMB((RQ_90thPercentile_chronic) ~ YEAR + Treatment+  ArableHort_Zscalled +
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal)
simulationOutput<-simulateResiduals(fittedModel=tweedie_full, plot=F)
plot(simulationOutput)   #  OK


tweedie_month <- glmmTMB((RQ_90thPercentile_chronic) ~ YEAR + ArableHort_Zscalled + 
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal)
simulationOutput<-simulateResiduals(fittedModel=tweedie_full, plot=F)
plot(simulationOutput)
# This is acceptable

tweedie_year <- glmmTMB((RQ_90thPercentile_chronic) ~ Treatment+  ArableHort_Zscalled +
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal)

tweedie_arable <- glmmTMB((RQ_90thPercentile_chronic) ~ YEAR + Treatment +
                            (1|Region),                # Mean structure
                          tweedie(link = "log"), # Tweedie family with log link
                          data = Arable_overal)



tweedie_int <- glmmTMB((RQ_90thPercentile_chronic) ~ 1 +
                         (1|Region),                # Mean structure
                       tweedie(link = "log"), # Tweedie family with log link
                       data = Arable_overal)

anova(tweedie_full, tweedie_year)
anova(tweedie_full,tweedie_arable)
anova(tweedie_full,tweedie_month)
summary(tweedie_full)



################################################################################################################
#  graphs by RQ for pesticide active ingredients
#----------------------------------------------------------------------------
# Currently approved insecticides
#  Select data from arable sites only
#  Note I have included permeation as its still widely used in the UK, albeit not for agricultural purposes
Arable_overal<-OVERALLRESULTS_pesticideXsite_combined
head(Arable_overal)

Arable_overal$YEAR<-as.factor(Arable_overal$YEAR)
unique(Arable_overal$Pesticide)   #  note NA indicates where there is no residue data for a sample



Arable_overal_insecticide<- Arable_overal[Arable_overal$Pesticide %in% c("Pirimicarb", "Cypermethrin", "Deltamethrin", "Esfenvalerate",
                                                                         "Lambda.cyhalothrin", "Tau.fluvalinate", "Permethrin"), ]

head(Arable_overal_insecticide)
unique(Arable_overal_insecticide$Pesticide)    

#NOTE MAY NEED TO CORRECT DATA FRAME AS ITS ONLY PRODUCING A MEAN OF SITES WHERE THE PESTIICED TYPE WAS FOUND

# Plotting a single year trend line and SE value


Arable_overal_insecticide$data_to_plot<-log(Arable_overal_insecticide$RQ_90thPercentile_chronic,2)    #  data to plot -  in this case log 2 transformed


graph_means<- Arable_overal_insecticide %>%
  group_by(YEAR, Pesticide) %>%
  summarise(mean_value = mean(data_to_plot),
            se_value = sd(data_to_plot) / sqrt(length(data_to_plot)),
            lower_ci = mean(data_to_plot) - 1.96 * sd(data_to_plot) / sqrt(n()),
            upper_ci = mean(data_to_plot) + 1.96 * sd(data_to_plot) / sqrt(n())
  )

#Some sites have no SE
graph_means[is.na(graph_means)] <- 0

unique(Arable_overal_insecticide$Pesticide)

ggplot(  Arable_overal_insecticide,  aes(  x = YEAR,y = data_to_plot  )) +
    # Raw data points
  geom_point(   aes(colour = Pesticide),    position = position_jitter(width = 0.2, height = 0),    size = 3,   alpha = 0.6  ) +
    # Mean trend lines
  geom_line(data = graph_means,   aes(  x = YEAR,  y = mean_value,  group = Pesticide,  colour = Pesticide), linewidth = 2) +
    # Mean points
  geom_point(  data = graph_means,  aes(x = YEAR,  y = mean_value,colour = Pesticide  ),  size = 4) +
    # Standard error bars
  geom_errorbar(data = graph_means, aes(  x = YEAR,  y = mean_value,
    ymin = mean_value - se_value,   ymax = mean_value + se_value, colour = Pesticide),    width = 0.4,    linewidth = 2  ) +
    # Colours
  scale_color_manual(
    values = c(
      "Cypermethrin"       = "orange3",
      "Deltamethrin"       = "cadetblue4",
      "Esfenvalerate"      = "dodgerblue4",
      "Lambda.cyhalothrin" = "red3",
      "Tau.fluvalinate"    = "coral4",
      "Permethrin"         = "grey15",
      "Pirimicarb"         = "grey"
    )  ) +
    # Reference lines
  geom_hline( yintercept = 0, linetype = "solid",   color = "gray20") +
    geom_vline(    xintercept = 0.5,    linetype = "solid",    color = "gray20"  ) +
    # Acute Level of Concern
  geom_hline(    yintercept = log(1, 2),    linetype = "dashed",    color = "firebrick",    linewidth = 1.5  ) +
    # Labels
  labs(    x = "Year",    y = expression( "Chronic RQ 90th Percentile (" *  log[2] *  " RQ)"    )  ) +
  coord_cartesian(ylim = c(-17, 2)) +
    # Theme
  theme_minimal() +
    theme(    axis.text.x = element_text(size = 18),    axis.text.y = element_text(size = 18),
        axis.title.x = element_text(      size = 20,      face = "bold"    ),
        axis.title.y = element_text(      size = 22,      face = "bold",      colour = "black"    ),
        legend.text = element_text(size = 14),    legend.title = element_text(size = 20), legend.position = "right"  ) +
    guides(    colour = guide_legend(title = NULL)  )


library(dplyr)

# total frequency accross all samples
Arable_overal_insecticide %>%
  filter(RQ_90thPercentile_chronic > 0) %>%
  group_by(Pesticide) %>%
  summarise(
    n_exceedances = n(),
    .groups = "drop"
  )

#Pesticide          n_exceedances
#1 Cypermethrin                 134
#2 Deltamethrin                  66
#3 Esfenvalerate                 16
#4 Lambda.cyhalothrin            33
#5 Permethrin                   245
#6 Pirimicarb                    10
#7 Tau.fluvalinate              399


#  focusing only on three commonest pyrethoids cypermethrin, permethrin and tau.fluvalinate
# as well as clothianidin as neonicotinoid of high frequency


Arable_overal_insecticide<- Arable_overal[Arable_overal$Pesticide %in% c("Cypermethrin", "Tau.fluvalinate", "Permethrin", "Clothianidin"), ]

head(Arable_overal_insecticide)
unique(Arable_overal_insecticide$Pesticide)    

#NOTE MAY NEED TO CORRECT DATA FRAME AS ITS ONLY PRODUCING A MEAN OF SITES WHERE THE PESTIICED TYPE WAS FOUND

# Plotting a single year trend line and SE value


Arable_overal_insecticide$data_to_plot<-log(Arable_overal_insecticide$RQ_90thPercentile_chronic,2)    #  data to plot -  in this case log 2 transformed


graph_means<- Arable_overal_insecticide %>%
  group_by(YEAR, Pesticide) %>%
  summarise(mean_value = mean(data_to_plot),
            se_value = sd(data_to_plot) / sqrt(length(data_to_plot)),
            lower_ci = mean(data_to_plot) - 1.96 * sd(data_to_plot) / sqrt(n()),
            upper_ci = mean(data_to_plot) + 1.96 * sd(data_to_plot) / sqrt(n())
  )

#Some sites have no SE
graph_means[is.na(graph_means)] <- 0

unique(Arable_overal_insecticide$Pesticide)

ggplot(  Arable_overal_insecticide,  aes(  x = YEAR,y = data_to_plot  )) +
  # Raw data points
  geom_point(   aes(colour = Pesticide),    position = position_jitter(width = 0.2, height = 0),    size = 3,   alpha = 0.6  ) +
  # Mean trend lines
  geom_line(data = graph_means,   aes(  x = YEAR,  y = mean_value,  group = Pesticide,  colour = Pesticide), linewidth = 2) +
  # Mean points
  geom_point(  data = graph_means,  aes(x = YEAR,  y = mean_value,colour = Pesticide  ),  size = 4) +
  # Standard error bars
  geom_errorbar(data = graph_means, aes(  x = YEAR,  y = mean_value,
                                          ymin = mean_value - se_value,   ymax = mean_value + se_value, colour = Pesticide),    width = 0.4,    linewidth = 2  ) +
  # Colours
  scale_color_manual(
    values = c(
      "Cypermethrin"       = "red3",
      "Permethrin"      = "dodgerblue4",
      "Tau.fluvalinate"    = "orange3",
      "Clothianidin"         = "grey15"
    )  ) +
  # Reference lines
  geom_hline( yintercept = 0, linetype = "solid",   color = "gray20") +
  geom_vline(    xintercept = 0.5,    linetype = "solid",    color = "gray20"  ) +
  # Acute Level of Concern
  geom_hline(    yintercept = log(1, 2),    linetype = "dashed",    color = "firebrick",    linewidth = 1.5  ) +
  # Labels
  labs(    x = "Year",    y = expression( "Chronic RQ 90th Percentile (" *  log[2] *  " RQ)"    )  ) +
  coord_cartesian(ylim = c(-17, 2)) +
  # Theme
  theme_minimal() +
  theme(    axis.text.x = element_text(size = 18),    axis.text.y = element_text(size = 18),
            axis.title.x = element_text(      size = 20,      face = "bold"    ),
            axis.title.y = element_text(      size = 22,      face = "bold",      colour = "black"    ),
            legend.text = element_text(size = 14),    legend.title = element_text(size = 20), legend.position = "right"  ) +
  guides(    colour = guide_legend(title = NULL)  )




insecticide_counts <- Arable_overal_insecticide %>%
  filter(RQ_90thPercentile_chronic > 0) %>%
  group_by(YEAR, Pesticide) %>%
  summarise(
    n_exceedances = n(),
    .groups = "drop"
  )

print(insecticide_counts, n=24)

insecticide_counts$year_continuous<-as.numeric(insecticide_counts$YEAR)

# Clothianidin
#resposne of risk

Clothianidin_RQchronic <- Arable_overal_insecticide %>% filter(Pesticide == "Clothianidin")

m_year<-lmer(log(RQ_90thPercentile_chronic) ~ YEAR  +
               (1|Region), data=Clothianidin_RQchronic)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-lmer(log(RQ_90thPercentile_chronic) ~ 1  +
              (1|Region), data=Clothianidin_RQchronic)
anova(m_int, m_year)
summary(m_year)

# Change in number of samples with residues over time

Clothianidin_count <- insecticide_counts %>% filter(Pesticide == "Clothianidin")

m_year<-glm(n_exceedances ~ year_continuous , data=Clothianidin_count)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-glm(n_exceedances ~ 1 , data=Clothianidin_count)
anova(m_int, m_year)
summary(m_year)


# Cypermethrin

Cypermethrin_RQchronic <- Arable_overal_insecticide %>% filter(Pesticide == "Cypermethrin")

m_year<-lmer(log(RQ_90thPercentile_chronic) ~ YEAR  +
               (1|Region), data=Cypermethrin_RQchronic)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-lmer(log(RQ_90thPercentile_chronic) ~ 1  +
              (1|Region), data=Cypermethrin_RQchronic)
anova(m_int, m_year)
summary(m_year)

Cypermethrin_count <- insecticide_counts %>% filter(Pesticide == "Cypermethrin")

m_year<-glm(n_exceedances ~ year_continuous , data=Cypermethrin_count)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-glm(n_exceedances ~ 1 , data=Cypermethrin_count)
anova(m_int, m_year)
summary(m_year)



# Permethrin
#resposne of risk

Permethrin_RQchronic <- Arable_overal_insecticide %>% filter(Pesticide == "Permethrin")

m_year<-lmer(log(RQ_90thPercentile_chronic) ~ YEAR  +
               (1|Region), data=Permethrin_RQchronic)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-lmer(log(RQ_90thPercentile_chronic) ~ 1  +
              (1|Region), data=Permethrin_RQchronic)
anova(m_int, m_year)
summary(m_year)

# Change in number of samples with residues over time

Permethrin_count <- insecticide_counts %>% filter(Pesticide == "Permethrin")

m_year<-glm(n_exceedances ~ year_continuous , data=Permethrin_count)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-glm(n_exceedances ~ 1 , data=Permethrin_count)
anova(m_int, m_year)
summary(m_year)

# Tau.fluvalinate
#resposne of risk

Tau.fluvalinate_RQchronic <- Arable_overal_insecticide %>% filter(Pesticide == "Tau.fluvalinate")

m_year<-lmer(log(RQ_90thPercentile_chronic) ~ YEAR  +
               (1|Region), data=Tau.fluvalinate_RQchronic)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-lmer(log(RQ_90thPercentile_chronic) ~ 1  +
              (1|Region), data=Tau.fluvalinate_RQchronic)
anova(m_int, m_year)
summary(m_year)

# Change in number of samples with residues over time

Tau.fluvalinate_count <- insecticide_counts %>% filter(Pesticide == "Tau.fluvalinate")

m_year<-glm(n_exceedances ~ year_continuous , data=Tau.fluvalinate_count)
simulationOutput<-simulateResiduals(fittedModel=m_year, plot=F)
plot(simulationOutput)  
m_int<-glm(n_exceedances ~ 1 , data=Tau.fluvalinate_count)
anova(m_int, m_year)
summary(m_year)

 





##################################################################################################################################
# Supplementary material analysis

#  The analyses presented above focus on 


#  Simulations for nectar foraging bees only

# Plotting annual overall trend line in RQ (actue) for nectar foragers only

#  Select data from arable sites only
Arable_overal<-OVERALLRESULTS_site_combined
head(Arable_overal)
Arable_overal$YEAR<-as.factor(Arable_overal$YEAR)
Arable_overal$ArableHort_Zscalled<-scale(Arable_overal$ArableHort)

sum(Arable_overal$RQ_90thPercentile_acute_Nect_For == 0, na.rm = TRUE) # three values that are 0

Arable_overal_no_zero <- Arable_overal[Arable_overal$RQ_90thPercentile_acute_Nect_For != 0, ]   #  rmeove the three sites with zero values
sum(Arable_overal_no_zero$RQ_90thPercentile_acute_Nect_For == 0, na.rm = TRUE) # three values that are 0

head(Arable_overal_no_zero)
# YEar overal acute 90th pecentile

Arable_overal_no_zero$data_to_plot<-log(Arable_overal_no_zero$RQ_90thPercentile_acute_Nect_For,2)   #  plotting data

graph_means<- Arable_overal_no_zero %>%
  group_by(YEAR, Treatment) %>%
  summarise(mean_value = mean(data_to_plot),
            se_value = sd(data_to_plot) / sqrt(length(data_to_plot)),
            lower_ci = mean(data_to_plot) - 1.96 * sd(data_to_plot) / sqrt(n()),
            upper_ci = mean(data_to_plot) + 1.96 * sd(data_to_plot) / sqrt(n())
  )

ggplot(  Arable_overal_no_zero,  aes(    x = YEAR,    y = data_to_plot  )) +
  # Raw data points
  geom_point(    aes(colour = Treatment),    position = position_jitter(width = 0.2, height = 0),
                 size = 3,    alpha = 0.6  ) +
  # Mean trend lines
  geom_line(data = graph_means,  aes(x = YEAR,y = mean_value, group = Treatment,
                                     colour = Treatment),linewidth = 2  ) +
  # Mean points
  geom_point(data = graph_means,  aes(x = YEAR,  y = mean_value,colour = Treatment),
             size = 4) +
  # Standard error bars
  geom_errorbar(data = graph_means,   aes(x = YEAR,  y = mean_value,  ymin = mean_value - se_value,
                                          ymax = mean_value + se_value,  colour = Treatment   ),  width = 0.4,linewidth = 2  ) +
  # Colours
  scale_color_manual( values = c(  "Aug" = "coral4",    "May" = "grey15"  )  ) +
  # Reference lines
  geom_hline( yintercept = 0,linetype = "solid",color = "gray20") +
  geom_vline(    xintercept = 0.5,  linetype = "solid",   color = "gray20"  ) +
  #  Level of Concern
  geom_hline(    yintercept = log(0.4, 2),    linetype = "dashed",    color = "firebrick",  linewidth = 1.5  ) +
  # Labels
  labs(    x = "Year",    y = expression(      "Acute RQ 90th Percentile (" *  log[2] * " RQ)"    )  ) +
  coord_cartesian(ylim = c(-23, 3)) +
  # Theme
  theme_minimal() +
  theme(    axis.text.x = element_text(size = 18),    axis.text.y = element_text(size = 18),
            axis.title.x = element_text(      size = 20,      face = "bold"    ),
            axis.title.y = element_text(      size = 22,      face = "bold",      colour = "black"    ),
            legend.text = element_text(size = 18),    legend.title = element_text(size = 20)  ) +
  guides(    colour = guide_legend(title = NULL)  )



library(glmmTMB)

# trying a 10x transformation
tweedie_full <- glmmTMB((RQ_90thPercentile_acute_Nect_For*10) ~ YEAR + ArableHort_Zscalled +
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal_no_zero)
simulationOutput<-simulateResiduals(fittedModel=tweedie_full, plot=F)
plot(simulationOutput)
# This is acceptable

tweedie_year <- glmmTMB((RQ_90thPercentile_acute_Nect_For*10) ~ YEAR +
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal_no_zero)

tweedie_arable <- glmmTMB((RQ_90thPercentile_acute_Nect_For*10) ~ ArableHort_Zscalled +
                            (1|Region),                # Mean structure
                          tweedie(link = "log"), # Tweedie family with log link
                          data = Arable_overal_no_zero)

tweedie_int <- glmmTMB((RQ_90thPercentile_acute_Nect_For*10) ~ 1 +
                         (1|Region),                # Mean structure
                       tweedie(link = "log"), # Tweedie family with log link
                       data = Arable_overal_no_zero)

anova(tweedie_full, tweedie_year)
anova(tweedie_full,tweedie_arable)
summary(tweedie_full)



#--------------------------------------------------------------------------------------------   
#90th percentile chronic year overall for NECTAR FORAGERS ONLY

Arable_overal<-OVERALLRESULTS_site_combined
Arable_overal$YEAR<-as.factor(Arable_overal$YEAR)
Arable_overal$ArableHort_Zscalled<-scale(Arable_overal$ArableHort)

sum(Arable_overal$RQ_90thPercentile_chronic_Nect_For == 0, na.rm = TRUE) # three values that are 0

Arable_overal_no_zero <- Arable_overal[Arable_overal$RQ_90thPercentile_chronic_Nect_For != 0, ]
sum(Arable_overal_no_zero$RQ_90thPercentile_chronic_Nect_For == 0, na.rm = TRUE) # three values that are 0

Arable_overal_no_zero$data_to_plot<-log(Arable_overal_no_zero$RQ_90thPercentile_chronic_Nect_For,2)   #  plotting data

graph_means<- Arable_overal_no_zero %>%
  group_by(YEAR, Treatment) %>%
  summarise(mean_value = mean(data_to_plot),
            se_value = sd(data_to_plot) / sqrt(length(data_to_plot)),
            lower_ci = mean(data_to_plot) - 1.96 * sd(data_to_plot) / sqrt(n()),
            upper_ci = mean(data_to_plot) + 1.96 * sd(data_to_plot) / sqrt(n())
  )

ggplot(  Arable_overal_no_zero,  aes(    x = YEAR,    y = data_to_plot  )) +
  # Raw data points
  geom_point(    aes(colour = Treatment),    position = position_jitter(width = 0.2, height = 0),
                 size = 3,    alpha = 0.6  ) +
  # Mean trend lines
  geom_line(data = graph_means,  aes(x = YEAR,y = mean_value, group = Treatment,
                                     colour = Treatment),linewidth = 2  ) +
  # Mean points
  geom_point(data = graph_means,  aes(x = YEAR,  y = mean_value,colour = Treatment),
             size = 4) +
  # Standard error bars
  geom_errorbar(data = graph_means,   aes(x = YEAR,  y = mean_value,  ymin = mean_value - se_value,
                                          ymax = mean_value + se_value,  colour = Treatment   ),  width = 0.4,linewidth = 2  ) +
  # Colours
  scale_color_manual( values = c(  "Aug" = "coral4",    "May" = "grey15"  )  ) +
  # Reference lines
  geom_hline( yintercept = 0,linetype = "solid",color = "gray20") +
  geom_vline(    xintercept = 0.5,  linetype = "solid",   color = "gray20"  ) +
  #  Level of Concern
  geom_hline(    yintercept = log(1, 2),    linetype = "dashed",    color = "firebrick",  linewidth = 1.5  ) +
  # Labels
  labs(    x = "Year",    y = expression(      "Chronic RQ 90th Percentile (" *  log[2] * " RQ)"    )  ) +
  coord_cartesian(ylim = c(-23, 3)) +
  # Theme
  theme_minimal() +
  theme(    axis.text.x = element_text(size = 18),    axis.text.y = element_text(size = 18),
            axis.title.x = element_text(      size = 20,      face = "bold"    ),
            axis.title.y = element_text(      size = 22,      face = "bold",      colour = "black"    ),
            legend.text = element_text(size = 18),    legend.title = element_text(size = 20)  ) +
  guides(    colour = guide_legend(title = NULL)  )



library(dplyr)

exceedance_LoC_Chronic_nectar <- Arable_overal_no_zero %>%
  filter(RQ_90thPercentile_chronic_Nect_For > 1) %>%
  group_by(YEAR, Treatment) %>%
  summarise(
    n_exceedances = n(),
    .groups = "drop"
  )

exceedance_LoC_Chronic_nectar 
``

#-------------------------------------------------------
# analysis
head(Arable_overal_no_zero)



library(glmmTMB)
tweedie_full <- glmmTMB((RQ_90thPercentile_chronic_Nect_For) ~ YEAR + Treatment*Year+  ArableHort_Zscalled +
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal_no_zero)
simulationOutput<-simulateResiduals(fittedModel=tweedie_full, plot=F)
plot(simulationOutput)



library(glmmTMB)
tweedie_full <- glmmTMB((RQ_90thPercentile_chronic_Nect_For) ~ YEAR + ArableHort_Zscalled +
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal_no_zero)
simulationOutput<-simulateResiduals(fittedModel=tweedie_full, plot=F)
plot(simulationOutput)
# This is acceptable

tweedie_year <- glmmTMB((RQ_90thPercentile_chronic_Nect_For) ~ YEAR +
                          (1|Region),                # Mean structure
                        tweedie(link = "log"), # Tweedie family with log link
                        data = Arable_overal_no_zero)

tweedie_arable <- glmmTMB((RQ_90thPercentile_chronic_Nect_For) ~ ArableHort_Zscalled +
                            (1|Region),                # Mean structure
                          tweedie(link = "log"), # Tweedie family with log link
                          data = Arable_overal_no_zero)

tweedie_int <- glmmTMB((RQ_90thPercentile_chronic_Nect_For) ~ 1 +
                         (1|Region),                # Mean structure
                       tweedie(link = "log"), # Tweedie family with log link
                       data = Arable_overal_no_zero)

anova(tweedie_full, tweedie_year)
anova(tweedie_full,tweedie_arable)
summary(tweedie_full)

max(Arable_overal$RQ_90thPercentile_chronic_Nect_For)

#how many times is the LoQ of 1 exceeded in each year
Arable_overal %>%
  group_by(YEAR) %>%
  summarise(
    n_above_1 = sum(RQ_90thPercentile_chronic_Nect_For > 1, na.rm = TRUE)
  )

################################################################################

# Map of data points

# spatial
library(raster)
library(dismo) #map raster on Google Map
library(mapview)
library(ggmap)
library(tmap)# https://r-spatialecology.github.io/ialena-2020/#9
library(landscapemetrics)
library(exactextractr) #  extract summed raster values from an overlay polygon


LCM_2021 <- raster(paste0("P:\\10059 NHMS pesticides 2024 season data\\ANALYSIS\\LCM2021_25m.tif"))   #  UKCEH land cover map  https://www.ceh.ac.uk/data/ukceh-land-cover-maps
crs(LCM_2021) #  coordinate reference system
#  +proj=tmerc +lat_0=49 +lon_0=-2 +k=0.9996012717 +x_0=400000 +y_0=-100000 +ellps=airy +units=m +no_defs 
# for each data set there is a Great Britain version in the

#----------------------------------------------------------------------------------
#Take over land cover raster map with 21 different categories and reduce these to arable 
#(value set to 1, note in LCM 3=arable) and other (set to 0, e.g. everything not 3 for arable set to 0)
# 
# reclassify Arable only
# all values > 0 and <= 1 become 1, etc.
m <- c(
  0, 2, 0,
  2, 3, 1,
  3,  21, 0)
rclmat <- matrix(m, ncol=3, byrow=TRUE) #  a 3 column matrix shoing c1=start value, c2=end value, c3 =  new descriptor)
LCM_2021_arable <- reclassify(LCM_2021, rclmat)
plot(LCM_2021_arable)

#-----------------------------------------------------------------------------------------------------
# Plot map for Arable land use and plot locations of samples

# England only samples 2023
# Samples labeled as compete only
# all sample dates
# Will include sampes without eDNA pollen anlaysis but present in archive.

# create color object with nice new colors!
chm_colors <- c( "gray80", "chartreuse4")

# plot reclassified data
plot(LCM_2021_arable,
     legend = FALSE,
     col = chm_colors,
     axes = FALSE,
     # remove the box around the plot
     box = FALSE,
     main = "")


legend("topleft",
       legend = c("Other",	"Arable and Horticulture"),
       fill = chm_colors,
       cex=.6,
       border = FALSE,
       bty = "n")   #  https://www.datasciencemadesimple.com/add-legend-plot-legend-function-r/


# Plot main 80 sites for 2022 sampling
#Enter in spatial locations and specify coordiante reference system

head(Arable_overal)
locations_sf <- st_as_sf(Arable_overal, coords = c("X.x", "Y"), crs = 27700) # British National Grid (EPSG:27700)
points(locations_sf,   pch = 19, col = "blue", cex = .8)  


# Tehs ame plot repeated but for seperate years


# create color object with nice new colors!
chm_colors <- c( "gray80", "chartreuse4")

# plot reclassified data
plot(LCM_2021_arable,
     legend = FALSE,
     col = chm_colors,
     axes = FALSE,
     # remove the box around the plot
     box = FALSE,
     main = "")


legend("topleft",
       legend = c("Other",	"Arable and Horticulture"),
       fill = chm_colors,
       cex=.6,
       border = FALSE,
       bty = "n")   #  https://www.datasciencemadesimple.com/add-legend-plot-legend-function-r/



head(Arable_overal)
locations_df_2019<- Arable_overal %>% filter(YEAR == "2019")
locations_sf_2019 <- st_as_sf(locations_df_2019, coords = c("X.x", "Y"), crs = 27700) # British National Grid (EPSG:27700)
locations_df_2020<- Arable_overal %>% filter(YEAR == "2020")
locations_sf_2020 <- st_as_sf(locations_df_2020, coords = c("X.x", "Y"), crs = 27700) # British National Grid (EPSG:27700)
locations_df_2021<- Arable_overal %>% filter(YEAR == "2021")
locations_sf_2021 <- st_as_sf(locations_df_2021, coords = c("X.x", "Y"), crs = 27700) # British National Grid (EPSG:27700)
locations_df_2022<- Arable_overal %>% filter(YEAR == "2022")
locations_sf_2022 <- st_as_sf(locations_df_2022, coords = c("X.x", "Y"), crs = 27700) # British National Grid (EPSG:27700)
locations_df_2023<- Arable_overal %>% filter(YEAR == "2023")
locations_sf_2023 <- st_as_sf(locations_df_2023, coords = c("X.x", "Y"), crs = 27700) # British National Grid (EPSG:27700)
locations_df_2024<- Arable_overal %>% filter(YEAR == "2024")
locations_sf_2024 <- st_as_sf(locations_df_2024, coords = c("X.x", "Y"), crs = 27700) # British National Grid (EPSG:27700)


points(locations_sf_2019,   pch = 19, col = "blue", cex = .8)  
points(locations_sf_2020,   pch = 19, col = "red", cex = .8)  
points(locations_sf_2021,   pch = 19, col = "black", cex = .8)  
points(locations_sf_2022,   pch = 19, col = "yellow", cex = .8)  
points(locations_sf_2023,   pch = 19, col = "purple", cex = .8)  
points(locations_sf_2024,   pch = 19, col = "orange", cex = .8)  


##############################################################################################
# Power analysis


#------------------------------------------------------------------------------------
# acute 90th percentile risk

# Power to detect an overal trend over time 209-2024

library(dplyr)

#---------------------------------------
# Prepare data
#---------------------------------------

Arable_overal_no_zero <- Arable_overal_no_zero %>%
  mutate(
    logRQ = log2(RQ_90thPercentile_acute)
  )

# Observed SD on log2 scale
sd_logRQ <- sd(
  Arable_overal_no_zero$logRQ,
  na.rm = TRUE
)

cat("Observed SD =", round(sd_logRQ, 4), "\n")

#---------------------------------------
# Simulation settings
#---------------------------------------

n_years <- 6              # 2019-2024
n_per_year <- 80          # samples/year
years <- 0:(n_years - 1)

nsim <- 10000             # increase for precision
alpha <- 0.05

#---------------------------------------
# Function to estimate power
#---------------------------------------

estimate_power <- function(percent_change){
  
  beta <- log2(1 + percent_change)
  
  pvals <- replicate(nsim, {
    
    sim_data <- expand.grid(
      YEAR = years,
      Sample = 1:n_per_year
    )
    
    sim_data$logRQ <-
      beta * sim_data$YEAR +
      rnorm(
        nrow(sim_data),
        mean = 0,
        sd = sd_logRQ
      )
    
    model <- lm(logRQ ~ YEAR, data = sim_data)
    
    summary(model)$coefficients["YEAR", "Pr(>|t|)"]
    
  })
  
  mean(pvals < alpha)
  
}

#---------------------------------------
# Check power at selected effect sizes
#---------------------------------------

effect_sizes <- c(0.05, 0.10, 0.25)

power_results <- data.frame(
  Annual_Change_Percent = effect_sizes * 100,
  Power = sapply(effect_sizes, estimate_power)
)

print(power_results)

#---------------------------------------
# Find annual change giving 80% power
#---------------------------------------

target_power <- 0.80

objective_function <- function(percent_change){
  
  estimate_power(percent_change) - target_power
  
}

result <- uniroot(
  objective_function,
  interval = c(0.001, 0.50)
)

annual_change_80 <- result$root

#---------------------------------------
# Convert to overall change from
# 2019 to 2024 (5 intervals)
#---------------------------------------

overall_change_80 <-
  ((1 + annual_change_80)^5 - 1) * 100

#---------------------------------------
# Display results
#---------------------------------------

cat(
  "\nAnnual change required for 80% power =",
  round(annual_change_80 * 100, 2),
  "%\n"
)

cat(
  "Equivalent overall change from 2019 to 2024 =",
  round(overall_change_80, 2),
  "%\n"
)



library(ggplot2)

# Range of annual effect sizes to evaluate
effect_sizes <- seq(0, 0.30, by = 0.01)

# Calculate power for each effect size
powers <- sapply(effect_sizes, estimate_power)

# Create dataframe for plotting
power_curve <- data.frame(
  Annual_Change = effect_sizes * 100,
  Power = powers
)

# Plot

ggplot(power_curve,
       aes(x = Annual_Change, y = Power)) +
  
  # Power curve
  geom_line(
    linewidth = 2,
    colour = "grey15"
  ) +
  
  # Points
  geom_point(
    size = 4,
    colour = "grey15"
  ) +
  
  # 80% power threshold
  geom_hline(
    yintercept = 0.80,
    linetype = "dashed",
    colour = "firebrick",
    linewidth = 1.5
  ) +
  
  # Reference lines
  geom_hline(
    yintercept = 0,
    linetype = "solid",
    colour = "gray20"
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "solid",
    colour = "gray20"
  ) +
  
  labs(
    x = "Annual change in 90th percentile acute RQ (%)",
    y = "Statistical power"
  ) +
  
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  
  theme_minimal() +
  
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(
      size = 20,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 22,
      face = "bold",
      colour = "black"
    )
  )



#------------------------------------------------------------------------------------
# Chronic 90th percentile risk

# Power to detect an overal trend over time 209-2024

library(dplyr)

#---------------------------------------
# Prepare data
#---------------------------------------

Arable_overal_no_zero <- Arable_overal_no_zero %>%
  mutate(
    logRQ = log2(RQ_90thPercentile_chronic)
  )

# Observed SD on log2 scale
sd_logRQ <- sd(
  Arable_overal_no_zero$logRQ,
  na.rm = TRUE
)

cat("Observed SD =", round(sd_logRQ, 4), "\n")

#---------------------------------------
# Simulation settings
#---------------------------------------

n_years <- 6              # 2019-2024
n_per_year <- 80          # samples/year
years <- 0:(n_years - 1)

nsim <- 10000             # increase for precision
alpha <- 0.05

#---------------------------------------
# Function to estimate power
#---------------------------------------

estimate_power <- function(percent_change){
  
  beta <- log2(1 + percent_change)
  
  pvals <- replicate(nsim, {
    
    sim_data <- expand.grid(
      YEAR = years,
      Sample = 1:n_per_year
    )
    
    sim_data$logRQ <-
      beta * sim_data$YEAR +
      rnorm(
        nrow(sim_data),
        mean = 0,
        sd = sd_logRQ
      )
    
    model <- lm(logRQ ~ YEAR, data = sim_data)
    
    summary(model)$coefficients["YEAR", "Pr(>|t|)"]
    
  })
  
  mean(pvals < alpha)
  
}

#---------------------------------------
# Check power at selected effect sizes
#---------------------------------------

effect_sizes <- c(0.05, 0.10, 0.25)

power_results <- data.frame(
  Annual_Change_Percent = effect_sizes * 100,
  Power = sapply(effect_sizes, estimate_power)
)

print(power_results)

#---------------------------------------
# Find annual change giving 80% power
#---------------------------------------

target_power <- 0.80

objective_function <- function(percent_change){
  
  estimate_power(percent_change) - target_power
  
}

result <- uniroot(
  objective_function,
  interval = c(0.001, 0.50)
)

annual_change_80 <- result$root

#---------------------------------------
# Convert to overall change from
# 2019 to 2024 (5 intervals)
#---------------------------------------

overall_change_80 <-
  ((1 + annual_change_80)^5 - 1) * 100

#---------------------------------------
# Display results
#---------------------------------------

cat(
  "\nAnnual change required for 80% power =",
  round(annual_change_80 * 100, 2),
  "%\n"
)

cat(
  "Equivalent overall change from 2019 to 2024 =",
  round(overall_change_80, 2),
  "%\n"
)



library(ggplot2)

# Range of annual effect sizes to evaluate
effect_sizes <- seq(0, 0.30, by = 0.01)

# Calculate power for each effect size
powers <- sapply(effect_sizes, estimate_power)

# Create dataframe for plotting
power_curve <- data.frame(
  Annual_Change = effect_sizes * 100,
  Power = powers
)

# Plot

ggplot(power_curve,
       aes(x = Annual_Change, y = Power)) +
  
  # Power curve
  geom_line(
    linewidth = 2,
    colour = "grey15"
  ) +
  
  # Points
  geom_point(
    size = 4,
    colour = "grey15"
  ) +
  
  # 80% power threshold
  geom_hline(
    yintercept = 0.80,
    linetype = "dashed",
    colour = "firebrick",
    linewidth = 1.5
  ) +
  
  # Reference lines
  geom_hline(
    yintercept = 0,
    linetype = "solid",
    colour = "gray20"
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "solid",
    colour = "gray20"
  ) +
  
  labs(
    x = "Annual change in 90th percentile chronic RQ (%)",
    y = "Statistical power"
  ) +
  
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  
  theme_minimal() +
  
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(
      size = 20,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 22,
      face = "bold",
      colour = "black"
    )
  )



