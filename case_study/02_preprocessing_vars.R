## Remove & transform variables (based on IDA results)
## impute remaining missing values in baseline covariates.
library(dplyr)
library(tidyr)

here::i_am("case_study/02_preprocessing_vars.R")
adat <- readRDS(file = "data/analysis_data.rds")

#######################################################################
## Variable removal or transformations
#######################################################################
## remove variables due to large missingness
adat <- adat %>% select(-c(IGA01, DLQIRS, QUTFERTB))
## remove variables due to uninformativeness
adat <- adat %>% select(-c(UBLOST, UGLUCST, ALP3, UWBCST, UPROTST)) # remove STUDYID as not wanted as predictor
## remove duplicated variables
adat <- adat %>% select(-c(GLCSFISI, GLCSFDSI, NAVTNF))
## merge sparse categories
adat <- adat %>% mutate(BMI = if_else(BMI %in% c("Underweight", "Normal Weight"), "Under or Normal Weight", BMI))
## variable transformations
adat <- adat %>%
  mutate(
    sqrt_PSTSCO = sqrt(PSTSCO), # use sqrt as PSTSCO can be 0
    log_TRIGFSI = log(TRIGFSI),
    log_ASTSI = log(ASTSI),
    log_ALTSI = log(ALTSI),
    log_GGTSI = log(GGTSI),
    log_LPASI = log(LPASI),
    log_CRPSI = log(CRPSI),
    sqrt_TIMEPSA = sqrt(TIMEPSA + 2) # use sqrt as TIMEPSA + 2 can be 0
  ) %>% ## minimum value for TIMEPSA is -2
  select(-c(PSTSCO, TRIGFSI, ASTSI, ALTSI, GGTSI, LPASI, CRPSI, TIMEPSA))

#######################################################################
## Impute remaining missing covariates
#######################################################################
## For missing data in the *outcome* variable we propose (for consistency)
## to follow the analytical strategy used in the main pre-specified
## clinical trial analyses for this endpoint, following the decided
## intercurrent event strategies and missing data handling approaches
## (see ICH E9 addendum). In situations, where these approaches are
## complex (e.g. various multiple imputation strategies used) subsequent
## analyses may become time-consuming or infeasible. In this case we
## suggest to use simpler analyses that are still in the spirit of
## the main estimand targeted in the clinical trial analyses.
## This may for example mean using single imputation approaches.

## For missing data in *baseline* variables, we provide following
## considerations and suggestions.
## * Consider to drop covariates for missingness > 10%-20%
## * We don't recommend using multiple imputation for baseline variables
##   as it would result in multiple analysis data-sets and thus more
##   time-consuming subsequent analyses.
## * For single imputation we recommend two methods:
##   (i) Imputation of median or mode of the non-missing values from the
##       same baseline variable.
##   or better
##   (ii) Regression imputation of the missing baseline
##        covariates/biomarkers based on all other variables.
## * While there are different ways of doing (ii) above we
##   recommend to perform multiple imputation to get multiple data-sets
##   with complete baseline variables, but then, rather than using all of
##   those data-sets in subsequent analyses, taking median/mode on the imputed
##   values for each missing to get a single dataset. The [`mice`](https://CRAN.R-project.org/package=mice)
##   provides a lot of flexibility and ease of use for this purpose.
## * The imputation of baseline covariates should be independent of
##   outcome or any other post-baseline variables.
## * The missing value indicator method creates extra binary covariates for
##   each covariate with missing data, indicating where a missing value was
##   observed. Running subsequent analyses could then be done using these
##   missing indicators. This allows to assess if the missingness is
##   informative [Groenwold et al (2012)](https://doi.org/10.1503/cmaj.110977).

## We encourage user to run analysis with different imputation methods for a stability check.

## Change variable class to either numeric or factor
adat <- adat %>%
  mutate_if(
    sapply(adat, class) %in% c("integer", "numeric"),
    as.numeric
  ) %>%
  mutate_if(
    sapply(adat, class) %in% c("factor", "character"),
    as.factor
  )


## Missing Value variables check again
missing_value_count <- adat %>%
  summarise(., across(everything(), ~ sum(is.na(.)))) %>% # Use this under R >= 4.0.0
  # summarise_all(funs(sum(is.na(.)))) %>%  # Use this line under R < 4
  as.data.frame() %>%
  `rownames<-`("na_count") %>%
  t() %>%
  as.data.frame() %>%
  tibble::rownames_to_column() %>%
  arrange(desc(na_count))

head(missing_value_count)

vars_impute <- c(missing_value_count %>%
                   filter(na_count > 0 & rowname != "Y") %>%
                   select(rowname)) # select covariates includes missing value


## optional step: Add indicator variable for missingness
# adat <- adat %>%
#  mutate_at(vars_impute$rowname, list(missing = ~ is.na(.) * 1.))

## Median/Mode imputation based on same variable
df_univariate_impute <- adat

# Median imputation for numeric variables
for (rn in vars_impute$rowname) {
  if (class(df_univariate_impute[[rn]]) == "numeric") {
    df_univariate_impute[rn][is.na(df_univariate_impute[rn])] <- median(df_univariate_impute[[rn]], na.rm = TRUE)
  }
}

# Mode imputation for factor variables
df_univariate_impute <- randomForest::na.roughfix(df_univariate_impute)


##############################
table(df_univariate_impute$STUDYID, df_univariate_impute$TRT01P)
### to mimic small sample size, choose CAIN457F2336 placebo patients(n = 114)
### and 50 patients from CAIN457F2342 study
set.seed(2025)
dat_plac <- df_univariate_impute %>% filter(STUDYID == "CAIN457F2336") %>% 
  dplyr::select(-STUDYID)
dat_trt <- df_univariate_impute %>% filter(STUDYID == "CAIN457F2342" & TRT01P == "AIN457 300 mg") %>% 
  dplyr::select(-STUDYID) %>% sample_n(50)
## Save imputed data
saveRDS(dat_plac %>% rbind(dat_trt), file = "data/analysis_imputed.rds")


