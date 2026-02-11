## File to read-in data, and initial data-manipulation.
## The code in this file will be quite project specific.
library(dplyr)
library(tidyr)

## file path on GPSII
userView <- ifelse(Sys.getenv("CLEARCASE_GPS_GMF_COMPILE") == "",
                   paste("/view/", Sys.getenv("USER"), "_view/", "vob", sep = ""), "vob"
)
challenge_path <- file.path(userView, "CAVA/Data/SubgroupChallenge")
## load datasets
load(file.path(challenge_path, "ADSL.Rda"))
load(file.path(challenge_path, "ADEFF.Rda"))
load(file.path(challenge_path, "ADBS.Rda"))

## Create a dictionary that contains the variables that we are using in the analysis
# dictionary = data.frame(PARAMCD = names(adsl), PARAM = as.character(lapply(adsl, function(x) attr(x, "label"))))
## Because in this case there are no labels in adsl we use the code for both columns
dictionary <- data.frame(PARAMCD = names(adsl), PARAM = names(adsl))
dictionary <- rbind(dictionary, adeff %>% select(PARAMCD, PARAM) %>% distinct())
dictionary <- rbind(dictionary, adbs %>% select(PARAMCD, PARAM) %>% distinct())
## remove duplicate here
dictionary <- dictionary %>% arrange(PARAMCD) %>% group_by(PARAMCD) %>% slice(1) %>% ungroup()

## Glimpse at loaded data structure
dplyr::glimpse(adsl)

## Create a "wide" data set
## 'value_class' gives the column data type
## for type numeric, AVAL is the value for PARAMCD
## for type factor, AVALC is the value for PARAMCD
adbs_wide_numeric <- adbs %>%
  filter(VARIABLE_TYPE == "NUMERIC") %>%
  select(SUBJID, STUDYID, PARAMCD, AVAL) %>%
  tidyr::pivot_wider(names_from = PARAMCD, values_from = AVAL)

adbs_wide_factor <- adbs %>%
  filter(VARIABLE_TYPE == "FACTOR") %>%
  select(SUBJID, STUDYID, PARAMCD, AVALC) %>%
  tidyr::pivot_wider(names_from = PARAMCD, values_from = AVALC)

## Get Week 16 ACR continuous value as endpoint
adeff_acrn <- adeff %>%
  filter(
    AVISITN == 16,
    PARAMCD == "ACRN"
  ) %>%
  select(SUBJID, STUDYID, PARAMCD, AVAL) %>%
  tidyr::pivot_wider(names_from = PARAMCD, values_from = AVAL)

## Finally, join all of the dataframes to get your analysis data ready
analysis_data <- adsl %>%
  left_join(adbs_wide_numeric, by = c("STUDYID", "SUBJID")) %>%
  left_join(adbs_wide_factor, by = c("SUBJID", "STUDYID")) %>%
  left_join(adeff_acrn, by = c("SUBJID", "STUDYID"))

## for the purpose here only keep placebo and 300mg group
analysis_data <- filter(analysis_data, TRT01P %in% c("placebo", "AIN457 300 mg"))

## apply imputation rules for missing values with specific meaning
analysis_data <- analysis_data %>%
  replace_na(list(
    NTNFGR2 = "0",
    MTXDOSE = 0,
    STERDOSE = 0,
    MTXUSE = "N",
    STERUSE = "N",
    PSONAFL = "N",
    PSOFL = "N",
    ANATITER = 0,
    MNAPSI = 0
  ))
## check missingness in age
is.na(analysis_data$AGE)
## use imputed
analysis_data <- analysis_data %>% mutate(AGE = coalesce(AGE, AGEIMP))
## check - no missingess
is.na(analysis_data$AGE)

## remove selected variables not of interest here
analysis_data <- select(analysis_data, -c(SUBJID, SITEID, STUDYTITLE, STUDYNAME, ARM, AGEIMP))
## Save as rds
dir.create("data/", showWarnings = FALSE)
saveRDS(analysis_data, file = "data/analysis_data.rds")
saveRDS(dictionary, file = "data/dictionary.rds")

