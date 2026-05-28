## 3.9.0 Extract ICU
# Created: October 2025
# Last updated: 2/17/2026

#install.packages(c("dplyr","rdrobust","RDHonest","sandwich","lmtest","arrow"))

# ============================================================================
# ICU DATA EXTRACTION 
# ============================================================================
# Pull ICU stays from inpatient specialty transfers
# Medical ICU = PTFCode 12
# Any ICU = PTFCode in (63, 12, 13)

suppressPackageStartupMessages({
  library(dplyr)
  library(rdrobust)
  library(RDHonest)
  library(sandwich)
  library(lmtest)
  library(VINCI)
  library(arrow)
  library(data.table)
  library(tidyverse)
  library(arrow)
})


# Connect to databases
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Cohort:
analysis_ds_2 <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds_2 <- analysis_ds_2 %>% 
  filter(TEMPERATURE >= 99 & TEMPERATURE <=102.9 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  dplyr::mutate(source = "Body Temperature") %>%
  dplyr::mutate(non_white = if_else(raceeth != "WHITE", 1, 0),
                female = if_else(gender == "F", 1, 0)) %>%
  collect()

dim_treating<- tbl(con_cdw, in_schema('Dim', 'TreatingSpecialty')) %>%
  select(TreatingSpecialtySID, Sta3n, SpecialtySID) %>% collect()

dim_specialty <- tbl(con_cdw, in_schema('Dim', 'Specialty')) %>%
  select(SpecialtySID, Sta3n, PTFCode) %>%
  filter(!is.na(PTFCode) & PTFCode %in% c('12', '13', '63')) %>% collect()

dim_treating <- dim_treating %>% inner_join(dim_specialty, c("SpecialtySID", "Sta3n"))

icu_data <- tbl(con_vinci, in_schema('Src', 'Inpat_SpecialtyTransfer')) %>%
  select(
    TreatingSpecialtySID,
    Sta3n,
    PatientSID,
    SpecialtyTransferDateTime
  ) %>%
  inner_join(dim_treating, by = c("TreatingSpecialtySID", "Sta3n"), copy = T
  ) %>%
  inner_join(cw_icn, by = "PatientSID", copy = T) %>%
  mutate(
    medical_icu = if_else(PTFCode == '12', 1, 0),
    any_icu = 1
  ) %>% 
  collect()

# Join ICU data with analysis dataset to create ICU outcome variables
# Need to join on PatientSID and calculate days difference

analysis_ds_compl <- analysis_ds_2 %>%
  select(EDISLogSID, PatientSID, PatientArrivalDateTime) %>%
  left_join(cw_icn %>% select(-Sta3n), by = "PatientSID", copy = T)

analysis_ds_with_icu <- icu_data %>% 
  select(PatientICN, SpecialtyTransferDateTime, medical_icu, any_icu) %>%
  left_join(analysis_ds_compl, by = "PatientICN") %>%
  mutate(days_to_icu = as.numeric(difftime(SpecialtyTransferDateTime, PatientArrivalDateTime, units = "days"))
  ) 

setDT(analysis_ds_with_icu)
analysis_ds_with_icu <- analysis_ds_with_icu[, `:=`(
  icu_any_30 = if_else(days_to_icu >= 0 & days_to_icu <= 30, 1, 0),
  icu_any_60 = if_else(days_to_icu >= 0 & days_to_icu <= 60, 1, 0),
  icu_any_90 = if_else(days_to_icu >= 0 & days_to_icu <= 90, 1, 0),
  icu_medical_30 = if_else(days_to_icu >= 0 & days_to_icu <= 30 & medical_icu == 1, 1, 0),
  icu_medical_60 = if_else(days_to_icu >= 0 & days_to_icu <= 60 & medical_icu == 1, 1, 0),
  icu_medical_90 = if_else(days_to_icu >= 0 & days_to_icu <= 90 & medical_icu == 1, 1, 0)
)]

analysis_ds_with_icu <- analysis_ds_with_icu %>% group_by(EDISLogSID) %>% 
  summarize(
    icu_any_30 = max(icu_any_30),
    icu_any_60 = max(icu_any_60),
    icu_any_90 = max(icu_any_90),
    icu_medical_30 = max(icu_medical_30),
    icu_medical_60 = max(icu_medical_60),
    icu_medical_90 = max(icu_medical_90))

analysis_ds_with_icu %>% write.parquet("parquet/analysis_ds_with_icu.parquet")
