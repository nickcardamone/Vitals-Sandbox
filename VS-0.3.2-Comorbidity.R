## Vitals Sandbox
## 0.3 Comorbidity
## Version 0.3.2
## Last updated: October 2025

## Objective: Extract variables for comorbidities using Elixhauser index

library(VINCI)
library(DBI)
library(dbplyr)
library(dplyr)
library(data.table)
library(stringr)
library(arrow)
library(tidyverse)
library(lubridate)
library(janitor)
library(readxl)
library(openxlsx)
library(comorbidity)
library(progressr)
library(future.apply)

# Connect to databases (MODIFY THESE CONNECTIONS)
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Set working directory (MODIFY THIS PATH)
# setwd("[YOUR_PROJECT_DIRECTORY]")

# Load ICD9 diagnosis data from pre-created table
chk_dx9 <- tbl(con_vinci, in_schema('Dflt', 'Dx9')) %>% collect()

# Load ICD10 diagnosis data from pre-created table
chk_dx10 <- tbl(con_vinci, in_schema('Dflt', 'Dx10')) %>% collect()

# Calculate Elixhauser comorbidity scores for ICD9 codes
elixhauser_dx9 = comorbidity(x=chk_dx9, 
                             id = "EDISLogSID", 
                             code = "ICD9Code", 
                             map = "elixhauser_icd9_quan", 
                             tidy.codes = FALSE, 
                             assign0 = FALSE)

# Calculate Elixhauser comorbidity scores for ICD10 codes
elixhauser_dx10 = comorbidity(x=chk_dx10, 
                              id = "EDISLogSID", 
                              code = "ICD10Code", 
                              map = "elixhauser_icd10_quan", 
                              tidy.codes = FALSE, 
                              assign0 = FALSE)

# Clean up memory
rm(chk_dx9)
rm(chk_dx10)
gc()

# Combine ICD9 and ICD10 Elixhauser scores
dx <- rbind(elixhauser_dx9, elixhauser_dx10) 

# Take distinct comorbidities
dx <- dx %>% distinct()

setDT(dx)

# For each EDISLogSID, take maximum value for each comorbidity
# (if a person has ICD9 and ICD10 codes for same condition)
dx <- dx[, lapply(.SD, max, na.rm = T),
         by = EDISLogSID, .SDcols = chf:depre]

# Sum all comorbidities to create total comorbidity burden score
dx <- dx[, `:=`(comorb_sum = rowSums(.SD, na.rm =T)), .SDcol = chf:depre] 

# Save final comorbidity dataset
write_parquet(dx, 'parquet/dx2.parquet')
