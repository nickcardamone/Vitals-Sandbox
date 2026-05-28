# VS-1

library(DBI) # Working with data in databases
library(dbplyr) # Working with data in databases
library(dplyr) # manipulate data
library(data.table) # working with big data
library(matrixStats) # functions that apply to rows and columns of matrices (fast)
library(stringr) # string var manipulation
library(arrow) # parquet files 
library(VINCI) # helper for accessing VINCI servers / databases
library(tidyverse) # helper functions
library(lubridate) # date/time variables
library(janitor) # data cleaning
library(readxl) # read excel files
library(openxlsx) # read excel files
library(knitr)
library(lubridate) # work with dates
library(parquetize)
library(table1)
library(AMR)
library(DOPE)
library(plyr)

con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Load source file with all medication orders for ED visits:

# Count MRI
# Count CT
# Count CT + MRI
# Count X-Ray
# Binary MRI
# Binary CT 
# Binary CT or MRI

# Collect all radiological orders from our cohort:
rad_edis_orders_cprs <- read_parquet("parquet/edis_orders_filt_item2.parquet") %>%
  filter(OrderService == "R") %>% 
  select(EDISLogSID, OrderableItemName) %>%
  distinct()

# Read to frequency table:
rad <- table(rad_edis_orders_cprs$OrderableItemName) %>% as.data.frame()

CT = c("\\bCT\\b", "\\bCTA\\b", "\\(CT\\", "COMPUTED TOMOGRAPH")
CT = paste0("(?i)", paste(CT, collapse = "|"))
XRAY = c("\\bXR\\b", "PA&LAT", "\\bCXR\\b", "VIEW", "XRAY", "X-RAY", "SERIES", "PORTABLE")
XRAY = paste0("(?i)", paste(XRAY, collapse = "|"))
MRI = c("MRI", "MAGNETIC IMAGE", "MAGNETIC RESONANCE")
MRI = paste0("(?i)", paste(MRI, collapse = "|"))

setDT(rad)
rad <- rad[, `:=`(
  is_CT = as.integer(str_detect(Var1, regex(CT, ignore_case = T))),
  is_XRAY = as.integer(str_detect(Var1, regex(XRAY, ignore_case = T))),
  is_MRI = as.integer(str_detect(Var1, regex(MRI, ignore_case = T)))
)]


rad_edis_orders_cprs_topmeds <- rad_edis_orders_cprs %>% 
  left_join(rad, by = c("OrderableItemName" = "Var1"))

setDT(rad_edis_orders_cprs_topmeds)
rad_edis_orders_cprs_topmeds <- rad_edis_orders_cprs_topmeds[, `:=`(
  is_CT = replace_na(is_CT, 0),
  is_XRAY = replace_na(is_XRAY, 0),
  is_MRI = replace_na(is_MRI, 0))]

red_edis_orders_cprs_topmeds_sum <- rad_edis_orders_cprs_topmeds %>%
  group_by(EDISLogSID) %>%
  dplyr::summarize(
    any_CT = max(is_CT),
    any_XRAY = max(is_XRAY),  
    any_MRI = max(is_MRI),
    count_CT = sum(is_CT),
    count_XRAY = sum(is_XRAY),
    count_MRI = sum(is_MRI)

  ) %>%
  mutate(EDISLogSID = as.character(EDISLogSID),
         count_CT_MRI = count_CT + count_MRI,
         any_CT_MRI = if_else(any_CT == 1 | any_MRI ==1, 1, 0))

# Save to parquet file
write_parquet(red_edis_orders_cprs_topmeds_sum, "parquet/red_edis_orders_cprs_topmeds_sum.parquet")




