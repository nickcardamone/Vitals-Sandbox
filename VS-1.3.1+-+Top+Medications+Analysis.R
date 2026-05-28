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

# Sodium chloride
# Acetaminophen
# Ibuprofen
# Acetaminophen and Ibuprofen
# Ondansetron
# Prednisone
# Ketorolac [All versions]

med_edis_orders_cprs <- read_parquet("parquet/edis_orders_filt_item2.parquet") %>%
  filter(OrderService == "M") %>% 
  select(EDISLogSID, OrderableItemName) %>%
  distinct()

test <- table(med_edis_orders_cprs$OrderableItemName) %>% as.data.frame()

med_names <- med_edis_orders_cprs %>% 
  select(OrderableItemName) %>% 
  distinct()

med_names <- med_names %>%  
  mutate(text = iconv(OrderableItemName, "latin1", "ASCII", sub = ""),
         text = gsub("[0-9]+", "",text),
         text = gsub("[^a-zA-Z ]", "", text),
         text = toupper(text)) %>% 
  na.omit() 


# Extract drug names from string using DOPE:

ext_abx <- function(x){
  md <- parse(x) %>% 
    lookup(searchClass = F, searchCategory = F, searchSynonym = F)
  flatten(md) %>% unlist() %>% as.data.frame()
}

tract_results <- lapply(med_names$text, ext_abx)

flatten_wide <- lapply(tract_results, function(df){
  tryCatch({
    df$id <- seq_len(nrow(df))
    pivot_wider(df,  names_from = 2, values_from = 1) %>% as.data.frame() %>% remove_empty(which = "cols")
  }, error = function(e) NA)
})

result_df <- do.call(rbind.fill, lapply(flatten_wide, as.data.frame))

med_names_all <- bind_cols(med_names, result_df)

write_parquet(med_names_all, "parquet/med_names_all.parquet")

med_names_all <- open_dataset("parquet/med_names_all.parquet") %>% 
  select(OrderableItemName, `1`:`11`) %>% 
  collect()

med_names_all_long <- med_names_all %>% 
  pivot_longer(!OrderableItemName, names_to = "num", values_to = "drug_name") %>% 
  na.omit() %>%
  filter(nchar(drug_name) >= 5)


sodium_chloride = "SODIUM CHLORIDE"
acetaminophen = c("TYLENOL", "ACETAMINOPHEN")
acetaminophen = paste0("(?i)", paste(acetaminophen, collapse = "|"))
ibuprofen = "IBUPROFEN"
acetaminophen_ibuprofen = c(acetaminophen, ibuprofen)
ondansetron = "ONDANSETRON"
prednisone = "PREDNISONE"
ketorolac = "KETOROLAC"

setDT(med_names_all_long)
med_names_all_long <- med_names_all_long[, `:=`(
  is_sodium_chloride = as.integer(str_detect(OrderableItemName, regex(sodium_chloride, ignore_case = T))),
  is_acetaminophen = as.integer(str_detect(drug_name, regex(acetaminophen, ignore_case = T))),
  is_ibuprofen = as.integer(str_detect(drug_name, regex(ibuprofen, ignore_case = T))),
  is_ondansetron = as.integer(str_detect(drug_name, regex(ondansetron, ignore_case = T))),
  is_prednisone = as.integer(str_detect(drug_name, regex(prednisone, ignore_case = T))),
  is_ketorolac = as.integer(str_detect(drug_name, regex(ketorolac, ignore_case = T)))
)]

med_names_all_long <- med_names_all_long[, `:=`(
  is_acetaminophen_ibuprofen = if_else(is_acetaminophen == 1 | is_ibuprofen==1,1,0),
  is_sodium_chloride = if_else(is_sodium_chloride == 1 & drug_name == "sodium" & num == 1, 1, 0)
)]

med_names_all_simp <- med_names_all_long %>%
  dplyr::group_by(OrderableItemName) %>%
  dplyr::summarize(
    drug_name = paste(drug_name, collapse = ";"),
    is_sodium_chloride = max(is_sodium_chloride),
    is_acetaminophen = max(is_acetaminophen),
    is_ibuprofen = max(is_ibuprofen),
    is_acetaminophen_ibuprofen = max(is_acetaminophen_ibuprofen),
    is_ondansetron = max(is_ondansetron),
    is_prednisone = max(is_prednisone),
    is_ketorolac = max(is_ketorolac))

med_edis_orders_cprs_topmeds <- med_edis_orders_cprs %>% 
  left_join(med_names_all_simp, by = "OrderableItemName")

setDT(med_edis_orders_cprs_topmeds)
med_edis_orders_cprs_topmeds <- med_edis_orders_cprs_topmeds[, `:=`(
  is_sodium_chloride = replace_na(is_sodium_chloride, 0),
  is_acetaminophen = replace_na(is_acetaminophen, 0),
  is_ibuprofen = replace_na(is_ibuprofen, 0),
  is_acetaminophen_ibuprofen = replace_na(is_acetaminophen_ibuprofen, 0),
  is_ondansetron = replace_na(is_ondansetron, 0),
  is_prednisone = replace_na(is_prednisone, 0),
  is_ketorolac = replace_na(is_ketorolac, 0))]

# Save to parquet file
write_parquet(med_edis_orders_cprs_topmeds, "parquet/med_edis_orders_cprs_topmeds.parquet")

med_edis_orders_cprs_topmeds_sum <- open_dataset("parquet/med_edis_orders_cprs_topmeds.parquet") %>%
  group_by(EDISLogSID) %>%
  summarize(
    any_sodium_chloride = max(is_sodium_chloride),
    any_acetaminophen = max(is_acetaminophen),
    any_ibuprofen = max(is_ibuprofen),
    any_acetaminophen_ibuprofen = max(is_acetaminophen_ibuprofen),
    any_ondansetron = max(is_ondansetron),
    any_prednisone = max(is_prednisone),
    any_ketorolac = max(is_ketorolac),
    count_sodium_chloride = sum(is_sodium_chloride),
    count_acetaminophen = sum(is_acetaminophen),
    count_ibuprofen = sum(is_ibuprofen),
    count_acetaminophen_ibuprofen = sum(is_acetaminophen_ibuprofen),
    count_ondansetron = sum(is_ondansetron),
    count_prednisone = sum(is_prednisone),
    count_ketorolac = sum(is_ketorolac)
    ) %>%
  mutate(EDISLogSID = as.character(EDISLogSID))
 
# Save to parquet file
write_parquet(med_edis_orders_cprs_topmeds_sum, "parquet/med_edis_orders_cprs_topmeds_sum.parquet")



# Examine counts:
janitor::tabyl(med_edis_orders_cprs_topmeds$is_sodium_chloride)
janitor::tabyl(med_edis_orders_cprs_topmeds$is_acetaminophen)
janitor::tabyl(med_edis_orders_cprs_topmeds$is_ibuprofen)
janitor::tabyl(med_edis_orders_cprs_topmeds$is_acetaminophen_ibuprofen)
janitor::tabyl(med_edis_orders_cprs_topmeds$is_ondansetron)
janitor::tabyl(med_edis_orders_cprs_topmeds$is_prednisone)
janitor::tabyl(med_edis_orders_cprs_topmeds$is_ketorolac)



