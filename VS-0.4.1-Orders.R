## Vitals Sandbox
## 0.4 Orders
## Last updated: October 2025

## Objective: Extract medication, lab, and radiology orders placed in the first 8 hours of ED visit

library(DBI)
library(dbplyr)
library(dplyr)
library(data.table)
library(matrixStats)
library(stringr)
library(arrow)
library(VINCI)
library(tidyverse)
library(lubridate)
library(janitor)
library(readxl)
library(openxlsx)
library(knitr)
library(parquetize)

'%!in%' <- function(x,y)!('%in%'(x,y))

# Connect to databases (MODIFY THESE CONNECTIONS)
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Load relevant patient identifiers
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))

edislog <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISLog'))
edisorder <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISOrder'))
cprsorder <- tbl(con_vinci, in_schema('Src', 'CPRSOrder_CPRSOrder')) %>%
  select(CPRSOrderSID, EnteredDateTime) %>%  
  na.omit() %>%
  filter(EnteredDateTime >= '2011-01-01') %>%
  group_by(CPRSOrderSID) %>%
  summarise(EnteredDateTime = min(EnteredDateTime))

ordereditem <- tbl(con_vinci, in_schema('Src', 'CPRSOrder_OrderedItem')) %>% 
  select(CPRSOrderSID, OrderableItemSID) %>% distinct() 

orderableitem <- tbl(con_cdw, in_schema('Dim', 'OrderableItem')) %>% 
  select(OrderableItemSID, OrderableItemName, DisplayGroupSID) %>% collect()

displaygroup <- tbl(con_cdw, in_schema('Dim', 'DisplayGroup')) %>% 
  select(DisplayGroupSID, DisplayGroupName) %>% collect()

# Step 1: Partition EDISLog to relevant dates and PatientSIDs
tempED <- edislog %>%
  filter(PatientArrivalDateTime >= as.POSIXct('2011-01-01'),
         PatientArrivalDateTime < as.POSIXct('2025-01-01')) %>% 
  inner_join(cw_sid %>% select(PatientICN, PatientSID), by= "PatientSID") %>% 
  mutate(
    timecutoff = sql(
      "CASE WHEN DATEDIFF(HOUR, PatientArrivalDateTime, PatientDepartureDateTime) > 8
        THEN DATEADD(HOUR, 8, PatientArrivalDateTime)
        ELSE PatientDepartureDateTime  END"
    )
  ) %>%
  select(
    EDISLogSID,
    PatientArrivalDateTime,
    timecutoff,
    PatientDepartureDateTime
  ) 
  
# Step 2: Join EDISOrders & CPRSOrders tables 
# Only keep orders in service categories L (Labs), M (Medications), or R (Radiology)
tempOrders <- edisorder %>% 
  select(EDISLogSID, CPRSOrderSID, OrderService) %>% 
  distinct() %>%
  filter(OrderService %in% c('L', 'M', 'R')) %>% 
  inner_join(tempED, by = "EDISLogSID") %>% 
  left_join(cprsorder, by = "CPRSOrderSID") %>% 
  filter(
    EnteredDateTime >= PatientArrivalDateTime,
    EnteredDateTime <= timecutoff
  ) %>% 
  select(EDISLogSID, CPRSOrderSID, OrderService, EnteredDateTime)

# Step 3: Join in orderable item information
edis_orders_filt_item <- ordereditem %>%
  inner_join(tempOrders %>% 
               select(EDISLogSID, CPRSOrderSID, OrderService, EnteredDateTime), by = "CPRSOrderSID") %>% 
  collect()
  
edis_orders_filt_item <- edis_orders_filt_item %>%   
  left_join(orderableitem, by = "OrderableItemSID", copy = T) %>% 
  left_join(displaygroup, by = "DisplayGroupSID", copy = T) %>% 
  write_parquet("parquet/edis_orders_filt_item2.parquet")

# Step 4: Count distinct order service types and pivot to wide format
edis_orders_cprs <- read_parquet(file = "parquet/edis_orders_filt_item2.parquet", 
                                 col_select = c("EDISLogSID", "EnteredDateTime", "OrderableItemName", "OrderService")) %>%
  distinct() %>% 
  collect()

setDT(edis_orders_cprs)

# Count orders by service type (M, R, L) for each ED visit
edis_orders_cprs <- edis_orders_cprs[, .(count = .N), by = .(EDISLogSID, OrderService)]

# Pivot to create count_M, count_R, count_L columns
edis_orders_cprs <- edis_orders_cprs %>% 
  pivot_wider(names_from = "OrderService", 
              values_from = "count", 
              names_prefix = "count_", 
              values_fill = 0) %>% 
  write_parquet("parquet/orders_new.parquet")

# Validation checks
janitor::tabyl(edis_orders_cprs$count_L)
janitor::tabyl(edis_orders_cprs$count_M)
janitor::tabyl(edis_orders_cprs$count_R)
