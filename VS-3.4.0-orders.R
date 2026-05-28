# Nick Cardamone
# 4 - Orders
# Last updated: 7/28/2025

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

'%!in%' <- function(x,y)!('%in%'(x,y))

# Connect to your databases
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Metadata tables:
meta <- tbl(con_cdw, in_schema('Meta', 'DWIndex')) %>% 
  collect() %>% 
  filter(grepl("CPRSOrder", DWSchema, ignore.case=T))

# load relevant patientsids, patienticns, and scrssn
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))

edislog <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISLog')) # EDISLog
edisorder <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISOrder')) # Orders in the ED
cprsorder <- tbl(con_vinci, in_schema('Src', 'CPRSOrder_CPRSOrder')) %>% # CPRS data 
  select(CPRSOrderSID, EnteredDateTime) %>%  
  na.omit() %>%  # remove if there's no CPRSOrderSID or no EnteredDateTime
  filter(EnteredDateTime >= '2011-01-01') %>% # Keep only those made after 1/1/2011
  group_by(CPRSOrderSID) %>% # group by CPRSOrderSID
  summarise(EnteredDateTime = min(EnteredDateTime))  # take earliest order with that CPRSOrderSID 
#orderedaction <- tbl(con_cdw, in_schema('Src', 'CPRSOrder_OrderedAction')) #%>% select(OrderableItemSID, OrderableItemName, OrderableItemCode) %>% collect()
ordereditem <- tbl(con_vinci, in_schema('Src', 'CPRSOrder_OrderedItem')) %>% select(CPRSOrderSID, OrderableItemSID) %>% distinct() 
orderableitem <- tbl(con_cdw, in_schema('Dim', 'OrderableItem')) %>% select(OrderableItemSID, OrderableItemName, DisplayGroupSID) %>% collect()
displaygroup <- tbl(con_cdw, in_schema('Dim', 'DisplayGroup')) %>% select(DisplayGroupSID, DisplayGroupName) %>% collect() # Which display group is it from?

# Step 1: Partition EDISLog to relevant dates and PatientSIDs
# Create cut-off variable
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
# Only keep orders that are in L, M, or R - 
# Only keep orders in relevant EDISLogSIDs, join non-NA CPRSOrderSID,  
# Filter CPRSOrder entry date to those Entered at or after arrival time and at or before discharge or 8 hours after arrival time. 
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

# Step 3: Join in orderable item information (there may be multiple medications or labs within a given order)
edis_orders_filt_item <- ordereditem %>% # Join by CPRSOrder.OrderedItem
  inner_join(tempOrders %>% 
               select(EDISLogSID, CPRSOrderSID, OrderService, EnteredDateTime), by = "CPRSOrderSID") %>% 
  collect()
  
edis_orders_filt_item <- edis_orders_filt_item %>%   
  left_join(orderableitem, by = "OrderableItemSID", copy = T) %>% 
  left_join(displaygroup, by = "DisplayGroupSID", copy = T) %>% 
  write_parquet("parquet/edis_orders_filt_item2.parquet")

# 196,137,557

# Step 4: Count distinct rows of order service types ordered at a given time and widen data frame to count_M, count_R, and count_L.  
edis_orders_cprs <- read_parquet(file = "parquet/edis_orders_filt_item2.parquet", col_select = c("EDISLogSID", "EnteredDateTime", "OrderableItemName", "OrderService")) %>%
  distinct() %>% 
  collect()

setDT(edis_orders_cprs)

edis_orders_cprs <- edis_orders_cprs[, .(count = .N), by = .(EDISLogSID, OrderService)]

# 44,814,436 (OrderableItemSID only)
# 51,479,080 (OrderableItemName)

# Pivot so that each OrderService type is it own column with a count (M, R, L)
# Fill missing with 0 (counted no M, R, or L)
edis_orders_cprs <- edis_orders_cprs %>% 
  pivot_wider(names_from = "OrderService", values_from = "count", names_prefix = "count_", values_fill = 0) %>% 
  write_parquet("parquet/orders_new.parquet")

# Examine counts:
janitor::tabyl(edis_orders_cprs$count_L)
janitor::tabyl(edis_orders_cprs$count_M)
janitor::tabyl(edis_orders_cprs$count_R)







