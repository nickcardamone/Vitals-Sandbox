# VS - 3.8.1.4 : Top Labs / Top Meds
# Nick Cardamone
# 5/14/2026

library(data.table)
library(arrow)
library(tidyverse)
library(janitor)
library(readxl)
library(openxlsx)
library(AMR)
library(DOPE)
library(plyr)

####################################
# Prepare all EDIS Orders (warning - this is large parquet file)
####################################
setwd("P:/ORD_Schwartz_202412057D/nick/Vitals Sandbox/R/Vitals-Sandbox/")

analysis_ds_EDIS <- open_dataset("parquet/analysis_dataset_filtered.parquet") %>%
  select(EDISLogSID) %>%
  distinct()

orders <- read_parquet("parquet/edis_orders_filt_item2.parquet") %>%
  mutate(EDISLogSID = as.character(EDISLogSID))

##################################################################################
# Extract antibiotic names: manually generated list based on review from DL and AS
##################################################################################

abx_list <- read_csv("antibiotics_list.csv") %>%
  mutate(br = str_split(Brand, "[;/]")) %>%
  unnest_wider(br, names_sep = "", names_repair = "unique") %>%
  filter(Generic != "Mupirocin", Brand != "Bacitracin") %>%
  mutate(Generic = if_else(Generic == "Penicillin G", "Penicillin", Generic))

##########################################################
# Extract synonyms for each antibiotics using AMR package
##########################################################

generic_names <- abx_list$Generic %>% na.omit() %>% unique()
brand_names <- c(abx_list$br1, abx_list$br2, abx_list$br3) %>% na.omit() %>% unique()
any_name <- c(generic_names, brand_names, "CEPHALEXIN", "Ceftolozane")

synm <- AMR::ab_synonyms(any_name)
synm_list <- synm %>%
  unlist() %>%
  as.vector() %>%
  as.data.frame() %>%
  filter(. != "") %>%
  distinct() %>%
  pull(.)

# drop any synonym that has fewer than 6 characters: these are more likely to be non-specific words that cause false positives (e.g. "Cef" matches Cefepime but also Cefazolin, Cefoxitin, etc.). 
terms <- synm_list[nchar(synm_list) >= 6] %>% unique()
terms <- terms[terms != "compound"]
any_pattern <- c(tolower(any_name), terms)

# Extract synonyms for top-3 antibiotics: cefepime, vancomycin, pip-taz.
t3_synm <- c(
  synm[["Cefepime"]],
  synm[["Vancomycin"]],
  synm[["Piperacillin/tazobactam"]]
)

# Flatten, deduplicate, lowercase, then add hardcoded tokens for common VA order-name patterns.
t3_terms <- t3_synm %>%
  unlist() %>% as.vector() %>% as.data.frame() %>% filter(. != "") %>% distinct() %>% pull(.) %>%
  tolower()

t3_terms <- unique(c(
  "cefepime", "vancomycin", "piperacillin/tazobactam",
  "piptazo", "piptaz", "zosyn", "pip taz",
  t3_terms
))

####################################
# Medications
####################################

# Extract all EDIS orders with OrderService "M" (medications), get distinct OrderableItemName, and join with analysis_ds_EDIS to filter to our analysis dataset. This gives us the list of unique medication items that appear in our dataset, which we will classify using the synonym-based patterns and exclusion rules defined below.
med_edis <- orders %>%
  filter(OrderService == "M") %>%
  transmute(EDISLogSID, OrderableItemName) %>%
  distinct() %>%
  inner_join(analysis_ds_EDIS %>% collect(), by = "EDISLogSID")

# Extract unique med names from our EDIS cohort for classification.
med_names <- table(med_edis$OrderableItemName) %>% as.data.frame() %>% arrange(desc(Freq))

# Extract medication names from each OrderableItemName using the AMR package's lookup() function, which returns a list of synonyms for each input term. We flatten this list and convert it to a data frame for easier manipulation. This step may take some time due to the number of items and the nature of the lookup function.
ext_abx <- function(x) {
  md <- parse(x) %>% AMR::lookup(searchClass = FALSE, searchCategory = FALSE, searchSynonym = FALSE)
  flatten(md) %>% unlist() %>% as.data.frame()
}
# Run the function then flatten the results into a wide format where each synonym category becomes a separate column. We also add an 'id' column to keep track of the original item index. We use tryCatch to handle any errors that may arise during the lookup process, returning NA for items that cause errors.
text <- as.character(med_names$Var1)
tract_results <- lapply(text, function(txt) tryCatch(ext_abx(txt), error = function(e) NA))

flatten_wide <- lapply(tract_results, function(df) {
  tryCatch({
    df$id <- seq_len(nrow(df))
    pivot_wider(df, names_from = 2, values_from = 1) %>%
      as.data.frame() %>%
      remove_empty(which = "cols")
  }, error = function(e) NA)
})

# Combined flattened results into a single dataframe.
result_df <- do.call(plyr::rbind.fill, lapply(flatten_wide, as.data.frame))
med_names_all <- bind_cols(med_names, result_df)

# STEP 1 – EXPORT (run once while connected to the grid, then re-comment)
# write_csv(med_names_all %>% rename(med = Var1) %>% select(med, starts_with(".")) %>%
#   rename_with(~paste0("medstring_", seq_along(.)), -med), "med_names_all.csv")

###############################################################################
# STEP 2 – LOAD (local iteration: load from CSV; skip AMR pipeline above)
###############################################################################

# CSV columns: med, medstring_1 .. medstring_N (one tokenized synonym per column)
med_names_all <- read.csv("med_names_all.csv") %>%
  dplyr::select(-X, -Freq)

# Pivot the wide synonym columns into long format (one synonym per row).
# No Freq column in the local CSV — Freq is added as NA and used only for ordering.
med_long <- med_names_all %>%
  #mutate(Freq = NA_integer_) %>%
  pivot_longer(-Var1, names_to = "num", values_to = "drug_name") %>%
  filter(!is.na(drug_name), nchar(drug_name) >= 4)

med_long <- med_long %>%
  mutate(
    lower_name       = str_replace(tolower(drug_name), stringr::regex("^z{2,5}", ignore_case = TRUE), ""),
    lower_item       = tolower(Var1),
    lower_item_clean = str_replace(tolower(Var1), stringr::regex("^(?:z{2,5}|x{2,3})", ignore_case = TRUE), "")
  )


####################################
# Helper patterns
####################################

# "tazobactam" removed: prevents ceftolozane/tazobactam from setting has_pip=1
# (ceftolozane/tazobactam contains "tazobactam" which would combine with has_taz=1 and incorrectly mark it is_top3; pip_taz combo requires piperacillin-side match)
pip_taz_tokens <- c("piperacillin", "piptazo", "piptaz", "pip taz", "pip/taz", "zosyn", "piper", "\\bpip\\b")
pip_regex <- regex(paste(pip_taz_tokens, collapse = "|"), ignore_case = TRUE)

# ---------------------------------------------------------------------------
# Route/form exclusion tokens (referenced by per-category exclusion regexes
# below; defined once so wording is consistent across categories)
# ---------------------------------------------------------------------------
# Ophthalmic / ear / topical routes
nonsystemic_routes <- paste(
  "\\bOPH\\b", "\\b,OPH\\b", ",OPH\\b", "SUSP,OPH", # ophthalmic abbreviations
  "OPHTH", "OPHTHALMIC",                                # ophthalmic full/partial
  "INTRAVIT", "INTRAVITREAL",                           # intravitreal injection
  "\\bOTIC\\b", "\\bEAR\\b",                           # ear/otic — \bOTIC\b prevents matching "OSMOTIC"/"ISO-OSMOTIC"
  "\\bEYE\\b", "EYE DROPS", "EYEDROPS",               # eye drops
  "\\bTOP(?:ICAL)?\\b",                                # topical (word-bounded to avoid TOPROL)
  "CREAM", "OINT", "\\bGEL\\b", "LOTION",             # topical forms
  "VAG",                                                # vaginal
  "INHL", "NEB",                                        # inhaled / nebulized
  "IRRG", "IRRIG",                                      # irrigation
  "DRESSING", "WOUND",                                  # wound care
  "APPLICATOR",
  "NASAL",                                              # nasal route
  "\\bSPRAY\\b",
  "SOAP", "SHAMPOO",
  sep = "|"
)

# Oral / rectal / non-IV vancomycin routes — shared between vanc_noniv and top3_excl.
# "\\bORAL\\b" matches ",ORAL" suffix (word boundary after comma), "CAP,ORAL",
# "SOLN,ORAL", "RENST-ORAL" (hyphen creates word boundary before ORAL), etc.
vanc_noniv_pat <- "\\bORAL\\b|\\bRECTAL\\b|\\bENEMA\\b|RENST-ORAL"
vanc_noniv <- regex(vanc_noniv_pat, ignore_case = TRUE)

# ---------------------------------------------------------------------------
# Per-category exclusion regexes
# Each regex is self-contained and documented. Changing one does NOT affect
# the others. Apply only in the Phase 2 mutate() chain below.
# ---------------------------------------------------------------------------

# Lab-order noise pattern — shared across abx_excl, top3_excl, pred_excl.
lab_noise_pat <- "CULTURE|C\\s*&\\s*S|C&S|PCR|LEVEL|TROUGH|RANDOM|DRAW"

# Antibiotic exclusions (is_any_abx)
# Excludes: non-systemic routes, compounded/kit noise, lab orders,
#           hepatic non-antibiotics, wound products, non-abx synonym imposters,
#           and vancomycin monitoring labs.
# NOTE: compound_noise is intentionally IN this list (compounded ophthalmic
# vancomycin is excluded), but intentionally NOT in top3_excl (compounded IV
# vancomycin/cefepime/pip-taz are valid top3 orders).

abx_excl <- regex(
  paste(
    nonsystemic_routes,
    #"COMPOUND|COMPOUNDED|MISCELLANEOUS",
    # non-systemic routes; legitimate IV premix kits, oral vancomycin compound packs (C. diff),
    # and multi-drug misc antibiotic orders (H. pylori triple therapy) should pass through.
    "FORMULA|OUTSOURCE",                                  # compounding formulas + outsourced orders
    "DRESSING|SILVER",                                    # wound care products
    lab_noise_pat,                                        # lab orders masquerading as med orders
    "VANCOMYCIN\\s+(LEVEL|TROUGH|RANDOM|DRAW)",          # vancomycin monitoring labs
    # Hepatic/GI non-systemic antibiotics
    "RIFAXIMIN",                                          # GI use only
    "NEOMYCIN\\s+(TAB|ORAL|SOLN)",                       # GI decontamination
    "NEOMYCIN SULFATE\\s+(TAB|ORAL|SOLN)",                       # GI decontamination
    "LACTULOSE",                                          # laxative, not antibiotic
    # Non-antibiotic items matching antibiotic synonym patterns
    "MOUTHWASH",
    "SULFASALAZINE",                                      # DMARD for arthritis/IBD
    "PREPARATION H",                                      # hemorrhoid product
    "\\bTROCHE\\b",                                      # oral topical lozenge (clotrimazole)
    "MIRACLE MOUTHWASH|TRIPLE MIX|\\bDENTAL\\b|\\b,DENTAL\\b",                       # mouthwash compounds
    "NYSTATIN.*(DIPHENHYDRAMINE|LIDOCAINE)|(DIPHENHYDRAMINE|LIDOCAINE).*NYSTATIN",  # magic mouthwash variants (diphenhydramine or lidocaine as co-ingredient)
    "SQUIBB.*(WAFER|POUCH)|OSTOMY.*SQUIBB|COLOSTOMY.*SQUIBB", # ostomy supplies
    "HYDROCODONE", "NALTREXONE",
    # Administrative / non-treatment antibiotic order identifiers
    "\\bLOCK\\b",                                       # antibiotic catheter lock solutions (not systemic)
    "QUICK ORDER MENU",                                  # VA menu navigation orders, not prescriptions
    "\\bFOLLOW-UP\\b",                                  # outpatient follow-up/scheduling orders
    "\\bOI\\s+MISCELLANEOUS\\b",                         # VA administrative misc OI identifiers
    "ANTIBIOTIC\\s+MONITORING\\s+PATIENT",              # antibiotic monitoring admin orders
    sep = "|"
  ), ignore_case = TRUE
)

# Top-3 antibiotic exclusions (is_top3): cefepime, vancomycin IV, pip-taz IV
# Stricter than abx_excl for route: oral/rectal/enema vancomycin is demoted
# from top3 but kept as any_abx (it is still an antibiotic, just not IV top3).
# compound_noise intentionally ABSENT: compounded IV orders are valid top3.
top3_excl <- regex(
  paste(
    nonsystemic_routes,                                   # ophthalmic/otic/topical
    vanc_noniv_pat,                                       # oral/rectal/enema vancomycin
    "VANCOMYCIN\\s+(LEVEL|TROUGH|RANDOM|DRAW)",           # monitoring labs
    lab_noise_pat,                                        # lab orders
    sep = "|"
  ), ignore_case = TRUE
)

# Prednisone exclusions (is_prednisone)
pred_excl <- regex(
  paste(
    nonsystemic_routes,
    "COMPOUND|COMPOUNDED|FORMULA|\\bKIT\\b|MISCELLANEOUS|RX\\b|OUTSOURCE",
    "DRESSING|SILVER",
    lab_noise_pat,
    sep = "|"
  ), ignore_case = TRUE
)

# Acetaminophen combination product block
# Any item matching acetaminophen/tylenol detection that ALSO contains one of
# these co-ingredients is excluded (it is a combo product, not plain APAP).
acetaminophen_combo_block <- regex(
  paste(
    "CODONE", "HYDROCODONE", "HYDROCODO", "HYDROCONE",    # oxycodone/hydrocodone (incl. misspellings)
    "\\bCODEINE\\b", "\\bCOD\\b", "CODEINE",       # codeine; \bCOD\b catches "W/COD 12MG"
    "TRAMADOL",
    "BUTALBITAL", "BUTALBUTAL", "\\bBUTALB\\b", "\\bBUTAL\\b",
    "\\bCAFFEINE\\b", "\\bCAFF\\b", "\\bCAFN\\b", "\\bCAFFE\\b",
    "ISOMETHEPTENE", "\\bISOMETH\\b", "\\bISOME\\b",
    "DICHLORALPHEN", "DICHLORAL", "\\bDICHLOR\\b",
    "DEXTROMETHORP", "\\bDM\\b",                          # dextromethorphan
    "DIPHENHYDRAMINE", "\\bDIPHEN\\b",                   # PM / antihistamine combos
    "PHENYLEPHRINE", "\\bPHENYLEP\\b", "PHENYLTOLOXAMINE", # decongestant combos (PHENYLEP = VA abbrev.)
    "\\bASPIRIN\\b", "\\bASA\\b",                        # aspirin combos
    "CHLORPHENIRAMINE", "CHLORPHENIR", "CHLORPHENAR", "\\bCTM\\b", # antihistamine combos (CHLORPHENAR = VA abbrev.)
    "DOXYLAMINE", "\\bDOXYL\\b",                         # sleep-aid combos
    "LIDOCAINE", "MAALOX", "CORICIDIN",
    "\\bPM\\b", "\\bCOLD\\b", "\\bSINUS\\b",            # product-line combo modifiers
    sep = "|"
  ), ignore_case = TRUE
)
tylenol_regex <- regex("TYLENOL", ignore_case = TRUE)

ondansetron_regex <- regex("ONDANSETRON|ZOFRAN", ignore_case = TRUE)

# Sodium chloride / normal saline exclusions
# Items matching NaCl detection that also match any of these are NOT IV saline.
sodium_chloride_bad <- regex(
  paste(
    # Route/form exclusions: these are not IV saline
    "IRRG|IRRIG|FLUSH|LOCK|NEB|INHL|INHAL|OPH|OPHTH|TAB|CAP|ORAL|GRANULE|DRESSING|WOUND|SPRAY|CONTACT LENS|\\bSYRINGE INJ\\b|\\bSYR INJ\\b|\\bSYR\\) INJ\\b|DILUENT|METRONIDAZOLE",
    "NASAL", "\\bGEL\\b", "ENEMA", "\\bOTIC\\b", "\\bEAR\\b", # additional non-IV routes — \bOTIC\b prevents matching ISO-OSMOTIC
    "4meq|14.6%|23.4%",
    "\\b5ML\\b|\\b10ML\\b|\\b15ML\\b|\\b3ML\\b",
    "RANITIDINE",
    # Drug-in-NaCl vehicles: classify by the primary drug, not the NaCl carrier.
    # \bHEPARIN\b changed to plain HEPARIN: word-boundary fails for prefixed names
    # like XXXHEPARIN and ZHEPARIN (prefix letters are word chars, no \b before H).
    "TRANEXAMIC|TIROFIBAN|ARGATROBAN|PHENYLEPHRINE|PHENOBARBITAL|PANTOPRAZOLE",
    "NOREPINEPHRINE|NICARDIPINE|NALOXONE|MORPHINE|MIDAZOLAM|MICAFUNGIN",
    "METHYLPREDNISOLONE|MAGNESIUM SULFATE|LEVETIRACETAM|LABETALOL|KETAMINE",
    "\\bINSULIN\\b|HYDROMORPHONE|HEPARIN|FLUCONAZOLE|FENTANYL|FAMOTIDINE",
    "ESMOLOL|EPINEPHRINE|\\bEPI\\b|DILTIAZEM|DEXMEDETOMIDINE",
    "CALCIUM GLUC|CALCIUM GLUCONATE|ZOLEDRONIC|BENZYL ALCOHOL|SINUS RINSE|LACTULOSE",
    "BACTERIOSTATIC|\\bBACT.\\b",
    sep = "|"
  ), ignore_case = TRUE
)

# Pre-compiled item-name fallback patterns: detect antibiotic/top3 names directly in
# OrderableItemName for premix/KIT/ISO-OSMOTIC/compound orders where AMR synonym
# extraction may return no rows (e.g., "CEFAZOLIN 1GM ISO-OSMOTIC DEXTROSE 50ML INJ").
abx_itemname_pat <- regex(
  paste0("\\b(?:", paste(c(
    # User-reported missed items
    "ampicillin", "azithromycin", "aztreonam", "cefazolin", "cefepime",
    "cefotetan", "ceftriaxone", "doxycycline", "amoxicillin", "clarithromycin",
    # Common broad-spectrum IV antibiotics ordered as premix / ISO-OSMOTIC bags
    "meropenem", "imipenem", "ertapenem", "doripenem",
    "piperacillin", "vancomycin", "linezolid", "daptomycin", "tigecycline",
    "ciprofloxacin", "levofloxacin", "moxifloxacin",
    "gentamicin", "tobramycin", "amikacin",
    "ceftazidime", "cefuroxime", "cefoxitin", "cefdinir", "cephalexin",
    "nafcillin", "oxacillin", "penicillin",
    "clindamycin", "metronidazole", "trimethoprim", "sulfamethoxazole",
    "nitrofurantoin", "rifampin", "tetracycline", "erythromycin",
    "colistin", "polymyxin", "cefadroxil", "fosfomycin"
  ), collapse = "|"), ")\\b"),
  ignore_case = TRUE)
t3_itemname_pat <- regex(
  "\\bcefepime\\b|\\bvancomycin\\b|\\bpiptaz\\b|\\bzosyn\\b",
  ignore_case = TRUE)


#####################
# Phase A: Aggregate raw detection signals from synonym rows
# No exclusions here — only max() of synonym-row matches and item-level flags.
# All inclusion/exclusion logic is in Phase B below.
#####################
setDT(med_long)
med_long[, `:=`(
  # Synonym-based detection (operates on lower_name — one row per synonym per item)
  is_any_abx_raw  = as.integer(lower_name %in% any_pattern),
  is_top3_raw     = as.integer(lower_name %in% t3_terms),
  # Item-level detection (lower_item is constant across all rows for the same item)
  has_pip         = as.integer(str_detect(lower_item, pip_regex)),
  has_taz         = as.integer(str_detect(lower_item, regex("taz", ignore_case = TRUE))),
  # NaCl: 5 surface forms — consolidated by max() in aggregation below
  sig_nacl        = as.integer(str_detect(lower_item, regex("nacl", ignore_case = TRUE))),
  sig_sodium_cl   = as.integer(str_detect(lower_item, regex("sodium\\s+chloride", ignore_case = TRUE))),
  sig_sod_cl      = as.integer(str_detect(lower_item, regex("sod chloride", ignore_case = TRUE))),
  sig_sod_cl2     = as.integer(str_detect(lower_item, regex("^sodium cl", ignore_case = TRUE))),
  sig_norm_saline = as.integer(str_detect(lower_item, regex("normal\\s+saline", ignore_case = TRUE))),
  # Other item-level drug detections
  is_acetaminophen_raw = as.integer(
    str_detect(lower_item, regex("acetaminophen|paracetamol", ignore_case = TRUE)) |
      str_detect(lower_item, tylenol_regex)
  ),
  is_ondansetron_raw = as.integer(str_detect(lower_item, ondansetron_regex)),
  is_prednisone_raw  = as.integer(
    str_detect(lower_item, regex("prednisone", ignore_case = TRUE)) &
      !str_detect(lower_item, regex("diphenhydramine|lidocaine", ignore_case = TRUE))
  ),
  # Item-name fallback: catches premix/KIT/ISO-OSMOTIC items where AMR extraction may return no synonyms
  # Uses lower_item_clean (ZZ/XXX prefix stripped) so \b word boundaries fire correctly
  is_abx_in_item   = as.integer(str_detect(lower_item_clean, abx_itemname_pat)),
  is_t3_in_item    = as.integer(str_detect(lower_item_clean, t3_itemname_pat))
)]

# Aggregate to one row per OrderableItemName
# max() over synonym rows is safe: item-level flags are identical for all rows
# of the same item; synonym flags (is_any_abx_raw, is_top3_raw) correctly OR
# across synonyms using max().
med_simp_raw <- med_long[, .(
  drug_name        = paste(lower_name, collapse = ";"),
  is_any_abx_raw   = max(is_any_abx_raw),
  is_top3_raw      = max(is_top3_raw),
  has_pip          = max(has_pip),
  has_taz          = max(has_taz),
  is_nacl_raw      = max(sig_nacl | sig_sodium_cl | sig_sod_cl | sig_sod_cl2 | sig_norm_saline),
  is_acetaminophen_raw = max(is_acetaminophen_raw),
  is_ondansetron_raw   = max(is_ondansetron_raw),
  is_prednisone_raw    = max(is_prednisone_raw),
  is_abx_in_item       = max(is_abx_in_item),
  is_t3_in_item        = max(is_t3_in_item)
), by = .(OrderableItemName = Var1)]

#####################
# Phase B: Apply all exclusions and cross-category rules in one transparent chain
# Each category is fully self-contained. Order matters only for:
#   is_top3 -> is_any_abx promotion (done inline, not as a correction patch)
#   is_sodium_chloride mutual exclusion (depends on other flags being finalized)
#####################
med_simp <- med_simp_raw %>%
  mutate(
    
    # --- is_top3 ---
    # IV cefepime / IV vancomycin / pip-taz only.
    # Excludes: non-systemic routes, oral/rectal/enema vancomycin, monitoring labs.
    # is_t3_in_item fallback catches ISO-OSMOTIC/RTU premix orders where AMR may return no synonyms.
    is_top3 = as.integer(
      ((has_pip & has_taz) | is_t3_in_item) &
        !str_detect(OrderableItemName, top3_excl)
    ),
    
    # --- is_any_abx ---
    # Any systemic antibiotic.
    # Excludes: non-systemic routes, compounding formulas, outsourced orders, lab orders,
    #           wound products, hepatic non-abx, synonym imposters, monitoring labs.
    # is_abx_in_item fallback catches premix/KIT/ISO-OSMOTIC items where AMR may return no synonyms.
    # is_top3 promotion (top3 implies any_abx) is applied inline immediately after.
    is_any_abx = as.integer(
      (pmax(is_any_abx_raw, is_abx_in_item) | (has_pip & has_taz)) &
        !str_detect(OrderableItemName, abx_excl)
    ),
    
    # top3 implies any_abx — inline, not a later correction patch
    is_any_abx = as.integer(pmax(is_any_abx, is_top3)),
    
    # DRAW VANCOMYCIN LEVEL orders: nurse draw associated with IV vancomycin treatment;
    # blocked by lab_noise_pat (DRAW, LEVEL) in abx_excl/top3_excl but are valid treatment orders.
    is_top3    = as.integer(pmax(is_top3,    str_detect(OrderableItemName, regex("\\bDRAW\\s+VANCOMYCIN\\b", ignore_case = TRUE)))),
    is_any_abx = as.integer(pmax(is_any_abx, is_top3)),
    
    # --- is_acetaminophen ---
    # Plain acetaminophen/paracetamol/Tylenol only.
    # Excludes: combination products containing any co-ingredient in combo_block.
    is_acetaminophen = as.integer(
      is_acetaminophen_raw &
        !str_detect(OrderableItemName, acetaminophen_combo_block)
    ),
    
    # --- is_ondansetron ---
    is_ondansetron = as.integer(is_ondansetron_raw),
    
    # --- is_prednisone ---
    # Systemic prednisone only.
    # Excludes: non-systemic routes, compound noise, wound products, lab orders.
    is_prednisone = as.integer(
      is_prednisone_raw &
        !str_detect(OrderableItemName, pred_excl)
    ),
    
    # --- is_sodium_chloride ---
    # IV / systemic normal saline only.
    # Excludes: non-IV routes/forms, drug-in-NaCl vehicles.
    # Mutual exclusion with named drug categories: if an item already has a
    # primary drug flag it is classified by that drug, not as plain saline.
    # This replaces the old post-aggregation Rule 2 correction patch.
    is_sodium_chloride = as.integer(
      is_nacl_raw &
        !str_detect(OrderableItemName, sodium_chloride_bad) &
        !(is_any_abx | is_acetaminophen | is_ondansetron | is_prednisone)
    ),
    
    # --- categorized ---
    # Derived last, after all flags are final.
    categorized = as.integer(
      is_any_abx | is_top3 | is_sodium_chloride |
        is_acetaminophen | is_ondansetron | is_prednisone
    )
  )

med_simp <- med_simp %>% 
  filter(OrderableItemName != "0.9% BACT. SODIUM CHLORIDE INJ ") %>% # remove stubborn item that should be excluded.
  filter(OrderableItemName != "NEOMYCIN SULFATE TAB ") # remove stubborn item that should be excluded.
  
med_simp_cat <- med_simp %>% 
  mutate(OrderableItemName = trimws(OrderableItemName)) %>%
  filter(categorized == 1)
  
cmb_meds <- read.xlsx("VS-3 Publication Analyses/cmb_meds_05_04_2026.xlsx") %>% distinct()

# Diff: cmb_meds (manual reference) vs med_simp_cat (algorithm output)
meds_missed  <- cmb_meds[cmb_meds$OrderableItemName %in% setdiff(cmb_meds$OrderableItemName, med_simp_cat$OrderableItemName), ]   # manual has, algo missed
meds_new     <- med_simp_cat[med_simp_cat$OrderableItemName %in% setdiff(med_simp_cat$OrderableItemName, cmb_meds$OrderableItemName), ]  # algo added, not in manual
meds_in_both <- merge(cmb_meds, med_simp_cat, by = "OrderableItemName", suffixes = c("_cmb", "_algo"))

med_classified_final <- med_simp

####################################
# Med classification output
# med_simp has one row per OrderableItemName with all category flags.
# Save locally for review/iteration; join back to orders as needed.
####################################
# write_parquet(med_simp, "parquet/med_classified.parquet")


####################################
# Lab patterns
####################################
blood_culture_rx <- regex(
  paste(
    "BLOOD\\s*(CULTURE|C&S)",                  # BLOOD CULTURE, BLOOD C&S
    "CULTURE,\\s*BLOOD",                        # CULTURE, BLOOD
    "\\bCULTURE BLOOD\\b",                     # CULTURE BLOOD
    "BLOOD AEROBIC/ANAEROBIC CULTURE",           # full form
    "CULTURE\\s*:\\s*\\(?\\s*BLOOD",          # CULTURE:BLOOD, CULTURE: (BLOOD) (1 SET)
    "\\bBLOOD\\s+CUL[T]?\\b",                 # BLOOD CULT (SET 1&2), BLOOD CUL SCREEN
    "\\bBLD\\s+CULTURE\\b",                    # BLD CULTURE PANEL
    "\\bBLOOD\\s+AER",                         # BLOOD AER/ANA CULTURE
    "\\bSUSCEPT\\w*\\s*-\\s*BLOOD\\b",        # CULTURE & SUSCEPT - BLOOD
    sep = "|"
  ),
  ignore_case = TRUE
)
# Fixed: \bURINE (REFLEX)\b and \bCULTURE: (URINE)\b had unescaped parens (capture groups, not literals).
# Fixed forms use \( \) for literal parentheses + \s* for flexible spacing. No-paren fallbacks retained.
# Added: \bURINE SCREEN\b (catches URINE SCREEN-MICROBIOLOGY) and CULTURE.*\bURINE\b
#   (catches CULTURE/SUSCEPTIBILITY-URINE). blood_culture_rx is checked first so CULTURE.* is safe.
urine_culture_rx <- regex(
  paste(
    "\\bURINE\\s*\\(REFLEX\\)",  "\\bURINE REFLEX\\b",       # URINE (Reflex) — paren and no-paren forms
    "\\bUA RFLX\\b",
    "\\bCULTURE:\\s*\\(URINE\\)", "\\bCULTURE:\\s*URINE\\b",  # CULTURE: (URINE) — paren and no-paren forms
    "\\bCULTURE URINE\\b", "\\bUA REFLEX\\b",
    "\\bURINE MICROSCOPIC\\b", "\\bUA MICROSCOPIC\\b",
    "URINALYSIS",
    "URINE\\s*(CULTURE|C&S)",
    "CULTURE,\\s*URINE", "URINE C&S",
    "\\bEMERGENCY ROOM UA\\b",
    "\\bURINE SCREEN\\b",                                     # e.g. URINE SCREEN-MICROBIOLOGY
    "CULTURE.*\\bURINE\\b",                                   # e.g. CULTURE/SUSCEPTIBILITY-URINE
    "\\bURINE\\s+MICROSCOP",                                  # URINE MICROSCOPIC, URINE MICROSCOPY
    "\\bMICROSCOP\\w+\\s+URINE\\b",                         # MICROSCOPIC URINE EXAM (reversed order)
    "\\bURINE\\s+MACRO\\b",                                   # URINE MACROSCOPIC, URINE MACRO w REFLEX
    "\\bCULT\\b.*\\bURINE\\b|\\bURINE\\b.*\\bCULT\\b",   # CULT, URINE (CULT as standalone word)
    "\\bC&S\\b.*\\bURINE\\b|\\bURINE\\b.*\\bC&S\\b",       # C&S FOLEY URINE, URINE GRAM STAIN AND C&S
    "\\bURINE\\s+CX\\b",                                      # URINE CX REFLEX
    sep = "|"
  ),
  ignore_case = TRUE
)
cbc_flow_block <- regex("FLOW", ignore_case = TRUE)
# DEHYD|DEHYR added to catch misspellings: "LACTATE DEHYROGENASE (LD)", "LACTATE DEHYD ISOS"
lactate_drop <- regex("DEHYD|DEHYR|DEHYDROGENASE|LDH|CSF|FLUID|RINGER|HALOPERIDOL LACTATE|MILRINONE|D-?LACTATE|PERIT|PLEUR|SYNOV|PERITONEAL|PLEURAL|SYNOVIAL", ignore_case = TRUE)
ua_exclude <- regex(
  paste(
    "BUPRENORPHINE|DRUG|W/RFX",                                # POC removed: valid POC urinalysis orders are included
    "TOX|OPIATE|OPIATES|BENZ|FENTANYL|NORFENTANYL|OXYCODONE|METHADONE|NICOTINE|TRICH|ANTIGEN|STREP",
    "PORPH|METANEPHRINE|HIAA|5-HYDROXY|AMYLASE|HEAVY METAL|METAL",
    "GLUCURONIDE",                                              # ethyl glucuronide (alcohol metabolite screen)
    "TRAMADOL",                                                # tramadol urine screen
    "SUBOXONE",                                                # suboxone brand (buprenorphine/naloxone) screen
    "\\bN/L\\b",                                              # N/L urine screen
    # 24H/24HR/24 HR/24 HOUR all caught by 24\s*H(OUR|R)?
    # RANDOM and PROFILE removed: redundant (PORPH/METAL/METANEPHRINE already exclude those random-UA analyte panels);
    # removal allows microalbumin, protein electrophoresis, and ratio-UA panels through
    "24\\s*H(?:OUR|R)?\\b|QUANT",
    # Creatinine/body-fluid specimens that contain \bUA\b incidentally
    "BODY FLUID|SPOT UA|\\bCREATININE\\b",
    # Specific analytes that share (UA) suffix but are not urinalysis panels
    # \(UA\) removed: too broad (blocked valid items like "(UA) MICROSCOPIC", "URINE PROTEIN (UA)")
    "ACETAMINOPHEN|\\bETOH\\b",
    # Known analyte-UA suffix items seen in review (ANALYTE UA(labcode) pattern)
    "ASCORBIC|ACORBIC|ARSENIC|ALDOSTERONE",
    # Discontinued lab order suffix: "ACORBIC ACID UA(d/c)"
    "UA\\s*\\(d/?c\\)",
    # Culture orders explicitly excluding urine specimens
    "NOT BLOOD OR URINE",
    # Non-urine specimen cultures (e.g. HSV culture non-urine, Chlamydia culture non-urine)
    "NON[-\\s]?URINE",
    # Diabetic urine screen — metabolic panel, not a urinalysis panel
    "DIABETIC\\s+URINE\\s+SCREEN",
    # Legionella urine antigen screen — targeted antigen test, not a UA panel
    "\\bLEGIONELLA\\b",
    # PCP/phencyclidine drug screens
    "PHENCYCLIDINE|\\bPCP\\b",
    sep = "|"
  ),
  ignore_case = TRUE
)


####################################
# Labs
####################################

lab_edis_orders_cprs <- orders %>%
  filter(OrderService == "L") %>%
  transmute(EDISLogSID, OrderableItemName) %>%
  inner_join(analysis_ds_EDIS %>% select(EDISLogSID) %>% collect(), by = "EDISLogSID")

lab_names <- table(lab_edis_orders_cprs$OrderableItemName) %>% as.data.frame() %>% arrange(desc(Freq))

# STEP 1 – EXPORT (run once while connected to the grid, then re-comment)
# write_csv(lab_names %>% rename(labname = Var1) %>% select(labname), "lab_names_all.csv")

# STEP 2 – LOAD
# CSV column: labname
lab_names <- read.csv("lab_names_all.csv") %>%
  dplyr::mutate(Var1) %>%
  dplyr::select(-X)

# CBC detection patterns — character vector (any() over str_detect calls).
# cbc_flow_block exclusion is applied inside categorize_labs.
cbc_patterns <- c(
  "^CBC$", "^CBC ", " CBC$", "\\bCBC\\b", "\\bZZCBC\\b", "\\bCBC3\\b",
  "CBC WITH", "CBC W/", "CBC &", "CBC +", "CBC/7",
  "DIFF, AUTOMATED", "AUTOMATED DIFF",
  "COMPLETE BLOOD COUNT", "CBC PROFILE",
  "CBC/PLT",
  "DIFF COUNT \\(BLOOD\\)", "DIFF COUNT-BLOOD", "DIFF\\s+COUNT\\s+BLOOD",
  "\\bDIFF\\s*\\(BLOOD\\)",     # DIFF (BLOOD), DIFF(BLOOD)
  "\\bDIFF\\s+BLOOD\\b",        # DIFF BLOOD
  "\\bDIFF\\s+COUNT\\b.*\\b(?:BLOOD|BLD)\\b",  # DIFF COUNT(MANUAL),BLOOD / DIFF COUNT/PERIPHERAL SMEAR, BLOOD* / DIFF COUNT(BLD)
  "\\b6 PART DIFF\\b",
  "\\bNHP\\b", "HEME PROFILE", "HEMATOLOGY PROFILE"
)

categorize_labs <- function(lab_name) {
  lu <- tryCatch(toupper(lab_name), error = function(e) lab_name)
  
  # Blood culture — checked first; CULTURE.* in urine_culture_rx is safe after this
  if (str_detect(lu, blood_culture_rx)) return("is_Blood_Culture")
  
  # CBC — exclude FLOW cytometry orders
  if (any(str_detect(lu, cbc_patterns))) {
    if (str_detect(lu, cbc_flow_block)) return(NA_character_)
    return("is_CBC")
  }
  
  # Lactate — exclude enzyme/fluid contexts
  # LACTIC[\s_]ACID catches underscore separator (LACTIC_ACID); ACID,?\s*LACTIC catches reversed order (ACID, LACTIC)
  if (str_detect(lu, "LACTIC[\\s_]ACID|ACID,?\\s*LACTIC|LACTATE")) {
    if (str_detect(lu, lactate_drop)) return(NA_character_)
    return("is_Lactate")
  }
  
  # UA — broad \bUA\b match catches -UA suffixes, CLINITEK UA, (UA) prefix, POC UA, etc.
  # plus named culture/reflex patterns. ua_exclude filters non-urinalysis UA uses.
  # \bZZUA\b catches ZZ-prefixed items (e.g. zzUA WITH REFLEX TO CULTURE) — same logic as \bZZCBC\b in cbc_patterns
  ua_detected <- str_detect(lu, "\\bUA\\b|\\bURINALYSIS\\b|\\bZZUA\\b")
  if (str_detect(lu, urine_culture_rx) || ua_detected) {
    if (str_detect(lu, ua_exclude)) return(NA_character_)
    return("is_UA")
  }
  
  NA_character_
}

lab_names_final <- lab_names %>%
  mutate(category = sapply(Var1, categorize_labs)) %>%
  mutate(present = 1) 

lab_names_final <- lab_names_final %>% 
  pivot_wider(names_from = "category", values_from = "present", values_fill = 0, values_fn = max)

lab_names_final <- lab_names_final %>%
  transmute(OrderableItemName = Var1, is_Blood_Culture, is_CBC, is_Lactate, is_UA)

lab_names_final_cat <- lab_names_final %>% 
  mutate(categorized = if_else(is_Blood_Culture + is_CBC + is_Lactate + is_UA>0, 1, 0)) %>% 
  filter(categorized == 1) %>%
  mutate(OrderableItemName = trimws(OrderableItemName))

cmb_labs <- read.xlsx("VS-3 Publication Analyses/cmb_labs_05_04_2026.xlsx") %>% distinct() %>% 
  mutate(OrderableItemName = trimws(Var1))

# Diff: cmb_labs (manual reference) vs lab_names_final_cat (algorithm output)
labs_missed  <- cmb_labs[cmb_labs$OrderableItemName %in% setdiff(cmb_labs$OrderableItemName, lab_names_final_cat$OrderableItemName), ]   # manual has, algo missed
labs_new     <- lab_names_final_cat[lab_names_final_cat$OrderableItemName %in% setdiff(lab_names_final_cat$OrderableItemName, cmb_labs$OrderableItemName), ]  # algo added, not in manual
labs_in_both <- merge(cmb_labs, lab_names_final_cat, by = "OrderableItemName", suffixes = c("_cmb", "_algo"))

lab_classified_final <- lab_names_final

####################################
# Lab classification output
# lab_names_final has one row per OrderableItemName with all category flags.
# Save locally for review/iteration; join back to orders as needed.
####################################
# write_parquet(lab_names_final, "parquet/lab_classified.parquet")

# Join med names to med orders of ed visits

med_outcomes <- med_edis %>% 
  left_join(med_classified_final, by = "OrderableItemName")

# We're only concerned with if they have * any * order that aligns with that category - so take distinct per EDISLogSID.
med_outcomes <- med_outcomes %>% 
  select(EDISLogSID, is_any_abx, is_top3, is_sodium_chloride, is_acetaminophen, is_ondansetron, is_prednisone) %>% 
  distinct()

med_outcomes <- med_outcomes %>% 
  dplyr::group_by(EDISLogSID) %>% 
  dplyr::summarize(
    is_any_abx = max(is_any_abx),
    is_top3 = max(is_top3),
    is_sodium_chloride = max(is_sodium_chloride),
    is_acetaminophen = max(is_acetaminophen),
    is_ondansetron = max(is_ondansetron),
    is_prednisone = max(is_prednisone)
  ) %>%
  collect()

med_outcomes %>% write_parquet("med_outcomes_may21.parquet")

# Join lab names to lab orders of ed visits

lab_outcomes <- lab_edis_orders_cprs %>% 
  left_join(lab_classified_final, by = "OrderableItemName")

lab_outcomes <- lab_outcomes %>% select(EDISLogSID, is_Blood_Culture, is_CBC, is_Lactate, is_UA) %>% distinct()

lab_outcomes <- lab_outcomes %>%
  dplyr::group_by(EDISLogSID) %>% 
  dplyr::summarize(
    is_Blood_Culture = max(is_Blood_Culture),
    is_CBC = max(is_CBC),
    is_Lactate = max(is_Lactate),
    is_UA = max(is_UA)
  ) %>%
  collect()

lab_outcomes %>% write_parquet("lab_outcomes_may21.parquet")
lab_outcomes <- open_dataset("lab_outcomes_may21.parquet") %>% collect()

####################################
# Outputs
####################################

tb <- createWorkbook()
addWorksheet(tb, "med_classified_final");      writeData(tb, "med_classified_final", med_classified_final)
addWorksheet(tb, "lab_classified_final");      writeData(tb, "lab_classified_final", lab_classified_final)
# Stata-style merge sheets
#addWorksheet(tb, "med_compare_both");        writeData(tb, "med_compare_both",    med_compare$both_changed)
#addWorksheet(tb, "med_compare_old_only");    writeData(tb, "med_compare_old_only", med_compare$old_only)
#addWorksheet(tb, "med_compare_new_only");    writeData(tb, "med_compare_new_only", med_compare$new_only)
saveWorkbook(tb, "lab_med_names_check_5_14_2026.xlsx", overwrite = T)

####################################
# Radiology (as before)
####################################

rad_edis_orders_cprs <- orders %>%
  filter(OrderService == "R") %>%
  select(EDISLogSID, OrderableItemName) %>%
  distinct()

rad <- table(rad_edis_orders_cprs$OrderableItemName) %>% as.data.frame()

CT <- paste0("(?i)", paste(c("\\bCT\\b", "\\bCTA\\b", "\\(CT\\", "COMPUTED TOMOGRAPH"), collapse = "|"))
XRAY <- paste0("(?i)", paste(c("\\bXR\\b", "PA&LAT", "\\bCXR\\b", "VIEW", "XRAY", "X-RAY", "SERIES", "PORTABLE"), collapse = "|"))
MRI <- paste0("(?i)", paste(c("MRI", "MAGNETIC IMAGE", "MAGNETIC RESONANCE"), collapse = "|"))

setDT(rad)
rad <- rad[, `:=`(
  is_CT = as.integer(str_detect(Var1, regex(CT, ignore_case = TRUE))),
  is_XRAY = as.integer(str_detect(Var1, regex(XRAY, ignore_case = TRUE))),
  is_MRI = as.integer(str_detect(Var1, regex(MRI, ignore_case = TRUE)))
)]

rad_edis_orders_cprs_topmeds <- rad_edis_orders_cprs %>%
  left_join(rad, by = c("OrderableItemName" = "Var1"))

setDT(rad_edis_orders_cprs_topmeds)
rads_outcomes <- rad_edis_orders_cprs_topmeds[, `:=`(
  is_CT = replace_na(is_CT, 0),
  is_XRAY = replace_na(is_XRAY, 0),
  is_MRI = replace_na(is_MRI, 0))]

setDT(rads_outcomes)
rads_outcomes <- rads_outcomes[, .(
  is_CT = max(is_CT),
  is_XRAY = max(is_XRAY),
  is_MRI = max(is_MRI)
), by = EDISLogSID][, `:=`(
  EDISLogSID = as.character(EDISLogSID),
  is_CT_MRI = if_else(is_CT == 1 | is_MRI == 1, 1, 0)
)
]

write_parquet(rads_outcomes, "parquet/rads_outcomes_april22.parquet")


####################################
# Outputs
####################################

med_top500_categorized <- med_classified_final %>% head(n = 500)
med_ALL_categorized <- med_classified_final %>% filter(categorized == 1)

lab_top500_categorized <- lab_classified_final %>% head(n = 500)
lab_ALL_categorized <- lab_classified_final %>% 
  filter(is_UA == 1 | is_CBC == 1 | is_Blood_Culture == 1 | is_Lactate == 1)

med_top500_categorized <- med_top500_categorized %>% mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName))
med_ALL_categorized <- med_ALL_categorized %>% mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName))

lab_top500_categorized <- lab_top500_categorized %>%
  mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName)) %>%
  select(OrderableItemName, is_UA, is_CBC, is_Blood_Culture, is_Lactate)
lab_ALL_categorized <- lab_ALL_categorized %>%
  mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName)) %>%
  select(OrderableItemName, is_UA, is_CBC, is_Blood_Culture, is_Lactate)

# Run lab comparison (snapshot before vs after lab fixes)
# lab_names_final_OLD must be captured if you want pre/post lab comparison;
# below compares using the final lab_names_final already produced.

tb <- createWorkbook()
addWorksheet(tb, "med_top500");              writeData(tb, "med_top500", med_top500_categorized)
addWorksheet(tb, "med_ALL_categorized");      writeData(tb, "med_ALL_categorized", med_ALL_categorized)
addWorksheet(tb, "lab_top500");              writeData(tb, "lab_top500", lab_top500_categorized)
addWorksheet(tb, "lab_ALL_categorized");      writeData(tb, "lab_ALL_categorized", lab_ALL_categorized)
saveWorkbook(tb, "lab_med_names_comparison_5_21_2026.xlsx", overwrite = T)




















