# VS - 3.8.1 : Top Labs / Top Meds
# Nick Cardamone
# 4/22/2026

library(DBI)
library(dbplyr)
library(dplyr)
library(data.table)
library(matrixStats)
library(stringr)
library(arrow)
library(tidyverse)
library(lubridate)
library(janitor)
library(readxl)
library(openxlsx)
library(knitr)
library(parquetize)
library(table1)
library(AMR)
library(DOPE)
library(plyr)

####################################
# Inputs
####################################
setwd("P:/ORD_Schwartz_202412057D/nick/Vitals Sandbox/R/Vitals-Sandbox/")

analysis_ds_EDIS <- open_dataset("parquet/analysis_dataset_filtered.parquet") %>%
  select(EDISLogSID) %>%
  distinct()

orders <- read_parquet("parquet/edis_orders_filt_item2.parquet") %>%
  mutate(EDISLogSID = as.character(EDISLogSID))

abx_list <- read_csv("antibiotics_list.csv") %>%
  mutate(br = str_split(Brand, "[;/]")) %>%
  unnest_wider(br, names_sep = "", names_repair = "unique") %>%
  filter(Generic != "Mupirocin", Brand != "Bacitracin") %>%
  mutate(Generic = if_else(Generic == "Penicillin G", "Penicillin", Generic))


####################################
# Lookup tables
####################################
#labs_combined <- readxl::read_xlsx("VS-3 Publication Analyses/cmb_labs_05_04_2026.xlsx") %>% distinct()
#meds_combined <- readxl::read_xlsx("VS-3 Publication Analyses/cmb_meds_05_04_2026.xlsx") %>% distinct()


####################################
# Build synonym lists
####################################

generic_names <- abx_list$Generic %>% na.omit() %>% unique()
brand_names <- c(abx_list$br1, abx_list$br2, abx_list$br3) %>% na.omit() %>% unique()
any_name <- c(generic_names, brand_names, "CEPHALEXIN")

synm <- AMR::ab_synonyms(any_name)
synm_list <- synm %>%
  unlist() %>%
  as.vector() %>%
  as.data.frame() %>%
  filter(. != "") %>%
  distinct() %>%
  pull(.)

#terms %>% write.csv("VS-3 Publication Analyses/working/terms.csv")
terms <- read.csv("VS-3 Publication Analyses/working/terms.csv")

terms <- synm_list[nchar(synm_list) >= 6] %>% unique()
any_pattern <- c(tolower(any_name), terms)

t3_synm <- c(synm[["Cefepime"]], synm[["Vancomycin"]], synm[["Piperacillin/tazobactam"]], synm[["Vancomycin"]], synm[["CEFTOLOZANE"]])
t3_terms <- t3_synm %>%
  unlist() %>% as.vector() %>% as.data.frame() %>% filter(. != "") %>% distinct() %>% pull(.) %>%
  tolower()
t3_terms <- unique(c("cefepime", "vancomycin", "piperacillin/tazobactam", "piptazo", "piptaz", "zosyn", "pip taz", t3_terms))

####################################
# Medications
####################################

med_edis <- orders %>%
  filter(OrderService == "M") %>%
  transmute(EDISLogSID, OrderableItemName) %>%
  distinct() %>%
  inner_join(analysis_ds_EDIS %>% collect(), by = "EDISLogSID")

med_names <- table(med_edis$OrderableItemName) %>% as.data.frame() %>% arrange(desc(Freq))
med_top500_raw <- med_names %>% arrange(desc(Freq)) %>% head(n = 500)

ext_abx <- function(x) {
  md <- parse(x) %>% lookup(searchClass = FALSE, searchCategory = FALSE, searchSynonym = FALSE)
  flatten(md) %>% unlist() %>% as.data.frame()
}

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

result_df <- do.call(rbind.fill, lapply(flatten_wide, as.data.frame))
med_names_all <- bind_cols(med_names, result_df)

#write_parquet(med_names_all, "parquet/med_names_all.parquet")

# Start from here:

med_names_all <- read_parquet("parquet/med_names_all.parquet")

med_names_all %>% write.csv("med_names_all.csv")

med_long <- med_names_all %>% 
  pivot_longer(!Var1:Freq, names_to = "num", values_to = "drug_name") %>%
  na.omit() %>%
  filter(nchar(drug_name) >= 4)

med_long <- med_long %>% mutate(lower_name = tolower(drug_name))

med_long <- med_long %>% mutate(lower_name = str_replace(lower_name, stringr::regex("^z{2,5}", ignore_case = T), ""))

med_long <- med_long %>% mutate(lower_item = tolower(Var1))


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
  "OTIC", "\\bEAR\\b",                                 # ear/otic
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

# Oral / rectal / non-IV vancomycin routes
# Used to demote oral/rectal vancomycin from is_top3 while keeping is_any_abx=1.
# "\\bORAL\\b" matches ",ORAL" suffix (word boundary after comma), "CAP,ORAL",
# "SOLN,ORAL", "RENST-ORAL" (hyphen creates word boundary before ORAL), etc.
vanc_noniv <- regex(
  "\\bORAL\\b|\\bRECTAL\\b|\\bENEMA\\b|RENST-ORAL",
  ignore_case = TRUE
)

# ---------------------------------------------------------------------------
# Per-category exclusion regexes
# Each regex is self-contained and documented. Changing one does NOT affect
# the others. Apply only in the Phase 2 mutate() chain below.
# ---------------------------------------------------------------------------

# Antibiotic exclusions (is_any_abx)
# Excludes: non-systemic routes, compounded/kit noise, lab orders,
#           hepatic non-antibiotics, wound products, non-abx synonym imposters,
#           and vancomycin monitoring labs.
# NOTE: compound_noise is intentionally IN this list (compounded ophthalmic
# vancomycin is excluded), but intentionally NOT in top3_excl (compounded IV
# vancomycin/cefepime/pip-taz are valid top3 orders).
labish <- regex("CULTURE|C\\s*&\\s*S|C&S|PCR|LEVEL|TROUGH|RANDOM|DRAW", ignore_case = TRUE)
vancomycin_test <- regex("VANCOMYCIN\\s+(LEVEL|TROUGH|RANDOM|DRAW)", ignore_case = TRUE)

abx_excl <- regex(
  paste(
    nonsystemic_routes,
    # Compounded/kit/outsourced orders are excluded for abx (but NOT top3 — see top3_excl)
    "COMPOUND|COMPOUNDED|FORMULA|\\bKIT\\b|MISCELLANEOUS|RX\\b|OUTSOURCE",
    "DRESSING|SILVER",                                    # wound care products
    "CULTURE|C\\s*&\\s*S|C&S|PCR|LEVEL|TROUGH|RANDOM|DRAW", # lab orders masquerading as med orders
    "VANCOMYCIN\\s+(LEVEL|TROUGH|RANDOM|DRAW)",          # vancomycin monitoring labs
    # Hepatic/GI non-systemic antibiotics
    "RIFAXIMIN",                                          # GI use only
    "NEOMYCIN\\s+(TAB|ORAL|SOLN)",                       # GI decontamination
    "LACTULOSE",                                          # laxative, not antibiotic
    # Non-antibiotic items matching antibiotic synonym patterns
    "MOUTHWASH",
    "SULFASALAZINE",                                      # DMARD for arthritis/IBD
    "PREPARATION H",                                      # hemorrhoid product
    "\\bTROCHE\\b",                                      # oral topical lozenge (clotrimazole)
    "MIRACLE MOUTHWASH|TRIPLE MIX",                       # mouthwash compounds
    "NYSTATIN.*DIPHENHYDRAMINE|DIPHENHYDRAMINE.*NYSTATIN",  # compounded oral rinse (HC/tetracycline/nystatin/diphenhydramine magic mouthwash variants)
    "SQUIBB.*(WAFER|POUCH)|OSTOMY.*SQUIBB|COLOSTOMY.*SQUIBB", # ostomy supplies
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
    "\\bORAL\\b|\\bRECTAL\\b|\\bENEMA\\b|RENST-ORAL",  # oral/rectal/enema vancomycin
    "VANCOMYCIN\\s+(LEVEL|TROUGH|RANDOM|DRAW)",          # monitoring labs
    "CULTURE|C\\s*&\\s*S|C&S|PCR|LEVEL|TROUGH|RANDOM|DRAW", # lab orders
    sep = "|"
  ), ignore_case = TRUE
)

# Prednisone exclusions (is_prednisone)
pred_excl <- regex(
  paste(
    nonsystemic_routes,
    "COMPOUND|COMPOUNDED|FORMULA|\\bKIT\\b|MISCELLANEOUS|RX\\b|OUTSOURCE",
    "DRESSING|SILVER",
    "CULTURE|C\\s*&\\s*S|C&S|PCR|LEVEL|TROUGH|RANDOM|DRAW",
    sep = "|"
  ), ignore_case = TRUE
)

# Acetaminophen combination product block
# Any item matching acetaminophen/tylenol detection that ALSO contains one of
# these co-ingredients is excluded (it is a combo product, not plain APAP).
acetaminophen_combo_block <- regex(
  paste(
    "CODONE", "HYDROCODONE", "HYDROCODO", "HYDROCONE",   # oxycodone/hydrocodone (incl. misspellings)
    "\\bCODEINE\\b", "\\bCOD\\b",                        # codeine; \bCOD\b catches "W/COD 12MG"
    "TRAMADOL",
    "BUTALBITAL", "BUTALBUTAL", "\\bBUTALB\\b", "\\bBUTAL\\b",
    "\\bCAFFEINE\\b", "\\bCAFF\\b", "\\bCAFN\\b", "\\bCAFFE\\b",
    "ISOMETHEPTENE", "\\bISOMETH\\b", "\\bISOME\\b",
    "DICHLORALPHEN", "DICHLORAL", "\\bDICHLOR\\b",
    "DEXTROMETHORP", "\\bDM\\b",                          # dextromethorphan
    "DIPHENHYDRAMINE", "\\bDIPHEN\\b",                   # PM / antihistamine combos
    "PHENYLEPHRINE", "PHENYLTOLOXAMINE",                  # decongestant combos
    "\\bASPIRIN\\b", "\\bASA\\b",                        # aspirin combos
    "CHLORPHENIRAMINE", "CHLORPHENIR", "\\bCTM\\b",      # antihistamine combos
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
    "NASAL", "\\bGEL\\b", "ENEMA", "OTIC", "\\bEAR\\b", # additional non-IV routes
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
    sep = "|"
  ), ignore_case = TRUE
)

# Kept for backwards-compatibility reference; no longer directly referenced
# in the categorization pipeline (per-category regexes above replace it).
nonsystemic <- regex(nonsystemic_routes, ignore_case = TRUE)
compound_noise <- regex("COMPOUND|COMPOUNDED|FORMULA|KIT|MISCELLANEOUS|RX\\b|OUTSOURCE", ignore_case = TRUE)
hepatic_nonabx <- regex("RIFAXIMIN|NEOMYCIN\\s+(TAB|ORAL|SOLN)|LACTULOSE", ignore_case = TRUE)
dressing_silver <- regex("DRESSING|SILVER", ignore_case = TRUE)
nonabx_imposters <- regex(
  paste(
    "MOUTHWASH", "SULFASALAZINE", "PREPARATION H", "\\bTROCHE\\b",
    "MIRACLE MOUTHWASH|TRIPLE MIX",
    "NYSTATIN.*DIPHENHYDRAMINE|DIPHENHYDRAMINE.*NYSTATIN",  # compounded oral rinse mouthwash
    "SQUIBB.*(WAFER|POUCH)|OSTOMY.*SQUIBB|COLOSTOMY.*SQUIBB",
    sep = "|"
  ), ignore_case = TRUE
)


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
  )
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
  is_prednisone_raw    = max(is_prednisone_raw)
), by = .(OrderableItemName = Var1, Freq)]

#####################
# Phase B: Apply all exclusions and cross-category rules in one transparent chain
# Each category is fully self-contained. Order matters only for:
#   is_top3 -> is_any_abx promotion (done inline, not as a correction patch)
#   is_sodium_chloride mutual exclusion (depends on other flags being finalized)
#####################
med_simp <- med_simp_raw %>%
  arrange(desc(Freq)) %>%
  mutate(
    
    # --- is_top3 ---
    # IV cefepime / IV vancomycin / pip-taz only.
    # Excludes: non-systemic routes, oral/rectal/enema vancomycin, monitoring labs.
    # compound_noise intentionally ABSENT: compounded IV orders are valid top3.
    is_top3 = as.integer(
      (is_top3_raw | (has_pip & has_taz)) &
        !str_detect(OrderableItemName, top3_excl)
    ),
    
    # --- is_any_abx ---
    # Any systemic antibiotic.
    # Excludes: non-systemic routes, compound/kit noise, lab orders,
    #           wound products, hepatic non-abx, synonym imposters, monitoring labs.
    # is_top3 promotion (top3 implies any_abx) is applied inline immediately after.
    is_any_abx = as.integer(
      (is_any_abx_raw | (has_pip & has_taz)) &
        !str_detect(OrderableItemName, abx_excl)
    ),
    
    # top3 implies any_abx — inline, not a later correction patch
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


####################################
# Assemble final med classification — LIKE lookup join
####################################
.meds_key <- str_squish(str_to_upper(meds_combined$OrderableItemName))

med_classified_final <- med_long %>%
  distinct(Var1) %>%
  pull(Var1) %>%
  purrr::map_dfr(function(item) {
    up <- str_squish(str_to_upper(item))
    hits <- which(str_detect(up, fixed(.meds_key)) | str_detect(.meds_key, fixed(up)))
    if (length(hits) == 0L) return(NULL)
    meds_combined[hits[[1L]], , drop = FALSE] %>%
      dplyr::mutate(OrderableItemName = item)
  })


med_classified_final_anti <- med_classified_final %>% left_join()


#####
# Lab patterns
#####

# Lab patterns
blood_culture_rx <- regex("BLOOD\\s*(CULTURE|C&S)|CULTURE,\\s*BLOOD|\\bCULTURE BLOOD\\b|BLOOD AEROBIC/ANAEROBIC CULTURE", ignore_case = TRUE)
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
    sep = "|"
  ),
  ignore_case = TRUE
)
cbc_flow_block <- regex("FLOW", ignore_case = TRUE)
# DEHYD|DEHYR added to catch misspellings: "LACTATE DEHYROGENASE (LD)", "LACTATE DEHYD ISOS"
lactate_drop <- regex("DEHYD|DEHYR|DEHYDROGENASE|LDH|CSF|FLUID|RINGER|HALOPERIDOL LACTATE|MILRINONE|D-?LACTATE|PERIT|PLEUR|SYNOV|PERITONEAL|PLEURAL|SYNOVIAL", ignore_case = TRUE)
ua_exclude <- regex(
  paste(
    "BUPRENORPHINE|DRUG|W/RFX|POC",
    "TOX|OPIATE|OPIATES|BENZ|FENTANYL|NORFENTANYL|OXYCODONE|METHADONE|NICOTINE|TRICH|ANTIGEN|STREP",
    "PORPH|METANEPHRINE|HIAA|5-HYDROXY|AMYLASE|HEAVY METAL|METAL",
    # 24H/24HR/24 HR/24 HOUR all caught by 24\s*H(OUR|R)?
    "24\\s*H(?:OUR|R)?\\b|RANDOM|QUANT|PROFILE",               # PANEL removed: over-excluded ZZURINALYSIS PANEL (WITH MICROSCOPIC);
    # real drug/24h/quantitative panels are already caught by DRUG, 24H, QUANT
    # Creatinine/body-fluid specimens that contain \bUA\b incidentally
    "BODY FLUID|SPOT UA|\\bCREATININE\\b",
    # UA as a parenthetical specimen-type suffix: "ACETAMINOPHEN (UA)"
    "\\(UA\\)",
    # Known analyte-UA suffix items seen in review (ANALYTE UA(labcode) pattern)
    "ASCORBIC|ACORBIC|ARSENIC|ALDOSTERONE",
    # Discontinued lab order suffix: "ACORBIC ACID UA(d/c)"
    "UA\\s*\\(d/?c\\)",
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
lab_top500_raw <- lab_names %>% arrange(desc(Freq)) %>% head(n = 500)

# write_parquet(lab_names, "parquet/lab_names.parquet")
lab_names <- read_parquet("parquet/lab_names.parquet")
lab_names %>% write.csv("lab_names_all.csv")

categorize_labs <- function(lab_name) {
  up  <- str_squish(str_to_upper(lab_name))
  lk  <- str_squish(str_to_upper(labs_combined$OrderableItemName))
  hits <- which(str_detect(up, fixed(lk)) | str_detect(lk, fixed(up)))
  if (length(hits) == 0L) return(NA_character_)
  row <- labs_combined[hits[[1L]], ]
  if (isTRUE(row$is_Blood_Culture == 1L)) return("is_Blood_Culture")
  if (isTRUE(row$is_CBC        == 1L)) return("is_CBC")
  if (isTRUE(row$is_Lactate    == 1L)) return("is_Lactate")
  if (isTRUE(row$is_UA         == 1L)) return("is_UA")
  NA_character_
}

lab_names_final <- lab_names %>%
  mutate(category = sapply(Var1, categorize_labs)) %>%
  mutate(present = 1) 

lab_names_final <- lab_names_final %>% pivot_wider(names_from = "category", values_from = "present", values_fill = 0)

lab_review_top <- lab_names_final 

lab_names_final <- lab_names_final %>%
  transmute(OrderableItemName = Var1, is_Blood_Culture, is_CBC, is_Lactate, is_UA)

####################################
# Assemble final lab classification — LIKE lookup join
####################################
.labs_key <- str_squish(str_to_upper(labs_combined$OrderableItemName))

lab_classified_final <- lab_names %>%
  pull(Var1) %>%
  purrr::map_dfr(function(item) {
    up <- str_squish(str_to_upper(item))
    hits <- which(str_detect(up, fixed(.labs_key)) | str_detect(.labs_key, fixed(up)))
    if (length(hits) == 0L) return(NULL)
    labs_combined[hits[[1L]], , drop = FALSE] %>%
      dplyr::mutate(OrderableItemName = item)
  }) %>%
  left_join(
    lab_names %>% dplyr::rename(OrderableItemName = Var1) %>% dplyr::select(OrderableItemName, Freq),
    by = "OrderableItemName"
  )

####################################
# Validation test fixture
# Run after categorize_labs() is defined (lab tests call it directly) and
# after all pattern objects are defined (med tests reference them directly).
# A failed stopifnot() names the exact item + category that broke, making
# pattern regressions immediately visible without running the full pipeline.
####################################
.test_med <- function(item, detect_regex, excl_regex = NULL) {
  hit <- str_detect(toupper(item), detect_regex)
  if (!is.null(excl_regex)) hit <- hit & !str_detect(toupper(item), excl_regex)
  as.integer(hit)
}
.test_lab <- function(item) categorize_labs(item)

# --- Med: is_top3 expected = 1 (IV systemic) ---
stopifnot(.test_med("VANCOMYCIN 1GM INJ",          regex("vancomycin", TRUE), top3_excl) == 1L)
stopifnot(.test_med("CEFEPIME 1GM INJ",             regex("cefepime",   TRUE), top3_excl) == 1L)
stopifnot(.test_med("PIPERACILLIN/TAZOBACTAM INJ",  pip_regex,               top3_excl) == 1L)
stopifnot(.test_med("PIP/TAZ 4.5GM INJ",            pip_regex,               top3_excl) == 1L)  # pip/taz slash form

# --- Med: is_top3 expected = 0 (oral/rectal/ophthalmic vancomycin) ---
stopifnot(.test_med("VANCOMYCIN CAP,ORAL",          regex("vancomycin", TRUE), top3_excl) == 0L)
stopifnot(.test_med("VANCOMYCIN SOLN,ORAL",         regex("vancomycin", TRUE), top3_excl) == 0L)
stopifnot(.test_med("VANCOMYCIN PWDR,RENST-ORAL",   regex("vancomycin", TRUE), top3_excl) == 0L)
stopifnot(.test_med("VANCOMYCIN RECTAL SOLN INJ",   regex("vancomycin", TRUE), top3_excl) == 0L)
stopifnot(.test_med("VANCOMYCIN 500MG/NS 500ML ENEMA,RTL", regex("vancomycin", TRUE), top3_excl) == 0L)
stopifnot(.test_med("VANCOMYCIN SOLN,OPH",          regex("vancomycin", TRUE), top3_excl) == 0L)
stopifnot(.test_med("FORTIFIED VANCOMYCIN SOLN,OPH",regex("vancomycin", TRUE), top3_excl) == 0L)
stopifnot(.test_med("VANCOMYCIN 1MG/0.1ML INTRAVITREAL DROPS OPH", regex("vancomycin", TRUE), top3_excl) == 0L)

# --- Med: is_any_abx expected = 0 (non-systemic / imposters) ---
stopifnot(.test_med("VANCOMYCIN SOLN,OPH",          regex("vancomycin", TRUE), abx_excl) == 0L)
stopifnot(.test_med("RIFAXIMIN TAB",                regex("rifaximin",  TRUE), abx_excl) == 0L)
stopifnot(.test_med("SULFASALAZINE TAB",            regex("sulfasalaz", TRUE), abx_excl) == 0L)
stopifnot(.test_med("HC/TETRACYCLINE/NYSTATIN/DIPHENHYDRAMINE SOLN,ORAL", regex("tetracycline", TRUE), abx_excl) == 0L)  # compound oral rinse

# --- Med: is_acetaminophen expected = 0 (combo products) ---
stopifnot(.test_med("TYLENOL PM TAB",                    tylenol_regex, acetaminophen_combo_block) == 0L)
stopifnot(.test_med("TYLENOL SINUS SEVERE TAB,ORAL",     tylenol_regex, acetaminophen_combo_block) == 0L)
stopifnot(.test_med("ACETAMINOPHEN 500/DIPHENHYDRAMINE 25 TAB", regex("acetaminophen", TRUE), acetaminophen_combo_block) == 0L)
stopifnot(.test_med("ACETAMINOPHEN 325-BUTAL 50-CAFN 40MG TAB", regex("acetaminophen", TRUE), acetaminophen_combo_block) == 0L)
stopifnot(.test_med("ACETAMINOPHEN/COD 300/60 MG TAB",  regex("acetaminophen", TRUE), acetaminophen_combo_block) == 0L)
stopifnot(.test_med("ACETAMINOPHEN 250/ASA 250/CAFF 65MG TAB", regex("acetaminophen", TRUE), acetaminophen_combo_block) == 0L)
stopifnot(.test_med("ACETAMINOPHEN/PHENYLTOLOXAMINE TAB",regex("acetaminophen", TRUE), acetaminophen_combo_block) == 0L)
stopifnot(.test_med("ZZACETAMINOPHEN 500/HYDROCODO 7.5MG/15ML ELIXIR", regex("acetaminophen", TRUE), acetaminophen_combo_block) == 0L)

# --- Med: is_acetaminophen expected = 1 (plain APAP) ---
stopifnot(.test_med("ACETAMINOPHEN 325MG TAB",      regex("acetaminophen", TRUE), acetaminophen_combo_block) == 1L)
stopifnot(.test_med("ACETAMINOPHEN 500MG TAB",      regex("acetaminophen", TRUE), acetaminophen_combo_block) == 1L)
stopifnot(.test_med("TYLENOL 325MG TAB",            tylenol_regex, acetaminophen_combo_block) == 1L)

# --- Med: is_sodium_chloride route exclusions ---
stopifnot(.test_med("SODIUM CHLORIDE GEL,NASAL",    regex("sodium\\s+chloride", TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("SODIUM CHLORIDE SOLN,NASAL",   regex("sodium\\s+chloride", TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("ENEMA NORMAL SALINE INJ,SOLN", regex("normal\\s+saline",   TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("HYDROGEN PEROXIDE/NORMAL SALINE (EAR) SOLN,OTIC", regex("normal\\s+saline", TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("XXXHEPARIN/0.45%SODIUM CHLORIDE INJ,SOLN", regex("sodium\\s+chloride", TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("ZHEPARIN 25,000 UNIT/NACL 0.45% 500ML INJ,SOLN", regex("nacl", TRUE), sodium_chloride_bad) == 0L)

# --- Lab: UA expected = "is_UA" ---
stopifnot(.test_lab("UA WITH MICROSCOPY") == "is_UA")
stopifnot(.test_lab("URINALYSIS") == "is_UA")
stopifnot(.test_lab("EMERGENCY ROOM UA") == "is_UA")
stopifnot(.test_lab("URINE (Reflex)") == "is_UA")                           # literal-paren REFLEX form (was unescaped capture group)
stopifnot(.test_lab("URINE SCREEN-MICROBIOLOGY") == "is_UA")                # urine microbiology screen
stopifnot(.test_lab("CULTURE/SUSCEPTIBILITY-URINE") == "is_UA")             # susceptibility/URINE form
stopifnot(.test_lab("CULTURE: (URINE)") == "is_UA")                         # literal-paren CULTURE form (was unescaped capture group)
stopifnot(.test_lab("ZZURINALYSIS PANEL (WITH MICROSCOPIC)") == "is_UA")    # PANEL no longer over-excludes

# --- Lab: UA expected = NA (should be excluded) ---
stopifnot(is.na(.test_lab("ACETAMINOPHEN (UA)")))
stopifnot(is.na(.test_lab("ACORBIC ACID UA(d/c)")))
stopifnot(is.na(.test_lab("ARSENIC TOTAL INORGANIC UA(QU-MAYO)")))
stopifnot(is.na(.test_lab("ALDOSTERONE 24 HR UA (L004291)")))
stopifnot(is.na(.test_lab("UA URINE DRUG SCREEN")))
stopifnot(is.na(.test_lab("UA 24 HR PROTEIN")))

# --- Lab: CBC expected = "is_CBC" ---
stopifnot(.test_lab("CBC WITH DIFF") == "is_CBC")
stopifnot(.test_lab("COMPLETE BLOOD COUNT") == "is_CBC")

# --- Lab: Lactate expected = "is_Lactate" ---
stopifnot(.test_lab("LACTIC ACID") == "is_Lactate")
stopifnot(.test_lab("LACTATE") == "is_Lactate")

# --- Lab: Lactate expected = NA (enzyme / fluid) ---
stopifnot(is.na(.test_lab("LACTATE DEHYDROGENASE")))
stopifnot(is.na(.test_lab("LACTATE DEHYROGENASE (LD)")))
stopifnot(is.na(.test_lab("CSF LACTATE")))

# --- Lab: Blood culture ---
stopifnot(.test_lab("BLOOD CULTURE") == "is_Blood_Culture")
stopifnot(.test_lab("BLOOD AEROBIC/ANAEROBIC CULTURE") == "is_Blood_Culture")

# --- Lab: CBC false negatives (boss review: these showed 0, should be is_CBC) ---
stopifnot(.test_lab("DIFF COUNT (BLOOD)") == "is_CBC")             # DIFF COUNT \(BLOOD\) in cbc_patterns
stopifnot(.test_lab("DIFF (BLOOD)") == "is_CBC")                   # \bDIFF\s*\(BLOOD\) in cbc_patterns
stopifnot(.test_lab("zzNHP-HEME PROFILE (dc'd 051424)") == "is_CBC") # HEME PROFILE catches ZZ-prefixed NHP
stopifnot(.test_lab("6 PART DIFF") == "is_CBC")                    # \b6 PART DIFF\b in cbc_patterns

# --- Lab: CBC false positives (boss review: FLOW items should not be is_CBC) ---
stopifnot(is.na(.test_lab("FLOW CYTOMETRY CBC (PB-sendout)")))       # cbc_flow_block: FLOW
stopifnot(is.na(.test_lab("FLOW: SPECIALTY ASSAY W/CBC (VIFC)")))    # cbc_flow_block: FLOW

# --- Lab: UA false negative (boss review: showed 0, should be is_UA) ---
stopifnot(.test_lab("UA (C&S If indicated) - IRIS") == "is_UA")     # ua_starts_name: ^UA\b

# --- Lab: UA false positives — drug / substance screen orders ---
# (boss review: these were categorized as UA, should be excluded)
stopifnot(is.na(.test_lab("BUPRENORPHINE UA SCREEN W/RFX")))         # BUPRENORPHINE in ua_exclude
stopifnot(is.na(.test_lab("BUPRENORPHINE, UA SCREEN")))              # BUPRENORPHINE in ua_exclude
stopifnot(is.na(.test_lab("DRUG SCREEN, UA")))                       # DRUG in ua_exclude
stopifnot(is.na(.test_lab("DRUG MONIT. OXYCODONE, QUANT UA (SPL)"))) # DRUG + OXYCODONE in ua_exclude
stopifnot(is.na(.test_lab("DRUG MONITORING, BENZ, QUANT UA (SPL)"))) # DRUG + BENZ in ua_exclude
stopifnot(is.na(.test_lab("URINALYSIS FOR DRUGS-dc'd 3.15.17")))     # URINALYSIS detected; DRUG excludes
stopifnot(is.na(.test_lab("FENTANYL & NORFENTANYL UA PNL")))         # FENTANYL + NORFENTANYL in ua_exclude
stopifnot(is.na(.test_lab("NICOTINE METABOLITE SCR UA(DC'D 1/1/17)"))) # NICOTINE in ua_exclude
stopifnot(is.na(.test_lab("zOPIATES (NOT OXY) CONFIRM UA (LABCORP)"))) # OPIATE in ua_exclude
stopifnot(is.na(.test_lab("OPIATES (NOT OXY) CONFIRM UA (L737834)"))) # OPIATE in ua_exclude

# --- Lab: UA false positives — porphyrins, strep antigen, trichomonas ---
stopifnot(is.na(.test_lab("PORPHYRINS FRACT.QNT, UA (D'CD 11/3/16)")))  # PORPH in ua_exclude
stopifnot(is.na(.test_lab("ZZ-PORPHYRINS,RANDOM UA (LC#120980)")))       # PORPH + RANDOM in ua_exclude
stopifnot(is.na(.test_lab("PORPHOBILINOGEN,UA")))                         # PORPH in ua_exclude
stopifnot(is.na(.test_lab("STREPTOCOCCUS PNEUMONIAE UA AG")))             # STREP + ANTIGEN in ua_exclude
stopifnot(is.na(.test_lab("ZZSTREP PNEUMO ANTIGEN-UA")))                  # STREP + ANTIGEN in ua_exclude
stopifnot(is.na(.test_lab("TRICHOMONAS UA")))                             # TRICH in ua_exclude

# --- Lab: UA false positives — 24-hour / quantitative / random / other analytes ---
stopifnot(is.na(.test_lab("5-HYDROXYINDOLEACETIC ACID(HIAA) 24H UA")))   # HIAA + 24H in ua_exclude
stopifnot(is.na(.test_lab("ZZ-AMYLASE(24hr ua)(D/C Feb.2015)")))          # AMYLASE + 24H in ua_exclude
stopifnot(is.na(.test_lab("HEAVY METALS (RANDOM UA) PANEL")))             # METAL + RANDOM in ua_exclude
stopifnot(is.na(.test_lab("METANEPHRINES,FRAC (RANDOM UA)")))             # METANEPHRINE + RANDOM in ua_exclude
stopifnot(is.na(.test_lab("ETOH (UA)")))                                  # \(UA\) in ua_exclude
stopifnot(is.na(.test_lab("ZZ-CREATININE (spot ua or body fluid)")))      # CREATININE + BODY FLUID in ua_exclude

# --- Lab: Lactate false positives (boss review: these were categorized, should be excluded) ---
stopifnot(is.na(.test_lab("CSF LACTIC ACID")))                     # CSF in lactate_drop
stopifnot(is.na(.test_lab("LACTIC ACID (CSF)")))                   # CSF in lactate_drop
stopifnot(is.na(.test_lab("LACTIC ACID,CSF")))                     # CSF in lactate_drop
stopifnot(is.na(.test_lab("LACTATE-CSF")))                         # CSF in lactate_drop
stopifnot(is.na(.test_lab("LACTATE CSF")))                         # CSF in lactate_drop
stopifnot(is.na(.test_lab("D-LACTATE")))                           # D-?LACTATE in lactate_drop
stopifnot(is.na(.test_lab("D-LACTATE, PLASMA")))                   # D-?LACTATE in lactate_drop
stopifnot(is.na(.test_lab("FLUID LACTIC ACID*NE")))                # FLUID in lactate_drop
stopifnot(is.na(.test_lab("FLUID LACTATE DEHYDROGENASE*IC")))      # FLUID + DEHYDROGENASE in lactate_drop
stopifnot(is.na(.test_lab("HALOPERIDOL LACTATE INJ,SOLN")))        # HALOPERIDOL LACTATE in lactate_drop
stopifnot(is.na(.test_lab("LACTATED RINGERS INJ,SOLN")))           # RINGER in lactate_drop
stopifnot(is.na(.test_lab("LACTATED RINGER'S INJ,SOLN")))          # RINGER in lactate_drop
stopifnot(is.na(.test_lab("MILRINONE LACTATE INJ,SOLN")))          # MILRINONE in lactate_drop
stopifnot(is.na(.test_lab("LACTATE DEHYD ISOS(PRIOR TO 4/29/14)"))) # DEHYD in lactate_drop
stopifnot(is.na(.test_lab("LACTATE Perit --WCO")))                 # PERIT in lactate_drop
stopifnot(is.na(.test_lab("LACTATE Pleur --WCO")))                 # PLEUR in lactate_drop
stopifnot(is.na(.test_lab("LACTATE Synov --WCO")))                 # SYNOV in lactate_drop

# --- Med: is_sodium_chloride expected = 0 (drug-in-NaCl vehicles from boss review) ---
stopifnot(.test_med("ZOLEDRONIC ACID 4MG/NORMAL SALINE INJ,SOLN",       regex("normal\\s+saline", TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("TRANEXAMIC ACID 1000MG/NACL 100ML INJ",             regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("TIROFIBAN 12.5MG IN 250ML NACL INJ,SOLN",          regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("ARGATROBAN (1MG/ML) in NACL INJ,SOLN",             regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("Sodium chloride sinus rinse KIT",                    regex("sodium\\s+chloride",TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("NOREPINEPHRINE 4MG/NACL 250ML BAG INJ",             regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("NICARDIPINE 20MG/NACL 200ML INJ,SOLN",              regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("NALOXONE/SODIUM CHLORIDE INJ,SOLN",                  regex("sodium\\s+chloride",TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("MORPHINE/0.9% NACL-INFUSION INJ,SOLN",              regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("MIDAZOLAM 100MG/NACL BAG INJ",                      regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("MICAFUNGIN 100MG/NACL 0.9% INJ,SOLN",               regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("METHYLPREDNISOLONE/NORMAL SALINE INJ,SOLN",         regex("normal\\s+saline",  TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("MAGNESIUM SULFATE 1GM/0.9% NACL INJ,SOLN",          regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("LEVETIRACETAM 1000MG/NACL INJ,SOLN",                regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("LACTULOSE 300ML/NACL 700ML RECTAL SYRUP",           regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("LABETALOL 1MG/ML/NACL INJ BAG,100ML INJ,SOLN",     regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("KETAMINE 250MG/NACL 0.9% 250ML INJ,SOLN",           regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("INSULIN REG 1 UNIT/ML-0.9% NACL 100ML INJ",         regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("HYDROMORPHONE 1MG/ML/NACL0.9%100ML(CADD) INJ,SOLN",regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("FLUCONAZOLE 200MG/NACL 100ML INJ,SOLN",             regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("FENTANYL 2500MCG/250ML NACL 0.9% INJ,SOLN",         regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("FAMOTIDINE 20MG/50ML NACL INJ,SOLN",                regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("ESMOLOL 2500MG/NACL 0.9% INJ,SOLN",                 regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("EPINEPHRINE 4MG/0.9% NACL 250ML INJ,SOLN",          regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
# EPI autoinjector: "adrenaclick" contains "nacl" as substring — excluded by \bEPI\b in sodium_chloride_bad
stopifnot(.test_med("EPI (EQV-ADRENACLICK) INJ,SOLN",                    regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("EPINEPHRINE (EQV-ADRENACLICK) INJ,SOLN",            regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("DILTIAZEM HCL 1MG/ML/NACL INJ",                     regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("DEXMEDETOMIDINE/SODIUM CHLORIDE INJ,SOLN",           regex("sodium\\s+chloride",TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("CALCIUM GLUCONATE 1GM/NACL 0.9% INJ,SOLN",          regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("BENZYL ALCOHOL/SODIUM CHLORIDE INJ",                 regex("sodium\\s+chloride",TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("PANTOPRAZOLE 0.8MG/ML/NACL INJ,SOLN",               regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("PHENOBARBITAL/0.9% NACL 50ML BAG INJ,SOLN",         regex("nacl",              TRUE), sodium_chloride_bad) == 0L)
stopifnot(.test_med("PHENYLEPHRINE 20MG/250ML 0.9% NACL INJ",            regex("nacl",              TRUE), sodium_chloride_bad) == 0L)

# --- Med: is_any_abx expected = 0 (additional imposters / wrong-route from boss review) ---
stopifnot(.test_med("CLOTRIMAZOLE (MYCELEX) TROCHE",                      regex("clotrimazole", TRUE), abx_excl) == 0L)  # \bTROCHE\b
stopifnot(.test_med("MIRACLE MOUTHWASH WITH TETRACYCLINE RINSE,ORAL",     regex("tetracycline", TRUE), abx_excl) == 0L)  # MIRACLE MOUTHWASH
stopifnot(.test_med("SQUIBB FLEXIBLE WAFER",                              regex("squibb",       TRUE), abx_excl) == 0L)  # SQUIBB.*(WAFER|POUCH)
stopifnot(.test_med("UROSTOMY (SQUIBB) POUCH",                            regex("squibb",       TRUE), abx_excl) == 0L)  # SQUIBB.*(POUCH) + OSTOMY.*SQUIBB
stopifnot(.test_med("OSTOMY (SQUIBB DRAINABLE) POUCH",                    regex("squibb",       TRUE), abx_excl) == 0L)  # SQUIBB.*(POUCH)
stopifnot(.test_med("COLOSTOMY SQUIBB DRAINABLE 2 1/2 IN FLG POUCH",     regex("squibb",       TRUE), abx_excl) == 0L)  # COLOSTOMY.*SQUIBB
stopifnot(.test_med("PREPARATION H SUPP,RTL",                             regex("preparation h",TRUE), abx_excl) == 0L)  # PREPARATION H
stopifnot(.test_med("CEFAZOLIN OPH",                                      regex("cefazolin",    TRUE), abx_excl) == 0L)  # \bOPH\b in nonsystemic_routes
stopifnot(.test_med("GENTAMICIN (FORTIFIED) OPH",                         regex("gentamicin",   TRUE), abx_excl) == 0L)  # \bOPH\b in nonsystemic_routes

# --- Med: is_top3 expected = 0 (ophthalmic / intravitreal vancomycin from boss review) ---
stopifnot(.test_med("VANCOMYCIN OPHTH SOLN MADE FROM INJ",                regex("vancomycin", TRUE), top3_excl) == 0L)   # OPHTH
stopifnot(.test_med("VANCOMYCIN OP OPHTHALMIC,CRC",                       regex("vancomycin", TRUE), top3_excl) == 0L)   # OPHTHALMIC
stopifnot(.test_med("COMPOUNDED VANCOMYCIN SOLN,OPH",                     regex("vancomycin", TRUE), top3_excl) == 0L)   # \bOPH\b
stopifnot(.test_med("CPD VANCOMYCIN INTRAVITREAL INJ,SOLN",               regex("vancomycin", TRUE), top3_excl) == 0L)   # INTRAVITREAL
stopifnot(.test_med("VANCOMYCIN 10MG/ML INTRAVITREAL  INJ",               regex("vancomycin", TRUE), top3_excl) == 0L)   # INTRAVITREAL
# Ophthalmic vancomycin: confirm both abx and top3 are excluded
stopifnot(.test_med("COMPOUNDED VANCOMYCIN SOLN,OPH",                     regex("vancomycin", TRUE), abx_excl)  == 0L)   # COMPOUND + \bOPH\b

# --- Med: is_prednisone expected = 0 (ophthalmic combination product from boss review) ---
stopifnot(.test_med("GENTAMICIN 0.3%/PREDNISONE ACETATE 1% SUSP,OPH",    regex("prednisone",  TRUE), pred_excl) == 0L)  # \bOPH\b

# --- Med: is_acetaminophen expected = 0 (additional combos from boss review) ---
stopifnot(.test_med("ZZACETAMINOPHEN/DIPHENHYDRAMINE TAB",                 regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # DIPHENHYDRAMINE
stopifnot(.test_med("ACETAMINOPHEN/PHENYLEPHRINE TAB",                     regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # PHENYLEPHRINE
stopifnot(.test_med("ACETAMINOPHEN/HYDROCONE SOLUTION ELIXIR",             regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # HYDROCONE
stopifnot(.test_med("ZZZ  ISOMETH/DICHLORAL/ACETAMINOPHEN CAP,ORAL",       regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # ISOMETH + DICHLORAL
stopifnot(.test_med("ACETAMINOPHEN/DM/PHENYLEPHRINE CAP,ORAL",             regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # \bDM\b + PHENYLEPHRINE
stopifnot(.test_med("ACETAMINOPHEN/DM/DOXYLAMINE LIQUID,ORAL",             regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # \bDM\b + DOXYLAMINE
stopifnot(.test_med("ACETAMINOPHEN/CHLORPHENIRAMINE TAB",                  regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # CHLORPHENIRAMINE
stopifnot(.test_med("ACETAMINOPHEN 500/CTM 2MG/DM 15MG TAB",              regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # \bCTM\b + \bDM\b
stopifnot(.test_med("ACETAMINOPHEN 120/COD 12MG/5ML ELIXIR",               regex("acetaminophen",TRUE), acetaminophen_combo_block) == 0L)  # \bCOD\b

message("All validation tests passed.")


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

med_outcomes %>% write_parquet("med_outcomes_may4.parquet")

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

lab_outcomes %>% write_parquet("lab_outcomes_may4.parquet")
lab_outcomes <- open_dataset("lab_outcomes_may4.parquet") %>% collect()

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


med_top500_categorized <- med_classified_final %>% arrange(desc(Freq)) %>% head(n = 500)
med_ALL_categorized <- med_classified_final %>% arrange(desc(Freq)) %>% filter(categorized == 1)

lab_top500_categorized <- lab_classified_final %>% arrange(desc(Freq)) %>% head(n = 500)
lab_ALL_categorized <- lab_classified_final %>% arrange(desc(Freq)) %>%
  filter(is_UA == 1 | is_CBC == 1 | is_Blood_Culture == 1 | is_Lactate == 1)

med_top500_categorized <- med_top500_categorized %>% mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName))
med_ALL_categorized <- med_ALL_categorized %>% mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName))

lab_top500_categorized <- lab_top500_categorized %>%
  mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName)) %>%
  select(OrderableItemName, Freq, is_UA, is_CBC, is_Blood_Culture, is_Lactate)
lab_ALL_categorized <- lab_ALL_categorized %>%
  mutate(OrderableItemName = stringi::stri_enc_toutf8(OrderableItemName)) %>%
  select(OrderableItemName, Freq, is_UA, is_CBC, is_Blood_Culture, is_Lactate)

####################################
# Stata-style list comparison helper
# Returns a data frame mirroring Stata merge:
#   merge_status == "both"     -> item in both old and new (_merge == 3)
#   merge_status == "old_only" -> item dropped from new  (_merge == 1)
#   merge_status == "new_only" -> item added in new       (_merge == 2)
# For "both" rows, flag_changed == TRUE when any categorization column differs.
####################################
compare_lists <- function(old_df, new_df,
                          key = "OrderableItemName",
                          flag_cols = c("is_any_abx", "is_top3", "is_sodium_chloride",
                                        "is_acetaminophen", "is_ondansetron", "is_prednisone",
                                        "categorized")) {
  old_key <- old_df[[key]]
  new_key <- new_df[[key]]
  
  both     <- intersect(old_key, new_key)
  old_only <- setdiff(old_key, new_key)
  new_only <- setdiff(new_key, old_key)
  
  # Rows in both: check for flag changes
  old_both <- old_df[old_df[[key]] %in% both, c(key, flag_cols), drop = FALSE]
  new_both <- new_df[new_df[[key]] %in% both, c(key, flag_cols), drop = FALSE]
  merged_both <- merge(old_both, new_both, by = key, suffixes = c("_OLD", "_NEW"))
  old_cols <- paste0(flag_cols, "_OLD")
  new_cols <- paste0(flag_cols, "_NEW")
  merged_both$flag_changed <- apply(
    merged_both[, old_cols, drop = FALSE] != merged_both[, new_cols, drop = FALSE],
    1, any, na.rm = TRUE
  )
  merged_both$merge_status <- "both"
  
  # Old-only rows
  old_only_df <- old_df[old_df[[key]] %in% old_only, c(key, "Freq", flag_cols), drop = FALSE]
  old_only_df$merge_status  <- "old_only"
  old_only_df$flag_changed  <- NA
  
  # New-only rows
  new_only_df <- new_df[new_df[[key]] %in% new_only, c(key, "Freq", flag_cols), drop = FALSE]
  new_only_df$merge_status  <- "new_only"
  new_only_df$flag_changed  <- NA
  
  list(
    summary   = data.frame(
      merge_status = c("both", "old_only", "new_only"),
      n            = c(length(both), length(old_only), length(new_only))
    ),
    both_changed = merged_both[merged_both$flag_changed == TRUE, ],
    old_only     = old_only_df,
    new_only     = new_only_df,
    all          = dplyr::bind_rows(
      merged_both %>% dplyr::select(!!rlang::sym(key), merge_status, flag_changed,
                                    dplyr::all_of(new_cols)),
      old_only_df %>% dplyr::rename_with(~ paste0(., "_NEW"), dplyr::all_of(flag_cols)),
      new_only_df %>% dplyr::rename_with(~ paste0(., "_NEW"), dplyr::all_of(flag_cols))
    )
  )
}

# Run med comparison (OLD = before post-agg enforcement, NEW = after)
med_compare <- compare_lists(med_simp_OLD, med_simp)
cat("\n=== Med list comparison (OLD vs NEW) ===\n")
print(med_compare$summary)
cat(sprintf("Items with changed flags: %d\n", nrow(med_compare$both_changed)))

# Run lab comparison (snapshot before vs after lab fixes)
# lab_names_final_OLD must be captured if you want pre/post lab comparison;
# below compares using the final lab_names_final already produced.

tb <- createWorkbook()
addWorksheet(tb, "med_top500");              writeData(tb, "med_top500", med_top500_categorized)
addWorksheet(tb, "med_ALL_categorized");      writeData(tb, "med_ALL_categorized", med_ALL_categorized)
addWorksheet(tb, "lab_top500");              writeData(tb, "lab_top500", lab_top500_categorized)
addWorksheet(tb, "lab_ALL_categorized");      writeData(tb, "lab_ALL_categorized", lab_ALL_categorized)
# Stata-style merge sheets
#addWorksheet(tb, "med_compare_both");        writeData(tb, "med_compare_both",    med_compare$both_changed)
#addWorksheet(tb, "med_compare_old_only");    writeData(tb, "med_compare_old_only", med_compare$old_only)
#addWorksheet(tb, "med_compare_new_only");    writeData(tb, "med_compare_new_only", med_compare$new_only)
saveWorkbook(tb, "lab_med_names_comparison_4_22_2026.xlsx", overwrite = T)












