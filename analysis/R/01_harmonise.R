# 01_harmonise.R -------------------------------------------------------------
# Eritrea lymphoma (National Health Laboratory, Asmara), 2010-2025
# Combines "Cleaned data up 2023.sav" (n=336) with "lymphoma data 2024 and 2025.sav"
# (n=123; free text + manual coding), then restricts to Meron's final list (n=433) into one de-identified analysis file with harmonised variables and
# body-region coding of the presenting site.
#
# Run from project root:  Rscript analysis/R/01_harmonise.R
# Raw files are read-only and never modified. Patient names/IDs are dropped.
# ---------------------------------------------------------------------------

suppressMessages({
  library(haven); library(dplyr); library(stringr); library(tidyr); library(readr)
})

raw_dir <- "data/raw"
out_dir <- "data/derived"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

old <- read_sav(file.path(raw_dir, "Cleaned data up 2023.sav"))
new <- read_sav(file.path(raw_dir, "lymphoma data 2024 and 2025.sav"))

# --- Body-region dictionary -------------------------------------------------
# Regions chosen to map onto a human-body figure and to approximate Ann Arbor
# nodal regions (above / below the diaphragm) plus common extranodal sites.
region_patterns <- list(
  cervical        = "cervical|cevical|neck|\\blap\\b.*neck|posterior cervical",
  submandibular   = "submandib|sub-mandib|submental",
  supraclavicular = "supraclav",
  axillary        = "axill",
  mediastinal     = "mediastin|thorac|chest mass|anterior chest|aterior chest",
  abdominal_ln    = "mesenter|abdominal (ln|lymph)|retroperiton|para-?aortic|abdominal mass|abdominal distension",
  inguinal        = "inguin|inginal|groin",
  waldeyer_ent    = "tonsil|nasophar|nasal|nose|maxill|parotid|conjunct|conjuct|orbit",
  gi              = "gastr|stomach|esophag|oesophag|colon|colonic|jejun|ileal|ileum|bowel|intestin|rectal",
  bone_marrow     = "\\bbm\\b|bone marrow",
  effusion        = "pleural|ascit|peritoneal fluid|pericardial|body flu|boody flu",
  skin_soft_bone  = "skin|soft tissue|bone tissue|sternal|sternum|knee|thigh|hip",
  other_organ     = "breast|thyroid|testi|ovary|uter|endometri|vulva|bladder|pancrea|liver|spleen"
)
above_diaphragm <- c("cervical","submandibular","supraclavicular","axillary","mediastinal","waldeyer_ent")
below_diaphragm <- c("abdominal_ln","inguinal")
nodal_regions   <- c("cervical","submandibular","supraclavicular","axillary","mediastinal","abdominal_ln","inguinal")

flag_regions <- function(text) {
  t <- str_to_lower(coalesce(text, ""))
  as_tibble(lapply(region_patterns, function(p) str_detect(t, p)))
}

# --- 2010-2023 ----------------------------------------------------------------
old_site_map <- c(
  "Cervical LN" = "cervical", "Submandibular LN" = "submandibular",
  "Supraclavicular LN" = "supraclavicular", "Axillary LN" = "axillary",
  "Mediastinal/Thoracic LN" = "mediastinal", "Mesenteric/Abdominal LN" = "abdominal_ln",
  "Inguinal LN" = "inguinal", "Extranodal – GI" = "gi",
  "Extranodal – Other Organs" = "other_organ", "Skin / Soft Tissue" = "skin_soft_bone",
  "Fluid Samples" = "effusion", "Multiple LN Sites" = "multiple_ln",
  "Other / Unspecified" = "unspecified"
)

# Clinical-history file (Meron, 9 Sep 2025): same 336 cases, different row order.
# Link on age + sex + diagnosis date; ties (3 keys) matched in order and flagged.
hx <- read_sav(file.path(raw_dir, "Data for clinical history.sav")) %>%
  mutate(sex_chr = ifelse(as.numeric(Sex) == 0, "male", "female"),
         key = paste(Age, sex_chr, date_of_diagnosis),
         lymph_lab = as.character(as_factor(clinical_history_lymphadenopathy))) %>%
  mutate(across(where(is.labelled), ~ suppressWarnings(as.numeric(as.character(zap_labels(.x)))))) %>%
  group_by(key) %>% mutate(k_i = row_number(), k_n = n()) %>% ungroup()
yn <- function(x) case_when(as.numeric(x) == 0 ~ TRUE, as.numeric(x) == 1 ~ FALSE, TRUE ~ NA)
hx <- hx %>% transmute(
  key, k_i, link_tie = k_n > 1,
  clinical_text_hx = na_if(str_squish(Clinical_history), ""),
  hx_lymphadenopathy = lymph_lab,
  hx_splenomegaly = yn(Clinical_History_Splenomegaly),
  hx_hepatomegaly = yn(Clinical_History_Hepatomegaly),
  hx_fever = case_when(as.numeric(history_fever) %in% 0:2 ~ TRUE, as.numeric(history_fever) == 3 ~ FALSE, TRUE ~ NA),
  hx_night_sweats = yn(HISTORY_OF_NIGHT_SWEATING),
  hx_weight_loss = yn(HISTORY_OF_WT_LOSS),
  hx_cough = yn(HISTORY_OF_COUGH),
  hx_weakness = yn(HISTOR_OF_GBW),
  duration_text_hx = na_if(duration_of_symptome, ""))
old <- old %>%
  mutate(key = paste(age, sex, date_of_diagnosis)) %>%
  group_by(key) %>% mutate(k_i = row_number()) %>% ungroup() %>%
  left_join(hx, by = c("key", "k_i"))
stopifnot(sum(!is.na(old$hx_lymphadenopathy) | !is.na(old$clinical_text_hx)) > 300)

old_h <- old %>%
  transmute(
    link_tie, hx_lymphadenopathy, hx_splenomegaly, hx_hepatomegaly, hx_fever,
    hx_night_sweats, hx_weight_loss, hx_cough, hx_weakness,
    source         = "NHL registry 2010-2023 (cleaned)",
    year           = as.integer(format(date_of_diagnosis, "%Y")),
    date           = date_of_diagnosis,
    age            = as.numeric(age),
    sex            = recode(str_to_lower(sex), male = "Male", female = "Female"),
    lymphoma_type  = case_when(
      lymphoma_type == "Non-Hodgkin Lymphoma" ~ "NHL",
      lymphoma_type == "Hodgkin Lymphoma"     ~ "HL",
      lymphoma_type == "Lymphoma, Unspecified"~ "Lymphoma, unspecified",
      TRUE ~ NA_character_),
    nhl_subtype    = na_if(nhl_subtype, "NA"),
    grade          = na_if(str_to_title(grade_of_disease), "Na"),
    specimen       = case_when(type_of_sample == "FNA" ~ "Cytology (FNA)",
                               type_of_sample == "BIOPSY" ~ "Histology (biopsy)",
                               type_of_sample == "BODY FLUID" ~ "Body fluid",
                               TRUE ~ NA_character_),
    primary_region = unname(old_site_map[anatomical_site_of_sampling]),
    site_text      = anatomical_site_of_sampling,
    clinical_text  = clinical_text_hx,        # from "Data for clinical history.sav"
    duration_months= suppressWarnings(as.numeric(duration_months)),
    zone_text      = address_clean,
    referring      = reffering_hospital,
    ihc_documented = str_detect(coalesce(comment_clean, ""), "IHC|Immunohisto"),
    raw_diagnosis  = diagnosis_clean
  )

# --- 2024-2025 ----------------------------------------------------------------
new_h <- new %>%
  mutate(dx_bin = as.character(as_factor(DIAGNOSIS_BINNED)),
         dxm    = str_to_upper(coalesce(DIAGNOSIS_MODIFIED, ""))) %>%
  transmute(
    source         = "NHL LIS 2024-2025",
    year           = as.integer(format(DrawDate, "%Y")),
    date           = DrawDate,
    age            = as.numeric(AGE_IN_YEARS),
    sex            = recode(Sex, M = "Male", F = "Female"),
    lymphoma_type  = case_when(
      dx_bin == "NHL" ~ "NHL",
      dx_bin == "HL"  ~ "HL",
      dx_bin == "UNSPECIFIED LYMPHOMA" ~ "Lymphoma, unspecified",
      dx_bin %in% c("SUSPICOUS LYMPHOMA", "LYMPHOMA DIFFERENTIAL") ~ "Suspected / differential",
      TRUE ~ NA_character_),
    nhl_subtype    = case_when(
      str_detect(dxm, "DIFFUSE LARGE|LARGE B") ~ "Large B-cell / DLBCL",
      str_detect(dxm, "SLL|SMALL B") ~ "Small lymphocytic / small B-cell",
      str_detect(dxm, "MALT") ~ "MALT lymphoma",
      str_detect(dxm, "FOLLICULAR") ~ "Follicular lymphoma",
      str_detect(dxm, "LYMPHOPLASM|LYMHPOPLASM") ~ "Lymphoplasmacytic",
      str_detect(dxm, "T CELL|ANGIOIMM") ~ "T-cell lymphoma",
      str_detect(dxm, "HAI?LRY") ~ "Hairy cell",
      TRUE ~ NA_character_),
    grade          = case_when(str_detect(dxm, "HIGH") ~ "High Grade",
                               str_detect(dxm, "LOW")  ~ "Low Grade",
                               TRUE ~ "Unspecified"),
    specimen       = case_when(TYPE_OF_SPECIMEN == "FNA" ~ "Cytology (FNA)",
                               TYPE_OF_SPECIMEN %in% c("BIOPSY","BONE MARROW BIOPSY") ~ "Histology (biopsy)",
                               TYPE_OF_SPECIMEN == "BODY FLUED" ~ "Body fluid",
                               TRUE ~ NA_character_),
    primary_region = NA_character_,           # filled below from Site text
    site_text      = na_if(Site, ""),
    clinical_text  = MacroscopicDescription,
    duration_months= NA_real_,                # TODO: parse from clinical_text
    zone_text      = na_if(Subzoba, ""),
    referring      = str_squish(Location),
    ihc_documented = str_detect(str_to_lower(Diagnosis), "immunohisto|ihc"),
    raw_diagnosis  = DIAGNOSIS_MODIFIED
  )

# Primary (sampled) region for 2024-25: first match on Site, else specimen text
site_flags <- flag_regions(new_h$site_text)
first_hit  <- apply(site_flags, 1, function(r) if (any(r)) names(region_patterns)[which(r)[1]] else NA_character_)
generic_ln <- str_detect(str_to_lower(coalesce(new_h$site_text, "")), "\\bln\\b|lymph|\\blap\\b")
new_h$primary_region <- case_when(
  str_detect(str_to_lower(coalesce(new_h$site_text, "")), "generali") ~ "multiple_ln",
  rowSums(site_flags[, nodal_regions]) >= 2 ~ "multiple_ln",
  !is.na(first_hit) ~ first_hit,
  new_h$specimen == "Body fluid" ~ "effusion",
  TRUE ~ NA_character_)

# Fallback when Site is blank or generic: use the clinical/macroscopic text
txt_flags <- flag_regions(new_h$clinical_text)
txt_first <- apply(txt_flags, 1, function(r) if (any(r)) names(region_patterns)[which(r)[1]] else NA_character_)
txt_gen   <- str_detect(str_to_lower(coalesce(new_h$clinical_text, "")), "generali|genrali|generall")
new_h <- new_h %>% mutate(
  region_source  = if_else(is.na(primary_region), "clinical text", "site field"),
  primary_region = case_when(
    !is.na(primary_region) ~ primary_region,
    txt_gen | rowSums(txt_flags[, nodal_regions]) >= 2 ~ "multiple_ln",
    !is.na(txt_first) ~ txt_first,
    TRUE ~ "unspecified"))
old_h$region_source <- "site field"

# --- Combine ------------------------------------------------------------------
dat <- bind_rows(old_h, new_h) %>%
  mutate(
    case_id   = sprintf("LY%04d", row_number()),
    period    = cut(year, c(2009, 2014, 2019, 2022, 2025),
                    labels = c("2010-14", "2015-19", "2020-22", "2023-25")),
    age_group = cut(age, c(-Inf, 14, 29, 44, 59, Inf),
                    labels = c("0-14", "15-29", "30-44", "45-59", "60+")),
    # Case-definition tiers for sensitivity analyses
    case_tier = case_when(
      lymphoma_type %in% c("NHL", "HL") ~ "1 Definite (HL/NHL)",
      lymphoma_type == "Lymphoma, unspecified" ~ "2 Probable (lymphoma NOS)",
      lymphoma_type == "Suspected / differential" ~ "3 Possible (suspected/differential)",
      TRUE ~ "9 Unclassifiable"),
    nodal_primary = primary_region %in% c(nodal_regions, "multiple_ln"),
    above_diaph   = primary_region %in% above_diaphragm,
    below_diaph   = primary_region %in% below_diaphragm
  ) %>%
  relocate(case_id)

# Multi-region involvement from clinical free text (all regions mentioned)
inv <- flag_regions(paste(dat$site_text, dat$clinical_text)) %>%
  rename_with(~ paste0("inv_", .x))
dat <- bind_cols(dat, inv) %>%
  mutate(
    b_symptom_any = if_else(source == "NHL LIS 2024-2025",
      str_detect(str_to_lower(coalesce(clinical_text, "")), "fever|night sweat|weight loss|wt\\.? ?loss"),
      hx_fever | hx_night_sweats | hx_weight_loss),
    organomegaly = if_else(source == "NHL LIS 2024-2025",
      str_detect(str_to_lower(coalesce(clinical_text, "")), "splenomeg|hepatomeg|hsm|organomeg"),
      hx_splenomegaly | hx_hepatomegaly),
    generalised_text = str_detect(str_to_lower(coalesce(clinical_text, "")), "generali|genrali|generall") |
                       coalesce(hx_lymphadenopathy, "") == "malti lymphadenopathy",
    n_nodal_regions  = rowSums(across(paste0("inv_", nodal_regions))),
    both_sides_diaph = rowSums(across(paste0("inv_", above_diaphragm))) > 0 &
                       rowSums(across(paste0("inv_", below_diaphragm))) > 0,
    has_clinical_text = !is.na(clinical_text) & clinical_text != ""
  )

# --- Manual coding of 2024-25 clinical notes (Claude, 4 Nov 2026; to be verified by Samuel/Meron)
# Only cytology/fluid requests (LY0337-LY0394) carry clinical history; biopsy records
# hold gross descriptions only -> symptoms are NA (not documented), never FALSE.
man <- read_csv(file.path(out_dir, "manual_coding_2024_25.csv"), show_col_types = FALSE)
stopifnot(setequal(man$case_id, dat$case_id[dat$source == "NHL LIS 2024-2025"]))
b01 <- function(x) as.logical(x)
dat <- dat %>% left_join(man, by = "case_id", suffix = c("", "_man")) %>%
  mutate(
    is_new = source == "NHL LIS 2024-2025",
    has_clinical_text = if_else(is_new, hx_available == 1, has_clinical_text),
    inv_cervical        = if_else(is_new, r_cervical == 1, inv_cervical),
    inv_submandibular   = if_else(is_new, r_submandibular == 1, inv_submandibular),
    inv_supraclavicular = if_else(is_new, r_supraclavicular == 1, inv_supraclavicular),
    inv_axillary        = if_else(is_new, r_axillary == 1, inv_axillary),
    inv_inguinal        = if_else(is_new, r_inguinal == 1, inv_inguinal),
    inv_abdominal_ln    = if_else(is_new, r_abdominal == 1, inv_abdominal_ln),
    inv_mediastinal     = if_else(is_new, r_chest == 1, inv_mediastinal),
    hx_fever        = if_else(is_new, b01(fever), hx_fever),
    hx_night_sweats = if_else(is_new, b01(night_sweats), hx_night_sweats),
    hx_weight_loss  = if_else(is_new, b01(weight_loss), hx_weight_loss),
    hx_cough        = if_else(is_new, b01(cough), hx_cough),
    hx_weakness     = if_else(is_new, b01(weakness), hx_weakness),
    hx_splenomegaly = if_else(is_new, b01(splenomegaly), hx_splenomegaly),
    hx_hepatomegaly = if_else(is_new, b01(hepatomegaly), hx_hepatomegaly),
    hx_lymphadenopathy = if_else(is_new, lap_pattern, hx_lymphadenopathy),
    duration_months = if_else(is_new, duration_months_man, duration_months),
    generalised_text = if_else(is_new, coalesce(lap_pattern == "generalised", FALSE), generalised_text),
    # B-symptoms: TRUE if any documented; FALSE only if history exists and none documented
    b_symptom_any = case_when(
      !has_clinical_text ~ NA,
      coalesce(hx_fever, FALSE) | coalesce(hx_night_sweats, FALSE) | coalesce(hx_weight_loss, FALSE) ~ TRUE,
      TRUE ~ FALSE),
    organomegaly = case_when(
      !has_clinical_text ~ NA,
      coalesce(hx_splenomegaly, FALSE) | coalesce(hx_hepatomegaly, FALSE) ~ TRUE,
      TRUE ~ FALSE),
    n_nodal_regions  = rowSums(across(paste0("inv_", nodal_regions)), na.rm = TRUE),
    both_sides_diaph = rowSums(across(paste0("inv_", above_diaphragm)), na.rm = TRUE) > 0 &
                       rowSums(across(paste0("inv_", below_diaphragm)), na.rm = TRUE) > 0,
    # Recording eras identified from record fingerprints (see docs/analysis_plan.md §3)
    record_era = case_when(is.na(year) ~ NA_character_, year <= 2014 ~ "A 2010-14 (names recorded)",
                           year <= 2020 ~ "B 2015-20",
                           year <= 2023 ~ "C 2021-23 (batch entry; referrer dropped 2022)",
                           TRUE ~ "D 2024-25 (LIS export)")
  ) %>%
  select(-any_of(c("hx_available", "r_cervical", "r_submandibular", "r_supraclavicular", "r_axillary",
                   "r_inguinal", "r_abdominal", "r_chest", "fever", "night_sweats", "weight_loss",
                   "cough", "weakness", "splenomegaly", "hepatomegaly", "lap_pattern", "duration_months_man", "is_new")))

# Candidate repeat samples across the 2023/2024 file boundary (same sex, age consistent,
# same region). Benchmark: 6-12 such pairs arise by chance between other year pairs.
# "probable" = rare site or <6 weeks apart; excluded in a sensitivity analysis.
dups <- tribble(~case_id, ~possible_duplicate_of, ~dup_strength,
  "LY0453", "LY0335", "probable",
  "LY0459", "LY0260", "probable",
  "LY0448", "LY0220", "probable",
  "LY0450", "LY0097", "probable",
  "LY0449", "LY0172/LY0249", "possible",
  "LY0385", "LY0009", "unlikely")
dat <- dat %>% left_join(dups, by = "case_id")

# --- Meron's final case list (email 28 Nov 2026: "Combined data up to 2025.sav", n=433) ------
# Meron removed (i) duplicates by name/age, (ii) cytology results superseded by histology for
# the same patient, (iii) unconfirmed "suspected/differential" cases. 2010-23 block is
# byte-identical to "Cleaned data up 2023.sav"; the 97 retained 2024-25 rows link 1:1 to the
# LIS file on age + sex + date (verified, no ties). Meron's lymphoma_type is authoritative.
fin <- read_sav(file.path(raw_dir, "Combined data up to 2025.sav")) %>% zap_labels() %>%
  filter(!is.na(ID_spesific_to_20245)) %>%
  transmute(key = paste(age, str_to_lower(sex), date_of_diagnosis),
            type_meron = case_when(lymphoma_type == "Non-Hodgkin Lymphoma" ~ "NHL",
                                   lymphoma_type == "Hodgkin Lymphoma" ~ "HL",
                                   str_detect(lymphoma_type, "Unsp") ~ "Lymphoma, unspecified"),
            site_meron_new = anatomical_site_of_sampling,
            in_final = TRUE)
stopifnot(nrow(fin) == 97, !anyDuplicated(fin$key))
dat <- dat %>%
  mutate(key = paste(age, str_to_lower(sex), date)) %>%
  left_join(fin, by = "key") %>%
  mutate(
    in_final = if_else(source == "NHL LIS 2024-2025", coalesce(in_final, FALSE), TRUE),
    excluded_reason = case_when(
      in_final ~ NA_character_,
      lymphoma_type == "Suspected / differential" ~ "Not confirmed (suspected/differential); removed by NHL",
      TRUE ~ "Unclassifiable / superseded; removed by NHL"),
    type_reclassified = !is.na(type_meron) & type_meron != coalesce(lymphoma_type, ""),
    lymphoma_type = coalesce(type_meron, lymphoma_type),
    case_tier = case_when(
      lymphoma_type %in% c("NHL", "HL") ~ "1 Definite (HL/NHL)",
      lymphoma_type == "Lymphoma, unspecified" ~ "2 Probable (lymphoma NOS)",
      lymphoma_type == "Suspected / differential" ~ "3 Possible (suspected/differential)",
      TRUE ~ "9 Unclassifiable"),
    # Meron 28 Nov 2026: pathology residency began 2021 (pathologists 1 -> 3) and the
    # database has been fully functional only since 2021; 2015 hard copies lost.
    record_era = case_when(is.na(year) ~ NA_character_, year <= 2020 ~ "Pre-2021 (single pathologist; paper records)",
                           year <= 2023 ~ "2021-23 (residency programme; database)",
                           TRUE ~ "2024-25 (LIS export)"),
    era3 = factor(case_when(is.na(year) ~ NA_character_, year <= 2020 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25"),
                  levels = c("pre2021", "2021_23", "2024_25")),
    # Meron confirmed no patient has >1 record (name-checked); our 4 "probable" cross-boundary
    # pairs are retained in the primary analysis and dropped in a sensitivity analysis.
    dup_sensitivity_drop = coalesce(dup_strength == "probable", FALSE)
  ) %>% select(-key, -type_meron)

# Sampled site on ONE scheme for all years: Meron's 13 categories (2010-23 cleaned file and
# 2024-25 combined file use the same list; spelling variants harmonised here).
site13 <- function(x) {
  x <- str_squish(coalesce(x, ""))
  case_when(
    str_detect(x, "^Cervical") ~ "Cervical LN", str_detect(x, "^Submandib") ~ "Submandibular LN",
    str_detect(x, "^Supraclav") ~ "Supraclavicular LN", str_detect(x, "^Axill") ~ "Axillary LN",
    str_detect(x, "^Mediastin") ~ "Mediastinal/Thoracic LN", str_detect(x, "^Mesenter") ~ "Mesenteric/Abdominal LN",
    str_detect(x, "^Inguin") ~ "Inguinal LN", str_detect(x, "GI$") ~ "Extranodal - GI",
    str_detect(x, "Other Organ") ~ "Extranodal - Other organs", str_detect(x, "^Skin") ~ "Skin / Soft tissue",
    str_detect(x, "^Fluid") ~ "Fluid samples", str_detect(x, "^Multiple") ~ "Multiple LN sites",
    str_detect(x, "^Maxill") ~ "Other / Unspecified",   # 1 case; maxillary region, not a nodal station
    TRUE ~ "Other / Unspecified")
}
dat <- dat %>% mutate(site_cat13 = site13(if_else(source == "NHL LIS 2024-2025", site_meron_new, site_text))) %>%
  select(-site_meron_new)
stopifnot(sum(dat$in_final) == 433)

saveRDS(dat, file.path(out_dir, "lymphoma_2010_2025_harmonised.rds"))
write_csv(dat, file.path(out_dir, "lymphoma_2010_2025_harmonised.csv"))
ana <- dat %>% filter(in_final)
saveRDS(ana, file.path(out_dir, "lymphoma_analysis_n433.rds"))
write_csv(ana, file.path(out_dir, "lymphoma_analysis_n433.csv"))

# --- Denominators (lab workload; context/total cases.docx + Meron 28 Nov 2026) --------
# 2015: hard copies lost (Meron) -> missing. 2010 total corrected to 2148 (Meron).
denom <- tribble(
  ~year, ~samples_cytology, ~samples_histology, ~samples_total, ~suspected_cytology, ~suspected_histology, ~suspected_total,
  2010,  958, 1190, 2148, 203, 72, 275,
  2011,  769,  784, 1553, 121, 37, 158,
  2012,  884,  712, 1596, 202, 38, 240,
  2013,  704,  656, 1360, 197, 36, 233,
  2014, 1413,  772, 2185, 348, 23, 371,
  2015,   NA,   NA,   NA,  NA, NA,  NA,
  2016,  308,  422,  730,  46, 16,  62,
  2017,  607,  592, 1199, 168, 22, 190,
  2018, 1433,  650, 2065, 306, 54, 360,
  2019,  820,  529, 1349, 135, 23, 158,
  2020,  851,  595, 1446, 125, 33, 158,
  2021, 1525,  784, 2309, 197, 61, 258,
  2022, 1918, 1303, 3221, 229, 70, 299,
  2023, 1909, 1545, 3454, 254, 64, 318,
  2024, 2011, 1816, 3827,  NA, NA, 365,
  2025, 1989, 1886, 3875,  NA, NA, 377)
write_csv(denom, file.path(out_dir, "lab_workload_denominators.csv"))

# --- Quick audit printed to console ---------------------------------------------
cat("Rows (all):", nrow(dat), " analysis set:", nrow(ana), "\n"); print(count(dat, in_final, excluded_reason)); dat <- ana
print(count(dat, year, source), n = 30)
print(count(dat, case_tier))
print(count(dat, period, primary_region) %>% pivot_wider(names_from = period, values_from = n, values_fill = 0))
cat("\nClinical text available:", sum(dat$has_clinical_text), "cases\n")
print(dat %>% filter(has_clinical_text) %>% summarise(
  generalised = mean(generalised_text), multi_region = mean(n_nodal_regions >= 2),
  both_sides = mean(both_sides_diaph)))
