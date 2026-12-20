# 10_era_percentages.R: re-express the v0.2 binary models as standardised percentages by era ---------
# Same fitted models as 05 (cached). For each era, every case is assigned that era (and the era's
# mid-year), predictions are averaged over cases: "% of cases with X if all cases had been
# diagnosed in this era". Easier to read than odds ratios and directly comparable with raw %.
source("analysis/R/00_setup.R")
d <- readRDS("outputs/models/presentation_data.rds") %>%
  mutate(nos = as.integer(lymphoma_type %in% "Lymphoma, unspecified" |
                 (lymphoma_type %in% "NHL" & (is.na(nhl_subtype) | str_detect(nhl_subtype, "Otherwise|NOS|^diffuse$")))),
         graded = as.integer(str_detect(coalesce(grade, ""), "High|Low")))
spec <- tribble(~outcome, ~var, ~label, ~group, ~sub,
  "extranodal", "extranodal", "Sampled outside a lymph node (extranodal)", "Where disease was sampled", quote(!is.na(extranodal)),
  "multi_region", "multi_region", "Nodes in two or more regions, or 'generalised'*", "Extent recorded in the request form", quote(has_clinical_text),
  "both_sides", "both_sides", "Nodes above and below the diaphragm*", "Extent recorded in the request form", quote(has_clinical_text),
  "b_symptoms", "bsym", "Fever, night sweats or weight loss recorded*", "Extent recorded in the request form", quote(has_clinical_text & !is.na(bsym)),
  "organomegaly", "organo", "Enlarged spleen or liver recorded*", "Extent recorded in the request form", quote(has_clinical_text & !is.na(organo)),
  "fna_only", "fna", "Diagnosed on needle cytology only (no biopsy)", "Diagnostic precision", quote(!is.na(specimen)),
  "nos", "nos", "Lymphoma without a subtype (non-Hodgkin / unspecified)", "Diagnostic precision", quote(lymphoma_type != "HL" | is.na(lymphoma_type)),
  "grade_recorded", "graded", "Grade recorded (non-Hodgkin)", "Diagnostic precision", quote(lymphoma_type %in% c("NHL", "Lymphoma, unspecified")))
eras <- tibble(era3 = c("pre2021", "2021_23", "2024_25"), mid = c(2015, 2022, 2024.5), lab = c("2010-20", "2021-23", "2024-25"))
out <- pmap_dfr(spec, function(outcome, var, label, group, sub) {
  fit <- readRDS(file.path("outputs/models", paste0("m3_bin_", outcome, ".rds")))
  dd <- d %>% filter(!!sub)
  pmap_dfr(eras, function(era3, mid, lab) { e <- era3
    nd <- dd %>% mutate(era3 = factor(e, levels = c("pre2021", "2021_23", "2024_25")), yr10 = (mid - 2017.5) / 10)
    p <- rowMeans(posterior_epred(fit, newdata = nd, ndraws = 2000))
    obs <- dd %>% filter(as.character(.data$era3) == e)
    tibble(outcome, label, group, era = lab, !!!as.list(q3(100 * p)), obs_pct = 100 * mean(obs[[var]], na.rm = TRUE), n_era = sum(!is.na(obs[[var]])))
  })
})
print(out, n = 40); write_csv(out, "outputs/tables/v03_era_percentages.csv")
