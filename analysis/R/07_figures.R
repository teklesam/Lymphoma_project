# 07_figures.R: publication figures (no in-figure titles; takeaways live in the captions) -------
source("analysis/R/00_setup.R"); library(ggforce); library(ggrepel); library(scales)
OI <- c(orange = "#E69F00", skyblue = "#56B4E9", green = "#009E73", yellow = "#F0E442",
        blue = "#0072B2", vermillion = "#D55E00", purple = "#CC79A7", grey = "#999999")
fig_dir <- "outputs/figures"; dir.create(fig_dir, showWarnings = FALSE)
save_fig <- function(p, name, w, h) { ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 400, bg = "white", device = ragg::agg_png)
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white") }
era_rules <- list(geom_vline(xintercept = c(2020.5, 2023.5), linetype = 3, colour = "grey45"),
                  annotate("text", x = c(2020.4, 2023.6), y = Inf, vjust = 1.3, hjust = c(1, 0), size = 2.5, colour = "grey30",
                           label = c("2021: database; services\nresume after COVID-19 ->", "2024:\nLIS")))

# ---- Figure 1: flow diagram ----------------------------------------------------------------------
all <- readRDS("data/derived/lymphoma_2010_2025_harmonised.rds")
boxes <- tibble(x = c(0, 0, 1.15, 0, 1.15, 0), y = c(5, 3.6, 3.6, 2.2, 2.2, 0.8),
  lab = c(sprintf("NHL pathology records with a lymphoma diagnosis\n2010-2023 cleaned register: n = %d\n2024-2025 laboratory information system: n = %d",
                  sum(all$source != "NHL LIS 2024-2025"), sum(all$source == "NHL LIS 2024-2025")),
          sprintf("Confirmed cases after NHL review (Meron, Nov 2026)\nn = %d", sum(all$in_final)),
          sprintf("Removed by NHL (2024-25)\nunconfirmed suspected / differential: %d\nunclassifiable or superseded cytology: %d",
                  sum(str_detect(coalesce(all$excluded_reason, ""), "suspected")), sum(str_detect(coalesce(all$excluded_reason, ""), "Unclass"))),
          sprintf("Dated cases with age known: n = %d\n(incidence, Model 1; 2015 records lost: %d cases)",
                  sum(!is.na(ana$year) & !is.na(ana$age)), sum(ana$year %in% 2015)),
          sprintf("Excluded from year-indexed models\nno diagnosis date: %d; age missing: %d", sum(is.na(ana$year)), sum(!is.na(ana$year) & is.na(ana$age))),
          sprintf("Presentation analyses\nsampled site known (body map): n = %d\ndocumented clinical history (extent of disease): n = %d",
                  nrow(readRDS("outputs/models/presentation_data.rds") %>% filter(!is.na(region7))),
                  sum(readRDS("outputs/models/presentation_data.rds")$has_clinical_text))))
p1 <- ggplot(boxes) + geom_label(aes(x, y, label = lab), size = 2.9, hjust = 0.5, label.padding = unit(0.45, "lines"), lineheight = 1.05) +
  annotate("segment", x = 0, xend = 0, y = c(4.45, 3.15, 1.75), yend = c(4.05, 2.65, 1.35), arrow = arrow(length = unit(2, "mm"))) +
  annotate("segment", x = c(0.42, 0.42), xend = c(0.62, 0.62), y = c(3.6, 2.2), yend = c(3.6, 2.2), arrow = arrow(length = unit(2, "mm"))) +
  coord_cartesian(xlim = c(-0.75, 1.75), ylim = c(0.2, 5.6)) + theme_void()
save_fig(p1, "fig1_flow", 7.5, 5)

# ---- Figure 2: incidence ---------------------------------------------------------------------------
emp <- read_csv("outputs/tables/m1_empirical_crude_asr_by_year.csv", show_col_types = FALSE)
asr <- read_csv("outputs/tables/m1_asr_model_by_year.csv", show_col_types = FALSE) %>% filter(type == "HL+NHL/NOS")
glob <- read_csv("data/external/globocan_eritrea.csv", show_col_types = FALSE)
glob_cases <- sum(glob$new_cases[glob$site %in% c("NHL", "Hodgkin lymphoma")])
asr_seg <- asr %>% mutate(seg = case_when(year <= 2020 ~ "a", year <= 2023 ~ "b", TRUE ~ "c"))
p2a <- ggplot() + geom_ribbon(data = asr_seg, aes(year, ymin = lo, ymax = hi, group = seg), fill = OI["blue"], alpha = .2) +
  geom_line(data = asr_seg, aes(year, med, group = seg), colour = OI["blue"], linewidth = .9) +
  geom_pointrange(data = emp, aes(year, asr, ymin = asr_lo, ymax = asr_hi), size = .25, colour = "grey20") + era_rules +
  scale_x_continuous(breaks = 2010:2025, minor_breaks = NULL) + scale_y_continuous(limits = c(0, 4.3), expand = expansion(c(0, .02))) +
  labs(x = NULL, y = "Age-standardised incidence\nper 100,000 per year (WHO World Std)", tag = "A") + theme_pub() +
  theme(axis.text.x = element_text(angle = 90, vjust = .5))
p2b <- ggplot(emp, aes(year, cases)) + geom_col(fill = "grey55", width = .7) +
  geom_hline(yintercept = glob_cases, linetype = 2, colour = OI["vermillion"]) +
  annotate("text", x = 2010, y = glob_cases, vjust = -0.5, hjust = 0, size = 2.8, colour = OI["vermillion"],
           label = sprintf("GLOBOCAN-modelled cases for Eritrea, 2024 (NHL %d + HL %d), borrowed from neighbouring countries",
                           glob$new_cases[glob$site == "NHL"], glob$new_cases[glob$site == "Hodgkin lymphoma"])) + era_rules[1] +
  scale_x_continuous(breaks = 2010:2025, minor_breaks = NULL) + scale_y_continuous(limits = c(0, 175), expand = expansion(c(0, .02))) +
  labs(x = "Year of diagnosis (2015: records lost)", y = "Confirmed lymphoma cases\nper year (dated, age known)", tag = "B") + theme_pub() +
  theme(axis.text.x = element_text(angle = 90, vjust = .5))
save_fig(p2a / p2b + plot_layout(heights = c(1.2, 1)), "fig2_incidence", 7.5, 7)

# ---- Figure 3: workload and yield ------------------------------------------------------------------
yd <- read_csv("outputs/tables/m2_yield_data.csv", show_col_types = FALSE)
m2b <- readRDS("outputs/models/m2_yield_samples.rds")
ep <- posterior_epred(m2b, newdata = yd %>% mutate(samples_total = 1000)); yd <- yd %>% mutate(fit = apply(ep, 2, median), lo = apply(ep, 2, quantile, .025), hi = apply(ep, 2, quantile, .975), seg = case_when(year <= 2020 ~ "a", year <= 2023 ~ "b", TRUE ~ "c"))
p3a <- ggplot(yd, aes(year)) + geom_col(aes(y = samples_total), fill = "grey70", width = .7) + geom_col(aes(y = suspected_total), fill = OI["orange"], width = .7) +
  era_rules + annotate("text", x = 2009.6, y = 3700, hjust = 0, size = 2.8, label = "grey = all cytology + histology samples\norange = samples suspected for lymphoma", colour = "grey25") +
  scale_x_continuous(breaks = 2010:2025, minor_breaks = NULL) + scale_y_continuous(labels = comma, expand = expansion(c(0, .05))) +
  labs(x = NULL, y = "Samples processed\nat NHL per year", tag = "A") + theme_pub() + theme(axis.text.x = element_text(angle = 90, vjust = .5))
p3b <- ggplot(yd, aes(year)) + geom_ribbon(aes(ymin = lo, ymax = hi, group = seg), fill = OI["blue"], alpha = .2) + geom_line(aes(y = fit, group = seg), colour = OI["blue"]) +
  geom_point(aes(y = per1000), size = 1.8) + era_rules[1] +
  scale_x_continuous(breaks = 2010:2025, minor_breaks = NULL, limits = c(2009.5, 2025.5)) + scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Year (2015: records lost)", y = "Confirmed lymphomas\nper 1,000 samples", tag = "B") + theme_pub() + theme(axis.text.x = element_text(angle = 90, vjust = .5))
save_fig(p3a / p3b, "fig3_workload_yield", 7.5, 6.5)

# ---- Body silhouette ---------------------------------------------------------------------------------
circ <- function(x0, y0, r, n = 60) tibble(x = x0 + r * cos(seq(0, 2 * pi, length.out = n)), y = y0 + r * sin(seq(0, 2 * pi, length.out = n)))
body <- bind_rows(
  circ(0, 9.1, 0.75) %>% mutate(part = "head"),
  tibble(x = c(-.28, .28, .28, -.28), y = c(8.4, 8.4, 7.75, 7.75), part = "neck"),
  tibble(x = c(-1.45, 1.45, 1.25, 1.05, -1.05, -1.25), y = c(7.85, 7.85, 5.5, 4.0, 4.0, 5.5), part = "torso"),
  tibble(x = c(-1.05, 1.05, 1.15, 0.1, -0.1, -1.15), y = c(4.05, 4.05, 3.2, 3.0, 3.0, 3.2), part = "pelvis"),
  tibble(x = c(-1.45, -1.15, -1.55, -2.05, -2.35, -2.0), y = c(7.85, 6.9, 4.9, 3.1, 3.2, 5.0), part = "larm"),
  tibble(x = c(1.45, 1.15, 1.55, 2.05, 2.35, 2.0), y = c(7.85, 6.9, 4.9, 3.1, 3.2, 5.0), part = "rarm"),
  tibble(x = c(-1.15, -0.1, -0.25, -0.45, -0.95, -1.05), y = c(3.2, 3.0, 0.2, 0, 0, 0.2), part = "lleg"),
  tibble(x = c(1.15, 0.1, 0.25, 0.45, 0.95, 1.05), y = c(3.2, 3.0, 0.2, 0, 0, 0.2), part = "rleg"))
pos <- tibble(region = c("Head & neck nodes", "Axillary nodes", "Inguinal nodes", "Deep nodes (chest/abdomen)",
                         "Extranodal: GI", "Extranodal: other organs/skin", "Serous effusion"),
              short = c("Head &\nneck nodes", "Axillary", "Inguinal", "Deep nodes", "GI tract", "Other organs\n/ skin", "Effusion"),
              x = c(0, 1.25, 0.75, 0.15, -0.35, 2.6, -0.75), y = c(7.95, 7.2, 3.35, 6.1, 4.75, 1.6, 6.9),
              lx = c(1.05, 1.75, 1.3, 0.75, -0.95, 2.6, -1.35), ly = c(8.75, 7.75, 3.35, 6.1, 4.75, 0.75, 7.45))
body_layer <- list(geom_polygon(data = body, aes(x, y, group = part), fill = "grey92", colour = "grey60", linewidth = .3),
                   coord_equal(xlim = c(-2.6, 3.4), ylim = c(-0.2, 10)), theme_void(base_size = 10))

bm <- read_csv("outputs/tables/m3a_bodymap_probabilities.csv", show_col_types = FALSE) %>% left_join(pos, by = "region") %>%
  left_join(readRDS("outputs/models/presentation_data.rds") %>% filter(!is.na(region7)) %>% count(period, name = "N"), by = "period") %>%
  mutate(panel = sprintf("%s (n = %d)", period, N))
p4 <- ggplot() + body_layer +
  geom_point(data = bm, aes(x, y, size = med, fill = med), shape = 21, colour = "grey15", alpha = .9) +
  geom_text(data = bm, aes(lx, ly, label = sprintf("%.0f%%\n(%.0f-%.0f)", 100 * med, 100 * lo, 100 * hi)), size = 2.1, lineheight = .85, fontface = "bold") +
  geom_text(data = bm %>% filter(period == "2010-14"), aes(lx, ly - 0.55, label = short), size = 1.9, colour = "grey35", lineheight = .85) +
  facet_wrap(~ panel, nrow = 1) + scale_size_area(max_size = 11, guide = "none") +
  scale_fill_viridis_c(option = "magma", direction = -1, begin = .15, labels = percent, limits = c(0, .65),
                       name = "Posterior share of cases sampled at this region (95% CrI); standardised to the pooled age, sex and type mix") +
  coord_equal(xlim = c(-2.6, 3.4), ylim = c(-0.4, 10)) +
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8), strip.text = element_text(face = "bold"))
save_fig(p4, "fig4_bodymap_periods", 10, 4.4)

# Figure 5: change map
ch <- read_csv("outputs/tables/m3a_change_2010_14_to_2023_25.csv", show_col_types = FALSE) %>% left_join(pos, by = "region")
p5 <- ggplot() + body_layer +
  geom_point(data = ch, aes(x, y, fill = p_increase), size = 11, shape = 21, colour = "grey15") +
  geom_label(data = ch, aes(x, y, label = sprintf("%s\n%+.0f pts (%+.0f to %+.0f)\nP(increase) = %.2f", str_replace(short, "\n", " "), 100 * diff_med, 100 * lo, 100 * hi, p_increase)),
             size = 2.1, nudge_x = ifelse(ch$x < 0, -1.45, 1.45), fill = "white", colour = "grey10", lineheight = .95) +
  scale_fill_distiller(palette = "RdBu", direction = -1, limits = c(0, 1), breaks = c(0, .1, .5, .9, 1),
                       name = "Posterior probability that the share\nof cases sampled here increased,\n2010-14 to 2023-25\n(0.5 = no evidence either way)") +
  coord_equal(xlim = c(-4.3, 4.9), ylim = c(-0.2, 10)) + theme(legend.position = "bottom", legend.title = element_text(size = 8), legend.key.width = unit(1.4, "cm"))
save_fig(p5, "fig5_change_map", 6.5, 7.5)

# Figure 6: region by age (heat table)
ma <- read_csv("outputs/tables/m4_region_by_age.csv", show_col_types = FALSE) %>% mutate(region = factor(region, levels = rev(pos$region)))
p6 <- ggplot(ma, aes(age_band, region, fill = med)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f%%\n(%.0f-%.0f)", 100 * med, 100 * lo, 100 * hi)), size = 2.5, lineheight = .9,
            colour = ifelse(ma$med > .35, "white", "grey10")) +
  scale_fill_viridis_c(option = "magma", direction = -1, begin = .1, labels = percent, name = "Posterior share (95% CrI)") +
  labs(x = "Age at diagnosis (years)", y = NULL) + theme_pub() + theme(panel.grid = element_blank())
save_fig(p6, "fig6_region_by_age", 7.5, 4.6)

# Figure 7: forest of era effects (extent, documentation, quality, duration)
be <- read_csv("outputs/tables/m3_m6_binary_effects.csv", show_col_types = FALSE) %>% filter(str_detect(term, "^OR 20"))
du <- read_csv("outputs/tables/m5_duration_effects.csv", show_col_types = FALSE) %>% filter(str_detect(term, "vs pre-2021")) %>%
  transmute(outcome = "duration", n, term = if_else(str_detect(term, "2021-23"), "OR 2021-23 vs pre-2021", "OR 2024-25 vs pre-2021"), med, lo, hi)
lab <- c(extranodal = "Extranodal sampled site", multi_region = "Several nodal regions / generalised*", both_sides = "Nodes both sides of diaphragm*",
         b_symptoms = "B-symptoms documented*", organomegaly = "Spleen / liver enlarged*", duration = "Symptom duration (ratio of medians)",
         fna_only = "Diagnosis by FNA cytology only", nos = "NHL without subtype (NOS)", grade_recorded = "Grade recorded (NHL)")
grp <- c(extranodal = "Presentation", multi_region = "Presentation", both_sides = "Presentation", b_symptoms = "Presentation",
         organomegaly = "Presentation", duration = "Presentation", fna_only = "Diagnostic quality", nos = "Diagnostic quality", grade_recorded = "Diagnostic quality")
fe <- bind_rows(be, du) %>% mutate(lab = factor(lab[outcome], levels = rev(lab)), grp = factor(grp[outcome], levels = c("Presentation", "Diagnostic quality")),
                                   era = if_else(str_detect(term, "2021-23"), "2021-23 vs pre-2021", "2024-25 vs pre-2021"))
p7 <- ggplot(fe, aes(med, lab, colour = era)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = .55), size = .3) +
  scale_x_log10(breaks = c(.1, .25, .5, 1, 2, 4, 10, 25), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "10", "25")) +
  scale_colour_manual(values = c(OI[["blue"]], OI[["vermillion"]]), name = NULL) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Adjusted odds ratio vs pre-2021 (duration: ratio of median durations)\nposterior median and 95% CrI; log scale; dashed line = no difference", y = NULL) + theme_pub()
save_fig(p7, "fig7_era_effects", 8, 5.2)
cat("Figures written:", list.files(fig_dir), "\n")
