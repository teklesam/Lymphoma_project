# 02_population.R ---------------------------------------------------------------
# Eritrea population by year x sex x 5-year age group, UN World Population Prospects 2024
# (medium variant, 1 July estimates, thousands -> persons), 2010-2025, plus the WHO
# World Standard Population (Ahmad et al. 2001) for direct age standardisation.
suppressMessages({library(dplyr); library(readr); library(tidyr)})
wpp <- read_csv("~/Documents/08 Data/other_datasets/WPP2024/WPP2024_PopulationByAge5GroupSex_Medium.csv.gz",
                show_col_types = FALSE) %>%
  filter(ISO3_code == "ERI", Time >= 2010, Time <= 2025) %>%
  transmute(year = Time, age5_start = pmin(AgeGrpStart, 85),
            Male = PopMale * 1000, Female = PopFemale * 1000) %>%
  pivot_longer(c(Male, Female), names_to = "sex", values_to = "pop") %>%
  group_by(year, sex, age5_start) %>% summarise(pop = sum(pop), .groups = "drop")
stopifnot(n_distinct(wpp$year) == 16, n_distinct(wpp$age5_start) == 18)
write_csv(wpp, "data/external/eritrea_wpp2024_pop_2010_2025.csv")

# WHO World Standard 2000-2025 (per 100,000), 85+ collapsed
who <- tibble(age5_start = seq(0, 85, 5),
  w = c(8860, 8690, 8600, 8470, 8220, 7930, 7610, 7150, 6590, 6040, 5370, 4550, 3720, 2960,
        2210, 1520, 910, 440 + 150 + 40 + 5))
who$w <- who$w / sum(who$w)
write_csv(who, "data/external/who_world_standard_2000.csv")
cat("Total population by year (millions):\n")
print(wpp %>% group_by(year) %>% summarise(pop_m = round(sum(pop) / 1e6, 3)), n = 16)
