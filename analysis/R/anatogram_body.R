# anatogram_body.R: body maps on the EBI Expression Atlas anatograms (gganatogram; Maag 2018, F1000Research
# 7:1576; GPL-2; anatograms CC BY 4.0, EMBL-EBI). Installed from GitHub (jespermaag/gganatogram) on
# 12 Dec 2026 at the user's request: the CRAN package is archived and has no build for R 4.6.
#
# Region -> anatomy mapping (all drawn from the package's own shapes except deep nodes):
#   Head & neck nodes   lymph_node pieces above y = 35 (cervical chain, both sides)
#   Axillary nodes      lymph_node pieces at y 35-60
#   Inguinal nodes      lymph_node pieces at y 80-110 (popliteal nodes, y > 120, shown in neutral grey)
#   Extranodal: GI      stomach, duodenum, small intestine, ileum, caecum, appendix, colon, rectum
#   Serous effusion     pleura (visible as the rim around the lungs)
#   Other organs/skin   skin (the band around the body outline)
#   Deep nodes          no node shapes in the anatogram: a mediastinal cluster at the carina and
#                       para-aortic nodes along the aorta are drawn as ellipses
# Coordinates: package units (body ~106 wide, 195 tall), y increases downwards, so plots use -y.
suppressMessages({ library(gganatogram); library(dplyr); library(tibble); library(purrr); library(ggplot2) })

.anat <- function(sex) if (sex == "Male") gganatogram::hgMale_list else gganatogram::hgFemale_list
.pieces <- function(L, organ) { k <- which(names(L) == organ)
  # sub-shapes within a group are separated by NA rows: split on them, otherwise ggplot joins them
  bind_rows(lapply(k, function(j) L[[j]] %>% mutate(sub = cumsum(is.na(x))) %>% filter(!is.na(x)) %>%
    mutate(group = paste(organ, j, group, sub, sep = "|")) %>% select(-sub))) }
.ell <- function(cx, cy, a, b, id, n = 40) { t <- seq(0, 2 * pi, length.out = n); tibble(x = cx + a * cos(t), y = cy + b * sin(t), group = id) }

anat_regions <- function(sex = c("Male", "Female")) {
  sex <- match.arg(sex); L <- .anat(sex)
  ln <- .pieces(L, "lymph_node") %>% group_by(group) %>% mutate(cy = mean(y)) %>% ungroup() %>%
    mutate(region = case_when(cy < 35 ~ "Head & neck nodes", cy < 60 ~ "Axillary nodes", cy < 110 ~ "Inguinal nodes", TRUE ~ "popliteal")) %>% select(-cy)
  # Meron's head & neck group also covers submandibular and supraclavicular nodes, which the
  # anatogram does not draw: add them next to its cervical chain (each side).
  cerv <- ln %>% filter(region == "Head & neck nodes") %>% group_by(group) %>% summarise(cx = mean(x), cy = mean(y), .groups = "drop") %>% arrange(cx)
  if (nrow(cerv) >= 2) { mid <- mean(cerv$cx); extra <- bind_rows(
      .ell(cerv$cx[1] + 0.8, cerv$cy[1] - 3.6, 1.8, 1.1, "hn|submand_r"), .ell(cerv$cx[2] - 0.8, cerv$cy[2] - 3.6, 1.8, 1.1, "hn|submand_l"),
      .ell(mid - (mid - cerv$cx[1]) * 1.9, cerv$cy[1] + 5.5, 2.8, 1.3, "hn|supraclav_r"), .ell(mid + (cerv$cx[2] - mid) * 1.9, cerv$cy[2] + 5.5, 2.8, 1.3, "hn|supraclav_l")) %>%
      mutate(region = "Head & neck nodes"); ln <- bind_rows(ln, extra) }
  gi <- bind_rows(lapply(c("stomach", "duodenum", "small_intestine", "ileum", "caecum", "appendix", "colon", "rectum"), function(o) .pieces(L, o))) %>%
    mutate(region = "Extranodal: GI")
  pl <- .pieces(L, "pleura") %>% mutate(region = "Serous effusion")
  # skin = the outer contour only: the longest sub-path of the body fill (drawn as a thick coloured band)
  ff <- anat_base(sex)$fill; tb <- table(ff$group); big <- names(tb)[tb >= 0.2 * max(tb)]   # body + head pieces, not small details
  sk <- ff %>% filter(group %in% big) %>% select(x, y, group) %>% group_by(group) %>% group_modify(~ bind_rows(.x, .x[1, ])) %>% ungroup() %>%
    mutate(region = "Extranodal: other organs/skin", group = paste("skin", group))
  ao <- .pieces(L, "aorta"); ax <- median(ao$x)
  tr <- .pieces(L, "trachea"); carina <- max(tr$y)
  tx <- median(tr$x)   # mediastinal: paratracheal + subcarinal nodes; abdominal: para-aortic chain
  deep <- bind_rows(.ell(tx - 2.6, carina - 4.5, 1.5, 2.0, "deep|paratracheal_r"), .ell(tx + 2.6, carina - 4.5, 1.5, 2.0, "deep|paratracheal_l"),
                    .ell(tx, carina + 0.8, 1.8, 1.3, "deep|subcarinal"),
                    .ell(ax - 3.4, 73, 1.6, 2.2, "deep|pa1"), .ell(ax + 2.4, 73, 1.6, 2.2, "deep|pa2"),
                    .ell(ax - 3.4, 79, 1.6, 2.2, "deep|pa3"), .ell(ax + 2.4, 79, 1.6, 2.2, "deep|pa4")) %>%
    mutate(region = "Deep nodes (chest/abdomen)")
  bind_rows(sk, pl, gi, ln, deep) %>% mutate(sex = sex)
}
anat_context <- function(sex = c("Male", "Female")) {
  sex <- match.arg(sex); L <- .anat(sex)
  bind_rows(lapply(c("lung", "heart", "liver", "spleen", "kidney", "urinary_bladder", "brain"), function(o) .pieces(L, o) %>% mutate(organ = o)))
}
anat_base <- function(sex = c("Male", "Female")) {
  sex <- match.arg(sex); L <- .anat(sex)
  L2 <- L; names(L2)[names(L2) %in% c("human_male_outline", "outline")] <- "OUTLINE"
  list(fill = .pieces(L2, "fillFigure"), outline = .pieces(L2, "OUTLINE")[1:0, ] %>% bind_rows(
    { o <- L2[[which(names(L2) == "OUTLINE")[1]]]; o %>% mutate(sub = cumsum(is.na(x))) %>% filter(!is.na(x)) %>% mutate(group = paste(group, sub)) }))
}
# Label anchor (package units) and side for each region
anat_anchor <- function(sex) {
  R0 <- anat_regions(sex); R <- R0 %>% group_by(region, group) %>% summarise(x = mean(x), y = mean(y), .groups = "drop")
  pick <- function(r, side) { d <- R %>% filter(region == r); if (side > 0) d[which.max(d$x), ] else d[which.min(d$x), ] }
  R <- R %>% filter(!(region == "Head & neck nodes" & grepl("^hn", group)), !(region == "Deep nodes (chest/abdomen)" & grepl("pa", group)))
  bind_rows(pick("Head & neck nodes", 1) %>% mutate(side = 1), pick("Axillary nodes", 1) %>% mutate(side = 1),
            pick("Inguinal nodes", 1) %>% mutate(side = 1), pick("Deep nodes (chest/abdomen)", -1) %>% mutate(side = -1),
            tibble(region = "Serous effusion", x = 41.5, y = 60, side = -1), tibble(region = "Extranodal: GI", x = 44, y = 85, side = -1),
            { sk <- R0 %>% filter(region == "Extranodal: other organs/skin", abs(y - 125) < 3, x > 53); tibble(region = "Extranodal: other organs/skin", x = max(sk$x) - 1, y = 125, side = 1) }) %>%
    select(region, x, y, side)
}
