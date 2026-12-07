
#jogsmith@ucsc.edu

rm(list = ls())


################################################################################
#set paths and load data
require(librarian)
librarian::shelf(tidyverse, lubridate, sf, stringr, purrr, terra, janitor,
                 rnaturalearth, rnaturalearthdata)

localdir <- here::here("output")

#load benthic survey data
load(file.path(localdir, "lda_patch_transitions.rda"))


str(transitions_tbl_constrained)

################################################################################
#Figure S4

patch_levels  <- c("BAR",  "FOR",   "INCIP")
patch_labels  <- c("Barren","Forest","Incipient")

# Build 3x3 transition matrix
trans_mat <- transitions_tbl_constrained %>%
  mutate(
    patch_2024 = factor(patch_2024,
                        levels = patch_levels,
                        labels = patch_labels),
    patch_2025 = factor(as.character(patch_2025),
                        levels = patch_levels,
                        labels = patch_labels)
  ) %>%
  count(patch_2024, patch_2025, name = "n") %>%
  tidyr::complete(patch_2025, patch_2024, fill = list(n = 0))


################################################################################
# Manuscript counts: distinguish annual samples from patches surveyed both years

annual_counts <- bind_rows(
  transitions_tbl_constrained %>%
    mutate(sample = "All surveyed patches"),
  transitions_tbl_constrained %>%
    drop_na(patch_2024, patch_2025) %>%
    mutate(sample = "Matched patches")
) %>%
  select(sample, patch_2024, patch_2025) %>%
  pivot_longer(
    cols = starts_with("patch_"),
    names_to = "year",
    names_prefix = "patch_",
    values_to = "state"
  ) %>%
  drop_na(state) %>%
  mutate(state = factor(state, levels = patch_levels, labels = patch_labels)) %>%
  count(sample, year, state, name = "n") %>%
  complete(sample, year, state, fill = list(n = 0)) %>%
  group_by(sample, year) %>%
  mutate(total = sum(n)) %>%
  ungroup() %>%
  pivot_wider(names_from = state, values_from = n) %>%
  select(sample, year, all_of(patch_labels), total) %>%
  arrange(sample, year)

# Rows are 2024 states; columns are 2025 states. Exclude unmatched patches.
transition_counts <- trans_mat %>%
  drop_na(patch_2024, patch_2025) %>%
  pivot_wider(names_from = patch_2025, values_from = n) %>%
  select(patch_2024, all_of(patch_labels)) %>%
  arrange(patch_2024)

state_changes <- trans_mat %>%
  drop_na(patch_2024, patch_2025) %>%
  filter(patch_2024 != patch_2025, n > 0) %>%
  arrange(patch_2024, patch_2025) %>%
  select(patch_2024, patch_2025, n)

unmatched_surveys <- transitions_tbl_constrained %>%
  filter(is.na(patch_2024) | is.na(patch_2025)) %>%
  select(site, zone, patch_2024, patch_2025)

print(annual_counts)
print(transition_counts)
print(state_changes)
print(unmatched_surveys)


p_transitions <- ggplot(trans_mat %>% drop_na(), aes(x = patch_2024, y = patch_2025, fill = n)) +
  geom_tile(color = "grey40") +
  geom_text(aes(label = n), size = 4) +
  coord_equal() +
  scale_fill_gradient(low = "white", high = "steelblue") +
  labs(
    x = "Patch type in 2024",
    y = "Patch type in 2025"
  ) +
  theme_bw() +
  theme(
    panel.grid       = element_blank(),
    legend.position  = "none",     
    axis.text        = element_text(size = 9, color = "black"),
    axis.title       = element_text(size = 10),
    strip.background = element_blank()
  )

p_transitions



ggsave(p_transitions, file = file.path(here::here("figures","S4_patch_transitions.png")), width = 6.5,
       height = 6.5, units = "in")




