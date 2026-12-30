# 01_qsm_fit.R ---------------------------------------------------------
# Summarise and visualise QSM best-fit parameters for the analyzed trees.
# Confirms that parameter selection is reasonable across species and tree sizes.
#
# Inputs:  data/qsm_best_fit_pars.csv
#          data/traits_clean.csv  (final analysis set; DBH join)
#          Fits are restricted to traits_clean trees (read_qsm_fit_pars()), so
#          figures describe the same trees as the analyses.
# Outputs: figures/qsm_parameter_stacked_bar.png
#          figures/qsm_distance_boxplot.png
#          figures/qsm_distance_dbh_scatter.png
# -----------------------------------------------------------------------------

source("config.R")
dir.create(FIGURES, showWarnings = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f, encoding = "UTF-8")

library(tidyverse)

# Final analysis set; QSM fits are restricted to these trees (one fit each)
traits_clean <- read_csv(file.path(PROCESSED_DATA, "traits_clean.csv"),
                         show_col_types = FALSE)
par_table <- read_qsm_fit_pars(file.path(PROCESSED_DATA, "qsm_best_fit_pars.csv"),
                               traits_clean)

# -- Parameter proportional stacked bar ---------------------------------------

par_prop <- par_table |>
  mutate(species = factor(species, levels = SPECIES_LEVELS)) |>
  pivot_longer(cols = c(PatchDiam1, PatchDiam2Max, PatchDiam2Min),
               names_to = "parameter", values_to = "value") |>
  group_by(parameter) |>
  mutate(value_rank = factor(dense_rank(value),
                             levels = seq_len(n_distinct(value)))) |>
  ungroup() |>
  count(species, parameter, value, value_rank) |>
  group_by(species, parameter) |>
  mutate(prop = n / sum(n)) |>
  ungroup()

fig_pars <- ggplot(par_prop, aes(x = species, y = prop, fill = value_rank)) +
  geom_col(position = "stack", width = 0.7) +
  geom_text(aes(label = ifelse(prop >= 0.08, sprintf("%.2f", value), "")),
            position = position_stack(vjust = 0.5), size = 6, colour = "grey20") +
  scale_x_discrete(labels = SPECIES_LABELS) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_brewer(palette = "Blues", direction = 1) +
  facet_wrap(~parameter) +
  labs(x = NULL, y = "Proportion of trees") +
  theme_bw() +
  theme(legend.position  = "none",
        axis.text.x      = element_text(angle = 35, hjust = 1, size = 13),
        axis.text.y      = element_text(size = 13),
        axis.title.y     = element_text(size = 14),
        strip.background = element_rect(fill = "grey92"),
        strip.text       = element_text(size = 13))

print(fig_pars)
ggsave(file.path(FIGURES, "qsm_parameter_stacked_bar.png"), fig_pars, width = 10, height = 5, dpi = 600, units = "in")

# -- Distance (fit error) boxplot by species (sites pooled) -------------------

dist_levels <- c(SPECIES_LEVELS, "overall")
dist_colors <- c(SPECIES_COLORS, overall = "grey60")
dist_labels <- c(SPECIES_LABELS, overall = "Overall")

dist_data <- bind_rows(
  par_table,
  par_table |> mutate(species = "overall")
) |>
  mutate(species = factor(species, levels = dist_levels))

dist_data |> filter(species != "overall") |>
  pull("distance_mm") |>
  (\(x) cat(sprintf("distance  mean=%.2f mm  sd=%.2f mm\n", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))))()

set.seed(SEED)
fig_dist <- ggplot(dist_data, aes(x = species, y = distance_mm, fill = species, colour = species)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.4) +
  geom_jitter(width = 0.15, height = 0, size = 1.5, alpha = 0.7,) +
  scale_fill_manual(values = dist_colors) +
  scale_colour_manual(values = dist_colors) +
  scale_x_discrete(labels = dist_labels) +
  labs(x = NULL, y = "QSM fit error (mm)") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x     = element_text(angle = 35, hjust = 1))

print(fig_dist)
ggsave(file.path(FIGURES, "qsm_distance_boxplot.png"), fig_dist, width = 6, height = 5, dpi = 600, units = "in")

# -- Distance ~ DBH scatter by species ----------------------------------------

par_dbh <- par_table |>
  left_join(traits_clean |> select(ID, site, dbh), by = c("ID", "site")) |>
  mutate(species = factor(species, levels = SPECIES_LEVELS))

m_pooled <- lm(distance_mm ~ dbh, data = par_dbh)
print(summary(m_pooled))

dbh_pred <- tibble(dbh = seq(min(par_dbh$dbh, na.rm = TRUE),
                             max(par_dbh$dbh, na.rm = TRUE), length.out = 100))
dbh_pred$distance_mm <- predict(m_pooled, newdata = dbh_pred)

fig_dbh <- ggplot(par_dbh, aes(x = dbh, y = distance_mm, colour = species)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_line(data = dbh_pred, aes(x = dbh, y = distance_mm),
            inherit.aes = FALSE, colour = "grey30", linewidth = 0.8, linetype = "dashed") +
  scale_colour_manual(values = SPECIES_COLORS, labels = SPECIES_LABELS) +
  labs(x = "DBH (cm)", y = "QSM fit error (mm)", colour = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")

print(fig_dbh)
ggsave(file.path(FIGURES, "qsm_distance_dbh_scatter.png"), fig_dbh, width = 7, height = 5, dpi = 600, units = "in")
