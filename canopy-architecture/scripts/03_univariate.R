# 03_univariate.R
# Per-trait species tests (size-controlled), order-restricted (Type A) test of
# concordance with the hurricane gradient, and the gradient figure.
# Inputs:  data/traits_clean.csv
# Outputs: figures/gradient_table_ordinal_supplemental.csv
#          figures/gradient_traits_ordinal.png

source("config.R")
dir.create(FIGURES, showWarnings = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f, encoding = "UTF-8")

library(emmeans)
library(tidyverse)
library(ggtext)

# -- Load traits ---------------------------------------------------------------

traits_clean <- read_csv(file.path(PROCESSED_DATA, "traits_clean.csv"),
                         show_col_types = FALSE) |>
  mutate(species = factor(species, levels = SPECIES_LEVELS))

trait_cols <- intersect(TRAIT_ORDER, names(traits_clean))

# -- Per-trait models ----------------------------------------------------------

results <- map(trait_cols, function(tr) {
  df <- traits_clean |>
    dplyr::select(all_of(c(tr, "dbh", "ba", "species"))) |>
    drop_na() |>
    mutate(species_ord = ordered(species, levels = SPECIES_LEVELS))

  fit_full <- lm(reformulate(c("dbh", "ba", "species_ord"), response = tr), data = df)
  sp_p     <- anova(fit_full)["species_ord", "Pr(>F)"]

  list(sp_p = sp_p, fit_full = fit_full)
})
names(results) <- trait_cols

# -- Species significance summary ---------------------------------------------

sp_pvals <- tibble(
  trait = trait_cols,
  p     = map_dbl(results, "sp_p"),
  sig   = p < 0.05
)

# -- Order-restricted (Type A) test for gradient concordance ------------------
# Significance for the gradient/concordance test is judged by an
# order-restricted (isotonic) hypothesis test via restriktor, rather than a
# polynomial linear contrast. This is a deliberate two-stage design:
#   Stage 1 (sp_sig, below) -- omnibus species F-test: does species explain
#     trait variation at all (any pattern), after controlling for size/
#     density? Also used for boxplot significance stars in 96_trait_figures.R.
#   Stage 2 (p_typeA, here) -- among traits with an a priori direction and a
#     significant stage-1 effect, is that effect consistent with the
#     hypothesized monotone hurricane-exposure gradient (ties between
#     adjacent species allowed, e.g. "ech=pal > den=car")? This is a Type A
#     restriktor test (H0: complete tie, HA: at least one hypothesized
#     inequality strictly true) -- see gradient_typeA_test().
# No multiple-testing correction is applied: each trait's constraint set is
# individually and a priori specified (not a family of exchangeable tests
# the way the polynomial contrast was), so there is no shared null to
# correct across.

gradient_traits <- trait_cols[!is.na(TRAIT_DIRECTION[trait_cols])]
typeA <- map(gradient_traits, function(tr) {
  gradient_typeA_test(
    data           = traits_clean,
    trait          = tr,
    direction      = TRAIT_DIRECTION[[tr]],
    species_levels = SPECIES_LEVELS
  )
})
names(typeA) <- gradient_traits
p_typeA <- map_dbl(typeA, "p_value")

# -- Gradient data frame for slope plot ---------------------------------------

gradient_df <- map_dfr(trait_cols, function(tr) {
  r      <- results[[tr]]
  sp_sig <- sp_pvals$sig[sp_pvals$trait == tr]

  # Adjusted species means (DBH/BA held at their sample means) directly from
  # the same dbh + ba + species_ord model used for the Type A test 
  emm <- summary(emmeans(r$fit_full, ~ species_ord), level = 0.95)

  tibble(
    species  = factor(as.character(emm$species_ord), levels = SPECIES_LEVELS),
    mean_adj = emm$emmean,
    ci_lo    = emm$lower.CL,
    ci_hi    = emm$upper.CL
  ) |>
    mutate(
      gradient_x = GRADIENT_SCORE[as.character(species)],
      trait      = tr,
      display    = TRAIT_LABELS[[tr]],
      p_typeA    = if (tr %in% gradient_traits) p_typeA[[tr]] else NA_real_,
      sp_sig     = sp_sig
    )
}) |>
    mutate(
    sig_grad    = sp_sig & !is.na(p_typeA) & p_typeA < 0.05,
    category    = case_when(
      !sp_sig  ~ "No species effect",
      sig_grad ~ "Concordant",
      TRUE     ~ "Discordant"
    ),
    facet_label = display,
    facet_label = factor(facet_label,
                         levels = unique(facet_label[match(TRAIT_ORDER, trait)])),
    line_col    = case_when(
      category == "Concordant" ~ "#2A9D8F",
      category == "Discordant" ~ "#E76F51",
      TRUE                     ~ "grey60"
    ),
    line_alpha  = if_else(category == "Concordant", 1, 0.6),
    line_type   = case_when(
      category == "Concordant" ~ "solid",
      category == "Discordant" ~ "dashed",
      TRUE                     ~ "dotted"
    )
  )

# -- Individual tree values for background scatter in the gradient plot ------
# Each tree's trait value adjusted to the sample-mean DBH/BA (its species'
# emmean plus its own leftover residual from the full model), so points
# scatter on the same scale as mean_adj -- illustrates within-species
# variability without needing a separate boxplot figure.

gradient_points_df <- map_dfr(trait_cols, function(tr) {
  if (!(tr %in% gradient_traits)) return(tibble())

  r   <- results[[tr]]
  emm <- summary(emmeans(r$fit_full, ~ species_ord), level = 0.95)
  emm_lookup <- setNames(emm$emmean, as.character(emm$species_ord))

  species_vec <- as.character(r$fit_full$model$species_ord)
  tibble(
    trait          = tr,
    species        = factor(species_vec, levels = SPECIES_LEVELS),
    gradient_x     = GRADIENT_SCORE[species_vec],
    adjusted_value = emm_lookup[species_vec] + resid(r$fit_full)
  )
})

# -- Supplemental table (Table S3) --------------------------------------------
gradient_table <- map_dfr(trait_cols, function(tr) {
  direction <- TRAIT_DIRECTION[[tr]]
  p_A       <- p_typeA[[tr]]
  sp_sig    <- sp_pvals$sig[sp_pvals$trait == tr]

  tibble(
    Group       = TRAIT_GROUP[[tr]],
    Trait       = TRAIT_LABELS[[tr]],
    p_species   = round(sp_pvals$p[sp_pvals$trait == tr], 4),
    Expected    = ifelse(direction > 0, "+", "−"),
    Pattern     = typeA[[tr]]$pattern,
    # p_TypeA is a post-hoc order-restricted test, only meaningful once the
    # omnibus species test is significant -- NA otherwise, rather than
    # reporting a post-hoc p-value with no significant overall effect to
    # follow up on.
    p_TypeA     = if_else(sp_sig, round(p_A, 4), NA_real_),
    Significant = if_else(sp_sig & p_A < 0.05, "*", "")
  )
})

write_csv(gradient_table,
          file.path(FIGURES, "gradient_table_ordinal_supplemental.csv"))
message(sprintf("Saved gradient_table_ordinal_supplemental.csv (%d traits)",
                nrow(gradient_table)))

# -- Gradient figure --

# Build the figure. `up` / `down` are the arrow characters added to each panel
# title.
make_gradient_plot <- function(up, down) {
  gdf <- gradient_df
  # Keep the label a factor so panels stay in TRAIT_ORDER
  # Direction arrow for each panel title (drawn separately, see below)
  arrow_map <- gdf |>
    distinct(trait, facet_label) |>
    mutate(arrow = if_else(TRAIT_DIRECTION[trait] > 0, up, down))

  pts <- gradient_points_df |>
    left_join(
      gdf |> distinct(trait, facet_label),
      by = "trait"
    )

  p <- ggplot(gdf, aes(x = gradient_x, y = mean_adj, group = trait)) +
    geom_jitter(
      data        = pts,
      aes(x = gradient_x, y = adjusted_value),
      inherit.aes = FALSE,
      width = 0.08, size = 0.8, alpha = 0.25, color = "grey50"
    ) +
    geom_line(aes(color = line_col, alpha = line_alpha, linetype = line_type),
              linewidth = 1.1) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi, color = line_col, alpha = line_alpha),
                  width = 0.15, linewidth = 0.6) +
    geom_point(aes(color = line_col, alpha = line_alpha), size = 3) +
    facet_wrap(~facet_label, scales = "free_y", ncol = 3, nrow = 7, dir = "v") +
    # Species names (italic) in gradient order
    scale_x_continuous(
      breaks = 1:4,
      labels = parse(text = sprintf("italic('%s')", SPECIES_LABELS[names(GRADIENT_SCORE)]))
    ) +
    scale_color_identity(
      guide  = "legend",
      labels = c("#2A9D8F" = "Concordant", "#E76F51" = "Discordant", "grey60" = "No species effect"),
      breaks = c("#2A9D8F", "#E76F51", "grey60")
    ) +
    scale_alpha_identity() +
    scale_linetype_identity() +
    labs(
      x       = "Species expected hurricane frequency (low \u2192 high)",
      y       = "Adjusted species mean (DBH + BA held at sample means)",
      color   = paste0("Hypothesized: ", up, " increase  ", down, " decrease")
    ) +
    theme_bw() +
    theme(
      strip.text             = element_markdown(face = "bold", size = 9,
                                              margin = margin(3, 16, 3, 3)),
      axis.text.x            = element_text(angle = 45, hjust = 1, size = 11),
      axis.text.y            = element_text(size = 9),
      axis.title             = element_text(size = 11),
      legend.title           = element_text(size = 7.5),
      legend.text            = element_text(size = 9),
      legend.key.height      = unit(0.8, "lines"),
      legend.background      = element_rect(fill = "white", color = NA),
      legend.margin          = margin(0, 0, 0, 0),
      panel.spacing          = unit(0.5, "lines"),
      plot.margin            = margin(5.5, 10, 5.5, 5.5),
      # Legend sits in the empty cell at the bottom right of the panel grid
      legend.position        = "inside",
      legend.position.inside = c(1, -0.04),
      legend.justification   = c(1, 0)
    )

  # Draw each arrow at the right edge of its panel strip, so titles stay
  # centered and all arrows line up
  lay <- ggplot_build(p)$layout$layout
  g   <- ggplotGrob(p)
  for (i in seq_len(nrow(lay))) {
    nm  <- paste0("strip-t-", lay$COL[i], "-", lay$ROW[i])
    idx <- which(g$layout$name == nm)
    arr <- arrow_map$arrow[match(as.character(lay$facet_label[i]), as.character(arrow_map$facet_label))]
    g$grobs[[idx]] <- grid::grobTree(
      g$grobs[[idx]],
      grid::textGrob(arr, x = grid::unit(1, "npc") - grid::unit(2, "mm"), hjust = 1,
                     gp = grid::gpar(fontsize = 11))
    )
  }
  g
}

ggsave(file.path(FIGURES, "gradient_traits_ordinal.png"),
       make_gradient_plot("\u2197", "\u2198"),
       width = 7.5, height = 10, dpi = 600, units = "in", device = ragg::agg_png)
