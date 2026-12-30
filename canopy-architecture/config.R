# Paths are relative to this folder
PROCESSED_DATA <- "data"
FIGURES        <- "figures"
SEED <- 1


# -- Species aesthetics -------------------------------------------------------
# Ordered from mesic to xeric -- consistent factor order for tables and plots.
# Colors from RColorBrewer::brewer.pal(4, "Set2").
SPECIES_LEVELS <- c("pinech", "pinpal", "pinden", "pincar")

SPECIES_LABELS <- c(
  pinech = "P. echinata",
  pinpal = "P. palustris",
  pinden = "P. densa",
  pincar = "P. caribaea"
)

SPECIES_COLORS <- c(
  pinech = "#66C2A5",
  pinpal = "#FC8D62",
  pinden = "#8DA0CB",
  pincar = "#E78AC3"
)

# Usage in ggplot2:
#   scale_colour_manual(values = SPECIES_COLORS, labels = SPECIES_LABELS)
#   scale_fill_manual(values = SPECIES_COLORS, labels = SPECIES_LABELS)
# To apply consistent factor ordering to a species column:
#   mutate(species = factor(species, levels = SPECIES_LEVELS))

# -- Trait display order, labels, and gradient expectations -------------------
# Single source of truth for trait metadata used by the analysis scripts.

TRAIT_ORDER <- c(
  # Tree structure
  "height", "width", "cbh", "cr_ratio", "slenderness",
  "buttress_ratio", "center_of_mass_rel",
  # Crown architecture
  "area_convex", "area_voxel", "lacunarity", "crown_area_moment",
  "volume_alpha", "volume_voxel",
  # Branch structure
  "n_primary_branches", "internode_distance_mean", "median_branch_vol",
  "prop_lte_2cm", "prop_gte_10cm",
  "branch_asymmetry", "skewness_branch_diam"
)

TRAIT_LABELS <- c(
  height                  = "Height",
  width                   = "Crown Width",
  cbh                     = "CBH",
  cr_ratio                = "Crown Ratio",
  slenderness             = "Slenderness (H/DBH)",
  buttress_ratio          = "Buttress Ratio",
  center_of_mass_rel      = "Relative Center of Mass",
  area_convex             = "Crown Area (convex)",
  area_voxel              = "Crown Area (voxel)",
  lacunarity              = "Crown Lacunarity",
  crown_area_moment       = "Crown Area Moment",
  volume_alpha            = "Crown Volume (alpha)",
  volume_voxel            = "Crown Volume (voxel)",
  n_primary_branches      = "1\u00b0 Branch Count",
  internode_distance_mean = "1\u00b0 Internode Distance",
  median_branch_vol       = "Median Branch Volume",
  prop_lte_2cm            = "Prop. Branches \u22642cm",
  prop_gte_10cm           = "Prop. Branches \u226510cm",
  branch_asymmetry        = "Branch Asymmetry",
  skewness_branch_diam    = "Branch Diam. Skewness"
)

TRAIT_GROUP <- c(
  height                  = "Tree Structure",
  width                   = "Tree Structure",
  cbh                     = "Tree Structure",
  cr_ratio                = "Tree Structure",
  slenderness             = "Tree Structure",
  buttress_ratio          = "Tree Structure",
  center_of_mass_rel      = "Tree Structure",
  area_convex             = "Crown Architecture",
  area_voxel              = "Crown Architecture",
  lacunarity              = "Crown Architecture",
  crown_area_moment       = "Crown Architecture",
  volume_alpha            = "Crown Architecture",
  volume_voxel            = "Crown Architecture",
  n_primary_branches      = "Branch Structure",
  internode_distance_mean = "Branch Structure",
  median_branch_vol       = "Branch Structure",
  prop_lte_2cm            = "Branch Structure",
  prop_gte_10cm           = "Branch Structure",
  branch_asymmetry        = "Branch Structure",
  skewness_branch_diam    = "Branch Structure"
)

# Gradient score: inland (1) → coastal / high hurricane frequency (4)
GRADIENT_SCORE <- c(pinech = 1, pinpal = 2, pinden = 3, pincar = 4)

# Expected direction of each trait with increasing hurricane frequency:
#   +1 = expected increases, -1 = expected decreases
TRAIT_DIRECTION <- c(
  height                  = -1,
  width                   = -1,
  cbh                     =  1,
  cr_ratio                = -1,
  slenderness             = -1,   # H/DBH: sturdier (lower) stems where cyclones are frequent
  buttress_ratio          =  1,   # more base flare / anchorage
  center_of_mass_rel      = -1,   # COM / H: more bottom-heavy
  area_convex             = -1,
  area_voxel              = -1,
  lacunarity              =  1,
  crown_area_moment       = -1,
  volume_alpha            = -1,
  volume_voxel            = -1,
  n_primary_branches      = -1,   # follows from height (-) and internode distance (+): fewer branches
  internode_distance_mean =  1,
  median_branch_vol       = -1,
  prop_lte_2cm            =  1,
  prop_gte_10cm           =  1,
  branch_asymmetry        = -1,
  skewness_branch_diam    =  1
)
