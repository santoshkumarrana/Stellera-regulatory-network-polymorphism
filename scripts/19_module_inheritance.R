# ==========================================================
# Step 19: Module inheritance classification (PP vs RW → RWh)
#
# Purpose:
#   Classify module-level hybrid inheritance patterns using
#   population-mean module eigengenes.
#
# Inheritance modes:
#   Additive
#   Dominant_PP
#   Dominant_RW
#   Transgressive
#   Intermediate_nonadditive
#
# Inputs:
#   data_processed/module_eigengenes_population_mean.csv
#
# Outputs:
#   module_inheritance_classification.csv
#   module_inheritance_summary.csv
# ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

set.seed(123)

in_file <- "data_processed/module_eigengenes_population_mean.csv"
outdir <- "data_processed"

dir.create(outdir, showWarnings = FALSE)

# ------------------------------------------------
# 1. Load population-level eigengenes
# ------------------------------------------------
df <- read.csv(in_file, stringsAsFactors = FALSE, check.names = FALSE)

ME_cols <- grep("^ME", colnames(df), value = TRUE)

# ------------------------------------------------
# 2. Keep parental morphs + hybrid
# ------------------------------------------------
df3 <- df %>%
  filter(Morph %in% c("PP","RW","RWh"))

# ------------------------------------------------
# 3. Morph means across populations
# ------------------------------------------------
morph_means <- df3 %>%
  group_by(Morph) %>%
  summarise(across(all_of(ME_cols), mean, na.rm=TRUE),
            .groups="drop")

# ------------------------------------------------
# 4. Morph SD across populations
# ------------------------------------------------
morph_sd <- df3 %>%
  group_by(Morph) %>%
  summarise(across(all_of(ME_cols), sd, na.rm=TRUE),
            .groups="drop")

# Helper function
getv <- function(tab, morph){
  tab %>% filter(Morph==morph) %>% select(all_of(ME_cols)) %>% as.numeric()
}

mu_PP  <- getv(morph_means, "PP")
mu_RW  <- getv(morph_means, "RW")
mu_RWh <- getv(morph_means, "RWh")

sd_PP <- getv(morph_sd, "PP")
sd_RW <- getv(morph_sd, "RW")

# ------------------------------------------------
# 5. Mid-parent expectation
# ------------------------------------------------
mid_parent <- (mu_PP + mu_RW) / 2

# ------------------------------------------------
# 6. Module-specific tolerance
# ------------------------------------------------
pooled_sd <- sqrt((sd_PP^2 + sd_RW^2)/2)

tol <- 0.5 * pooled_sd

# ------------------------------------------------
# 7. Inheritance classification
# ------------------------------------------------
classify_module <- function(i){

  pp <- mu_PP[i]
  rw <- mu_RW[i]
  hy <- mu_RWh[i]

  mp <- mid_parent[i]
  t  <- tol[i]

  lo <- min(pp, rw)
  hi <- max(pp, rw)

  if(is.na(hy)) return(NA)

  # Transgressive
  if(hy < (lo - t) | hy > (hi + t))
    return("Transgressive")

  # Additive
  if(abs(hy - mp) <= t)
    return("Additive")

  # Dominance
  if(abs(hy - pp) <= t)
    return("Dominant_PP")

  if(abs(hy - rw) <= t)
    return("Dominant_RW")

  # Non-additive intermediate
  return("Intermediate_nonadditive")
}

inheritance <- sapply(seq_along(ME_cols), classify_module)

# ------------------------------------------------
# 8. Output module table
# ------------------------------------------------
out <- tibble(
  Module = ME_cols,
  Mean_PP = mu_PP,
  Mean_RW = mu_RW,
  Mean_RWh = mu_RWh,
  MidParent = mid_parent,
  Tolerance = tol,
  Inheritance = inheritance
)

write.csv(
  out,
  file.path(outdir,"module_inheritance_classification.csv"),
  row.names=FALSE
)

# ------------------------------------------------
# 9. Summary table
# ------------------------------------------------
summ <- out %>%
  count(Inheritance) %>%
  mutate(percent = 100*n/sum(n)) %>%
  arrange(desc(n))

write.csv(
  summ,
  file.path(outdir,"module_inheritance_summary.csv"),
  row.names=FALSE
)

cat("Step 12 completed successfully.\n")