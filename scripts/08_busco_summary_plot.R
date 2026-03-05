#!/usr/bin/env Rscript
# ==============================================================================
# Step 08: Reads BUSCO short_summary*.txt files from results/busco/<label>/
# Produces a stacked horizontal bar plot:
#   Complete(Single), Complete(Duplicated), Fragmented, Missing
#  Adds the label string "C:..[S:..,D:..],F:..,M:..,n:.."
#
# Output:
#   results/busco/BUSCO_panelA.pdf
#   results/busco/BUSCO_panelA.png
#===============================================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(readr)
})

BUSCO_DIR <- Sys.getenv("BUSCO_DIR", unset = "results/busco")
OUT_PDF  <- file.path(BUSCO_DIR, "BUSCO_panelA.pdf")
OUT_PNG  <- file.path(BUSCO_DIR, "BUSCO_panelA.png")

# Order to match your figure
wanted_order <- c("Flower", "Leaf", "Merged", "Root", "Stem")

# Find all short summary files
sum_files <- list.files(
  BUSCO_DIR,
  pattern = "^short_summary.*\\.txt$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(sum_files) == 0) {
  stop("No BUSCO short_summary*.txt found under: ", BUSCO_DIR)
}

# Helper to extract the key BUSCO line with C/S/D/F/M/n
extract_busco_line <- function(lines) {
  # BUSCO v5 typically includes a line like:
  # "C:1588[...],F:16,M:10,n:1614"
  hit <- lines[str_detect(lines, "^\\s*C:")]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

# Parse one file
parse_one <- function(f) {
  label <- basename(dirname(f))  # parent folder name = label from -o
  lines <- readLines(f, warn = FALSE)

  x <- extract_busco_line(lines)
  if (is.na(x)) {
    stop("Could not find 'C:' line in: ", f)
  }

  # Example:
  # C:1588[...],F:16,M:10,n:1614
  # We want: C, S, D, F, M, n
  C <- as.numeric(str_match(x, "C:(\\d+)")[,2])
  S <- as.numeric(str_match(x, "S:(\\d+)")[,2])
  D <- as.numeric(str_match(x, "D:(\\d+)")[,2])
  F <- as.numeric(str_match(x, "F:(\\d+)")[,2])
  M <- as.numeric(str_match(x, "M:(\\d+)")[,2])
  n <- as.numeric(str_match(x, "n:(\\d+)")[,2])

  tibble(
    Assembly = label,
    C = C, S = S, D = D, F = F, M = M, n = n,
    label_text = str_trim(x)
  )
}

df <- bind_rows(lapply(sum_files, parse_one)) %>%
  # Keep only the assemblies we actually want for the panel
  filter(Assembly %in% wanted_order) %>%
  mutate(Assembly = factor(Assembly, levels = wanted_order))

if (nrow(df) == 0) {
  stop("Parsed BUSCO files, but none matched wanted_order: ",
       paste(wanted_order, collapse = ", "))
}

# Convert to plotting percentages for stacked bars
plot_df <- df %>%
  transmute(
    Assembly,
    `Complete (Single-copy)` = 100 * (S / n),
    `Complete (Duplicated)`  = 100 * (D / n),
    `Fragmented`             = 100 * (F / n),
    `Missing`                = 100 * (M / n),
    label_text
  ) %>%
  pivot_longer(
    cols = c(`Complete (Single-copy)`, `Complete (Duplicated)`, `Fragmented`, `Missing`),
    names_to = "Category",
    values_to = "Percent"
  )

# Position the text label near the left side of each bar
label_positions <- df %>%
  select(Assembly, label_text) %>%
  mutate(x = 2)  # move if you prefer; 2% into the bar looks like your panel

p <- ggplot(plot_df, aes(x = Percent, y = Assembly, fill = Category)) +
  geom_col(width = 0.8) +
  geom_text(
    data = label_positions,
    aes(x = x, y = Assembly, label = label_text),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3
  ) +
  labs(x = "%BUSCOs", y = NULL) +
  coord_cartesian(xlim = c(0, 100)) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "right",
    axis.text.y = element_text(size = 12)
  )

ggsave(OUT_PDF, p, width = 8, height = 3, dpi = 300)
ggsave(OUT_PNG, p, width = 8, height = 3, dpi = 300)

message("Wrote: ", OUT_PDF)
message("Wrote: ", OUT_PNG)