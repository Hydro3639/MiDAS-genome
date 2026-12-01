############################################################
## Input:
##   - sources/Fig3b.xlsx
##     Sheet: "GTDB.r226" (skip = 1)
##     Required columns:
##       SA.ID, Continent, GTDB.hq.ratio, GTDB.all.ratio,
##       midas.hq.mOTUs.ratio, midas.all.mOTUs.ratio,
##       midas.allMAGs.ratio
##     Sheet: "GWMC.DK"
##     Required columns:
##       Accession, ratio, Group, Continent
##   - sources/Fig3b_GWASMC_recovery.tsv
##     Required columns:
##       Dataset, SampleID, GWASMC_HQ, GWASMC_HQMQ
##   - sources/Fig3c.xlsx
##     Sheet: "Genus"
##     Required columns:
##       Genus, Category, No.of_HQ_MAGs_MiDAS, No.of_HQ_MAGs_GWASMC
##
## Output:
##   - figures/Fig.3.pdf
##   #- results/Fig3c_comparison.tsv
##   #- results/Fig3c_summary_statistics.tsv
##   - ../envs/Fig.3.sessionInfo.txt
############################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(readxl)
  library(patchwork)
  library(tidyr)
  library(scales)
  library(grid)
})

input_reference <- "sources/Fig3b.xlsx"
input_gwasmc <- "sources/Fig3b_GWASMC_recovery.tsv"
input_core <- "sources/Fig3c.xlsx"
output_figure <- "figures/Fig.3.pdf"

for (directory in c("figures", "results", "../envs")) {
  if (!dir.exists(directory)) dir.create(directory, recursive = TRUE)
}

# ============================================================
# Panel a: Continental distribution of HQ and MQ MAGs
# ============================================================

continent_mag_data <- data.frame(
  Category = c(
    "Asia",
    "Europe",
    "North America",
    "Oceania",
    "South America"
  ),
  hqmag_num = c(5110, 7451, 5726, 2083, 1907),
  mqmag_num = c(6498, 11595, 7872, 2967, 2292)
)

continent_mag_data$Category <- factor(
  continent_mag_data$Category,
  levels = c(
    "Asia",
    "Europe",
    "North America",
    "Oceania",
    "South America"
  )
)

continent_mag_long <- tidyr::gather(
  continent_mag_data,
  key = "Variable",
  value = "Value",
  -Category
)

continent_mag_long$Variable <- factor(
  continent_mag_long$Variable,
  levels = c("mqmag_num", "hqmag_num")
)

continent_labels <- c(
  "Asia" = "Asia\n(n=18)",
  "Europe" = "Europe\n(n=30)",
  "North America" = "North America\n(n=21)",
  "Oceania" = "Oceania\n(n=7)",
  "South America" = "South America\n(n=7)"
)

p_continents <- ggplot(
  continent_mag_long,
  aes(x = Category, y = Value, fill = Variable)
) +
  geom_bar(
    stat = "identity",
    position = "stack",
    width = 0.6,
    color = NA
  ) +
  scale_fill_manual(
    values = c("mqmag_num" = "#f4b3ad", "hqmag_num" = "#ed665dFF"),
    breaks = c("mqmag_num", "hqmag_num"),
    labels = c("mqmag_num" = "MQ", "hqmag_num" = "HQ")
  ) +
  geom_text(
    aes(label = scales::comma(Value), y = Value),
    color = "white",
    position = position_stack(vjust = 0.5),
    size = 6
  ) +
  scale_x_discrete(labels = continent_labels) +
  labs(
    x = "",
    y = "Number of MAGs",
    fill = "Quality"
  ) +
  scale_y_continuous(labels = scales::comma) +
  theme_bw(base_size = 26) +
  theme(
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      color = "black"
    ),
    axis.text.y = element_text(color = "black"),
    text = element_text(size = 26),
    axis.text = element_text(color = "black"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    legend.position = c(0.8, 0.75),
    legend.key.width = unit(1.2, "cm"),
    legend.key.height = unit(1.0, "cm"),
    legend.key.spacing.y = unit(0.6, "cm"),
    legend.background = element_rect(
      fill = "white",
      color = NA
    ),
    legend.key = element_blank()
  )

# ============================================================
# Panel b: Community recovery
# ============================================================

write_tsv <- function(data, path) {
  write.table(data, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}

recovery_levels <- c(
  "GTDB-HQ species-rep",
  "GTDB-HQ+MQ species-rep",
  "GWASMC-HQ species-rep",
  "GWASMC-HQ+MQ species-rep",
  "MiDAS-HQ species-rep",
  "MiDAS-HQ+MQ species-rep",
  "MiDAS-HQ+MQ MAGs"
)
recovery_colors <- c(
  "GTDB-HQ species-rep" = "#1E90FF",
  "GTDB-HQ+MQ species-rep" = "#00468B",
  "GWASMC-HQ species-rep" = "#8DC884",
  "GWASMC-HQ+MQ species-rep" = "#2E7D32",
  "MiDAS-HQ species-rep" = "#C2A5CF",
  "MiDAS-HQ+MQ species-rep" = "#7B3294",
  "MiDAS-HQ+MQ MAGs" = "#FFD700"
)
continent_levels <- c("Africa", "Asia", "Europe", "North America", "Oceania", "South America")

# Study-sample community recovery.
study_raw <- as.data.frame(read_excel(input_reference, sheet = "GTDB.r226", skip = 1))
study_columns <- c(
  "SA.ID", "Continent", "GTDB.hq.ratio", "GTDB.all.ratio",
  "midas.hq.mOTUs.ratio", "midas.all.mOTUs.ratio", "midas.allMAGs.ratio"
)
study <- study_raw[!is.na(study_raw$SA.ID) & grepl("^[0-9]{3}-", study_raw$SA.ID), study_columns]

external <- as.data.frame(read_excel(input_reference, sheet = "GWMC.DK"))
external_groups <- c(
  "GTDB-HQ_spRep", "GTDB-HQ-MQ_spRep", "MiDAS-HQ_spRep",
  "MiDAS-HQ-MQ_spRep", "MiDAS-HQ-MQ_MAGs"
)
external_meta <- unique(external[c("Accession", "Continent")])

# GWASMC community recovery (%).
gwasmc <- read.delim(input_gwasmc, check.names = FALSE, stringsAsFactors = FALSE)
sample_metadata <- rbind(
  data.frame(Dataset = "Study", SampleID = study$SA.ID, Continent = study$Continent),
  data.frame(Dataset = "External", SampleID = external_meta$Accession, Continent = external_meta$Continent)
)
sample_key <- function(data) paste(data$Dataset, data$SampleID, sep = "::")
gwasmc$Continent <- sample_metadata$Continent[match(sample_key(gwasmc), sample_key(sample_metadata))]

study_map <- c(
  "GTDB.hq.ratio" = "GTDB-HQ species-rep",
  "GTDB.all.ratio" = "GTDB-HQ+MQ species-rep",
  "midas.hq.mOTUs.ratio" = "MiDAS-HQ species-rep",
  "midas.all.mOTUs.ratio" = "MiDAS-HQ+MQ species-rep",
  "midas.allMAGs.ratio" = "MiDAS-HQ+MQ MAGs"
)
study_long <- do.call(rbind, lapply(names(study_map), function(column) {
  data.frame(Dataset = "Study", SampleID = study$SA.ID, Continent = study$Continent,
             Group = unname(study_map[column]), ratio = as.numeric(study[[column]]),
             stringsAsFactors = FALSE)
}))
external_map <- setNames(
  c("GTDB-HQ species-rep", "GTDB-HQ+MQ species-rep", "MiDAS-HQ species-rep",
    "MiDAS-HQ+MQ species-rep", "MiDAS-HQ+MQ MAGs"), external_groups
)
external_long <- data.frame(
  Dataset = "External", SampleID = external$Accession, Continent = external$Continent,
  Group = unname(external_map[external$Group]), ratio = as.numeric(external$ratio),
  stringsAsFactors = FALSE
)
gw_long <- rbind(
  data.frame(gwasmc[c("Dataset", "SampleID", "Continent")], Group = "GWASMC-HQ species-rep", ratio = gwasmc$GWASMC_HQ),
  data.frame(gwasmc[c("Dataset", "SampleID", "Continent")], Group = "GWASMC-HQ+MQ species-rep", ratio = gwasmc$GWASMC_HQMQ)
)
plot_data <- rbind(study_long, external_long, gw_long)

plot_data$Group <- factor(plot_data$Group, levels = recovery_levels)
plot_data$Continent <- factor(plot_data$Continent, levels = continent_levels)
plot_data <- plot_data[order(match(plot_data$Dataset, c("Study", "External")),
                             plot_data$Continent, plot_data$Group, plot_data$SampleID), ]

make_recovery_plot <- function(data, title) {
  samples <- unique(data[c("SampleID", "Continent")])
  counts <- table(factor(samples$Continent, levels = continent_levels))
  labels <- setNames(paste0(names(counts), "\n(n=", as.integer(counts), ")"), names(counts))
  ggplot(data, aes(x = Continent, y = ratio, fill = Group,
                   group = interaction(Continent, Group))) +
    geom_boxplot(width = 0.78, alpha = 0.7, outlier.shape = NA,
                 linewidth = 0.45, position = position_dodge(width = 0.86)) +
    geom_point(shape = 21, size = 1.65, stroke = 0.3, alpha = 0.6,
               position = position_jitterdodge(jitter.width = 0.22, dodge.width = 0.86, seed = 20261111)) +
    scale_fill_manual(values = recovery_colors, breaks = recovery_levels, drop = FALSE) +
    scale_x_discrete(labels = labels, drop = TRUE) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 20),
                       expand = expansion(mult = c(0.01, 0.025))) +
    labs(x = NULL, y = "Microbial community\nrecovery estimation (%)", fill = NULL, title = title) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    theme_bw(base_size = 22) +
    theme(
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "#E5E5E5", linewidth = 0.3),
      axis.text = element_text(color = "black"), axis.text.x = element_text(size = 19),
      plot.title = element_text(size = 24, hjust = 0.5, margin = margin(b = 14)),
      legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal",
      legend.title = element_blank(), legend.text = element_text(size = 16),
      legend.key.width = grid::unit(0.5, "cm"), legend.key.height = grid::unit(0.5, "cm"),
      legend.spacing.x = grid::unit(0.15, "cm"), legend.box.margin = margin(t = 12),
      legend.background = element_blank(), legend.key = element_blank(),
      plot.margin = margin(12, 12, 6, 12)
    )
}
p_study <- make_recovery_plot(plot_data[plot_data$Dataset == "Study", ], "Datasets from this study")
p_external <- make_recovery_plot(plot_data[plot_data$Dataset == "External", ], "External datasets")
p_external_shared <- p_external + theme(axis.text.y = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank())

# ============================================================
# Panel c: HQ MAGs per core genus
# ============================================================

core_categories <- c("Strict core", "General core", "Loose core")
core_catalogs <- c("MiDAS-HQ", "GWASMC-HQ")

core_columns <- c(
  "Genus", "Category", "No.of_HQ_MAGs_MiDAS", "No.of_HQ_MAGs_GWASMC"
)
core_raw <- as.data.frame(readxl::read_excel(input_core, sheet = "Genus"))
core_data <- core_raw[core_raw$Category %in% core_categories, core_columns]
core_data$Category <- factor(core_data$Category, levels = core_categories)
core_data$MiDAS_HQ_MAGs <- as.numeric(core_data$No.of_HQ_MAGs_MiDAS)
core_data$GWASMC_HQ_MAGs <- as.numeric(core_data$No.of_HQ_MAGs_GWASMC)

# Include zero counts in both distributions.
core_long <- rbind(
  data.frame(core_data[c("Genus", "Category")], Catalog = "MiDAS-HQ",
             No.of_HQ_MAGs = core_data$MiDAS_HQ_MAGs),
  data.frame(core_data[c("Genus", "Category")], Catalog = "GWASMC-HQ",
             No.of_HQ_MAGs = core_data$GWASMC_HQ_MAGs)
)
core_long$Catalog <- factor(core_long$Catalog, levels = core_catalogs)

# Quartiles and 1.5-IQR whiskers on the original counts.
core_groups <- interaction(core_long$Category, core_long$Catalog,
                           drop = TRUE, lex.order = TRUE)
core_summary <- do.call(rbind, lapply(split(core_long, core_groups), function(part) {
  values <- part$No.of_HQ_MAGs
  quartiles <- unname(quantile(values, c(0.25, 0.5, 0.75), type = 7))
  count_iqr <- quartiles[3L] - quartiles[1L]
  inside <- values >= quartiles[1L] - 1.5 * count_iqr &
    values <= quartiles[3L] + 1.5 * count_iqr
  data.frame(
    Category = as.character(part$Category[1L]),
    Catalog = as.character(part$Catalog[1L]),
    Median = quartiles[2L], Q25 = quartiles[1L], Q75 = quartiles[3L],
    Whisker_lower = min(values[inside]),
    Whisker_upper = max(values[inside]),
    stringsAsFactors = FALSE
  )
}))
rownames(core_summary) <- NULL
core_summary$Category <- factor(core_summary$Category, levels = core_categories)
core_summary$Catalog <- factor(core_summary$Catalog, levels = core_catalogs)
core_summary <- core_summary[order(core_summary$Category, core_summary$Catalog), ]

#write_tsv(core_data[c("Genus", "Category", "MiDAS_HQ_MAGs", "GWASMC_HQ_MAGs")],
#          "results/Fig3c_comparison.tsv")
#write_tsv(core_summary,
#          "results/Fig3c_summary_statistics.tsv")
p_ge <- ggplot(
  core_long,
  aes(x = Category, y = No.of_HQ_MAGs, fill = Catalog,
      group = interaction(Category, Catalog))
) +
  geom_boxplot(
    data = core_summary,
    aes(x = Category, ymin = Whisker_lower, lower = Q25, middle = Median,
        upper = Q75, ymax = Whisker_upper, fill = Catalog,
        group = interaction(Category, Catalog)),
    inherit.aes = FALSE, stat = "identity", orientation = "x",
    width = 0.7, alpha = 0.9, linewidth = 0.45,
    position = position_dodge(width = 0.5)
  ) +
  geom_point(
    shape = 21, size = 2.5, stroke = 0.25, alpha = 0.7,
    position = position_jitterdodge(
      jitter.width = 0.4, jitter.height = 0,
      dodge.width = 0.5)
  ) +
  scale_fill_manual(
    values = c("MiDAS-HQ" = "#C2A5CF", "GWASMC-HQ" = "#8DC884"),
    labels = c("MiDAS", "GWASMC"),
    breaks = core_catalogs, drop = FALSE
  ) +
  scale_y_continuous(
    trans = "log1p",
    limits = c(0, 350),
    breaks = c(0, 1, 3, 10, 30, 100, 300),
    expand = expansion(mult = c(0.08, 0.08))
    ) +
  geom_text(
    data = core_summary,
    aes(
      x = Category, y = Median,
      label = format(Median, trim = TRUE, scientific = FALSE),
      group = Catalog
    ),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.5),
    hjust = 0.5, vjust = -1.8,
    size = 6.8, color = "black"
  ) +
  coord_flip() +
  labs(x = NULL, y = "HQ MAGs/core genus", fill = NULL) +
  guides(fill = guide_legend(ncol = 1)) +
  theme_bw(base_size = 28) +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black"),
    legend.position = "inside",
    legend.position.inside = c(0.99, 0.99),
    legend.justification = c(1, 1),
    legend.direction = "vertical",
    legend.title = element_blank(), legend.text = element_text(size = 26),
    legend.background = element_blank(), legend.key = element_blank(),
    plot.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt")
  )
p_ge
# ============================================================
# Assemble Figure 3
# ============================================================

# Panel b keeps its own shared legend within the full figure.
p_recovery <- (p_study | p_external_shared) +
  plot_layout(widths = c(5, 6), guides = "collect") &
  theme(legend.position = "bottom")

make_panel_label <- function(
    letter,
    size = 28,
    family = "sans",
    face = "plain"
) {
  wrap_elements(
    full = textGrob(
      letter,
      x = 0.02,
      y = 0.98,
      hjust = 0,
      vjust = 1,
      gp = gpar(
        fontsize = size,
        fontfamily = family,
        fontface = face
      )
    )
  )
}

label_a <- make_panel_label("a")
label_b <- make_panel_label("b")
label_c <- make_panel_label("c")

top_left_block <- label_a / p_continents +
  plot_layout(heights = c(0.04, 1))
top_right_block <- label_c / p_ge +
  plot_layout(heights = c(0.04, 1))
p_top <- top_left_block | top_right_block
bottom_block <- label_b / p_recovery +
  plot_layout(heights = c(0.04, 1))
p_combined <- (p_top / bottom_block) +
  plot_layout(heights = c(1.5, 2.7))

# ============================================================
# Export
# ============================================================

ggsave(
  filename = output_figure,
  plot = p_combined,
  width = 24,
  height = 16,
  bg = "white"
)
writeLines(capture.output(sessionInfo()), "../envs/Fig.3.sessionInfo.txt")

