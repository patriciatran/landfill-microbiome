Microbiome Analysis of a Landfill
================
Patricia Tran & Damayanti Rodriguez Ramos
2026-12-11

- [1 About This Project](#1-about-this-project)
  - [1.1 Tips:](#11-tips)
  - [1.2 Input data needed](#12-input-data-needed)
- [2 Load Libraries and Create Output
  Directories](#2-load-libraries-and-create-output-directories)
- [3 Load Metadata](#3-load-metadata)
- [4 Load OTU Count Tables](#4-load-otu-count-tables)
  - [4.1 Bacteria](#41-bacteria)
  - [4.2 Archaea](#42-archaea)
  - [4.3 Fungi](#43-fungi)
- [5 Load Taxonomy Tables](#5-load-taxonomy-tables)
- [6 Remove Sample 1441](#6-remove-sample-1441)
- [7 Define Factor Ordering and Color
  Palettes](#7-define-factor-ordering-and-color-palettes)
- [8 Compute Relative Abundance
  Tables](#8-compute-relative-abundance-tables)
- [9 Plot Phyla by Depth (Boxplots)](#9-plot-phyla-by-depth-boxplots)
- [10 Community Bar Plots of All
  Phyla](#10-community-bar-plots-of-all-phyla)
- [11 Mean Relative Abundance by
  Phylum](#11-mean-relative-abundance-by-phylum)
- [12 OTU Count Diagnostics and
  Richness](#12-otu-count-diagnostics-and-richness)
- [13 Extract and Plot Top Taxa](#13-extract-and-plot-top-taxa)
- [14 Heatmaps: Correlation Between Taxa and Environmental
  Variables](#14-heatmaps-correlation-between-taxa-and-environmental-variables)
- [15 Venn Diagrams Across Wells](#15-venn-diagrams-across-wells)
- [16 Canonical Correspondence Analysis
  (CCA)](#16-canonical-correspondence-analysis-cca)
- [17 Alpha and Beta Diversity](#17-alpha-and-beta-diversity)
  - [17.1 Construct Phyloseq Objects](#171-construct-phyloseq-objects)
    - [17.1.1 Bar plot on phyloseq object using
      MicroViz](#1711-bar-plot-on-phyloseq-object-using-microviz)
  - [17.2 Alpha Diversity](#172-alpha-diversity)
  - [17.3 Statistical Comparisons Across
    Groups](#173-statistical-comparisons-across-groups)
  - [17.4 Shannon Diversity index
    all:](#174-shannon-diversity-index-all)
  - [17.5 Beta Diversity (Bray-Curtis
    NMDS)](#175-beta-diversity-bray-curtis-nmds)
- [18 Soil Biogeochemistry Plots](#18-soil-biogeochemistry-plots)
- [19 Session info](#19-session-info)

# 1 About This Project

In this project, we analyze OTUs from 37 landfill sites representing
different conditions (age, depth, and operational status) alongside soil
chemistry data. The workflow plots relative abundances across samples,
correlates microbial taxa with environmental parameters, performs
Canonical Correspondence Analysis (CCA), evaluates alpha and beta
diversity, and builds an OTU co-occurrence network.

## 1.1 Tips:

Rendering this whole Rmd from a OneDrive folder (or a folder on the
cloud does not work very well!) I suggest simply having it locally for
example in Documents or Desktop.

## 1.2 Input data needed

The folder directory is organized this this

    This R script
    Input/
    |--Bacteria/
    |--Fungi/
    |--Archaea/
    Figures/
    |---All the R output figures are saved here
    Tables/
    |---All the R output tables are saved here

The `Input` data are available on this github repository. After all the
`Figures/` are generated, the folder size will be 75MB. This includes
figures for the paper and other exploratory figures that were not used.

# 2 Load Libraries and Create Output Directories

``` r
library(tidyverse)
library(readxl)
library(ggtext)
library(RColorBrewer)
library(cowplot)
library(plotly)
library(colorspace)
library(pheatmap)
library(vegan)
library(ggrepel)
library(ggordiplots)
library(ggpubr)
library(ggvenn)
library(phyloseq)
library(igraph)

dir.create("Figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Tables", showWarnings = FALSE, recursive = TRUE)
```

# 3 Load Metadata

The input files are under in Input folder. Because of the larger size of
these, they are not uploaded to GitHub, but are available as
Supplementary files.

This chunk of code also generates a simple heatmap showing whether
fungi, archaea or bacteria data is available for the samples. While most
samples have all three, certain samples may not have any fungi or archea
data available.

``` r
bacteria_metadata <- read.csv("Input/Bacteria/Bacteria_metadata.withenvironmentalforcca.csv") %>%
  dplyr::select(sample_id, WellName, Depth, Years, Sites) %>%
  mutate(origin = "Bacteria_metadata", Depth = as.factor(Depth),
         Sites = ifelse(Sites == "Inactive","Closed",Sites))

archaea_metadata <- read.csv("Input/Archaea/Archaea_metadata.withenvironmental.csv") %>%
  dplyr::select(sample_id = sample, WellName, Depth, Years, Sites) %>%
  mutate(origin = "Bacteria_metadata", Depth = as.factor(Depth),
         Sites = ifelse(Sites == "Inactive","Closed",Sites))

fungi_metadata <- read.csv("Input/Fungi/Fungi_metadata.withenvironmentalforcca.csv") %>%
  dplyr::select(sample_id, WellName, Depth, Years, Sites) %>%
  mutate(origin = "Bacteria_metadata", Depth = as.factor(Depth),
         Sites = ifelse(Sites == "Inactive","Closed",Sites))

metadata_all <- full_join(bacteria_metadata, archaea_metadata) %>%
  full_join(fungi_metadata)

metadata_all <- metadata_all %>% mutate(Sites = ifelse(Sites == "Inactive","Closed",Sites))

write.table(metadata_all, "Tables/metadata_sample_all.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

ggplot(metadata_all, aes(x = origin, y = sample_id, fill = origin)) +
  geom_tile(color = "white", linewidth = 0.75) +
  facet_grid(WellName ~ ., scales = "free", space = "free") +
  theme_classic() +
  scale_fill_manual(values = c("red", "green", "blue")) +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold"),
    panel.border = element_blank(),
    strip.background = element_blank(),
    legend.position = "none"
  ) +
  ylab("Sample ID")
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/load-metadata-1.png)<!-- -->

``` r
ggsave("Figures/sample.description.pdf", width = 11, height = 6, create.dir = TRUE)

ggplot(metadata_all, aes(x = origin, y = Depth, fill = origin)) +
  geom_tile(color = "white", linewidth = 0.75) +
  facet_grid(WellName ~ ., scales = "free", space = "free") +
  theme_classic() +
  scale_fill_manual(values = c("red", "green", "blue")) +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold"),
    panel.border = element_blank(),
    strip.background = element_blank(),
    legend.position = "none"
  ) +
  ylab("Depth (m)") +
  scale_y_discrete(limits = rev)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/load-metadata-2.png)<!-- -->

``` r
ggsave("Figures/sample.description.by.depth.pdf", width = 11, height = 6, create.dir = TRUE)

ggplot(metadata_all, aes(x = origin, y = sample_id, fill = origin)) +
  geom_tile(color = "white", linewidth = 0.75) +
  facet_grid(WellName + Depth + Sites ~ ., scales = "free", space = "free") +
  theme_classic() +
  scale_fill_manual(values = c("red", "green", "blue")) +
  theme(
    strip.text.y = element_text(angle = 0, face = "bold"),
    panel.border = element_blank(),
    strip.background = element_blank(),
    legend.position = "none"
  ) +
  scale_y_discrete(limits = rev)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/load-metadata-3.png)<!-- -->

``` r
ggsave("Figures/sample.description.by.depth.sampleid.pdf", width = 6, height = 11, create.dir = TRUE)
```

# 4 Load OTU Count Tables

The OTU data was previously generated using mothur. Please refer to the
Methods section of the paper for more details. This section loads the
OTU tables into R.

## 4.1 Bacteria

``` r
bacteria_otu_counts <- read.table("Input/Bacteria/final.opti_mcc.0.03.norm.shared",
                                  sep = "\t", header = TRUE) %>%
  select(sample_id = Group, starts_with("Otu")) %>%
  pivot_longer(-sample_id, names_to = "otu", values_to = "count")
```

## 4.2 Archaea

``` r
# Harmonize sample "SC" to "SC1" in the archaeal OTU table to match metadata
arch_otu_counts <- read.table("Input/Archaea/final.opti_mcc.0.03.norm.shared",
                              sep = "\t", header = TRUE) %>%
  select(sample_id = Group, starts_with("Otu")) %>%
  pivot_longer(-sample_id, names_to = "otu", values_to = "count") %>%
  mutate(sample_id = ifelse(sample_id == "SC", "SC1", sample_id))
```

## 4.3 Fungi

``` r
fungi_otu_counts <- read.table("Input/Fungi/stability.trim.contigs.unique.precluster.denovo.uchime.opti_mcc.0.03.norm.shared",
                               sep = "\t", header = TRUE) %>%
  select(sample_id = Group, starts_with("Otu")) %>%
  pivot_longer(-sample_id, names_to = "otu", values_to = "count")
```

# 5 Load Taxonomy Tables

The taxonomy tables, also previously generated, are loaded onto R.

``` r
read_mothur_taxonomy <- function(filepath) {
  read.table(filepath, sep = "\t", header = TRUE) %>%
    select(OTU, Taxonomy) %>%
    rename_all(tolower) %>%
    mutate(taxonomy = str_replace_all(taxonomy, "\\(\\d+\\)", "")) %>%
    separate(
      taxonomy,
      into = c("kingdom", "phylum", "class", "order", "family", "genus", "species"),
      sep = ";",
      fill = "right"
    )
}

bacteria_taxonomy <- read_mothur_taxonomy("Input/Bacteria/final.opti_mcc.0.03.cons.taxonomy")
archaea_taxonomy  <- read_mothur_taxonomy("Input/Archaea/final.opti_mcc.0.03.cons.taxonomy")
fungi_taxonomy    <- read_mothur_taxonomy("Input/Fungi/stability.trim.contigs.unique.precluster.denovo.uchime.opti_mcc.0.03.cons.taxonomy")
```

# 6 Remove Sample 1441

Sample `1441` lacked sufficient DNA for sequencing and assembly in
mothur and is excluded from downstream analysis.

``` r
bacteria_metadata   <- bacteria_metadata %>% filter(sample_id != "1441")
bacteria_otu_counts <- bacteria_otu_counts %>% filter(sample_id != "1441")

archaea_metadata    <- archaea_metadata %>% filter(sample_id != "1441")
arch_otu_counts     <- arch_otu_counts %>% filter(sample_id != "1441")

fungi_metadata      <- fungi_metadata %>% filter(sample_id != "1441")
fungi_otu_counts    <- fungi_otu_counts %>% filter(sample_id != "1441")
```

# 7 Define Factor Ordering and Color Palettes

To ensure consistency in the plots and because we want to organize the
wells in a specific order, we create an R list here.

``` r
well_levels <- c("Control", "Surface", "GW143", "GW144", "GW53", "GW54", "Leachate")

sites_levels <- c("Control", "Surface", "Active", "Closed", "Leachate")

depth_levels <- c("Control", "3", "10", "20", "30", "40", "50", "60", "70", "80", "90", "Leachate")

sampleid_levels <- c(
  "lea", "539", "548", "538", "547", "537", "546", "536", "545", "535",
  "544", "534", "543", "533", "542", "532", "541", "531", "1447", "1437",
  "1446", "1436", "1445", "1435", "1444", "1434", "1443", "1433", "1442",
  "1432", "1441", "1431", "S10", "S9", "S8", "S7", "S6", "SC1"
)

years_levels <- c("0", "3", "3_0", "3_15", "3_30", "3_40", "3_45", "3_60", "8", "20")

color <- c(
  "#5C89FF", "#DC267F", "#FE6100", "#785EF0", "#FFB000", "#74E760", "#8E4FDC",
  "#1CB9A4", "#88CCEE", "#CC6677", "#DDCC77", "#117733", "#332288", "#AA4499",
  "#44AA99", "#999933", "#882255", "#661100", "#6699CC", "#888888", "#9D5A45",
  "#2F5B65", "#287CFB", "#D5F798", "#BB36B1", "#C44E2D", "#E099B2", "#A5C500",
  "#00FFA0", "#DA03FF"
)

color2 <- rev(color)
color3 <- c(color2, color)
```

# 8 Compute Relative Abundance Tables

This chunk of code converts the raw abundance data into relative
abundances. It also adds columns for the metadata, and organize them in
a specific order as per the previous section, using those R levels.

``` r
build_rel_abund_table <- function(metadata_df, counts_df, taxonomy_df) {
  inner_join(metadata_df, counts_df, by = "sample_id") %>%
    inner_join(taxonomy_df, by = "otu") %>%
    group_by(sample_id) %>%
    mutate(rel_abund = count / sum(count)) %>%
    ungroup() %>%
    pivot_longer(cols = kingdom:species, names_to = "level", values_to = "taxon") %>%
    filter(!is.na(count)) %>%
    mutate(
      WellName  = factor(WellName, levels = well_levels),
      Sites     = factor(Sites, levels = sites_levels),
      Depth     = factor(Depth, levels = depth_levels),
      sample_id = factor(sample_id, levels = sampleid_levels),
      Years     = factor(Years, levels = years_levels)
    )
}

bacteria_otu_rel_abund <- build_rel_abund_table(bacteria_metadata, bacteria_otu_counts, bacteria_taxonomy)
arch_otu_rel_abund     <- build_rel_abund_table(archaea_metadata, arch_otu_counts, archaea_taxonomy)
fungi_otu_rel_abund    <- build_rel_abund_table(fungi_metadata, fungi_otu_counts, fungi_taxonomy)
```

# 9 Plot Phyla by Depth (Boxplots)

We tried to plot a few boxplots for exploratory analysis. The first one
is just for one well (GW143) for all bacteria (since there are too many
wells + taxa to plot), and the others are for archaea and fungi (all
wells).

``` r
ggplot(bacteria_otu_rel_abund %>% filter(WellName == "GW143", level == "phylum"),
       aes(x = Depth, y = rel_abund)) +
  geom_boxplot() +
  facet_wrap(vars(taxon), scales = "free") +
  theme_bw()
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/phylum-depth-boxplots-1.png)<!-- -->

``` r
ggplot(arch_otu_rel_abund %>% filter(level == "phylum"),
       aes(x = Depth, y = rel_abund, col = WellName)) +
  geom_boxplot() +
  facet_wrap(vars(taxon), scales = "free") +
  theme_bw()
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/phylum-depth-boxplots-2.png)<!-- -->

``` r
ggplot(fungi_otu_rel_abund %>% filter(level == "phylum"),
       aes(x = Depth, y = rel_abund, col = WellName)) +
  geom_boxplot() +
  facet_wrap(vars(taxon), scales = "free") +
  theme_bw()
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/phylum-depth-boxplots-3.png)<!-- -->

# 10 Community Bar Plots of All Phyla

We turned out plotting code into a function so that we can reuse it.
There are two plotting functions: the first is a stacked bar plot
(`make_community_bar`) and the other is a bar plot showing the total
count per sample (`make_total_count_bar`). This is because comparing
relative abundances across samples can be hard to interpret if the
samples have drastically different raw counts. We also stacked those two
plots on top of each other so it would all be in one single figure.

``` r
make_community_bar <- function(rel_abund_df, y_label) {
  rel_abund_df %>%
    filter(count != 0, level == "phylum") %>%
    ggplot(aes(x = sample_id, y = rel_abund, fill = taxon)) +
    geom_col() +
    scale_y_continuous(labels = scales::percent) +
    labs(x = NULL, y = y_label) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      legend.position = "bottom",
      legend.key.size = unit(8, "pt")
    ) +
    scale_fill_manual(values = color3)
}

make_total_count_bar <- function(counts_df) {
  counts_df %>%
    mutate(sample_id = factor(sample_id, levels = sampleid_levels)) %>%
    group_by(sample_id) %>%
    summarise(totalCountPerSample = sum(count), .groups = "drop") %>%
    ggplot(aes(x = sample_id, y = totalCountPerSample)) +
    geom_col() +
    theme_bw() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid = element_blank(),
      axis.title.x = element_blank()
    )
}

whole_community_plot_bacteria <- make_community_bar(bacteria_otu_rel_abund, "Relative Abundance Bacteria (%)")
bar_plot_panel_bact           <- make_total_count_bar(bacteria_otu_counts)

whole_community_plot_arch     <- make_community_bar(arch_otu_rel_abund, "Relative Abundance Archaea (%)")
bar_plot_panel_arch           <- make_total_count_bar(arch_otu_counts)

whole_community_plot_fungi    <- make_community_bar(fungi_otu_rel_abund, "Relative Abundance Fungi (%)")
bar_plot_panel_fungi          <- make_total_count_bar(fungi_otu_counts)

plot_grid(bar_plot_panel_bact, whole_community_plot_bacteria, ncol = 1, rel_heights = c(1, 3))
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/community-barplots-1.png)<!-- -->

``` r
plot_grid(bar_plot_panel_arch, whole_community_plot_arch, ncol = 1, rel_heights = c(1, 3))
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/community-barplots-2.png)<!-- -->

``` r
plot_grid(bar_plot_panel_fungi, whole_community_plot_fungi, ncol = 1, rel_heights = c(1, 3))
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/community-barplots-3.png)<!-- -->

# 11 Mean Relative Abundance by Phylum

This is the mean relative abundance by phylum by sample.

``` r
plot_mean_rel_abund_phylum <- function(otu_rel_abund_df) {
  otu_rel_abund_df %>%
    filter(level == "phylum") %>%
    group_by(sample_id, taxon) %>%
    summarize(rel_abund = sum(rel_abund), .groups = "drop") %>%
    group_by(sample_id, taxon) %>%
    summarize(mean_rel_abund = 100 * mean(rel_abund), .groups = "drop") %>%
    mutate(
      taxon = str_replace(taxon, "(.*)_unclassified", "Unclassified *\\1*"),
      taxon = str_replace(taxon, "^(\\S*)$", "*\\1*")
    ) %>%
    ggplot(aes(x = sample_id, y = mean_rel_abund, fill = taxon)) +
    geom_col() +
    scale_y_continuous(expand = c(0, 0)) +
    scale_fill_manual(values = color3) +
    labs(x = NULL, y = "Mean Relative Abundance (%)") +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      legend.position = "bottom",
      legend.text = element_markdown(),
      legend.key.size = unit(10, "pt")
    )
}

plot_mean_rel_abund_phylum(bacteria_otu_rel_abund)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/mean-rel-abund-1.png)<!-- -->

``` r
plot_mean_rel_abund_phylum(arch_otu_rel_abund)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/mean-rel-abund-2.png)<!-- -->

``` r
plot_mean_rel_abund_phylum(fungi_otu_rel_abund)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/mean-rel-abund-3.png)<!-- -->

# 12 OTU Count Diagnostics and Richness

This some further data exploration. We’re plotting the samples that are
non-zeros counts, or that have greather than 10 counts. We wanted to
know if there is a linear relationship between the non-zeros samples and
if they have more than 10 counts.

There is somewhat of a linear relationship in the bacteria and fungi
data, but not in the fungi dataset.

We also have stacked bar plot + bar plot combo like for the subsection
`Community Bar Plots of All Phyla`, but this time the bar plot shows the
taxa richness (how many DIFFERENT taxa we have). Previously it was
showing the counts (which could be many of the same taxa). In other
words, if the bar for a given sample has fewer colors = lower taxa
richness ; if it has many colors = right richness.

``` r
plot_otu_nonzero_scatter <- function(counts_df) {
  p <- counts_df %>%
    group_by(sample_id) %>%
    summarize(
      OTU_NonZeros = sum(count != 0),
      OTU_greater_than_10 = sum(count > 10),
      .groups = "drop"
    ) %>%
    ggplot(aes(x = OTU_NonZeros, y = OTU_greater_than_10, col = sample_id)) +
    geom_point() +
    theme_classic()
  ggplotly(p)
}

plot_otu_nonzero_scatter(bacteria_otu_counts)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/otu-richness-1.png)<!-- -->

``` r
plot_otu_nonzero_scatter(arch_otu_counts)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/otu-richness-2.png)<!-- -->

``` r
plot_otu_nonzero_scatter(fungi_otu_counts)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/otu-richness-3.png)<!-- -->

``` r
bar_plot_panel_OTU_richness <- function(otu_counts) {
  otu_counts %>%
    group_by(sample_id) %>%
    summarize(OTU_NonZeros = sum(count != 0), .groups = "drop") %>%
    mutate(sample_id = factor(sample_id, levels = sampleid_levels)) %>%
    ggplot(aes(x = sample_id, y = OTU_NonZeros)) +
    geom_col() +
    theme_classic() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid = element_blank(),
      axis.title.x = element_blank()
    ) +
    ylab("Richness (# of non-zero OTUs)")
}

bar_plot_panel_OTU_richness_bact  <- bar_plot_panel_OTU_richness(bacteria_otu_counts)
bar_plot_panel_OTU_richness_arch  <- bar_plot_panel_OTU_richness(arch_otu_counts)
bar_plot_panel_OTU_richness_fungi <- bar_plot_panel_OTU_richness(fungi_otu_counts)

barplot_richness_bact <- plot_grid(bar_plot_panel_OTU_richness_bact, whole_community_plot_bacteria, ncol = 1, rel_heights = c(1, 3))

ggsave(plot = barplot_richness_bact, filename = "Figures/BarPlot_Richness_Bact.pdf", width = 11, height = 8.5, create.dir = TRUE)

barplot_richness_arch <- plot_grid(bar_plot_panel_OTU_richness_arch, whole_community_plot_arch, ncol = 1, rel_heights = c(1, 3))
ggsave(plot = barplot_richness_arch, filename = "Figures/BarPlot_Richness_Arch.pdf", width = 11, height = 8.5, create.dir = TRUE)

barplot_richness_fungi <- plot_grid(bar_plot_panel_OTU_richness_fungi, whole_community_plot_fungi, ncol = 1, rel_heights = c(1, 3))
ggsave(plot = barplot_richness_fungi, filename = "Figures/BarPlot_Richness_Fungi.pdf", width = 11, height = 8.5, create.dir = TRUE)
```

# 13 Extract and Plot Top Taxa

Sometimes, plotting all the taxas can be overwhelming for data
visualization. We explored the option to get a certain % of top taxa.
Because we want to try out how different choices in % would affect the
plots, we turned that into a function called `getTopTaxaTable`.

Then we also plot all the options.

``` r
getTopTaxaTable <- function(df, df_rel, n, taxonomic_level, taxonomy_table, metadata_table) {
  list_top_otus <- df %>%
    group_by(sample_id) %>%
    slice_max(order_by = count, n = n, with_ties = FALSE) %>%
    pull(otu) %>%
    unique()

  df_rel_clean <- df_rel %>%
    filter(otu %in% list_top_otus, level == taxonomic_level) %>%
    group_by(taxon, sample_id, otu, WellName, Sites, Depth, Years) %>%
    summarize(rel_abund = sum(rel_abund), .groups = "drop") %>%
    mutate(
      taxon = str_replace(taxon, "(.*)_unclassified", "Unclassified *\\1*"),
      taxon = str_replace(taxon, "^(\\S*)$", "*\\1*")
    )

  df_rel_clean_max_by_taxon <- df_rel_clean %>%
    group_by(sample_id, taxon, WellName, Depth, Sites, Years) %>%
    summarize(max = max(rel_abund), .groups = "drop") %>%
    arrange(desc(max))

  list(list_top_otus, df_rel_clean, df_rel_clean_max_by_taxon)
}

class_top5_bact   <- getTopTaxaTable(bacteria_otu_counts, bacteria_otu_rel_abund, 5, "class", bacteria_taxonomy, bacteria_metadata)
class_top10_bact  <- getTopTaxaTable(bacteria_otu_counts, bacteria_otu_rel_abund, 10, "class", bacteria_taxonomy, bacteria_metadata)
class_top20_bact  <- getTopTaxaTable(bacteria_otu_counts, bacteria_otu_rel_abund, 20, "class", bacteria_taxonomy, bacteria_metadata)

class_top5_arch   <- getTopTaxaTable(arch_otu_counts, arch_otu_rel_abund, 5, "class", archaea_taxonomy, archaea_metadata)
class_top10_arch  <- getTopTaxaTable(arch_otu_counts, arch_otu_rel_abund, 10, "class", archaea_taxonomy, archaea_metadata)
class_top20_arch  <- getTopTaxaTable(arch_otu_counts, arch_otu_rel_abund, 20, "class", archaea_taxonomy, archaea_metadata)

class_top5_fungi  <- getTopTaxaTable(fungi_otu_counts, fungi_otu_rel_abund, 5, "class", fungi_taxonomy, fungi_metadata)
class_top10_fungi <- getTopTaxaTable(fungi_otu_counts, fungi_otu_rel_abund, 10, "class", fungi_taxonomy, fungi_metadata)
class_top20_fungi <- getTopTaxaTable(fungi_otu_counts, fungi_otu_rel_abund, 20, "class", fungi_taxonomy, fungi_metadata)

genus_top20_bact  <- getTopTaxaTable(bacteria_otu_counts, bacteria_otu_rel_abund, 20, "genus", bacteria_taxonomy, bacteria_metadata)
genus_top20_arch  <- getTopTaxaTable(arch_otu_counts, arch_otu_rel_abund, 20, "genus", archaea_taxonomy, archaea_metadata)
genus_top20_fungi <- getTopTaxaTable(fungi_otu_counts, fungi_otu_rel_abund, 20, "genus", fungi_taxonomy, fungi_metadata)

# Genus top 5 for the paper:
genus_top5_fungi <- getTopTaxaTable(fungi_otu_counts, fungi_otu_rel_abund, 5, "genus", fungi_taxonomy, fungi_metadata)
genus_top5_bact  <- getTopTaxaTable(bacteria_otu_counts, bacteria_otu_rel_abund, 5, "genus", bacteria_taxonomy, bacteria_metadata)
genus_top5_arch   <- getTopTaxaTable(arch_otu_counts, arch_otu_rel_abund, 5, "genus", archaea_taxonomy, archaea_metadata)

# Count how many unique taxon for each group
length(unique(genus_top5_bact[[2]]$taxon))
```

    ## [1] 66

``` r
length(unique(genus_top5_arch[[2]]$taxon))
```

    ## [1] 14

``` r
length(unique(genus_top5_fungi[[2]]$taxon))
```

    ## [1] 48

``` r
PlottingOTUS <- function(top_phyla_table, percent_threshold, horizontal = FALSE) {
  taxa_df     <- top_phyla_table[[2]]
  thresh_prop <- percent_threshold / 100

  taxa_df <- taxa_df %>%
    mutate(
      taxa_to_plot = ifelse(rel_abund < thresh_prop, NA, taxon),
      sample_id    = factor(sample_id, levels = sampleid_levels),
      WellName     = factor(WellName, levels = well_levels),
      Sites        = factor(Sites, levels = sites_levels),
      Depth        = factor(Depth, levels = depth_levels)
    )

  my_otu_plot <- taxa_df %>%
    arrange(Depth, Years) %>%
    ggplot(aes(x = factor(sample_id), y = rel_abund, fill = taxa_to_plot)) +
    geom_col() +
    scale_fill_manual(
      values = color3,
      na.value = "black",
      labels = function(breaks) {
        breaks[is.na(breaks)] <- paste0("Less than ", percent_threshold, "%")
        breaks
      }
    ) +
    scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
    facet_grid(~ Sites * Years * WellName, scales = "free_x", space = "free") +
    labs(x = NULL, y = "Mean Relative Abundance (%)") +
    theme_classic() +
    theme(
      axis.text.x     = element_text(angle = 90, hjust = 0.5, vjust = 0.5),
      legend.text     = element_markdown(),
      legend.key.size = unit(10, "pt"),
      strip.text.y    = element_text(angle = 0)
    )

  if (isTRUE(horizontal)) {
    out_plot <- my_otu_plot +
      coord_flip() +
      facet_grid(Sites * Years * WellName ~ ., scales = "free_y", space = "free") +
      theme(axis.text.x = element_text(angle = 0))
  } else {
    out_plot <- my_otu_plot
  }

  return(out_plot)
}


# Bacteria (Class, Top 5)
p_class_top5_bact_1 <- PlottingOTUS(class_top5_bact, 1, horizontal = TRUE)
p_class_top5_bact_1
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-1.png)<!-- -->

``` r
ggsave(plot = p_class_top5_bact_1, filename = "Figures/PlottingOTU_class_top5_bact_1percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

p_class_top5_bact_5 <- PlottingOTUS(class_top5_bact, 5, horizontal = TRUE)
p_class_top5_bact_5
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-2.png)<!-- -->

``` r
ggsave(plot = p_class_top5_bact_5, filename = "Figures/PlottingOTU_class_top5_bact_5percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

p_class_top5_bact_10 <- PlottingOTUS(class_top5_bact, 10, horizontal = TRUE)
p_class_top5_bact_10
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-3.png)<!-- -->

``` r
ggsave(plot = p_class_top5_bact_10, filename = "Figures/PlottingOTU_class_top5_bact_10percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

# Archaea (Class, Top 10)
p_class_top10_arch_1 <- PlottingOTUS(class_top10_arch, 1, horizontal = TRUE)
p_class_top10_arch_1
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-4.png)<!-- -->

``` r
ggsave(plot = p_class_top10_arch_1, filename = "Figures/PlottingOTU_class_top10_arch_1percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

p_class_top10_arch_5 <- PlottingOTUS(class_top10_arch, 5, horizontal = TRUE)
p_class_top10_arch_5
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-5.png)<!-- -->

``` r
ggsave(plot = p_class_top10_arch_5, filename = "Figures/PlottingOTU_class_top10_arch_5percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

p_class_top10_arch_20 <- PlottingOTUS(class_top10_arch, 20, horizontal = TRUE)
p_class_top10_arch_20
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-6.png)<!-- -->

``` r
ggsave(plot = p_class_top10_arch_20, filename = "Figures/PlottingOTU_class_top10_arch_20percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

# Fungi (Class, Top 10)
p_class_top10_fungi_5 <- PlottingOTUS(class_top10_fungi, 5, horizontal = TRUE)
p_class_top10_fungi_5
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-7.png)<!-- -->

``` r
ggsave(plot = p_class_top10_fungi_5, filename = "Figures/PlottingOTU_class_top10_fungi_5percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

p_class_top10_fungi_10 <- PlottingOTUS(class_top10_fungi, 10, horizontal = TRUE)
p_class_top10_fungi_10
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-8.png)<!-- -->

``` r
ggsave(plot = p_class_top10_fungi_10, filename = "Figures/PlottingOTU_class_top10_fungi_10percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

# Genus (Top 20 across Kingdoms)
p_genus_top20_bact_5 <- PlottingOTUS(genus_top20_bact, 5, horizontal = TRUE)
p_genus_top20_bact_5
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-9.png)<!-- -->

``` r
ggsave(plot = p_genus_top20_bact_5, filename = "Figures/PlottingOTU_genus_top20_bact_5percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

p_genus_top20_arch_5 <- PlottingOTUS(genus_top20_arch, 5, horizontal = TRUE)
p_genus_top20_arch_5
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-10.png)<!-- -->

``` r
ggsave(plot = p_genus_top20_arch_5, filename = "Figures/PlottingOTU_genus_top20_arch_5percent.pdf", width = 11, height = 8.5, create.dir = TRUE)

p_genus_top20_fungi_5 <- PlottingOTUS(genus_top20_fungi, 5, horizontal = TRUE)
p_genus_top20_fungi_5
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/top-taxa-functions-11.png)<!-- -->

``` r
ggsave(plot = p_genus_top20_fungi_5, filename = "Figures/PlottingOTU_genus_top20_fungi_5percent.pdf", width = 11, height = 8.5, create.dir = TRUE)
```

# 14 Heatmaps: Correlation Between Taxa and Environmental Variables

We collected a number of soil chemistry data. We want to know if the
taxa were correlated with the environmental variables. We created the
function `MakeCorrelationPlot` to do that – but accounted for a few
things. First, we can only make a correlation if there is at least 3
samples in it, and we don’t want to do a correlation if there were no
samples associated with the soil chemistry data on a given day.

The ggplot save heatmap function is distinct from the main
MakeCorrelationPlot function because rendering it (knitting in
Rmarkdown) was giving us issues.

``` r
soil_chemistry_all_samples <- read_excel("Input/Bacteria/soil_chemistry_updated_v2.xlsx", na = "NA") %>%
  mutate(sample_id = as.character(sample_id)) %>%
  group_by(sample_id) %>%
  summarise(across(everything(), ~ first(na.omit(.x))), .groups = "drop")

MakeCorrelationPlot <- function(species_matrix, environmental_matrix, metadata, type, my_title) {
  samples_to_keep <- metadata %>%
    filter(Sites == type) %>%
    pull(sample_id) %>%
    as.character()

  sp_wide <- species_matrix %>%
    mutate(sample_id = as.character(sample_id)) %>%
    filter(sample_id %in% samples_to_keep) %>%
    group_by(sample_id, taxon) %>%
    summarize(total_rel_abund = sum(rel_abund), .groups = "drop") %>%
    pivot_wider(names_from = taxon, values_from = total_rel_abund, values_fill = 0) %>%
    column_to_rownames("sample_id")

  env_wide <- environmental_matrix %>%
    mutate(sample_id = as.character(sample_id)) %>%
    filter(sample_id %in% samples_to_keep) %>%
    column_to_rownames("sample_id") %>%
    mutate(Depth = suppressWarnings(as.numeric(as.character(Depth)))) %>%
    select(where(~ is.numeric(.x) && sum(!is.na(.x)) >= 3 && sd(.x, na.rm = TRUE) > 0))

  common_samples <- intersect(rownames(sp_wide), rownames(env_wide))
  sp_wide  <- sp_wide[common_samples, , drop = FALSE]
  env_wide <- env_wide[common_samples, , drop = FALSE]

  if (nrow(sp_wide) < 3 || ncol(sp_wide) == 0 || ncol(env_wide) == 0) {
    message("Skipping heatmap (fewer than 3 overlapping samples or no valid variables): ", my_title)
    return(invisible(NULL))
  }

  cor_results <- expand_grid(taxon = colnames(sp_wide), envr_var = colnames(env_wide)) %>%
    rowwise() %>%
    mutate(
      test_res = list({
        x <- as.numeric(sp_wide[[taxon]])
        y <- as.numeric(env_wide[[envr_var]])
        valid <- complete.cases(x, y)
        if (sum(valid) >= 3 && sd(x[valid]) > 0 && sd(y[valid]) > 0) {
          ct <- cor.test(x[valid], y[valid])
          tibble(R = unname(ct$estimate), p_value = ct$p.value)
        } else {
          tibble(R = NA_real_, p_value = NA_real_)
        }
      })
    ) %>%
    unnest(test_res) %>%
    ungroup() %>%
    mutate(
      p_value_adjusted = p.adjust(p_value, method = "BH"),
      significant      = ifelse(!is.na(p_value_adjusted) & p_value_adjusted <= 0.05, "*", "")
    )

  data_heatmap <- cor_results %>%
    select(taxon, envr_var, R) %>%
    pivot_wider(names_from = envr_var, values_from = R) %>%
    column_to_rownames("taxon") %>%
    as.matrix()

  data_labels <- cor_results %>%
    select(taxon, envr_var, significant) %>%
    pivot_wider(names_from = envr_var, values_from = significant, values_fill = "") %>%
    column_to_rownames("taxon") %>%
    as.matrix()

  valid_rows <- rowSums(is.finite(data_heatmap)) >= 0
  valid_cols <- colSums(is.finite(data_heatmap)) >= 0

  data_heatmap <- data_heatmap[valid_rows, valid_cols, drop = FALSE]
  data_labels  <- data_labels[valid_rows, valid_cols, drop = FALSE]

  if (nrow(data_heatmap) == 0 || ncol(data_heatmap) == 0) {
    message("Skipping heatmap (no finite correlations): ", my_title)
    return(invisible(NULL))
  }

  # Replace any remaining NA, NaN, or Inf with 0 so dist() and hclust() never fail
  data_heatmap[!is.finite(data_heatmap)] <- 0

  can_cluster_rows <- nrow(data_heatmap) >= 2 && any(apply(data_heatmap, 1, sd) > 0)
  can_cluster_cols <- ncol(data_heatmap) >= 2 && any(apply(data_heatmap, 2, sd) > 0)

  pheatmap(
    data_heatmap,
    display_numbers = data_labels,
    cluster_rows = can_cluster_rows,
    cluster_cols = can_cluster_cols,
    main = my_title
  )
}

save_pheatmap_pdf <- function(pheatmap_obj, filename, width = 12, height = 8) {
  if (!is.null(pheatmap_obj)) {
    ggsave(
      filename = filename,
      plot = pheatmap_obj$gtable,
      width = width,
      height = height,
      create.dir = TRUE
    )
  }
}

# Bacteria
p_corr_bact_active <- MakeCorrelationPlot(
  class_top10_bact[[2]], soil_chemistry_all_samples, bacteria_metadata, "Active",
  "Bacteria & environmental parameters in active landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-1.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_bact_active, "Figures/Heatmap_Corr_Bacteria_Active.pdf", height = 10)

p_corr_bact_closed <- MakeCorrelationPlot(
  class_top10_bact[[2]], soil_chemistry_all_samples, bacteria_metadata, "Closed",
  "Bacteria & environmental parameters in closed landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-2.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_bact_closed, "Figures/Heatmap_Corr_Bacteria_Closed.pdf", height = 10)

# Archaea
p_corr_arch_active <- MakeCorrelationPlot(
  class_top10_arch[[2]], soil_chemistry_all_samples, archaea_metadata, "Active",
  "Archaea & environmental parameters in active landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-3.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_arch_active, "Figures/Heatmap_Corr_Archaea_Active.pdf", height = 10)

p_corr_arch_closed <- MakeCorrelationPlot(
  class_top10_arch[[2]], soil_chemistry_all_samples, archaea_metadata, "Closed",
  "Archaea & environmental parameters in closed landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-4.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_arch_closed, "Figures/Heatmap_Corr_Archaea_Closed.pdf", height = 10)

# Fungi
p_corr_fungi_active <- MakeCorrelationPlot(
  class_top10_fungi[[2]], soil_chemistry_all_samples, fungi_metadata, "Active",
  "Fungi & environmental parameters in active landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-5.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_fungi_active, "Figures/Heatmap_Corr_Fungi_Active.pdf", height = 10)

p_corr_fungi_closed <- MakeCorrelationPlot(
  class_top10_fungi[[2]], soil_chemistry_all_samples, fungi_metadata, "Closed",
  "Fungi & environmental parameters in closed landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-6.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_fungi_closed, "Figures/Heatmap_Corr_Fungi_Closed.pdf", height = 10)

# The same plots but at the GENUS level for the paper:
# Bacteria
p_corr_bact_active_paper <- MakeCorrelationPlot(
  genus_top5_bact[[2]], soil_chemistry_all_samples, bacteria_metadata, "Active",
  "Bact, genus, top 5%,\n & environmental parameters in active landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-7.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_bact_active_paper, "Figures/Heatmap_Corr_Bact_Active_top5_genus.pdf", height = 10)

p_corr_bact_closed_paper <- MakeCorrelationPlot(
  genus_top5_bact[[2]], soil_chemistry_all_samples, bacteria_metadata, "Closed",
  "Bact, genus, top 5%,\n & environmental parameters in active landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-8.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_bact_closed_paper, "Figures/Heatmap_Corr_Bact_Closed_top5_genus.pdf", height = 10)

# Archaea
p_corr_arch_active_paper <- MakeCorrelationPlot(
  genus_top5_arch[[2]], soil_chemistry_all_samples, archaea_metadata, "Active",
  "Archea, genus, top 5%,\n & environmental parameters in active landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-9.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_arch_active_paper, "Figures/Heatmap_Corr_Arch_Active_top5_genus.pdf", height = 10)

p_corr_arch_closed_paper <- MakeCorrelationPlot(
  genus_top5_arch[[2]], soil_chemistry_all_samples, archaea_metadata, "Closed",
  "Archea, genus, top 5%,\n & environmental parameters in closed landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-10.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_arch_closed_paper, "Figures/Heatmap_Corr_Arch_Closed_top5_genus.pdf", height = 10)

# Fungi
p_corr_fungi_active_paper <- MakeCorrelationPlot(
  genus_top5_fungi[[2]], soil_chemistry_all_samples, fungi_metadata, "Active",
  "Fungi, genus, top 5%,\n & environmental parameters in active landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-11.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_fungi_active_paper, "Figures/Heatmap_Corr_Fungi_Active_top5_genus.pdf", height = 10)

p_corr_fungi_closed_paper <- MakeCorrelationPlot(
  genus_top5_fungi[[2]], soil_chemistry_all_samples, fungi_metadata, "Closed",
  "Fungi, genus, top 5%,\n & environmental parameters in closed landfill sites"
)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-12.png)<!-- -->

``` r
save_pheatmap_pdf(p_corr_fungi_closed_paper, "Figures/Heatmap_Corr_Fungi_Closed_top5_genus.pdf", height = 10)

# arrange them in panels:
plot_grid(p_corr_bact_active_paper$gtable, p_corr_bact_closed_paper$gtable,
          p_corr_arch_active_paper$gtable, p_corr_arch_closed_paper$gtable,
          p_corr_fungi_active$gtable, p_corr_fungi_closed_paper$gtable,
          nrow = 3)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/correlation-heatmaps-13.png)<!-- -->

``` r
#ggsave("Figures/Heatmap_Corr_for_Paper_All_Top5_Genus.pdf", width = 10, height = 11)
```

# 15 Venn Diagrams Across Wells

Here, we wanted to know if OTUs overlapped between wells. We selected a
few target wells that were scientifically relevant: GW143, GW144, GW53
and GW54.

``` r
MakeVennPlot <- function(otu_rel_abund_table) {
  wells_target <- c("GW143", "GW144", "GW53", "GW54")

  well_otus <- otu_rel_abund_table %>%
    filter(count > 0, WellName %in% wells_target) %>%
    ungroup() %>%
    distinct(WellName, otu)

  venn_set <- split(well_otus$otu, as.character(well_otus$WellName))

  ggvenn(
    venn_set,
    fill_color = c("#35AABA", "#35BA9E", "#9B35BA", "#BA3583"),
    stroke_size = 0.5,
    set_name_size = 4
  )
}

Plot1 <- MakeVennPlot(bacteria_otu_rel_abund) + ggtitle("Bacteria")
Plot2 <- MakeVennPlot(arch_otu_rel_abund) + ggtitle("Archaea")
Plot3 <- MakeVennPlot(fungi_otu_rel_abund) + ggtitle("Fungi")

ggarrange(Plot1, Plot2, Plot3, nrow = 1, labels = c("G", "H", "I"))
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/venn-diagrams-1.png)<!-- -->

``` r
ggsave("Figures/VennDiagram_All.pdf", width = 11, height = 4, create.dir = TRUE)
```

# 16 Canonical Correspondence Analysis (CCA)

A CCA is a ordination methods that allows us to correlative multiple
environmental data (environmental matrix) with a species (otu) abundance
table.

``` r
MakeCCAPlot <- function(my_matrix, environmental_matrix, my_metadata) {
  matrix_name <- gsub("[^A-Za-z0-9_.-]", "_", deparse1(substitute(my_matrix)))

  sp.matrix <- my_matrix[[2]] %>%
    mutate(sample_id = as.character(sample_id)) %>%
    group_by(sample_id, taxon) %>%
    summarize(total_rel_abund = sum(rel_abund), .groups = "drop") %>%
    pivot_wider(names_from = taxon, values_from = total_rel_abund, values_fill = 0) %>%
    column_to_rownames("sample_id")

  # Identify valid non-leachate sample IDs directly from metadata
  valid_samples <- my_metadata %>%
    mutate(sample_id = as.character(sample_id)) %>%
    filter(!WellName %in% c("Leachate", "lea"), !sample_id %in% c("Leachate", "lea")) %>%
    pull(sample_id) %>%
    unique()

  # Clean environmental matrix and drop metadata columns to avoid .x/.y suffix collisions
  env_clean <- environmental_matrix %>%
    mutate(sample_id = as.character(sample_id)) %>%
    filter(sample_id %in% valid_samples) %>%
    select(-any_of(c("Depth", "Years", "Sites", "WellName", "origin"))) %>%
    group_by(sample_id) %>%
    summarise(across(everything(), ~ first(na.omit(.x))), .groups = "drop") %>%
    column_to_rownames("sample_id") %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(.x))))

  env_clean[is.na(env_clean)] <- 0
  env_clean <- env_clean[, apply(env_clean, 2, sd) > 0, drop = FALSE]

  # Align rows strictly present in both species and environmental matrices
  common_rows <- intersect(rownames(sp.matrix), rownames(env_clean))
  sp.matrix   <- sp.matrix[common_rows, , drop = FALSE]
  env_clean   <- env_clean[common_rows, , drop = FALSE]

  # Remove any taxa columns that are all-zero across the remaining samples
  sp.matrix <- sp.matrix[, colSums(sp.matrix) > 0, drop = FALSE]

  otu.cca <- cca(sp.matrix ~ ., data = env_clean)

  veg_1 <- as.data.frame(otu.cca$CCA$biplot) %>%
    rownames_to_column("env")

  veg_2 <- as.data.frame(otu.cca$CCA$v) %>%
    rownames_to_column("taxon")

  my_plot <- ggplot() +
    geom_point(data = veg_2, aes(x = CCA1, y = CCA2, label = taxon), color = "red") +
    geom_point(data = veg_1, aes(x = CCA1, y = CCA2, label = env), color = "blue") +
    geom_text_repel(data = veg_2, aes(x = CCA1, y = CCA2, label = taxon), nudge_y = -0.05) +
    geom_segment(
      data = veg_1,
      aes(x = 0, y = 0, xend = CCA1, yend = CCA2),
      col = "blue",
      alpha = 0.5,
      arrow = arrow(length = unit(0.25, "cm"))
    ) +
    geom_text_repel(
      data = veg_1,
      aes(x = CCA1, y = CCA2, label = env),
      nudge_y = -0.05,
      color = "blue",
      size = 3
    ) +
    theme_bw() +
    theme(axis.text = element_text(size = 16), axis.title = element_text(size = 18))

  ggsave(
    plot = my_plot,
    filename = paste0("Figures/cca_", matrix_name, ".pdf"),
    width = 11,
    height = 11,
    create.dir = TRUE
  )

  interactive_plot <- ggplotly(my_plot)
  htmlwidgets::saveWidget(interactive_plot, paste0("Figures/cca_", matrix_name, ".html"), selfcontained = TRUE)

  return(my_plot)
}

MakeCCAPlot(class_top10_bact, soil_chemistry_all_samples, bacteria_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-1.png)<!-- -->

``` r
MakeCCAPlot(class_top10_arch, soil_chemistry_all_samples, archaea_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-2.png)<!-- -->

``` r
MakeCCAPlot(class_top20_arch, soil_chemistry_all_samples, archaea_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-3.png)<!-- -->

``` r
MakeCCAPlot(class_top5_fungi, soil_chemistry_all_samples, fungi_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-4.png)<!-- -->

``` r
MakeCCAPlot(class_top10_fungi, soil_chemistry_all_samples, fungi_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-5.png)<!-- -->

``` r
MakeCCAPlot(class_top20_fungi, soil_chemistry_all_samples, fungi_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-6.png)<!-- -->

``` r
MakeCCAPlot(genus_top20_bact, soil_chemistry_all_samples, bacteria_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-7.png)<!-- -->

``` r
MakeCCAPlot(genus_top20_arch, soil_chemistry_all_samples, archaea_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-8.png)<!-- -->

``` r
MakeCCAPlot(genus_top20_fungi, soil_chemistry_all_samples, fungi_metadata)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/cca-analysis-9.png)<!-- -->

# 17 Alpha and Beta Diversity

We will just use the premade alpha and beta diversity functions that can
be run on a phyloseq (aka PS) object. We created a function
`create_phyloseq_object` that takes in a otu table (fungi, bact, arch),
the taxonomy table, and the metadata table to create the PS object. We
now have 3 PS object.

## 17.1 Construct Phyloseq Objects

``` r
create_phyloseq_object <- function(otu_counts, taxo_table, metadata_table) {
  otu_mat <- otu_counts %>%
    pivot_wider(names_from = otu, values_from = count, values_fill = 0) %>%
    column_to_rownames("sample_id") %>%
    t()
  otu_ps <- otu_table(otu_mat, taxa_are_rows = TRUE)

  taxo_mat <- taxo_table %>%
    column_to_rownames("otu") %>%
    rename(
      Domain = kingdom, Phylum = phylum, Class = class,
      Order = order, Family = family, Genus = genus, Species = species
    ) %>%
    as.matrix()
  taxo_ps <- tax_table(taxo_mat)

  metadata_ps <- sample_data(
    metadata_table %>%
      column_to_rownames("sample_id") %>%
      select(-any_of("origin"))
  )

  phyloseq(otu_ps, taxo_ps, metadata_ps)
}

phyloseq_bacteria <- create_phyloseq_object(bacteria_otu_counts, bacteria_taxonomy, bacteria_metadata)
phyloseq_arch     <- create_phyloseq_object(arch_otu_counts, archaea_taxonomy, archaea_metadata)
phyloseq_fungi    <- create_phyloseq_object(fungi_otu_counts, fungi_taxonomy, fungi_metadata)

## Remake the phyloseq object, but name the Sites Closed --> Closed instead
bacteria_metadata <- bacteria_metadata %>% mutate(Sites = ifelse(Sites == "Closed", "Closed", Sites))

archaea_metadata <- archaea_metadata %>% mutate(Sites = ifelse(Sites == "Closed", "Closed", Sites))

fungi_metadata <- fungi_metadata %>% mutate(Sites = ifelse(Sites == "Closed", "Closed", Sites))


phyloseq_bacteria <- create_phyloseq_object(bacteria_otu_counts, bacteria_taxonomy, bacteria_metadata)
phyloseq_arch     <- create_phyloseq_object(arch_otu_counts, archaea_taxonomy, archaea_metadata)
phyloseq_fungi    <- create_phyloseq_object(fungi_otu_counts, fungi_taxonomy, fungi_metadata)
```

### 17.1.1 Bar plot on phyloseq object using MicroViz

``` r
library(microViz)

plot1 <- tax_fix(phyloseq_bacteria) %>% comp_barplot(
    tax_level    = "Phylum",
    n_taxa       = 7,
    merge_other  = TRUE,
    bar_width    = 0.85,
    sample_order = "asis"
  ) +
  coord_flip()


plot2 <- tax_fix(phyloseq_arch) %>% comp_barplot(
    tax_level    = "Phylum",
    n_taxa       = 7,
    merge_other  = TRUE,
    bar_width    = 0.85,
    sample_order = "asis"
  ) +
  coord_flip()

plot3 <- tax_fix(phyloseq_fungi) %>% comp_barplot(
    tax_level    = "Phylum",
    n_taxa       = 7,
    merge_other  = TRUE,
    bar_width    = 0.85,
    sample_order = "asis"
  ) +
  coord_flip()

ggarrange(plot1, plot2, plot3, labels="AUTO", nrow=3)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/microviz-ps-plot-1.png)<!-- -->

``` r
ggsave("Figures/all_abundance_microviz.pdf", width = 7, height = 12)
```

## 17.2 Alpha Diversity

We use the function `plot_richness` from the phyloseq package to do this
directly.

``` r
plot_richness(phyloseq_bacteria, nrow = 3)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-diversity-1.png)<!-- -->

``` r
ggsave("Figures/Diversity_Alpha_plotrichness_Bact.pdf", width = 10, height = 4, create.dir = TRUE)

plot_richness(phyloseq_arch, nrow = 3)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-diversity-2.png)<!-- -->

``` r
ggsave("Figures/Diversity_Alpha_plotrichness_Arch.pdf", width = 10, height = 4, create.dir = TRUE)

plot_richness(phyloseq_fungi, nrow = 3)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-diversity-3.png)<!-- -->

``` r
ggsave("Figures/Diversity_Alpha_plotrichness_Fungi.pdf", width = 10, height = 4, create.dir = TRUE)

PlotAlphaDiv <- function(phyloseq_object_bact, phyloseq_object_arch, phyloseq_object_fungi, group, index) {
  make_panel <- function(ps_obj, title_str, ylab_str) {
    plot_richness(ps_obj, x = group, measures = index, color = "Sites", title = title_str) +
      geom_boxplot(alpha = 0.6) +
      xlab(group) +
      ylab(ylab_str) +
      theme_classic() +
      theme(legend.position = "right", axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12))
  }

  plot1 <- make_panel(phyloseq_object_bact, "Alpha Diversity Measurement Bacteria", "Alpha Diversity Bacteria")
  plot2 <- make_panel(phyloseq_object_arch, "Alpha Diversity Measurement Archaea", "Alpha Diversity Archaea")
  plot3 <- make_panel(phyloseq_object_fungi, "Alpha Diversity Measurement Fungi", "Alpha Diversity Fungi")

  my_plot <- ggarrange(plot1, plot2, plot3, labels = c("A", "B", "C"), common.legend = TRUE)

  ggsave(
    my_plot,
    filename = paste0("Figures/Diversity_Alpha_", index, "_All_", group, ".pdf"),
    width = 11,
    height = 8,
    create.dir = TRUE
  )

  return(my_plot)
}

PlotAlphaDiv(phyloseq_bacteria, phyloseq_arch, phyloseq_fungi, "WellName", "Shannon")
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-diversity-4.png)<!-- -->

``` r
PlotAlphaDiv(phyloseq_bacteria, phyloseq_arch, phyloseq_fungi, "Depth", "Shannon")
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-diversity-5.png)<!-- -->

``` r
PlotAlphaDiv(phyloseq_bacteria, phyloseq_arch, phyloseq_fungi, "WellName", "Chao1")
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-diversity-6.png)<!-- -->

``` r
PlotAlphaDiv(phyloseq_bacteria, phyloseq_arch, phyloseq_fungi, "Depth", "Chao1")
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-diversity-7.png)<!-- -->

## 17.3 Statistical Comparisons Across Groups

We compared the alpha-diversities between the samples to see which ones
were significantly different.

``` r
PlotDiversity_Compare <- function(phyloseq_object, my_group, my_index) {
  div.index <- vegan::diversity(t(as(otu_table(phyloseq_object), "matrix")), index = my_index)

  meta_df <- as(sample_data(phyloseq_object), "data.frame") %>%
    rownames_to_column("sample_id")

  div_df <- data.frame(sample_id = names(div.index), div.index = as.numeric(div.index)) %>%
    left_join(meta_df, by = "sample_id")

  groups_present <- unique(na.omit(as.character(div_df[[my_group]])))
  list_to_compare <- combn(groups_present, 2, simplify = FALSE)

  ggboxplot(
    div_df,
    x = my_group,
    y = "div.index",
    color = my_group,
    add = "jitter"
  ) +
    theme_classic() +
    stat_compare_means(comparisons = list_to_compare, label = "p.signif")
}

Plot1 <- PlotDiversity_Compare(phyloseq_bacteria, "WellName", "shannon") + ggtitle("Bacteria")
Plot2 <- PlotDiversity_Compare(phyloseq_arch, "WellName", "shannon") + ggtitle("Archaea")
Plot3 <- PlotDiversity_Compare(phyloseq_fungi, "WellName", "shannon") + ggtitle("Fungi")

ggarrange(Plot1, Plot2, Plot3, labels = c("A", "B", "C"), common.legend = TRUE)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-comparisons-1.png)<!-- -->

``` r
ggsave("Figures/Diversity_Alpha_Shannon_WellName_all_with_stats.pdf", width = 11, height = 6, create.dir = TRUE)

Plot1 <- PlotDiversity_Compare(phyloseq_bacteria, "Depth", "shannon") + ggtitle("Bacteria")
Plot2 <- PlotDiversity_Compare(phyloseq_arch, "Depth", "shannon") + ggtitle("Archaea")
Plot3 <- PlotDiversity_Compare(phyloseq_fungi, "Depth", "shannon") + ggtitle("Fungi")

ggarrange(Plot1, Plot2, Plot3, labels = c("A", "B", "C"), common.legend = TRUE)
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-comparisons-2.png)<!-- -->

``` r
ggsave("Figures/Diversity_Alpha_Shannon_Depth_all_with_stats.pdf", width = 11, height = 6, create.dir = TRUE)

# Between sites:


Plot1 <- PlotDiversity_Compare(phyloseq_bacteria, "Sites", "shannon") + ggtitle("Bacteria") + theme(axis.text = element_text(size=12),axis.title = element_text(size=14))+
  ylab("Shannon diversity index")
Plot1
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-comparisons-3.png)<!-- -->

``` r
Plot2 <- PlotDiversity_Compare(phyloseq_arch, "Sites", "shannon") + ggtitle("Archaea") + theme(axis.text = element_text(size=12),axis.title = element_text(size=14))+
  ylab("Shannon diversity index")
Plot2
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-comparisons-4.png)<!-- -->

``` r
Plot3 <- PlotDiversity_Compare(phyloseq_fungi, "Sites", "shannon") + ggtitle("Fungi") + theme(axis.text = element_text(size=12), axis.title = element_text(size=14))+
  ylab("Shannon diversity index")
Plot3
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-comparisons-5.png)<!-- -->

``` r
ggarrange(Plot1, Plot2, Plot3, labels = c("A", "B", "C"), common.legend = TRUE, nrow=1)+
  theme(axis.text = element_text(size=12))
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/alpha-comparisons-6.png)<!-- -->

``` r
ggsave("Figures/Diversity_Alpha_Shannon_Sites_all_with_stats.pdf", width = 12, height = 5, create.dir = TRUE)
```

## 17.4 Shannon Diversity index all:

``` r
# Order I want:
site_levels <- c("Control", "Surface", "Active", "Closed", "Leachate")
well_levels <- c("GW143", "GW144", "GW3", "GW4")



PlotShannonDiv <- function(ps.object){
  
  taxa.shannon <- vegan::diversity(t(as(otu_table(ps.object), "matrix")), 
                                                   index = "shannon")
  
  shannon_df <- data.frame(
  SampleID = names(taxa.shannon),
  Shannon  = as.numeric(taxa.shannon),
  row.names = NULL
) %>%
  left_join(
    as(sample_data(ps.object), "data.frame") %>%
      rownames_to_column("SampleID"),
    by = "SampleID"
  ) %>%
  mutate(
    Sites_clean = str_to_title(trimws(as.character(Sites))),
    Sites_ord   = factor(Sites_clean, levels = site_levels),
    Well_ord    = factor(trimws(as.character(WellName)), levels = well_levels)
  ) %>%
  arrange(Sites_ord, Well_ord, SampleID) %>%
  mutate(
    SampleID = factor(SampleID, levels = rev(unique(SampleID)))
  )

my_plot <- ggplot(shannon_df, aes(x=Shannon, y=SampleID, col=WellName))+
  geom_point()+
  theme_cowplot()+
      scale_color_manual(values = c(
       "Control" = "red", "Leachate" = "violet", Surface = "hotpink2",
       "GW143"="orange",
       "GW144"="darkgreen",
       "GW53"="skyblue2",
       "GW54"="blue"
    )) 

return(my_plot)
}


Plot1 <- PlotShannonDiv(ps.object = phyloseq_bacteria)
Plot2 <- PlotShannonDiv(ps.object = phyloseq_arch)
Plot3 <- PlotShannonDiv(ps.object = phyloseq_fungi)


ggarrange(Plot1, Plot2, Plot3, labels = c("A", "B", "C"), common.legend = TRUE, nrow=1, legend="right")+
  theme(axis.text = element_text(size=12))
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/shannon-diversity-full-1.png)<!-- -->

``` r
ggsave("Figures/Diversity_shannon_all.pdf", width = 11, height = 6, create.dir = TRUE)
```

## 17.5 Beta Diversity (Bray-Curtis NMDS)

We did a similar function for the meta diversities.

``` r
MakeOrdinationPlotsNMDS <- function(phyloseq_object) {
  ps_name <- gsub("[^A-Za-z0-9_.-]", "_", deparse1(substitute(phyloseq_object)))
  otu_mat <- t(as(otu_table(phyloseq_object), "matrix"))

  BC.nmds <- vegan::metaMDS(otu_mat, distance = "bray", k = 2, trymax = 1000, trace = 0)

  BC.nmds.point <- as.data.frame(BC.nmds$points) %>%
    rownames_to_column("sample")

  metadata.df <- as(sample_data(phyloseq_object), "data.frame") %>%
    rownames_to_column("sample")

  BC.nmds.point <- left_join(BC.nmds.point, metadata.df, by = "sample")
  
  # The colors will be WellNames instead
  p_nmds <- ggplot(BC.nmds.point, aes(x = MDS1, 
                                      y = MDS2, 
                                      col = WellName, 
                                      shape = Sites)) +
    geom_point(size = 5) +
    ggtitle("Bray-Curtis NMDS") +
    scale_shape_manual(values = c(
      "Active" = 19, "Closed" = 1, "Surface" = 24, "Leachate" = 15, "Control" = 7
    )) +
    stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, fill=NA) +
    scale_color_manual(values = c(
       "Control" = "red", "Leachate" = "violet", Surface = "hotpink2",
       "GW143"="orange",
       "GW144"="darkgreen",
       "GW53"="skyblue2",
       "GW54"="blue"
    )) +
    theme_classic()+
    ggtitle("")
  
  #p_nmds

  ggsave(plot = p_nmds,
         filename = paste0("Figures/NMDS_plot_", ps_name, ".pdf"), 
        width = 8, 
        height = 5, 
        create.dir = TRUE)

  otu_bray <- vegdist(otu_mat, method = "bray")
  ord <- cmdscale(otu_bray, k = nrow(otu_mat) - 1, eig = TRUE, add = TRUE)

  pdf(paste0("Figures/NMDS_plot_", ps_name, "_option2.pdf"), width = 8, height = 5)
  gg_ordiplot(ord, groups = metadata.df$Depth)
  dev.off()

  return(p_nmds)
}

plot1 <- MakeOrdinationPlotsNMDS(phyloseq_bacteria)
plot2 <- MakeOrdinationPlotsNMDS(phyloseq_arch)
plot3 <- MakeOrdinationPlotsNMDS(phyloseq_fungi)

ggarrange(plot1, plot2, plot3, labels=c("D","E","F"), 
          nrow=1, 
          common.legend = TRUE, legend = "right")
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/beta-diversity-nmds-1.png)<!-- -->

``` r
ggsave("Figures/NMDS_all.pdf", width = 11, height = 4, create.dir = TRUE)
```

# 18 Soil Biogeochemistry Plots

This is simply summarizing the soil chemistry data for all the samples
to get an overview.

``` r
soil_chemistry_all_samples %>%
  left_join(bacteria_metadata %>% mutate(sample_id = as.character(sample_id)), by = "sample_id") %>%
  pivot_longer(cols = `NO3-`:Temperature, names_to = "variable", values_to = "value") %>%
  mutate(Sites = ifelse(is.na(Sites), "Control", as.character(Sites))) %>%
  filter(variable %in% c("pH", "Temperature", "OM", "NO3-", "NO2-", "SO42-")) %>%
  ggplot(aes(x = Sites, y = value)) +
  geom_boxplot() +
  geom_jitter(width = 0.15) +
  facet_grid(variable ~ ., scales = "free") +
  theme_classic()
```

![](microbiome_analysis_of_a_landfill_files/figure-gfm/soil-biogeochem-1.png)<!-- -->

``` r
ggsave("Figures/some_biogeochem_data.pdf", width = 11, height = 11, create.dir = TRUE)
```

# 19 Session info

``` r
sessionInfo()
```

    ## R version 4.6.0 (2026-04-24)
    ## Platform: aarch64-apple-darwin23
    ## Running under: macOS Tahoe 26.7.3
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/Chicago
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices datasets  utils     methods   base     
    ## 
    ## other attached packages:
    ##  [1] microViz_0.13.2    igraph_2.3.4       phyloseq_1.56.0    ggvenn_0.1.19     
    ##  [5] ggpubr_1.0.0       ggordiplots_0.4.3  glue_1.8.1         ggrepel_0.9.8     
    ##  [9] vegan_2.7-8        permute_0.10-1     pheatmap_1.0.13    colorspace_2.1-4  
    ## [13] plotly_4.12.1      cowplot_1.2.0      RColorBrewer_1.1-3 ggtext_0.2.0      
    ## [17] readxl_1.6.0       lubridate_1.9.5    forcats_1.0.1      stringr_1.6.0     
    ## [21] dplyr_1.2.1        purrr_1.2.2        readr_2.2.0        tidyr_1.3.2       
    ## [25] tibble_3.3.1       ggplot2_4.0.5      tidyverse_2.0.0   
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gridExtra_2.3.1     rlang_1.3.0         magrittr_2.0.5     
    ##  [4] ade4_1.7-24         otel_0.3.0          compiler_4.6.0     
    ##  [7] mgcv_1.9-5          systemfonts_1.3.3   vctrs_0.7.3        
    ## [10] reshape2_1.4.5      pkgconfig_2.0.3     crayon_1.5.3       
    ## [13] fastmap_1.2.0       backports_1.5.1     XVector_0.52.0     
    ## [16] labeling_0.4.3      promises_1.5.0      rmarkdown_2.32     
    ## [19] markdown_2.1        tzdb_0.5.0          ragg_1.5.2         
    ## [22] xfun_0.63           litedown_1.0        jsonlite_2.0.0     
    ## [25] biomformat_1.40.0   later_1.4.8         broom_1.0.13       
    ## [28] parallel_4.6.0      cluster_2.1.8.3     R6_2.6.1           
    ## [31] stringi_1.8.9       car_3.1-5           cellranger_1.1.0   
    ## [34] Rcpp_1.1.2          Seqinfo_1.2.0       iterators_1.0.14   
    ## [37] knitr_1.52          IRanges_2.46.0      Matrix_1.7-6       
    ## [40] splines_4.6.0       timechange_0.4.0    tidyselect_1.2.1   
    ## [43] rstudioapi_0.19.0   abind_1.4-8         yaml_2.3.12        
    ## [46] websocket_1.4.4     codetools_0.2-20    processx_3.10.0    
    ## [49] lattice_0.23-1      plyr_1.8.9          Biobase_2.72.0     
    ## [52] withr_3.0.3         S7_1.0.0            Rtsne_0.17         
    ## [55] evaluate_1.0.5      survival_3.8-12     xml2_1.6.0         
    ## [58] Biostrings_2.80.2   pillar_1.11.1       BiocManager_1.30.27
    ## [61] carData_3.0-6       renv_1.3.1          foreach_1.5.2      
    ## [64] stats4_4.6.0        generics_0.1.4      chromote_0.5.1     
    ## [67] microbiome_1.34.0   hms_1.1.4           S4Vectors_0.50.3   
    ## [70] scales_1.4.0        webshot2_0.1.2      tools_4.6.0        
    ## [73] data.table_1.18.6.1 webshot_0.5.5       ggsignif_0.6.4     
    ## [76] grid_4.6.0          ape_5.8-1           crosstalk_1.2.2    
    ## [79] nlme_3.1-172        Formula_1.2-6       cli_3.6.6          
    ## [82] textshaping_1.0.5   viridisLite_0.4.3   gtable_0.3.6       
    ## [85] rstatix_1.1.0       digest_0.6.39       BiocGenerics_0.58.1
    ## [88] htmlwidgets_1.6.4   farver_2.1.2        multtest_2.68.0    
    ## [91] htmltools_0.5.9     lifecycle_1.0.5     httr_1.4.9         
    ## [94] gridtext_0.1.6      MASS_7.3-66
