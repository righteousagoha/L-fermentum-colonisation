# 05_supplementary_analyses.R
# Lactobacillus trajectory, genera tracking, post-hoc analyses
# Study: Rapid human gut colonisation by a multi-strain L. fermentum complex

library(MicrobiotaProcess)
library(tidyverse)
library(ggplot2)
library(ggpubr)

setwd("C:/Users/Admin/OneDrive/Desktop/Bioinformatics/Bless2")

# --- 1. Load data ---

Righteous_mpse <- readRDS("Righteous_mpse.rds")
dat <- Righteous_mpse %>% as_tibble()

# --- 2. Lactobacillus relative abundance per type ---

lacto_by_type <- dat %>%
  group_by(Sample, Type) %>%
  mutate(rel = Abundance / sum(Abundance) * 100) %>%
  ungroup() %>%
  filter(grepl("Lactobacillus", Genus)) %>%
  group_by(Sample, Type) %>%
  summarise(Lacto_pct = sum(rel), .groups = "drop")

lacto_by_type %>%
  group_by(Type) %>%
  summarise(
    n = n(),
    mean_pct = round(mean(Lacto_pct), 2),
    sd_pct = round(sd(Lacto_pct), 2),
    min_pct = round(min(Lacto_pct), 2),
    max_pct = round(max(Lacto_pct), 2)
  )

# --- 3. Lactobacillus trajectory per host per timepoint ---

lacto_all <- dat %>%
  group_by(Sample, Type, TimepointHuman, TimepointAnimal) %>%
  mutate(rel = Abundance / sum(Abundance) * 100) %>%
  ungroup() %>%
  filter(grepl("Lactobacillus", Genus)) %>%
  group_by(Sample, Type, TimepointHuman, TimepointAnimal) %>%
  summarise(Lacto_pct = sum(rel), .groups = "drop")

lacto_human <- lacto_all %>%
  filter(Type == "Human gut") %>%
  mutate(Timepoint = factor(TimepointHuman, 
                             levels = c("Day 0", "Day 3", "Day 7", "Day 14")),
         Host = "Human")

lacto_animal <- lacto_all %>%
  filter(Type == "Animal gut") %>%
  mutate(Timepoint = factor(TimepointAnimal,
                             levels = c("Day 0", "Day 3", "Day 7", "Day 14")),
         Host = "Animal")

lacto_combined <- bind_rows(
  lacto_human %>% select(Sample, Host, Timepoint, Lacto_pct),
  lacto_animal %>% select(Sample, Host, Timepoint, Lacto_pct)
)
lacto_combined$Host <- factor(lacto_combined$Host, levels = c("Animal", "Human"))

lacto_summary <- lacto_combined %>%
  group_by(Host, Timepoint) %>%
  summarise(
    mean_pct = round(mean(Lacto_pct), 2),
    sd_pct = round(sd(Lacto_pct), 2),
    se_pct = round(sd(Lacto_pct) / sqrt(n()), 2),
    .groups = "drop"
  )
print(lacto_summary)

# --- 4. Lactobacillus trajectory figure ---

comparisons <- list(c("Day 0", "Day 3"), c("Day 0", "Day 7"), c("Day 0", "Day 14"))

png("Figure_Lactobacillus_Trajectory.png", width = 12, height = 6, units = "in", res = 600)
print(
  ggplot(lacto_combined, aes(x = Timepoint, y = Lacto_pct)) +
    geom_line(aes(group = Sample), color = "grey70", linewidth = 0.4, alpha = 0.6) +
    geom_point(aes(group = Sample), color = "grey70", size = 1.5, alpha = 0.6) +
    stat_summary(fun = mean, geom = "line", aes(group = 1), 
                 color = "#0e5f82", linewidth = 1.2) +
    stat_summary(fun = mean, geom = "point", color = "#0e5f82", size = 3.5) +
    stat_summary(fun.data = mean_se, geom = "errorbar", 
                 color = "#0e5f82", width = 0.15, linewidth = 0.6) +
    stat_compare_means(comparisons = comparisons, method = "wilcox.test",
                       label = "p.signif", size = 4.5, tip.length = 0.01,
                       step.increase = 0.12, bracket.size = 0.4) +
    facet_wrap(~Host, scales = "free_y") +
    labs(x = "", y = expression(italic("Lactobacillus") ~ "relative abundance (%)")) +
    theme_classic() +
    theme(
      axis.title.y = element_text(size = 14, face = "bold", color = "black"),
      axis.text = element_text(size = 12, face = "bold", color = "black"),
      strip.text = element_text(size = 14, face = "bold", color = "black"),
      strip.background = element_rect(fill = "grey95", color = "black"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      panel.spacing = unit(1.5, "lines")
    )
)
dev.off()

# --- 5. Top 10 declining genera (human gut, Day 0 to Day 14) ---

declining_genera <- dat %>%
  filter(Type == "Human gut") %>%
  group_by(Sample, TimepointHuman, Genus) %>%
  summarise(count = sum(Abundance), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(rel = count / sum(count) * 100) %>%
  ungroup() %>%
  group_by(Genus, TimepointHuman) %>%
  summarise(mean_pct = round(mean(rel), 2), .groups = "drop") %>%
  pivot_wider(names_from = TimepointHuman, values_from = mean_pct) %>%
  mutate(Change = `Day 14` - `Day 0`) %>%
  arrange(Change)

cat("Top 10 declining genera (human gut):\n")
print(head(declining_genera, 10))

cat("\nTop 10 increasing genera (human gut):\n")
print(tail(declining_genera %>% arrange(Change), 10) %>% arrange(desc(Change)))

# --- 6. Top 10 genera trajectory (human) ---

top10_genera <- dat %>%
  filter(Type == "Human gut") %>%
  group_by(Genus) %>%
  summarise(mean_rel = mean(Abundance)) %>%
  arrange(desc(mean_rel)) %>%
  slice_head(n = 10) %>%
  pull(Genus)

top10_human <- dat %>%
  filter(Type == "Human gut", Genus %in% top10_genera) %>%
  group_by(Sample, TimepointHuman, Genus) %>%
  summarise(count = sum(Abundance), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(rel = count / sum(count) * 100) %>%
  ungroup() %>%
  mutate(
    Genus_clean = gsub("g__", "", Genus),
    Timepoint = factor(TimepointHuman, levels = c("Day 0", "Day 3", "Day 7", "Day 14"))
  ) %>%
  group_by(Genus_clean, Timepoint) %>%
  summarise(mean_rel = mean(rel), se_rel = sd(rel) / sqrt(n()), .groups = "drop")

png("Figure_Top10_Genera_Trajectory_Human.png", width = 14, height = 8, units = "in", res = 600)
print(
  ggplot(top10_human, aes(x = Timepoint, y = mean_rel, color = Genus_clean, group = Genus_clean)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2.5) +
    geom_errorbar(aes(ymin = mean_rel - se_rel, ymax = mean_rel + se_rel),
                  width = 0.15, linewidth = 0.4) +
    labs(x = "", y = "Mean relative abundance (%)", color = "") +
    theme_classic() +
    theme(
      axis.title.y = element_text(size = 14, face = "bold", color = "black"),
      axis.text = element_text(size = 12, face = "bold", color = "black"),
      legend.text = element_text(size = 10, face = "italic", color = "black"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5)
    )
)
dev.off()

sessionInfo()
