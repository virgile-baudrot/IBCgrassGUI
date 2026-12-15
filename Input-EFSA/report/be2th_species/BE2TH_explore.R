# Figures 4.1 to 4.3 of the report: species of the BE2TH pools (co-occurrence between biomes, traits, species and PFTs).
# Run from the repository root: Rscript Input-EFSA/report/be2th_species/BE2TH_explore.R

library(tidyverse)
library(reshape2)

df_BE2TH <- read_csv("Input-EFSA/data/BE2TH_cleaned.csv", show_col_types = FALSE)

# figures for the report (A4 text width ~16 cm)
PATH_FIG <- "Output-EFSA/report/be2th_species/0_figures/"
dir.create(PATH_FIG, recursive = TRUE, showWarnings = FALSE)

biome_cols <- c("ALP_I1", "ATL_I1", "BLS_I1", "BOR_I1",
                "CON_I1", "MAC_I1", "MED_I1", "PAN_I1", "STE_I1")

# presence (1) or absence (0) of each species in each biome
df_biomes <- df_BE2TH %>%
  select(all_of(biome_cols)) %>%
  mutate(across(everything(), as.numeric))


###### Figure 4.1: co-occurrence of the species between biomes
co_long <- melt(crossprod(as.matrix(df_biomes)))

ggplot(co_long, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = value), size = 3) +
  scale_fill_gradient(low = "white", high = "#805ad5",
                      name = "Number of\n Species") +
  labs(title = "Co-occurrence of Species",
       x = "Biomes",
       y = "Biomes") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(hjust = 0.5))
ggsave(paste0(PATH_FIG, "Figure_4.1_cooccurrence.png"), width = 16, height = 12, units = "cm", dpi = 300, bg = "white")


###### Figure 4.2: correlation between biomes
cor_long <- melt(cor(df_biomes, use = "pairwise.complete.obs"))

ggplot(cor_long, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(value, 2)), size = 3) +
  scale_fill_gradient2(low = "#67a9cf", mid = "white", high = "#ef8a62",
                       midpoint = 0, limit = c(-1, 1), name = "Correlation") +
  labs(title = "Correlation between biomes",
       x = "Biomes",
       y = "Biomes") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(hjust = 0.5))
ggsave(paste0(PATH_FIG, "Figure_4.2_correlation.png"), width = 16, height = 12, units = "cm", dpi = 300, bg = "white")


###### Figure 4.3: number of species and of PFTs per biome
# only the traits passed to the model (Category and Palat are not used in the simulations);
# a PFT is a unique combination of these traits
pft_cols <- c("LMR", "MaxMass..mg.", "mSeed..mg.", "Dist..m.",
              "Gmax", "Memo..weeks.", "SLA.comb.", "Clonal",
              "meanSpacerLength..cm.", "sdSpacerLength..cm.", "Resshare", "MaxAge")

bar_data <- df_BE2TH %>%
  unite("PFT_ID", all_of(pft_cols), sep = "_", remove = FALSE) %>%
  select(PFT_ID, all_of(biome_cols)) %>%
  pivot_longer(cols = all_of(biome_cols), names_to = "Biome", values_to = "Presence") %>%
  filter(Presence == 1) %>%
  group_by(Biome) %>%
  summarise(
    Number_species = n(),
    Number_PFT = n_distinct(PFT_ID)
  ) %>%
  mutate(Biome = str_remove(Biome, "_I1")) %>%
  pivot_longer(cols = c("Number_species", "Number_PFT"),
               names_to = "Number", values_to = "Count")

ggplot(bar_data, aes(x = Biome, y = Count, fill = Number)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("Number_PFT" = "#d9d9d9", "Number_species" = "#969696")) +
  labs(x = "Biomes",
       y = "Number of Species or PFT") +
  theme_minimal() +
  theme(panel.grid.major.x = element_blank())
ggsave(paste0(PATH_FIG, "Figure_4.3_species_vs_PFT.png"), width = 16, height = 9, units = "cm", dpi = 300, bg = "white")
