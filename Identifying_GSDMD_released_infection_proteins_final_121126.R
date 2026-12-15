#.R file to identify GSDMD-NT released proteins.

#reading the raw data file provided by mass spec core facility:
library(readxl)
library(dplyr)
raw_dat_TMT <- read_excel("TMT_quantifications_proteins.xlsx")
raw_dat_TMT_df <- data.frame(raw_dat_TMT)

#retaining proteins with labelling significance >15 and have 2 peptides:
dat_TMT_df <- raw_dat_TMT_df %>% filter(Significance > 15, X.Peptides >= 2)
#replace all 0 with 1 to avoid division by 0:
dat_TMT_df[dat_TMT_df == 0] <- 1

#Retaining only human proteins from the accession:
dat_TMT_df <- dat_TMT_df %>% filter(grepl("_HUMAN", dat_TMT_df$Accession))

#editing the accession to make it row names:
rownames(dat_TMT_df) <- dat_TMT_df$Accession
dat_TMT_df$Symbols <- gsub("\\|.*", "", row.names(dat_TMT_df))
row.names(dat_TMT_df) <- dat_TMT_df$Symbols

#output: List of 1237 UniProt IDs that are human and have significance above 15 and at least 2 peptides.






#Filtering proteins using mean protein intensity for each condition

#filtering proteins using the following two criteria:
#infected WT protein intensity > uninfected WT protein intensity & infected WT protein intensity > infected GSDMD KO protein intensity
dat_TMT_df_filtered <- dat_TMT_df %>% 
  filter(Ect1.wt.infected.Intensity > Ect1.wt.uninfected.Intensity & 
           Ect1.wt.infected.Intensity > Ect1.GSDMD.KO.infected.Intensity)





#Performing two-way ANOVA analysis to compare protein intensities of the 149 filtered proteins across all four conditions:
library(dplyr)
library(tidyr)
library(broom)
library(purrr)

# Define columns for each group
WT_uninf <- 5:7  
WT_inf <- 8:10 
GSDMDKO_uninf <- 11:13
GSDMDKO_inf <- 14:16

# Combine all group columns
all_group_cols <- c(WT_uninf, WT_inf, GSDMDKO_uninf, GSDMDKO_inf)

# Define group names
group_names <- rep(c("WT_uninf", "WT_inf", "GSDMDKO_uninf", "GSDMDKO_inf"), each = 3)

# Extract cell types and conditions from group names
cell_types <- rep(c("WT", "WT", "GSDMDKO", "GSDMDKO"), each = 3)
conditions <- rep(c("uninfected", "infected", "uninfected", "infected"), each = 3)

# Reshape data to long format
dat_long <- dat_TMT_df_filtered %>%
  pivot_longer(cols = all_group_cols, names_to = "Group_Replicate", values_to = "Intensity") %>%
  mutate(
    cell_type = rep(cell_types, times = nrow(dat_TMT_df_filtered)),
    condition = rep(conditions, times = nrow(dat_TMT_df_filtered)),
    Symbols = rep(dat_TMT_df_filtered$Symbol, each = length(all_group_cols))
  )


# Perform two-way ANOVA for each protein ID

perform_two_way_anova <- function(id_data) {
  aov_result <- aov(Intensity ~ cell_type * condition, data = id_data)
  tidy(aov_result)}

# Apply two-way ANOVA to each protein ID and extract results
anova_results <- dat_long %>%
  group_by(Symbols) %>%
  nest() %>%
  mutate(anova_summary = map(data, perform_two_way_anova)) %>%
  select(Symbols, anova_summary) %>%
  unnest(anova_summary)

#outputfile: containing the two-way ANOVA results for each protein ID across all four conditions.
print(anova_results)









#Performing Fisher's LSD post hoc testing:

library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(emmeans)


# Perform Fisher's LSD post hoc test for each protein ID
fisher_lsd_posthoc <- function(id_data) {
  model <- aov(Intensity ~ cell_type * condition, data = id_data)
  
  pairs <- emmeans(
    model,
    ~ cell_type * condition
  ) %>%
    pairs(adjust = "none") %>%   # Uncorrected Fisher's LSD
    summary() %>%
    as.data.frame()
  
  pairs
}

fisher_lsd_results_2way <- dat_long %>%
  group_by(Symbols) %>%
  nest() %>%
  mutate(
    fisher_lsd_summary = map(data, fisher_lsd_posthoc)
  ) %>%
  select(Symbols, fisher_lsd_summary) %>%
  unnest(fisher_lsd_summary)



#filtering proteins that show pyroptosis and infection conditions <0.05.
SS_res_2way <- fisher_lsd_results_2way %>%
  filter(
    contrast %in% c(
      "GSDMDKO infected - WT infected",
      "WT infected - WT uninfected"
    ),
    p.value < 0.05
  ) %>%
  group_by(Symbols) %>%
  filter(n_distinct(contrast) == 2) %>%  # Must have both contrasts
  ungroup() %>%
  arrange(Symbols, p.value)

#output: "SS_res_2way" contains the list of 21 Uniprot IDs that are significantly different in both contrasts and are termed as proteins released via GSDMD pores upon T. vaginalis infection. 



