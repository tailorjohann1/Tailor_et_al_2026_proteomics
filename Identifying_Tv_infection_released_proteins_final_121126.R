#.R file to identify Tv infection released proteins.

#reading the raw data file provided by mass spec core facility:
#Identifying proteins released upon infection regardless of the damage mechanisms:
library(readxl)
library(dplyr)
raw_dat_TMT <- read_excel("TMT_quantifications_proteins.xlsx")
raw_dat_TMT_df <- data.frame(raw_dat_TMT)

#filtering protein with only significance above 15 and two #peptides
dat_TMT_df <- raw_dat_TMT_df %>% filter(Significance > 15, X.Peptides >= 2)
#replace all 0 with 1 to avoid division by 0::
dat_TMT_df[dat_TMT_df == 0] <- 1

#filtering only for human from the accession::
dat_TMT_df <- dat_TMT_df %>% filter(grepl("_HUMAN", dat_TMT_df$Accession))

#editing the accession to make it row names:
rownames(dat_TMT_df) <- dat_TMT_df$Accession
dat_TMT_df$Symbols <- gsub("\\|.*", "", row.names(dat_TMT_df))
row.names(dat_TMT_df) <- dat_TMT_df$Symbols

#output: List of 1237 UniProt IDs that are human and have significance above 15 and at least 2 peptides.






#filtering proteins using one paramter: infected WT protein intensity > uninfected WT protein intensity
dat_TMT_df_filtered <- dat_TMT_df %>% 
  filter(Ect1.wt.infected.Intensity > Ect1.wt.uninfected.Intensity)

#output: list of 345 UniProt IDs that are released upon infection by Ect1 cells regardless of the damage mechanisms.






## Performing T-test to compare protein intensities between infected and uninfected conditions:
# Define the column indices for the two groups
group1_cols <- 5:7  
group2_cols <- 8:10  

# Perform t-tests between groups of columns and extract p-values
t_test_results <- apply(dat_TMT_df_filtered[, c(group1_cols, group2_cols)], 1, function(row) {
  group1 <- as.numeric(row[1:length(group1_cols)])
  group2 <- as.numeric(row[(length(group1_cols) + 1):(length(group1_cols) + length(group2_cols))])
  # Perform t-test and return p-value
  t_test <- t.test(group1, group2)
  return(t_test$p.value)
})

#Add p-values to the original data frame
dat_TMT_df_filtered$p_value_ttest <- t_test_results

#Filtering for significant proteins based on p-value threshold (p < 0.05):
significant_proteins <- dat_TMT_df_filtered %>% 
  filter(p_value_ttest < 0.05)

#output: "significant_proteins" contains the list of 192 proteins that are strong candidates for being released upon infection by Ect1 cells regardless of the damage mechanisms, based on statistical significance.



