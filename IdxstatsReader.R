library(ggplot2)
library(dplyr)
library(stringr)


# ---- User-defined directory path ----
dir_path <- "C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/idxstats"

# ---- List all idxstats files in the directory ----
idx_files <- list.files(path = dir_path, 
                        pattern = "^[A-Za-z]*(2|3|4|5|6|7|8|9|10)_markdup\\.bamidxstats\\.txt$", 
                        full.names = TRUE)

# ---- Initialize an empty list to store dataframes ----
idxstats_list <- list()

# ---- Loop to read each file and store in the list ----
for (file in idx_files) {
  
  # Extract just the filename
  filename <- basename(file)
  
  # Extract sample ID (e.g., A1, E2)
  sample_id <- sub("_.*", "", filename)
  
  # Read the idxstats file
  df <- read.table(file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  
  # Assign column names
  colnames(df) <- c("Chromosome", "Length", "Mapped", "Unmapped")
  
  # Store in the list using the sample ID as the name
  idxstats_list[[sample_id]] <- df
}


# Define chromosomes of interest
target_chroms <- c(paste0("chr", 1:22), "chrX", "chrY", "NC_001526.4")

# Initialize an empty list to hold filtered data
plot_data_list <- list()

# Loop through all samples in idxstats_list
for (sample_id in names(idxstats_list)) {
  
  df <- idxstats_list[[sample_id]]
  
  # Filter for chromosomes of interest
  df_filtered <- df[df$Chromosome %in% target_chroms, ]
  df_filtered$coverage <- df_filtered$Mapped / df_filtered$Length
  # Ensure consistent chromosome order
  df_filtered$Chromosome <- factor(df_filtered$Chromosome, levels = target_chroms)
  
  # Add sample ID to the dataframe
  df_filtered$Sample <- sample_id
  
  # Add to the list
  plot_data_list[[sample_id]] <- df_filtered
}

# Combine all filtered data into one dataframe
combined_df <- do.call(rbind, plot_data_list)

# Plot: Mapped reads per chromosome with one line per sample
ggplot(combined_df, aes(x = Chromosome, y = Mapped, group = Sample, color = Sample)) +
  geom_line() +
  geom_point(size = 1) +
  theme_minimal() +
  labs(title = "Mapped Reads per Chromosome for All Samples",
       x = "Chromosome",
       y = "Mapped Reads") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggplot(combined_df, aes(x = Chromosome, y = coverage, group = Sample, color = Sample)) +
  geom_line() +
  geom_point(size = 1) +
  theme_minimal() +
  labs(title = "Mapped Reads per Chromosome for All Samples",
       x = "Chromosome",
       y = "Mapped Reads") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

############log normalised############
ggplot(combined_df, aes(x = Chromosome, y = log10(coverage), group = Sample, color = Sample)) +
  geom_line() +
  geom_point(size = 1) +
  theme_minimal() +
  labs(title = "log 10 Mapped Reads per Chromosome for All Samples",
       x = "Chromosome",
       y = "Mapped Reads") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))














#####################BELOW COVERAGE CALCULATIONS DONT WORK#################

# Remove 'chr' prefix for comparison (if needed)
combined_df$Chromosome_clean <- gsub("^chr", "", combined_df$Chromosome)

# Filter for human autosomes (chr1–chr22 only)
autosome_df <- combined_df %>%
  filter(Chromosome_clean %in% as.character(1:22))

# Calculate average human coverage per sample (autosomes only)
human_avg_cov <- autosome_df %>%
  group_by(Sample) %>%
  summarise(human_avg_cov = mean(coverage, na.rm = TRUE))

# Extract HPV16 coverage per sample
hpv_cov <- combined_df %>%
  filter(Chromosome == "NC_001526.4") %>%
  select(Sample, hpv_cov = coverage)

# Merge and calculate HPV ploidy
hpv_ploidy_df <- left_join(human_avg_cov, hpv_cov, by = "Sample") %>%
  mutate(hpv_ploidy = (hpv_cov / human_avg_cov) * 2)

# Display the result
print(hpv_ploidy_df)





######average coverage PER BASE##############
# For human autosomes
human_autosomes <- combined_df %>% 
  filter(Chromosome %in% paste0("chr", 1:22))

human_avg_cov <- mean(human_autosomes$Mapped / human_autosomes$Length)

# For HPV genome
hpv_row <- combined_df %>% filter(Chromosome == "NC_001526.4")

hpv_cov <- hpv_row$Mapped / hpv_row$Length

# Calculate ploidy
hpv_ploidy <- (hpv_cov / human_avg_cov) * 2

print(hpv_ploidy)
