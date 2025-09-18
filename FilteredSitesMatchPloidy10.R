# Load libraries
library(Gviz)
library(VariantAnnotation)
library(rtracklayer)
library(Rsamtools)
library(data.table)
library(tidyverse)
library(dplyr)
library(TDAmapper)
#################INSTRUCTIONS###################
#1. Select the correct inputs (or make your own)
#2. change directory routes to the files for each of your required sample annotated vcfs
#3. select the collectly appropriate dataframe.list

######################write file sample IDs into this variable SELECT FOR PATIENT####################

######################Patient A########################
inputs <- c("A2","A3","A4","A5","A6","A7","A8") #patientA
dataframelist <- c("df2","df3","df4","df5","df6","df7","df8")
###############importing#######################
df2 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A2.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df3 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A3.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df4 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A4.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df5 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A5.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df6 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A6.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df7 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A7.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df8 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A8.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')



b <- 0
for(i in dataframelist){
  df <- get(i)
  b <- b + 1
  print(i)
  print(b)
  #generating a variant specific ID
  df$VARIANT_ID <- paste(df$`#CHROM`, df$POS, df$REF, df$ALT, sep = ":")
  
  #applying a sample identifier to each
  df$SOURCE <- paste(inputs[b])
  assign(i, df) 
  
}
print(b)
b <- 0
####################identifying unique lines##################

variant_sets <- lapply(dataframelist, function(df_name) {
  unique(get(df_name)$VARIANT_ID)
})
# Step 2: Intersection (common to all)
common_variants <- Reduce(intersect, variant_sets)

# Step 3: Union (present in at least one)
all_variants <- Reduce(union, variant_sets)

# Step 4: Variants present in some but not all
partial_variants <- setdiff(all_variants, common_variants)

print(partial_variants)
variants_table <- as.data.frame(partial_variants)

variant_info_list <- lapply(partial_variants, function(variant) {
  pos <- ref <- alt <- NA  # initialize placeholders
  sample_sources <- c()
  
  # Search each dataframe
  for (df_name in dataframelist) {
    df <- get(df_name)
    match_row <- df[df$VARIANT_ID == variant, ]
    
    if (nrow(match_row) > 0) {
      # Capture the first found POS/REF/ALT info
      if (is.na(pos)) {
        pos <- match_row$POS[1]
        ref <- match_row$REF[1]
        alt <- match_row$ALT[1]
      }
      sample_sources <- c(sample_sources, match_row$SOURCE[1])
    }
  }
  
  data.frame(
    VARIANT_ID = variant,
    POS = pos,
    REF = ref,
    ALT = alt,
    SAMPLES_WITH_VARIANT = paste(sample_sources, collapse = ","),
    stringsAsFactors = FALSE
  )
})

# Combine into a final dataframe
partial_variant_details_with_samples <- do.call(rbind, variant_info_list)

partial_variant_details_with_samples$SAMPLES_WITHOUT_VARIANT <- sapply(
  partial_variant_details_with_samples$SAMPLES_WITH_VARIANT,
  function(present_samples) {
    present_vec <- unlist(strsplit(present_samples, ","))
    absent_vec <- setdiff(inputs, present_vec)
    paste(absent_vec, collapse = ",")
  }
)
partial_variant_details_with_samples_A <- data.table::copy(partial_variant_details_with_samples)

######################Patient E########################
inputs <- c("E2","E3","E4","E5","E6","E7","E8","E9") #patientE
dataframelist <- c("df2","df3","df4","df5","df6","df7","df8","df9")
###############importing#######################
df2 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E2.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df3 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E3.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df4 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E4.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df5 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E5.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df6 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E6.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df7 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E7.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df8 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E8.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df9 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E9.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
b <- 0
for(i in dataframelist){
  df <- get(i)
  b <- b + 1
  print(i)
  print(b)
  #generating a variant specific ID
  df$VARIANT_ID <- paste(df$`#CHROM`, df$POS, df$REF, df$ALT, sep = ":")
  
  #applying a sample identifier to each
  df$SOURCE <- paste(inputs[b])
  assign(i, df) 
  
}
print(b)
b <- 0
####################identifying unique lines##################

variant_sets <- lapply(dataframelist, function(df_name) {
  unique(get(df_name)$VARIANT_ID)
})
# Step 2: Intersection (common to all)
common_variants <- Reduce(intersect, variant_sets)

# Step 3: Union (present in at least one)
all_variants <- Reduce(union, variant_sets)

# Step 4: Variants present in some but not all
partial_variants <- setdiff(all_variants, common_variants)

print(partial_variants)
variants_table <- as.data.frame(partial_variants)

variant_info_list <- lapply(partial_variants, function(variant) {
  pos <- ref <- alt <- NA  # initialize placeholders
  sample_sources <- c()
  
  # Search each dataframe
  for (df_name in dataframelist) {
    df <- get(df_name)
    match_row <- df[df$VARIANT_ID == variant, ]
    
    if (nrow(match_row) > 0) {
      # Capture the first found POS/REF/ALT info
      if (is.na(pos)) {
        pos <- match_row$POS[1]
        ref <- match_row$REF[1]
        alt <- match_row$ALT[1]
      }
      sample_sources <- c(sample_sources, match_row$SOURCE[1])
    }
  }
  
  data.frame(
    VARIANT_ID = variant,
    POS = pos,
    REF = ref,
    ALT = alt,
    SAMPLES_WITH_VARIANT = paste(sample_sources, collapse = ","),
    stringsAsFactors = FALSE
  )
})

# Combine into a final dataframe
partial_variant_details_with_samples <- do.call(rbind, variant_info_list)

partial_variant_details_with_samples$SAMPLES_WITHOUT_VARIANT <- sapply(
  partial_variant_details_with_samples$SAMPLES_WITH_VARIANT,
  function(present_samples) {
    present_vec <- unlist(strsplit(present_samples, ","))
    absent_vec <- setdiff(inputs, present_vec)
    paste(absent_vec, collapse = ",")
  }
)
partial_variant_details_with_samples_E <- data.table::copy(partial_variant_details_with_samples)

######################Patient F########################
inputs <- c("F2","F3","F4","F5","F6") #Patient F
dataframelist <- c("df2","df3","df4","df5","df6")
###############importing#######################
df2 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F2.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df3 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F3.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df4 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F4.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df5 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F5.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df6 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F6.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
b <- 0
for(i in dataframelist){
  df <- get(i)
  b <- b + 1
  print(i)
  print(b)
  #generating a variant specific ID
  df$VARIANT_ID <- paste(df$`#CHROM`, df$POS, df$REF, df$ALT, sep = ":")
  
  #applying a sample identifier to each
  df$SOURCE <- paste(inputs[b])
  assign(i, df) 
  
}
print(b)
b <- 0
####################identifying unique lines##################

variant_sets <- lapply(dataframelist, function(df_name) {
  unique(get(df_name)$VARIANT_ID)
})
# Step 2: Intersection (common to all)
common_variants <- Reduce(intersect, variant_sets)

# Step 3: Union (present in at least one)
all_variants <- Reduce(union, variant_sets)

# Step 4: Variants present in some but not all
partial_variants <- setdiff(all_variants, common_variants)

print(partial_variants)
variants_table <- as.data.frame(partial_variants)

variant_info_list <- lapply(partial_variants, function(variant) {
  pos <- ref <- alt <- NA  # initialize placeholders
  sample_sources <- c()
  
  # Search each dataframe
  for (df_name in dataframelist) {
    df <- get(df_name)
    match_row <- df[df$VARIANT_ID == variant, ]
    
    if (nrow(match_row) > 0) {
      # Capture the first found POS/REF/ALT info
      if (is.na(pos)) {
        pos <- match_row$POS[1]
        ref <- match_row$REF[1]
        alt <- match_row$ALT[1]
      }
      sample_sources <- c(sample_sources, match_row$SOURCE[1])
    }
  }
  
  data.frame(
    VARIANT_ID = variant,
    POS = pos,
    REF = ref,
    ALT = alt,
    SAMPLES_WITH_VARIANT = paste(sample_sources, collapse = ","),
    stringsAsFactors = FALSE
  )
})

# Combine into a final dataframe
partial_variant_details_with_samples <- do.call(rbind, variant_info_list)

partial_variant_details_with_samples$SAMPLES_WITHOUT_VARIANT <- sapply(
  partial_variant_details_with_samples$SAMPLES_WITH_VARIANT,
  function(present_samples) {
    present_vec <- unlist(strsplit(present_samples, ","))
    absent_vec <- setdiff(inputs, present_vec)
    paste(absent_vec, collapse = ",")
  }
)
partial_variant_details_with_samples_F <- data.table::copy(partial_variant_details_with_samples)

######################Patient G########################
inputs <- c("G2","G3","G4","G5","G6","G7","G8","G9","G10") #patientG
dataframelist <- c("df2","df3","df4","df5","df6","df7","df8","df9","df10")
###############importing#######################
df2 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G2.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df3 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G3.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df4 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G4.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df5 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G5.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df6 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G6.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df7 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G7.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df8 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G8.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df9 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G9.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df10 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G10.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
b <- 0
for(i in dataframelist){
  df <- get(i)
  b <- b + 1
  print(i)
  print(b)
  #generating a variant specific ID
  df$VARIANT_ID <- paste(df$`#CHROM`, df$POS, df$REF, df$ALT, sep = ":")
  
  #applying a sample identifier to each
  df$SOURCE <- paste(inputs[b])
  assign(i, df) 
  
}
print(b)
b <- 0
####################identifying unique lines##################

variant_sets <- lapply(dataframelist, function(df_name) {
  unique(get(df_name)$VARIANT_ID)
})
# Step 2: Intersection (common to all)
common_variants <- Reduce(intersect, variant_sets)

# Step 3: Union (present in at least one)
all_variants <- Reduce(union, variant_sets)

# Step 4: Variants present in some but not all
partial_variants <- setdiff(all_variants, common_variants)

print(partial_variants)
variants_table <- as.data.frame(partial_variants)

variant_info_list <- lapply(partial_variants, function(variant) {
  pos <- ref <- alt <- NA  # initialize placeholders
  sample_sources <- c()
  
  # Search each dataframe
  for (df_name in dataframelist) {
    df <- get(df_name)
    match_row <- df[df$VARIANT_ID == variant, ]
    
    if (nrow(match_row) > 0) {
      # Capture the first found POS/REF/ALT info
      if (is.na(pos)) {
        pos <- match_row$POS[1]
        ref <- match_row$REF[1]
        alt <- match_row$ALT[1]
      }
      sample_sources <- c(sample_sources, match_row$SOURCE[1])
    }
  }
  
  data.frame(
    VARIANT_ID = variant,
    POS = pos,
    REF = ref,
    ALT = alt,
    SAMPLES_WITH_VARIANT = paste(sample_sources, collapse = ","),
    stringsAsFactors = FALSE
  )
})

# Combine into a final dataframe
partial_variant_details_with_samples <- do.call(rbind, variant_info_list)

partial_variant_details_with_samples$SAMPLES_WITHOUT_VARIANT <- sapply(
  partial_variant_details_with_samples$SAMPLES_WITH_VARIANT,
  function(present_samples) {
    present_vec <- unlist(strsplit(present_samples, ","))
    absent_vec <- setdiff(inputs, present_vec)
    paste(absent_vec, collapse = ",")
  }
)
partial_variant_details_with_samples_G <- data.table::copy(partial_variant_details_with_samples)
######################Patient H########################
inputs <- c("H2","H3","H4","H5","H6","H7") #Patient H
dataframelist <- c("df2","df3","df4","df5","df6","df7")
###############importing#######################
df2 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H2.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df3 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H3.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df4 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H4.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df5 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H5.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df6 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H6.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')
df7 = fread(file='C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H7.annotated.hpv.vcf', sep='\t', header = TRUE, skip = '#CHROM')

b <- 0
for(i in dataframelist){
  df <- get(i)
  b <- b + 1
  print(i)
  print(b)
  #generating a variant specific ID
  df$VARIANT_ID <- paste(df$`#CHROM`, df$POS, df$REF, df$ALT, sep = ":")
  
  #applying a sample identifier to each
  df$SOURCE <- paste(inputs[b])
  assign(i, df) 
  
}
print(b)
b <- 0
####################identifying unique lines##################

variant_sets <- lapply(dataframelist, function(df_name) {
  unique(get(df_name)$VARIANT_ID)
})
# Step 2: Intersection (common to all)
common_variants <- Reduce(intersect, variant_sets)

# Step 3: Union (present in at least one)
all_variants <- Reduce(union, variant_sets)

# Step 4: Variants present in some but not all
partial_variants <- setdiff(all_variants, common_variants)

print(partial_variants)
variants_table <- as.data.frame(partial_variants)

variant_info_list <- lapply(partial_variants, function(variant) {
  pos <- ref <- alt <- NA  # initialize placeholders
  sample_sources <- c()
  
  # Search each dataframe
  for (df_name in dataframelist) {
    df <- get(df_name)
    match_row <- df[df$VARIANT_ID == variant, ]
    
    if (nrow(match_row) > 0) {
      # Capture the first found POS/REF/ALT info
      if (is.na(pos)) {
        pos <- match_row$POS[1]
        ref <- match_row$REF[1]
        alt <- match_row$ALT[1]
      }
      sample_sources <- c(sample_sources, match_row$SOURCE[1])
    }
  }
  
  data.frame(
    VARIANT_ID = variant,
    POS = pos,
    REF = ref,
    ALT = alt,
    SAMPLES_WITH_VARIANT = paste(sample_sources, collapse = ","),
    stringsAsFactors = FALSE
  )
})

# Combine into a final dataframe
partial_variant_details_with_samples <- do.call(rbind, variant_info_list)

partial_variant_details_with_samples$SAMPLES_WITHOUT_VARIANT <- sapply(
  partial_variant_details_with_samples$SAMPLES_WITH_VARIANT,
  function(present_samples) {
    present_vec <- unlist(strsplit(present_samples, ","))
    absent_vec <- setdiff(inputs, present_vec)
    paste(absent_vec, collapse = ",")
  }
)
partial_variant_details_with_samples_H <- data.table::copy(partial_variant_details_with_samples)


All_Results_table_complete <- rbind(partial_variant_details_with_samples_A,partial_variant_details_with_samples_E,partial_variant_details_with_samples_F,partial_variant_details_with_samples_H,partial_variant_details_with_samples_G)



###################Assigning gene to each position###################################
genesA <- data.table(gene = c("E1", "E1^E4", "E2", "E5", "L2", "L1", "E6", "E7"),
                     start = as.numeric(c("1", "1", "1892", "2986", "3373", "4775", "7125", "7604")),
                     end = as.numeric(c("1950", "2756", "2989", "3237", "4794", "6292", "7601", "7900")))



All_Results_table_complete$gene <- ""

# Loop through genesA and append gene names if position matches
for (i in 1:nrow(genesA)) {
  start_pos <- genesA$start[i]
  end_pos <- genesA$end[i]
  gene_name <- genesA$gene[i]
  
  match_idx <- which(All_Results_table_complete$POS >= start_pos & All_Results_table_complete$POS <= end_pos)
  
  # Append gene names, adding semicolon if already populated
  for (j in match_idx) {
    if (All_Results_table_complete$gene[j] == "") {
      All_Results_table_complete$gene[j] <- gene_name
    } else {
      All_Results_table_complete$gene[j] <- paste0(All_Results_table_complete$gene[j], ";", gene_name)
    }
  }
}

# Optionally replace empty strings with NA
All_Results_table_complete$gene[All_Results_table_complete$gene == ""] <- "non-coding"
#write.csv(All_Results_table_complete, "VariantTable.csv", row.names = FALSE)


########Does mutational rate differ between metastasis and primary





