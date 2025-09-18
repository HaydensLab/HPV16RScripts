# Load libraries
library(Gviz)
library(VariantAnnotation)
library(rtracklayer)
library(Rsamtools)
library(qqman)
library(data.table)
library(ggbio)
library(R.utils)
library(ggplot2)
library(tidyverse)
library(dplyr)
############################################THIIIIIIIIIS IS RAW VCF OUTPUT INCLUDING ALL VARIANTS########################################
##########################Generating a manhattan plot for each person############################
#########PATIENT H###################
vcfH2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H2.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH2, "#CHROM", "CHR")
vcfH2[, CHR := 1]
vcfH2[, Patient := "H"]
vcfH2[, QUAL := as.numeric(QUAL)]

vcfH3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H3.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH3, "#CHROM", "CHR")
vcfH3[, CHR := 1]
vcfH3[, Patient := "H"]
vcfH3[, QUAL := as.numeric(QUAL)]

vcfH4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H4.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH4, "#CHROM", "CHR")
vcfH4[, CHR := 1]
vcfH4[, Patient := "H"]
vcfH4[, QUAL := as.numeric(QUAL)]

vcfH5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H5.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH5, "#CHROM", "CHR")
vcfH5[, CHR := 1]
vcfH5[, Patient := "H"]
vcfH5[, QUAL := as.numeric(QUAL)]

vcfH6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H6.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH6, "#CHROM", "CHR")
vcfH6[, CHR := 1]
vcfH6[, Patient := "H"]
vcfH6[, QUAL := as.numeric(QUAL)]

vcfH7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H7.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH7, "#CHROM", "CHR")
vcfH7[, CHR := 1]
vcfH7[, Patient := "H"]
vcfH7[, QUAL := as.numeric(QUAL)]

#########PATIENT A###################
vcfA2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A2.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA2, "#CHROM", "CHR")
vcfA2[, CHR := 1]
vcfA2[, Patient := "A"]
vcfA2[, QUAL := as.numeric(QUAL)]

vcfA3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A3.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA3, "#CHROM", "CHR")
vcfA3[, CHR := 1]
vcfA3[, Patient := "A"]
vcfA3[, QUAL := as.numeric(QUAL)]

vcfA4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A4.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA4, "#CHROM", "CHR")
vcfA4[, CHR := 1]
vcfA4[, Patient := "A"]
vcfA4[, QUAL := as.numeric(QUAL)]

vcfA5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A5.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA5, "#CHROM", "CHR")
vcfA5[, CHR := 1]
vcfA5[, Patient := "A"]
vcfA5[, QUAL := as.numeric(QUAL)]

vcfA6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A6.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA6, "#CHROM", "CHR")
vcfA6[, CHR := 1]
vcfA6[, Patient := "A"]
vcfA6[, QUAL := as.numeric(QUAL)]

vcfA7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A7.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA7, "#CHROM", "CHR")
vcfA7[, CHR := 1]
vcfA7[, Patient := "A"]
vcfA7[, QUAL := as.numeric(QUAL)]

vcfA8 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A8.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA8, "#CHROM", "CHR")
vcfA8[, CHR := 1]
vcfA8[, Patient := "A"]
vcfA8[, QUAL := as.numeric(QUAL)]

#########PATIENT E###################
vcfE2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E2.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE2, "#CHROM", "CHR")
vcfE2[, CHR := 1]
vcfE2[, Patient := "E"]
vcfE2[, QUAL := as.numeric(QUAL)]

vcfE3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E3.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE3, "#CHROM", "CHR")
vcfE3[, CHR := 1]
vcfE3[, Patient := "E"]
vcfE3[, QUAL := as.numeric(QUAL)]

vcfE4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E4.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE4, "#CHROM", "CHR")
vcfE4[, CHR := 1]
vcfE4[, Patient := "E"]
vcfE4[, QUAL := as.numeric(QUAL)]

vcfE5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E5.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE5, "#CHROM", "CHR")
vcfE5[, CHR := 1]
vcfE5[, Patient := "E"]
vcfE5[, QUAL := as.numeric(QUAL)]

vcfE6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E6.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE6, "#CHROM", "CHR")
vcfE6[, CHR := 1]
vcfE6[, Patient := "E"]
vcfE6[, QUAL := as.numeric(QUAL)]

vcfE7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E7.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE7, "#CHROM", "CHR")
vcfE7[, CHR := 1]
vcfE7[, Patient := "E"]
vcfE7[, QUAL := as.numeric(QUAL)]

vcfE8 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E8.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE8, "#CHROM", "CHR")
vcfE8[, CHR := 1]
vcfE8[, Patient := "E"]
vcfE8[, QUAL := as.numeric(QUAL)]

vcfE9 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E9.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE9, "#CHROM", "CHR")
vcfE9[, CHR := 1]
vcfE9[, Patient := "E"]
vcfE9[, QUAL := as.numeric(QUAL)]

#########PATIENT G###################
vcfG2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G2.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG2, "#CHROM", "CHR")
vcfG2[, CHR := 1]
vcfG2[, Patient := "G"]
vcfG2[, QUAL := as.numeric(QUAL)]

vcfG3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G3.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG3, "#CHROM", "CHR")
vcfG3[, CHR := 1]
vcfG3[, Patient := "G"]
vcfG3[, QUAL := as.numeric(QUAL)]

vcfG4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G4.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG4, "#CHROM", "CHR")
vcfG4[, CHR := 1]
vcfG4[, Patient := "G"]
vcfG4[, QUAL := as.numeric(QUAL)]

vcfG5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G5.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG5, "#CHROM", "CHR")
vcfG5[, CHR := 1]
vcfG5[, Patient := "G"]
vcfG5[, QUAL := as.numeric(QUAL)]

vcfG6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G6.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG6, "#CHROM", "CHR")
vcfG6[, CHR := 1]
vcfG6[, Patient := "G"]
vcfG6[, QUAL := as.numeric(QUAL)]

vcfG7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G7.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG7, "#CHROM", "CHR")
vcfG7[, CHR := 1]
vcfG7[, Patient := "G"]
vcfG7[, QUAL := as.numeric(QUAL)]

vcfG8 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G8.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG8, "#CHROM", "CHR")
vcfG8[, CHR := 1]
vcfG8[, Patient := "G"]
vcfG8[, QUAL := as.numeric(QUAL)]

vcfG9 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G9.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG9, "#CHROM", "CHR")
vcfG9[, CHR := 1]
vcfG9[, Patient := "G"]
vcfG9[, QUAL := as.numeric(QUAL)]

vcfG10 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G10.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG10, "#CHROM", "CHR")
vcfG10[, CHR := 1]
vcfG10[, Patient := "G"]
vcfG10[, QUAL := as.numeric(QUAL)]

#########PATIENT F###################
vcfF2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F2.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF2, "#CHROM", "CHR")
vcfF2[, CHR := 1]
vcfF2[, Patient := "F"]
vcfF2[, QUAL := as.numeric(QUAL)]

vcfF3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F3.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF3, "#CHROM", "CHR")
vcfF3[, CHR := 1]
vcfF3[, Patient := "F"]
vcfF3[, QUAL := as.numeric(QUAL)]

vcfF4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F4.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF4, "#CHROM", "CHR")
vcfF4[, CHR := 1]
vcfF4[, Patient := "F"]
vcfF4[, QUAL := as.numeric(QUAL)]

vcfF5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F5.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF5, "#CHROM", "CHR")
vcfF5[, CHR := 1]
vcfF5[, Patient := "F"]
vcfF5[, QUAL := as.numeric(QUAL)]

vcfF6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F6.hpv.vcf.gz", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF6, "#CHROM", "CHR")
vcfF6[, CHR := 1]
vcfF6[, Patient := "F"]
vcfF6[, QUAL := as.numeric(QUAL)]





#plotGrandLinear(vcf.gr2, aes(y = QUAL),
#  xlab = "APV16 genome", 
#  color = "coral") +theme_bw() +theme(legend.position = "none")

#manhattan(vcf.gr2, chr="CHR", bp="POS", snp="ID", p="P")
vcf_all <- rbindlist(list(vcfE2, vcfE3,vcfE4,vcfE5,vcfE6,vcfE7,vcfE8,vcfE9,vcfH2, vcfH3,vcfH4,vcfH5,vcfH6,vcfH7,vcfF2, vcfF3,vcfF4,vcfF5,vcfF6,vcfG2, vcfG3,vcfG4,vcfG5,vcfG6,vcfG7,vcfG8,vcfG9,vcfG10,vcfA2, vcfA3,vcfA4,vcfA5,vcfA6,vcfA7,vcfA8), use.names = TRUE, fill = TRUE)
vcf_all[, Patient := as.factor(Patient)]


#################histogram#################
p1 <-ggplot(vcf_all, aes(x = POS, fill = Patient)) +
  geom_histogram(binwidth = 30, position = "identity") +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Distribution of mutations along the HPV16 Genome in all Patients"
  ) +
  theme_minimal()


##############peak histogram##############

hist_data <- ggplot_build(
  ggplot(vcf_all, aes(x = POS, fill=Patient)) +
    geom_histogram(binwidth = 30)
)$data[[1]]


peak_bin <- hist_data[which.max(hist_data$count), ]


peak_position <- (peak_bin$xmin + peak_bin$xmax) / 2


p2 <- ggplot(vcf_all, aes(x = POS, fill=Patient)) +
  geom_histogram(binwidth = 30, position="identity") +
  geom_vline(xintercept = peak_position, color = "black", linetype = "dashed", size = 1) +
  annotate("text",
           x = peak_position+2500,
           y = peak_bin$count,  # slightly above the bar
           label = paste0("Peak at genomic position ", peak_position, " located at the E5-L2 NCR"),
           color = "black",
           vjust = 0,  size = 3 
  ) +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Mutation distribution across the HPV16 genome"
  ) +
  theme_minimal()

max_count1 <- max(ggplot_build(p1)$data[[1]]$count)
max_count2 <- max(ggplot_build(p2)$data[[1]]$count)
max_y <- max(max_count1, max_count2)

p1 <- p1 + coord_cartesian(ylim = c(0, max_y))
p2 <- p2 + coord_cartesian(ylim = c(0, max_y))

print(p1)
print(p2)









###########Patient A remove

vcf_all_noA <- rbindlist(list(vcfE2, vcfE3,vcfE4,vcfE5,vcfE6,vcfE7,vcfE8,vcfE9,vcfH2, vcfH3,vcfH4,vcfH5,vcfH6,vcfH7,vcfF2, vcfF3,vcfF4,vcfF5,vcfF6,vcfG2, vcfG3,vcfG4,vcfG5,vcfG6,vcfG7,vcfG8,vcfG9,vcfG10), use.names = TRUE, fill = TRUE)
vcf_all_noA[, Patient := as.factor(Patient)]

ggplot(vcf_all_noA, aes(x = POS, fill = Patient)) +
  geom_histogram(binwidth = 30, position = "identity") +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Distribution of mutations in the HPV16 genome with A excluded"
  ) +
  theme_minimal()

#################Highlighted peak no A#####################

hist_data <- ggplot_build(
  ggplot(vcf_all_noA, aes(x = POS, fill=Patient)) +
    geom_histogram(binwidth = 30)
)$data[[1]]


peak_bin <- hist_data[which.max(hist_data$count), ]


peak_position <- (peak_bin$xmin + peak_bin$xmax) / 2


ggplot(vcf_all_noA, aes(x = POS, fill=Patient)) +
  geom_histogram(binwidth = 30,position = "identity") +
  geom_vline(xintercept = peak_position, color = "black", linetype = "dashed", size = 1) +
  annotate("text",
           x = peak_position+2600,
           y = peak_bin$count,  # slightly above the bar
           label = paste0("Peak at genomic position ", round(peak_position), " located at the E5-L2 NCR"),
           color = "black",
           vjust = 0,  size = 3 
  ) +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Distribution of mutations in the HPV16 genome with A excluded"
  ) +
  theme_minimal()