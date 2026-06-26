# Load libraries
library(Gviz)
library(VariantAnnotation)
library(rtracklayer)
library(Rsamtools)
library(qqman)
library(data.table)
#library(ggbio)
library(R.utils)
library(ggplot2)
library(tidyverse)
library(dplyr)
############################################THIIIIIIIIIS IS RAW VCF OUTPUT INCLUDING ALL VARIANTS########################################
##########################Generating a manhattan plot for each person############################
#########PATIENT H###################
vcfH2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H2.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH2, "#CHROM", "CHR")
vcfH2[, CHR := 1]
vcfH2[, Patient := "H"]
vcfH2[, QUAL := as.numeric(QUAL)]

vcfH3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H3.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH3, "#CHROM", "CHR")
vcfH3[, CHR := 1]
vcfH3[, Patient := "H"]
vcfH3[, QUAL := as.numeric(QUAL)]

vcfH4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H4.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH4, "#CHROM", "CHR")
vcfH4[, CHR := 1]
vcfH4[, Patient := "H"]
vcfH4[, QUAL := as.numeric(QUAL)]

vcfH5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H5.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH5, "#CHROM", "CHR")
vcfH5[, CHR := 1]
vcfH5[, Patient := "H"]
vcfH5[, QUAL := as.numeric(QUAL)]

vcfH6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H6.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH6, "#CHROM", "CHR")
vcfH6[, CHR := 1]
vcfH6[, Patient := "H"]
vcfH6[, QUAL := as.numeric(QUAL)]

vcfH7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientH/H7.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfH7, "#CHROM", "CHR")
vcfH7[, CHR := 1]
vcfH7[, Patient := "H"]
vcfH7[, QUAL := as.numeric(QUAL)]

#########PATIENT A###################
vcfA2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A2.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA2, "#CHROM", "CHR")
vcfA2[, CHR := 1]
vcfA2[, Patient := "A"]
vcfA2[, QUAL := as.numeric(QUAL)]

vcfA3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A3.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA3, "#CHROM", "CHR")
vcfA3[, CHR := 1]
vcfA3[, Patient := "A"]
vcfA3[, QUAL := as.numeric(QUAL)]

vcfA4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A4.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA4, "#CHROM", "CHR")
vcfA4[, CHR := 1]
vcfA4[, Patient := "A"]
vcfA4[, QUAL := as.numeric(QUAL)]

vcfA5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A5.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA5, "#CHROM", "CHR")
vcfA5[, CHR := 1]
vcfA5[, Patient := "A"]
vcfA5[, QUAL := as.numeric(QUAL)]

vcfA6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A6.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA6, "#CHROM", "CHR")
vcfA6[, CHR := 1]
vcfA6[, Patient := "A"]
vcfA6[, QUAL := as.numeric(QUAL)]

vcfA7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A7.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA7, "#CHROM", "CHR")
vcfA7[, CHR := 1]
vcfA7[, Patient := "A"]
vcfA7[, QUAL := as.numeric(QUAL)]

vcfA8 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientA/A8.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfA8, "#CHROM", "CHR")
vcfA8[, CHR := 1]
vcfA8[, Patient := "A"]
vcfA8[, QUAL := as.numeric(QUAL)]

#########PATIENT E###################
vcfE2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E2.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE2, "#CHROM", "CHR")
vcfE2[, CHR := 1]
vcfE2[, Patient := "E"]
vcfE2[, QUAL := as.numeric(QUAL)]

vcfE3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E3.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE3, "#CHROM", "CHR")
vcfE3[, CHR := 1]
vcfE3[, Patient := "E"]
vcfE3[, QUAL := as.numeric(QUAL)]

vcfE4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E4.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE4, "#CHROM", "CHR")
vcfE4[, CHR := 1]
vcfE4[, Patient := "E"]
vcfE4[, QUAL := as.numeric(QUAL)]

vcfE5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E5.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE5, "#CHROM", "CHR")
vcfE5[, CHR := 1]
vcfE5[, Patient := "E"]
vcfE5[, QUAL := as.numeric(QUAL)]

vcfE6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E6.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE6, "#CHROM", "CHR")
vcfE6[, CHR := 1]
vcfE6[, Patient := "E"]
vcfE6[, QUAL := as.numeric(QUAL)]

vcfE7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E7.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE7, "#CHROM", "CHR")
vcfE7[, CHR := 1]
vcfE7[, Patient := "E"]
vcfE7[, QUAL := as.numeric(QUAL)]

vcfE8 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E8.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE8, "#CHROM", "CHR")
vcfE8[, CHR := 1]
vcfE8[, Patient := "E"]
vcfE8[, QUAL := as.numeric(QUAL)]

vcfE9 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientE/E9.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfE9, "#CHROM", "CHR")
vcfE9[, CHR := 1]
vcfE9[, Patient := "E"]
vcfE9[, QUAL := as.numeric(QUAL)]

#########PATIENT G###################
vcfG2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G2.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG2, "#CHROM", "CHR")
vcfG2[, CHR := 1]
vcfG2[, Patient := "G"]
vcfG2[, QUAL := as.numeric(QUAL)]

vcfG3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G3.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG3, "#CHROM", "CHR")
vcfG3[, CHR := 1]
vcfG3[, Patient := "G"]
vcfG3[, QUAL := as.numeric(QUAL)]

vcfG4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G4.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG4, "#CHROM", "CHR")
vcfG4[, CHR := 1]
vcfG4[, Patient := "G"]
vcfG4[, QUAL := as.numeric(QUAL)]

vcfG5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G5.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG5, "#CHROM", "CHR")
vcfG5[, CHR := 1]
vcfG5[, Patient := "G"]
vcfG5[, QUAL := as.numeric(QUAL)]

vcfG6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G6.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG6, "#CHROM", "CHR")
vcfG6[, CHR := 1]
vcfG6[, Patient := "G"]
vcfG6[, QUAL := as.numeric(QUAL)]

vcfG7 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G7.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG7, "#CHROM", "CHR")
vcfG7[, CHR := 1]
vcfG7[, Patient := "G"]
vcfG7[, QUAL := as.numeric(QUAL)]

vcfG8 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G8.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG8, "#CHROM", "CHR")
vcfG8[, CHR := 1]
vcfG8[, Patient := "G"]
vcfG8[, QUAL := as.numeric(QUAL)]

vcfG9 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G9.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG9, "#CHROM", "CHR")
vcfG9[, CHR := 1]
vcfG9[, Patient := "G"]
vcfG9[, QUAL := as.numeric(QUAL)]

vcfG10 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientG/G10.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfG10, "#CHROM", "CHR")
vcfG10[, CHR := 1]
vcfG10[, Patient := "G"]
vcfG10[, QUAL := as.numeric(QUAL)]

#########PATIENT F###################
vcfF2 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F2.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF2, "#CHROM", "CHR")
vcfF2[, CHR := 1]
vcfF2[, Patient := "F"]
vcfF2[, QUAL := as.numeric(QUAL)]

vcfF3 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F3.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF3, "#CHROM", "CHR")
vcfF3[, CHR := 1]
vcfF3[, Patient := "F"]
vcfF3[, QUAL := as.numeric(QUAL)]

vcfF4 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F4.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF4, "#CHROM", "CHR")
vcfF4[, CHR := 1]
vcfF4[, Patient := "F"]
vcfF4[, QUAL := as.numeric(QUAL)]

vcfF5 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F5.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
setnames(vcfF5, "#CHROM", "CHR")
vcfF5[, CHR := 1]
vcfF5[, Patient := "F"]
vcfF5[, QUAL := as.numeric(QUAL)]

vcfF6 = fread(file="C:/Users/hayde/Documents/MASTERS DEGREE DISS/New_DataStore/VarCalPloidy10updated/PatientF/F6.trim.annotated.hpv.vcf", sep='\t', header = TRUE, skip = '#CHROM')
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


#library(plotVCF)
#createVCFplot(dataframevcf,FASTA_FILE = fasta_file)
ggplot(vcf_all, aes(x = POS, y = QUAL, color = Patient)) +
  geom_point(alpha = 0.7, size = 2) + geom_smooth(method = "lm", se = FALSE,aes(group = 1), color = "black")+
  labs(
    x = "Genomic Position",
    y = "QUAL Score",
    title = "Scatter Plot of Mutations by Position"
  ) +
  theme_minimal()

ggplot(vcf_all, aes(x = POS, y = QUAL, color = Patient)) +
  geom_point(alpha = 0.7, size = 2) + geom_smooth(method = "lm", se = FALSE)+
  labs(
    x = "Genomic Position",
    y = "QUAL Score",
    title = "Scatter Plot of Mutations by Position"
  ) +
  theme_minimal()



#importing gtf
gtf <- import("HPVgenomic.gtf")
gtf_genes <- subset(gtf, type == "gene")
gtf_df <- as.data.frame(gtf_genes)
ggplot(vcf_all, aes(x = POS, y = QUAL, color = Patient)) +
  geom_point(alpha = 0.7) +
  labs(x = "Genomic Position", y = "QUAL Score") +
  theme_minimal()



###Plotting the mutations within each gene####
genes <- data.table(gene = c("E1", "E1^E4", "E2", "E5", "L2", "L1", "E6", "E7"),
                    start = as.numeric(c("1", "1", "1892", "2986", "3373", "4775", "7125", "7604")),
                    end = as.numeric(c("1950", "2756", "2989", "3237", "4794", "6292", "7601", "7900")))
genes[, variant_count := sapply(seq_len(.N), function(i) {
  sum(vcf_all$POS >= genes$start[i] & vcf_all$POS <= genes$end[i])
})]
genes[, gene := factor(gene, levels = genes[order(-variant_count)]$gene)]
ggplot(genes, aes(x = gene, y = variant_count)) +
  geom_bar(stat = "identity", fill = "black") +
  labs(
    x = "Gene",
    y = "Number of Variants",
    title = "Variant Counts per Gene"
  ) +
  theme_minimal()

#####################Patient E individual#################
vcf_all_E <- rbindlist(list(vcfE2, vcfE3,vcfE4,vcfE5,vcfE6,vcfE7,vcfE8,vcfE9))
genesE <- data.table(gene = c("E1", "E1^E4", "E2", "E5", "L2", "L1", "E6", "E7"),
                     start = as.numeric(c("1", "1", "1892", "2986", "3373", "4775", "7125", "7604")),
                     end = as.numeric(c("1950", "2756", "2989", "3237", "4794", "6292", "7601", "7900")))
genesE[, variant_count := sapply(seq_len(.N), function(i) {
  sum(vcf_all_E$POS >= genesE$start[i] & vcf_all_E$POS <= genesE$end[i])
})]
genesE[, gene := factor(gene, levels = genesE[order(-variant_count)]$gene)]
genesE[, Patient := "E"]

#####################Patient A individual#################
vcf_all_A <- rbindlist(list(vcfA2, vcfA3,vcfA4,vcfA5,vcfA6,vcfA7,vcfA8))
genesA <- data.table(gene = c("E1", "E1^E4", "E2", "E5", "L2", "L1", "E6", "E7"),
                     start = as.numeric(c("1", "1", "1892", "2986", "3373", "4775", "7125", "7604")),
                     end = as.numeric(c("1950", "2756", "2989", "3237", "4794", "6292", "7601", "7900")))
genesA[, variant_count := sapply(seq_len(.N), function(i) {
  sum(vcf_all_A$POS >= genesA$start[i] & vcf_all_A$POS <= genesA$end[i])
})]
genesA[, gene := factor(gene, levels = genesA[order(-variant_count)]$gene)]
genesA[, Patient := "A"]
#####################Patient F individual#################
vcf_all_F <- rbindlist(list(vcfF2,vcfF3,vcfF4,vcfF5,vcfF6))
genesF <- data.table(gene = c("E1", "E1^E4", "E2", "E5", "L2", "L1", "E6", "E7"),
                     start = as.numeric(c("1", "1", "1892", "2986", "3373", "4775", "7125", "7604")),
                     end = as.numeric(c("1950", "2756", "2989", "3237", "4794", "6292", "7601", "7900")))
genesF[, variant_count := sapply(seq_len(.N), function(i) {
  sum(vcf_all_F$POS >= genesF$start[i] & vcf_all_F$POS <= genesF$end[i])
})]
genesF[, gene := factor(gene, levels = genesF[order(-variant_count)]$gene)]
genesF[, Patient := "F"]

#####################Patient G individual#################


vcf_all_G <- rbindlist(list(vcfG2,vcfG3,vcfG4,vcfG5,vcfG6,vcfG7,vcfG8,vcfG9,vcfG10))

genesG <- data.table(gene = c("E1", "E1^E4", "E2", "E5", "L2", "L1", "E6", "E7"),
                     start = as.numeric(c("1", "1", "1892", "2986", "3373", "4775", "7125", "7604")),
                     end = as.numeric(c("1950", "2756", "2989", "3237", "4794", "6292", "7601", "7900")))
genesG[, variant_count := sapply(seq_len(.N), function(i) {
  sum(vcf_all_G$POS >= genesG$start[i] & vcf_all_G$POS <= genesG$end[i])
})]
genesG[, gene := factor(gene, levels = genesG[order(-variant_count)]$gene)]
genesG[, Patient := "G"]

#####################Patient H individual#################


vcf_all_H <- rbindlist(list(vcfH2,vcfH3,vcfH4,vcfH5,vcfH6,vcfH7))
genesH <- data.table(gene = c("E1", "E1^E4", "E2", "E5", "L2", "L1", "E6", "E7"),
                     start = as.numeric(c("1", "1", "1892", "2986", "3373", "4775", "7125", "7604")),
                     end = as.numeric(c("1950", "2756", "2989", "3237", "4794", "6292", "7601", "7900")))
genesH[, variant_count := sapply(seq_len(.N), function(i) {
  sum(vcf_all_H$POS >= genesH$start[i] & vcf_all_H$POS <= genesH$end[i])
})]
genesH[, gene := factor(gene, levels = genesH[order(-variant_count)]$gene)]
genesH[, Patient := "H"]
combineddata <- rbind(genesA,genesE,genesH,genesF,genesG)

ggplot(combineddata, aes(x = gene, y = variant_count, fill = Patient)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  labs(
    x = "Gene",
    y = "Number of Variants",
    title = "Variant Counts per Gene by Patient"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



ggplot(combineddata, aes(x = gene, y = variant_count, fill = Patient)) +
  geom_bar(stat = "identity", position = "stack") +  # stacked bars by Patient
  labs(
    x = "Gene",
    y = "Number of Variants",
    title = "Variant Counts per Gene by Patient"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))




#################histogram#################
p1 <-ggplot(vcf_all, aes(x = POS, fill = Patient)) +
  geom_histogram(binwidth = 50, position = "identity") +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Distribution of Mutations Along the Genome in all Patients"
  ) +
  theme_minimal()


##############peak histogram##############

hist_data <- ggplot_build(
  ggplot(vcf_all, aes(x = POS, fill=Patient)) +
    geom_histogram(binwidth = 50)
)$data[[1]]


peak_bin <- hist_data[which.max(hist_data$count), ]


peak_position <- (peak_bin$xmin + peak_bin$xmax) / 2


p2 <- ggplot(vcf_all, aes(x = POS, fill=Patient)) +
  geom_histogram(binwidth = 50, position="identity") +
  geom_vline(xintercept = peak_position, color = "black", linetype = "dashed", size = 1) +
  annotate("text",
           x = peak_position+2500,
           y = peak_bin$count,  # slightly above the bar
           label = paste0("Peak at genomic position ", peak_position, " located at the NCR"),
           color = "black",
           vjust = 0,  size = 3 
  ) +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Mutation Distribution across the HPV16 reference genome (variant calls from all patients)"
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
  geom_histogram(binwidth = 50, position = "identity") +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Distribution of Mutations Along the Genome A excluded"
  ) +
  theme_minimal()

#################Highlighted peak no A#####################

hist_data <- ggplot_build(
  ggplot(vcf_all_noA, aes(x = POS, fill=Patient)) +
    geom_histogram(binwidth = 50)
)$data[[1]]


peak_bin <- hist_data[which.max(hist_data$count), ]


peak_position <- (peak_bin$xmin + peak_bin$xmax) / 2


ggplot(vcf_all_noA, aes(x = POS, fill=Patient)) +
  geom_histogram(binwidth = 50,position = "identity") +
  geom_vline(xintercept = peak_position, color = "black", linetype = "dashed", size = 1) +
  annotate("text",
           x = peak_position+2500,
           y = peak_bin$count,  # slightly above the bar
           label = paste0("Peak at genomic position ", round(peak_position), " located at the NCR"),
           color = "black",
           vjust = 0,  size = 3 
  ) +
  labs(
    x = "Genomic Position",
    y = "Mutation Count",
    title = "Mutation Distribution with Peak Highlighted with A excluded"
  ) +
  theme_minimal()




######normalised plot of mutations per gene normalised for gene size##########
combineddataNormalised <- data.table::copy(combineddata)
combineddataNormalised[, gene_Length := (combineddataNormalised$end - start)+1]
combineddataNormalised[, normalised_mutations := variant_count /gene_Length]
combineddataNormalised <- combineddataNormalised[rev(order(combineddataNormalised$normalised_mutations)),]



gene_totals <- combineddataNormalised[, .(total_norm = sum(normalised_mutations)), by = gene]
#gene_totals <- combineddataNormalised[, .(mean_norm = mean(normalised_mutations)), by = gene]

combineddataNormalised[, gene := factor(gene, levels = gene_totals[order(-total_norm)]$gene)]




ggplot(combineddataNormalised, aes(x = gene, y = normalised_mutations, fill = Patient)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Gene",
    y = "Normalised mutation rate (Mutation count/gene length)",
    title = "Length-normalized Mutation Rate per Gene by Patient"
  ) +
  theme_minimal()

###excluding A#####
combineddataNormalisedNoA <- combineddata[!grep("A", combineddata$Patient),]
combineddataNormalisedNoA[, gene_Length := (combineddataNormalisedNoA$end - start)+1]
combineddataNormalisedNoA[, normalised_mutations := variant_count /gene_Length]
combineddataNormalisedNoA <- combineddataNormalisedNoA[rev(order(combineddataNormalisedNoA$normalised_mutations)),]



gene_totals <- combineddataNormalisedNoA[, .(total_norm = sum(normalised_mutations)), by = gene]


combineddataNormalisedNoA[, gene := factor(gene, levels = gene_totals[order(-total_norm)]$gene)]




ggplot(combineddataNormalisedNoA, aes(x = gene, y = normalised_mutations, fill = Patient)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Gene",
    y = "Normalised mutation rate (Mutation count/gene length)",
    title = "Length-normalized Mutation Rate per Gene by Patient (A excluded)"
  ) +
  theme_minimal()

###excluding E because of TP53 mutation#####
combineddataNormalisedNoE <- combineddata[!grep("E", combineddata$Patient),]
combineddataNormalisedNoE[, gene_Length := (combineddataNormalisedNoE$end - start)+1]
combineddataNormalisedNoE[, normalised_mutations := variant_count /gene_Length]
combineddataNormalisedNoE <- combineddataNormalisedNoE[rev(order(combineddataNormalisedNoE$normalised_mutations)),]



gene_totals <- combineddataNormalisedNoE[, .(total_norm = sum(normalised_mutations)), by = gene]


combineddataNormalisedNoE[, gene := factor(gene, levels = gene_totals[order(-total_norm)]$gene)]




ggplot(combineddataNormalisedNoE, aes(x = gene, y = normalised_mutations, fill = Patient)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Gene",
    y = "Normalised mutation rate (Mutation count/gene length)",
    title = "Length-normalized Mutation Rate per Gene by Patient (E excluded)"
  ) +
  theme_minimal()

################excluding both E and A to see what happens################
###excluding E because of TP53 mutation#####
combineddataNormalisedNoENoA <- combineddata[!grep("E|A", combineddata$Patient),]
combineddataNormalisedNoENoA[, gene_Length := (combineddataNormalisedNoENoA$end - start)+1]
combineddataNormalisedNoENoA[, normalised_mutations := variant_count /gene_Length]
combineddataNormalisedNoENoA <- combineddataNormalisedNoENoA[rev(order(combineddataNormalisedNoENoA$normalised_mutations)),]

gene_totals <- combineddataNormalisedNoENoA[, .(total_norm = sum(normalised_mutations)), by = gene]


combineddataNormalisedNoENoA[, gene := factor(gene, levels = gene_totals[order(-total_norm)]$gene)]

ggplot(combineddataNormalisedNoENoA, aes(x = gene, y = normalised_mutations, fill = Patient)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Gene",
    y = "Normalised mutation rate (Mutation count/gene length)",
    title = "Length-normalized Mutation Rate per Gene by Patient (E excluded)"
  ) +
  theme_minimal()




############onlyA
combineddataNormalisedOnlyA <- combineddata[grep("A", combineddata$Patient),]
combineddataNormalisedOnlyA[, gene_Length := (combineddataNormalisedOnlyA$end - start)+1]
combineddataNormalisedOnlyA[, normalised_mutations := variant_count /gene_Length]
combineddataNormalisedOnlyA <- combineddataNormalisedOnlyA[rev(order(combineddataNormalisedOnlyA$normalised_mutations)),]

gene_totalsA <- combineddataNormalisedOnlyA[, .(total_norm = sum(normalised_mutations)), by = gene]


combineddataNormalisedOnlyA[, gene := factor(gene, levels = gene_totalsA[order(-total_norm)]$gene)]


ggplot(combineddataNormalisedOnlyA, aes(x = gene, y = normalised_mutations, fill = Patient)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Gene",
    y = "Normalised mutation rate (Mutation count/gene length)",
    title = "Mutations per gene in A"
  ) +
  theme_minimal()

########################boxplot of total number of mutations per individual####################
ggplot(bind_rows(genesA, genesE, genesF, genesG, genesH), aes(x = Patient, y = log10(variant_count + 1), fill = Patient)) +
  geom_violin(trim = FALSE) +
  labs(title = "Mutation Count per Gene per Patient", x = "Patient", y = "Log10(Variant Count + 1)") +
  theme_minimal()+geom_boxplot(width = 0.1, outlier.shape = NA)


######################################Mutational type count############################
####################### Mutation Type Analysis #######################

# Create a Mutation_Type column (e.g., "A>G")
vcf_all[, Mutation_Type := paste0(REF, ">", ALT)]

# Filter to only include standard SNVs (not indels or complex)
vcf_all_snv <- vcf_all[
  nchar(REF) == 1 & nchar(ALT) == 1 & 
    REF %in% c("A", "C", "G", "T") & 
    ALT %in% c("A", "C", "G", "T")
]

# Count each mutation type overall
mutation_counts <- vcf_all_snv[, .N, by = Mutation_Type]
mutation_counts <- mutation_counts[order(-N)]  # Sort by frequency

# Plot mutation types
ggplot(mutation_counts, aes(x = reorder(Mutation_Type, -N), y = N, fill = Mutation_Type)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  labs(
    x = "Mutation Type",
    y = "Count",
    title = "Distribution of Mutation Types (SNVs)"
  ) +
  theme_minimal()




##########################Stats testing Mutation_type categories#################################
chisq.test(genes$variant_count)
genesnoA <- genes



chiTotals<-chisq.test(mutation_counts$N)
# Standardized residuals
std_resid <- chiTotals$stdres

# Combine residuals with mutation types for easy viewing
residuals_df <- data.frame(
  Mutation_Type = mutation_counts$Mutation_Type,
  Count = mutation_counts$N,
  Std_Residual = std_resid
)




ggplot(residuals_df, aes(x = reorder(Mutation_Type, Std_Residual), y = Std_Residual, fill = Mutation_Type)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed", color = "red") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Standardized Residuals from Chi-square Test",
       x = "Mutation Type",
       y = "Standardized Residual")



##############################MEANS OF SUBSTITUTION TYPES####################################

vcf_all[, Mutation_Type := paste0(REF, ">", ALT)]


vcf_all_snv <- vcf_all[
  nchar(REF) == 1 & nchar(ALT) == 1 &
    REF %in% c("A", "C", "G", "T") &
    ALT %in% c("A", "C", "G", "T")
]


mutation_counts_per_patient <- vcf_all_snv[, .N, by = .(Mutation_Type, Patient)]


mutation_mean_per_type <- mutation_counts_per_patient[, .(Mean_Count = mean(N)), by = Mutation_Type]


mutation_mean_per_type <- mutation_mean_per_type[order(-Mean_Count)]


ggplot(mutation_mean_per_type, aes(x = reorder(Mutation_Type, -Mean_Count), y = Mean_Count, fill = Mutation_Type)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  labs(
    x = "Mutation Type",
    y = "Mean Count per Patient",
    title = "Mean Number of Mutation Types per Patient (SNVs)"
  ) +
  theme_minimal()

chiTotals1 <- chisq.test(mutation_mean_per_type$Mean_Count)

# Standardized residuals
std_resid <- chiTotals1$stdres

# Combine residuals with mutation types for easy viewing
residuals_df <- data.frame(
  Mutation_Type = mutation_mean_per_type$Mutation_Type,
  Count = mutation_mean_per_type$Mean_Count,
  Std_Residual = std_resid
)




ggplot(residuals_df, aes(x = reorder(Mutation_Type, Std_Residual), y = Std_Residual, fill = Mutation_Type)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed", color = "red") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Standardized Residuals from Chi-square Test of patient means",
       x = "Mutation Type",
       y = "Standardized Residual")

#########################################MEANS OF TOTAL MUTATION NUMBER###############################
# Calculate mean variant count per gene across all patients
gene_means1 <- combineddata[, .(Mean_Mutations = mean(variant_count)), by = gene]

# Sort for plotting
gene_means1 <- gene_means1[order(-Mean_Mutations)]

# Plot
ggplot(gene_means1, aes(x = reorder(gene, -Mean_Mutations), y = Mean_Mutations, fill = gene)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  labs(
    x = "Gene",
    y = "Mean Mutation Count per Patient",
    title = "Average Number of Mutations per Gene Across Patients"
  ) +
  theme_minimal()


#######################mean normalised rate all###################
mean_normalised <- combineddataNormalised %>%
  group_by(gene) %>%
  summarise(mean_normalised_mutations = mean(normalised_mutations, na.rm = TRUE))

#################noA no E################
mean_normalisednoae <- combineddataNormalisedNoENoA %>%
  group_by(gene) %>%
  summarise(mean_normalised_mutations = mean(normalised_mutations, na.rm = TRUE))

################stats testing################
shapiro.test(combineddataNormalised$normalised_mutations)
bartlett.test(combineddataNormalised$normalised_mutations ~ combineddataNormalised$gene)
print("Calculating p value for raw mutations per gene")
chisq.test(genes$variant_count)
kruskal.test(genes$variant_count ~ genes$gene)
print("Calculating p value for mean mutations per gene")
chisq.test(gene_means1$Mean_Mutations)
kruskal.test(gene_means1$Mean_Mutations ~ gene_means1$gene)

print("Calculating p value for normalised mutation rate by gene")
kruskal.test(normalised_mutations ~ gene, data=combineddataNormalised)
print("Calculating p value for mean normalised mutation rate by gene")
kruskal.test(mean_normalised$mean_normalised_mutations~ mean_normalised$gene, data=mean_normalised)

print("Calculating p value for raw count of each substitution type")
print(chiTotals)
print("Calculating p value for mean of each substitution type")
print(chiTotals1)
chisq.test(mutation_counts$N) #raw mutation counts.
##########Removing the E1^E4 gene from dataset#############
df_filteredNormalised <- mean_normalised[mean_normalised$gene != "E1^E4", ]
print("Calculating p value for mean normalised mutation rate by gene")
kruskal.test(df_filteredNormalised$mean_normalised_mutations~ df_filteredNormalised$gene, data=df_filteredNormalised)


# Construct contingency table
apo_vs_others <- matrix(c(469, 921), nrow = 1)

# Expected under null: equal distribution?
chisq.test(apo_vs_others, p = c(0.5, 0.5))

binom.test(x = 469, n = 1390, p = 2/12, alternative = "greater")






aov_result <- aov(normalised_mutations ~ gene, data = combineddataNormalised)
summary(aov_result)
TukeyHSD(aov_result)

aov_results1 <- aov(variant_count ~ gene, data = combineddata)
summary(aov_results1)



####linear model



boxplot(normalised_mutations ~ gene,
        data = combineddataNormalisedNoA,
        main = "Normalized Mutation Rate by Gene",
        xlab = "Gene",
        ylab = "Normalized Mutation Rate",
        col = "lightgrey",
        border = "darkblue",
        las = 2)

stripchart(normalised_mutations ~ gene,
           data = combineddataNormalisedNoA,
           method = "jitter",
           pch = 16,
           vertical = TRUE,
           add = TRUE)


kruskal.test(combineddataNormalised$Patient ~ combineddataNormalised$normalised_mutations)
##################################################IS THE MUTATIONAL RATE HIGHER IN PRIMARIES OR SECONDARIES



#vcf_all$CHR <- "NC_001526.4"
#write.csv(vcf_all, "allmutationsAllPatients.csv", row.names = FALSE)

################FILTERED VARIANT ANALYSIS################
## Remove (1) variants universal within a patient (clonal/germline)
## Remove (2) variants universal across ALL samples (sequencing artefacts)
## What remains: variants that show genuine intra-patient and inter-patient variation

# --- Assign sample IDs to each row before combining ---
# Add a sample label column to each data.table
label_samples <- function(dt, sample_name) {
  dt[, Sample := sample_name]
  return(dt)
}

vcfH2_l <- label_samples(copy(vcfH2), "H2"); vcfH3_l <- label_samples(copy(vcfH3), "H3")
vcfH4_l <- label_samples(copy(vcfH4), "H4"); vcfH5_l <- label_samples(copy(vcfH5), "H5")
vcfH6_l <- label_samples(copy(vcfH6), "H6"); vcfH7_l <- label_samples(copy(vcfH7), "H7")

vcfA2_l <- label_samples(copy(vcfA2), "A2"); vcfA3_l <- label_samples(copy(vcfA3), "A3")
vcfA4_l <- label_samples(copy(vcfA4), "A4"); vcfA5_l <- label_samples(copy(vcfA5), "A5")
vcfA6_l <- label_samples(copy(vcfA6), "A6"); vcfA7_l <- label_samples(copy(vcfA7), "A7")
vcfA8_l <- label_samples(copy(vcfA8), "A8")

vcfE2_l <- label_samples(copy(vcfE2), "E2"); vcfE3_l <- label_samples(copy(vcfE3), "E3")
vcfE4_l <- label_samples(copy(vcfE4), "E4"); vcfE5_l <- label_samples(copy(vcfE5), "E5")
vcfE6_l <- label_samples(copy(vcfE6), "E6"); vcfE7_l <- label_samples(copy(vcfE7), "E7")
vcfE8_l <- label_samples(copy(vcfE8), "E8"); vcfE9_l <- label_samples(copy(vcfE9), "E9")

vcfG2_l <- label_samples(copy(vcfG2), "G2"); vcfG3_l <- label_samples(copy(vcfG3), "G3")
vcfG4_l <- label_samples(copy(vcfG4), "G4"); vcfG5_l <- label_samples(copy(vcfG5), "G5")
vcfG6_l <- label_samples(copy(vcfG6), "G6"); vcfG7_l <- label_samples(copy(vcfG7), "G7")
vcfG8_l <- label_samples(copy(vcfG8), "G8"); vcfG9_l <- label_samples(copy(vcfG9), "G9")
vcfG10_l <- label_samples(copy(vcfG10), "G10")

vcfF2_l <- label_samples(copy(vcfF2), "F2"); vcfF3_l <- label_samples(copy(vcfF3), "F3")
vcfF4_l <- label_samples(copy(vcfF4), "F4"); vcfF5_l <- label_samples(copy(vcfF5), "F5")
vcfF6_l <- label_samples(copy(vcfF6), "F6")

# Combine all labelled samples into one table
vcf_labelled <- rbindlist(list(
  vcfH2_l, vcfH3_l, vcfH4_l, vcfH5_l, vcfH6_l, vcfH7_l,
  vcfA2_l, vcfA3_l, vcfA4_l, vcfA5_l, vcfA6_l, vcfA7_l, vcfA8_l,
  vcfE2_l, vcfE3_l, vcfE4_l, vcfE5_l, vcfE6_l, vcfE7_l, vcfE8_l, vcfE9_l,
  vcfG2_l, vcfG3_l, vcfG4_l, vcfG5_l, vcfG6_l, vcfG7_l, vcfG8_l, vcfG9_l, vcfG10_l,
  vcfF2_l, vcfF3_l, vcfF4_l, vcfF5_l, vcfF6_l
), use.names = TRUE, fill = TRUE)

vcf_labelled[, Patient := as.factor(Patient)]

# How many unique samples exist per patient
samples_per_patient <- vcf_labelled[, .(n_samples = uniqueN(Sample)), by = Patient]
print(samples_per_patient)

# --- FILTER 1: Remove variants universal within a patient ---
# A variant (defined by POS + REF + ALT) is flagged if it appears in ALL
# samples from that patient — these are likely clonal or germline variants.

vcf_labelled[, variant_id := paste(POS, REF, ALT, sep = "_")]

# For each patient, count how many samples each variant appears in
within_patient_counts <- vcf_labelled[,
                                      .(n_samples_with_variant = uniqueN(Sample)),
                                      by = .(Patient, variant_id)
]

# Merge in the total samples per patient
within_patient_counts <- merge(within_patient_counts, samples_per_patient, by = "Patient")

# Flag variants present in ALL samples of that patient
within_patient_counts[, universal_within_patient := (n_samples_with_variant == n_samples)]

# Get the set of (Patient, variant_id) pairs to exclude
universal_within <- within_patient_counts[universal_within_patient == TRUE,
                                          .(Patient, variant_id)
]

cat("Variants removed as universal within at least one patient:", nrow(universal_within), "\n")

# Remove these from the labelled table
vcf_filtered1 <- vcf_labelled[
  !within_patient_counts[universal_within_patient == TRUE][vcf_labelled,
                                                           on = .(Patient, variant_id), nomatch = 0L
  ],
  on = .(Patient, variant_id)
]

# Cleaner approach using an anti-join
vcf_filtered1 <- vcf_labelled[
  !universal_within,
  on = .(Patient, variant_id)
]

cat("Rows remaining after Filter 1:", nrow(vcf_filtered1), "\n")

# --- FILTER 2: Remove variants universal across ALL samples globally ---
# A variant appearing in every single sample in the dataset is likely a
# systematic sequencing artefact or reference genome issue.

total_samples <- uniqueN(vcf_labelled$Sample)
cat("Total samples in dataset:", total_samples, "\n")

global_counts <- vcf_labelled[,
                              .(n_global_samples = uniqueN(Sample)),
                              by = variant_id
]

universal_global <- global_counts[n_global_samples == total_samples, variant_id]
cat("Variants removed as universal across ALL samples:", length(universal_global), "\n")

vcf_filtered2 <- vcf_filtered1[!variant_id %in% universal_global]

cat("Rows remaining after both filters:", nrow(vcf_filtered2), "\n")

# --- Count filtered variants per gene per patient ---
genes_filtered <- data.table(
  gene  = c("E1", "E1^E4", "E2",  "E5",  "L2",  "L1",  "E6",  "E7"),
  start = as.numeric(c(1,   1,    1892,  2986,  3373,  4775,  7125,  7604)),
  end   = as.numeric(c(1950, 2756, 2989,  3237,  4794,  6292,  7601,  7900))
)

build_gene_counts <- function(vcf_dt, patient_label) {
  dt <- copy(genes_filtered)
  dt[, variant_count := sapply(seq_len(.N), function(i) {
    uniqueN(vcf_dt[POS >= dt$start[i] & POS <= dt$end[i], variant_id])
  })]
  dt[, Patient := patient_label]
  return(dt)
}

# Subset per patient then count unique filtered variants
gf_H <- build_gene_counts(vcf_filtered2[Patient == "H"], "H")
gf_A <- build_gene_counts(vcf_filtered2[Patient == "A"], "A")
gf_E <- build_gene_counts(vcf_filtered2[Patient == "E"], "E")
gf_G <- build_gene_counts(vcf_filtered2[Patient == "G"], "G")
gf_F <- build_gene_counts(vcf_filtered2[Patient == "F"], "F")

combined_filtered <- rbind(gf_H, gf_A, gf_E, gf_G, gf_F)

# Order genes by total filtered variant count for a clean x-axis
# Set gene order manually
gene_order_filtered <- c("E1^E4", "E1", "E2", "E5", "L2", "L1", "E6", "E7")

combined_filtered[, gene := factor(gene, levels = gene_order_filtered)]

# --- Plot: stacked bar of filtered unique variants per gene ---
ggplot(combined_filtered, aes(x = gene, y = variant_count, fill = Patient)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(
    x = "Gene",
    y = "Number of unique variants",
    title = "Non-ubiquitous variant counts per gene (Moderate/High impact score)",
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



################TABLE OF FILTERED UNIQUE VARIANTS################

# Extract all unique variants that pass both filters
# with their gene annotation, patient, and relevant VCF fields

# First, get one representative row per unique variant per patient
# (taking the first occurrence across timepoints)
vcf_filtered2_unique <- vcf_filtered2[,
                                      .SD[1],
                                      by = .(Patient, variant_id)
]

# Annotate each variant with its gene location
# A variant can overlap multiple genes (e.g. E1 and E1^E4 share coordinates)
# so we label all overlapping genes, comma-separated

annotate_genes <- function(pos) {
  hits <- genes_filtered[pos >= start & pos <= end, gene]
  if (length(hits) == 0) return("intergenic")
  return(paste(hits, collapse = "/"))
}

vcf_filtered2_unique[, Gene := sapply(POS, annotate_genes)]

# Select and tidy the columns for the final table
variant_table <- vcf_filtered2_unique[, .(
  Patient,
  Gene,
  Position  = POS,
  Ref       = REF,
  Alt       = ALT,
  Mutation  = paste0(REF, ">", ALT),
  QUAL,
  Sample_first_seen = Sample
)][order(Patient, Gene, Position)]

print(variant_table)

# --- Save to CSV ---
write.csv(variant_table, "filtered_unique_variants.csv", row.names = FALSE)

# --- Pretty HTML table (optional, opens in viewer) ---
if (requireNamespace("knitr", quietly = TRUE) &&
    requireNamespace("kableExtra", quietly = TRUE)) {
  library(knitr)
  library(kableExtra)
  
  variant_table %>%
    kable(
      caption = "Unique variants passing both filters (clonal and artefact variants removed)",
      align   = c("c","c","r","c","c","c","r","c")
    ) %>%
    kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width        = FALSE,
      font_size         = 12
    ) %>%
    column_spec(1, bold = TRUE) %>%
    column_spec(3, monospace = TRUE) %>%
    column_spec(6, bold = TRUE, color = "firebrick") %>%
    row_spec(0, bold = TRUE, background = "#f0f0f0") %>%
    print()
}





################SANITY CHECK COUNTS TABLE################

sanity_check <- combined_filtered[, .(
  Patient, Gene = gene, Variant_Count = variant_count
)][order(Patient, Gene)]

# Wide format - patients as columns, genes as rows
sanity_wide <- dcast(sanity_check, Gene ~ Patient, value.var = "Variant_Count")
sanity_wide[, Row_Total := rowSums(.SD, na.rm = TRUE), .SDcols = patterns("^[A-Z]$")]

# Add column totals row
col_totals <- sanity_wide[, lapply(.SD, sum, na.rm = TRUE), .SDcols = -"Gene"]
col_totals[, Gene := "TOTAL"]
sanity_wide <- rbind(sanity_wide, col_totals, fill = TRUE)

print(sanity_wide)
