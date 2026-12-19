# Author        : Jeong-Woon, Park
# Created Date  : 2020-09-21
# Modified Date : 2026-12-12
# Environment   : R 4.0.2 -> R 4.6.2 (2026-12-12)

# Setup & Packages
set.seed(20261212)
packages <- c("data.table", "tidyverse", "stringr", "ChAMP")
lapply(packages, library, character.only = TRUE)

# Load the EPIC Chip dataset & Filtering
GSE129428 <- champ.load(directory = ".", arraytype = "EPIC", force = TRUE)

# Check the dataset.
typeof(GSE129428)
names(GSE129428)

# Explore the genomic feature distribution of the filtered CpG probes using CpG.GUI or champ.QC
CpG.GUI(CpG = rownames(GSE129428$beta), arraytype = "EPIC")

# Explore the sample-level quality of the filtered data using QC.GUI or champ.QC
QC.GUI(beta = GSE129428$beta, pheno = GSE129428$pd$Sample_Group, arraytype = "EPIC")
#champ.QC(beta = GSE129428$beta, pheno = GSE129428$pd$Sample_Group, resultsDir = "QC_Result")

# Normalization
GSE129428_Norm_beta <- champ.norm(beta = GSE129428$beta, arraytype = "EPIC", cores = 8)

# Check technical batch effects (Array, Slide)
GSE129428$pd$Slide <- as.character(GSE129428$pd$Slide)
champ.SVD(beta = as.data.frame(GSE129428_Clean$Norm_beta), 
          pd = GSE129428_Clean$pd %>% select(Array, Slide))

# Run ComBat to remove technical batch effects (Slide) while preserving Sample_Group.
GSE129428_final_beta <- champ.runCombat(beta = GSE129428_Norm_beta, 
                                        pd = GSE129428$pd, 
                                        variablename = "Sample_Group", 
                                        batchname = c("Slide", "Array"), logitTrans = FALSE)

# Identify Differential Methylation Positions (DMP)
myDMP  <- champ.DMP(beta = GSE129428_final_beta, 
                    pheno = GSE129428$pd$Sample_Group,
                    compare.group = c("Control", "Bipolar"),
                    arraytype = "EPIC")

# Explore the differentially methylated probes (DMPs) and their genomic features using DMP.GUI function.
DMP.GUI(DMP = myDMP, beta = GSE129428_final_beta, pheno = GSE129428$pd$Sample_Group, arraytype = "EPIC")

# Identify Differential Methylation Region (DMR)
myDMR <- champ.DMR(beta = GSE129428_final_beta, 
                   pheno = GSE129428$pd$Sample_Group,
                   compare.group = c("Control", "Bipolar"),
                   arraytype = "EPIC", cores = 1)

# Explore the differentially methylated regions (DMRs) and regional methylation patterns using DMR.GUI() function.
DMR.GUI(DMR = myDMR, beta = GSE129428_final_beta, pheno = GSE129428$pd$Sample_Group, arraytype = "EPIC")

# Perform gene set enrichment analysis on significant DMPs and DMRs using champ.GSEA() function.
myGSEA <- champ.GSEA(beta = GSE129428_final_beta,
                     pheno = GSE129428$pd$Sample_Group,
                     DMP = myDMP[[1]], DMR = myDMR,
                     adjPval = 0.05, method = "fisher", arraytype = "EPIC")

# Estimate Copy Number Variation (CNV) using ChAMP's champ.CNA function.
myCNA <- champ.CNA(intensity = GSE129428_final_beta, 
                   pheno = GSE129428$pd$Sample_Group,
                   controlGroup = "Control",
                   sampleCNV = FALSE,
                   arraytype = "EPIC")
