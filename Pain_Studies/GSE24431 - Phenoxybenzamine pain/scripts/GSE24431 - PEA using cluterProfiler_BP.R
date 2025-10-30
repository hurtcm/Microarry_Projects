################################################################
#####               Pathway Enrichment Analysis
####                   using cluterProfiler()
##
################################################################
###     Script to perform Overexpression analysis and 
###         Pathway Enrichment Analysis. 
##
##   Author: Carl M. Hurt                Date: 04/11/2025
################################################################
#
#
##  Clear the environment
rm(list = ls(all.names = TRUE))
gc()
options(prompt = "R>:")

##  Set directory paths.
getwd()

#   Base directory for all related scripts GSE18803 work
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE24431 - Phenoxybenzamine pain"

#   Location within working directory for data files (data)
data_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE24431 - Phenoxybenzamine pain/data"

#   Location within working directory for results of analysis
#       files (results/)
results_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE24431 - Phenoxybenzamine pain/results"

#   Location of the background genes bk_gd_path 
bkgd_genes <- "~/R Programming Workspace/Bioinfo Projects/bkgd_genes"
#   Location of path to working downloaded background genes,

#   Make the above path scripts one line for each before 
#       attempting to execute them. 
setwd(base_path)

#  Libraries Required:
library(clusterProfiler)
library(tidyverse)
library(org.Rn.eg.db)
library(AnnotationDbi)

#   Graphic packages:
library(pheatmap)
library(DOSE)
library(enrichplot)
library(ggupset)

##  Read gene annotation files obtained from ?????
#       micro-array or hi-throughput RNA Seq platform.
setwd(data_path)
getwd()

##  Read features data into an object. 
gene_annot <- read.csv("GSE24431_fData.csv") 
head(gene_annot) |> view()
colnames(gene_annot)

##  Subset object, gene_annot, with useful columns like
#       c(ID, REF_SEQ, Gene Symbol, ENSEMBL_ID)
gene_annot <- gene_annot[ , c( 2, 8, 11, 14)]
    
##  Read gene expression analysis data.  
setwd(results_path)
de_genes <-read.csv("de_genes.csv")
nrow(de_genes)
de_genes <- as.data.frame(de_genes)
head(de_genes)

##  Make adjustments to the column names. 
#       Note list below as possible choices. 
colnames(de_genes) <-  c("ID", "logFC", "AveExpr", "t", 
                     "p_value", "adj_p_val", "B")
colnames(de_genes)

##  Join the data frames de_genes and gene annotation
de_genes <- left_join(de_genes, gene_annot, 
                     by = "ID", keep = TRUE)
which(de_genes$ID.x != de_genes$ID.y) # Verify join correct
head(de_genes)
##  Obtain the significant genes that are present in the 
#       differentially expressed data set
#
##  Subset significant upward expressing gene.
genes_up <- de_genes[de_genes$logFC > 0 &
                    de_genes$adj_p_val < 0.05, ]
is.na(genes_up$ENTREZ_GENE_ID) |> which() 
head(genes_up)
genes_up[is.na(genes_up$ENTREZ_GENE_ID), ]
write.csv(genes_up, "genes_up.csv")

##  Subset significant downward expressing gene. 
genes_dn <- de_genes[de_genes$logFC < 0 &
                de_genes$adj_p_val < 0.05, ]
is.na(genes_dn$ENTREZ_GENE_ID) |> which()
genes_dn[is.na(genes_dn$ENTREZ_GENE_ID), ]
write.csv(genes_dn, "genes_dn.csv")

##  Cluster Profiler - Pathway Enrichment Analysis for
#       Biological Processes (BP).  
#   Note: The data set are derived from rat RNA.
#       Organism data base rat (coded - Rn) - OrgDb.Rn.eg.db 
keytypes(org.Rn.eg.db)

## Up regulation of gene expression - Enrichment Analysis
#       Biological Process Analysis
genes_up_BP <- enrichGO(gene = genes_up$SYMBOL,
                         OrgDb = "org.Rn.eg.db",
                         keyType = "SYMBOL",
                         ont = "BP",
                         universe = de_genes$SYMBOL)
##
genes_up_BP1 <- as.data.frame(genes_up_BP)
write.csv(genes_up_BP1, "genes_up_BP.csv")

##
barplot(genes_up_BP)

##
dotplot(genes_up_BP, showCategory = 15)

##
cnetplot(genes_up_BP)

##
heatplot(genes_up_BP, showCategory = 10)

##
upsetplot(genes_up_BP)

##
genes_up_BP2 <- pairwise_termsim(genes_up_BP)

##
emapplot(genes_up_BP2)

##
treeplot(genes_up_BP2)


###
genes_dn_BP <- enrichGO(gene = genes_dn$SYMBOL,
                         OrgDb = "org.Rn.eg.db",
                         keyType = "SYMBOL",
                         ont = "BP"
                         universe = de_genes$SYMBOL)

#
genes_dn_BP1 <- as.data.frame(genes_dn_BP)
write.csv(genes_dn_BP1, "genes_dn_BP.csv")

##
barplot(genes_dn_BP)

##
dotplot(genes_dn_BP, showCategory = 15)

##
cnetplot(genes_dn_BP)

##
heatplot(genes_dn_BP, showCategory = 10)

##
upsetplot(genes_dn_BP)

genes_dn_BP2 <- pairwise_termsim(genes_dn_BP)

##
emapplot(genes_dn_BP2)

##
treeplot(genes_dn_BP2)




















