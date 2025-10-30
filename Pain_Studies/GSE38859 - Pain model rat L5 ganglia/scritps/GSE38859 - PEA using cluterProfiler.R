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
##  GSE38859 - Pain model rat L5 injury
#
##  Clear the environment
rm(list = ls(all.names = TRUE))
gc()
options(prompt = "R>:")

##  Set directory paths.
getwd()

#   Base directory for all related scripts GSE18803 work
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE38859 - Pain model rat L5 ganglia"

#   Location within working directory for data files (data)
data_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE38859 - Pain model rat L5 ganglia/data"

#   Location within working directory for results of analysis
#       files (results/)
results_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE38859 - Pain model rat L5 ganglia/results"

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

##  Read data into an object. 
setwd(data_path)
gene_annot <- read_csv("GSE38859_fData.csv")
head(gene_annot) |> view()
colnames(gene_annot)

##  Subset gene_annot columns: ID, gene_assignment, 
#       mrna_assignment
gene_annot <- gene_annot[ ,c(2, 11, 12)]
gene_annot |>  head(10) |> view()

##  gene_annot object has multiple variables within 
#       gene_assignment. 
##  Extract REF_SEQ ID, ENSEMBL ID, AND GENE_SYMBOL from 
#       gene_assignment variable and make separate variables.  
gene_annot <- 
    gene_annot |> 
    mutate(
        REF_SEQ = str_extract(gene_annot$gene_assignment,
                               "NM\\w+"),
        ENSEMBL = str_extract(gene_annot$gene_assignment,
                              "ENS\\w+"),
        temp = str_remove(gene_annot$gene_assignment, 
                          "NM\\w+"),
        GENE_SYMBOL = str_extract(temp, "\\w+")
    )

colnames(gene_annot)
gene_annot <- gene_annot[ , c(1, 4, 5, 7)] 
gene_annot |>  head(10) |> view()

##  Read gene expression analysis data.  
setwd(results_path)
de_genes <-read_csv("de_genes.csv")
nrow(de_genes)
de_genes <- as.data.frame(de_genes)
head(de_genes)

##  Make adjustments to the column names. 
#       Note list below: to choose from. 
colnames(de_genes) <-  c("ID", "logFC", "AveExpr", "t", 
                     "p_value", "adj_p_val", "B")
colnames(de_genes)

##  Join the data frames de_genes and gene annotation
de_genes <- left_join(de_genes, gene_annot, 
                     by = "ID", keep = TRUE)
which(de_genes$ID.x != de_genes$ID.y) # Verify join correct
de_genes |> head(10) |> view()
##  Save de_genes with annotations as de_genes_annot.csv
setwd(results_path)
write.csv(de_genes, "de_genes_annot.csv", row.names = TRUE)
de_genes <- read.csv("de_genes_annot.csv")
## Gene IDs available 
keytypes(org.Rn.eg.db) # "REFSEQ", "SYMBOL", "ENSEMBL"

##  Obtain the significant genes that are present in the 
#       differentially expressed data set
#
##  Subset significant downward expressing gene.
genes_up <- de_genes[de_genes$logFC > 0 &
                    de_genes$adj_p_val < 0.05, ]
head(genes_up)
genes_up <- as.data.frame(genes_up)
nrow(genes_up)
#nrow(na.omit(genes_up)) 

##  Save up regulated genes 
write.csv(genes_up, "genes_up.csv", row.names = TRUE)

#   Identify the number of missing gene annotations for ENSEMBL 
#       and REF_SEQ
sum(is.na(genes_up$ENSEMBL)) # Returns 62 missing values
sum(is.na(genes_up$REF_SEQ)) # Returns 23 missing values

##  Subset significant downward expressing gene. 
genes_dn <- de_genes[de_genes$logFC < 0 &
                de_genes$adj_p_val < 0.05, ]
head(genes_dn)
nrow(genes_dn)
#nrow(na.omit(genes_dn))

#   Identify the number of missing gene annotations for ENSEMBL 
#       and REF_SEQ
sum(is.na(genes_dn$ENSEMBL)) # Returns 53 missing values.
sum(is.na(genes_dn$REF_SEQ)) # Returns 70 missing values.

##  Cluster Profiler - Pathway Enrichment Analysis for
#       Biological Processes (BP).  
#   Note: The data set are derived from rat RNA.
#       Organism data base rat (coded - Rn) - OrgDb.Rn.eg.db 

## Up regulation of gene expression - Enrichment Analysis
#       Biological Process (BP) Analysis
genes_up_BP <- enrichGO(gene = genes_up$GENE_SYMBOL,
                         OrgDb = "org.Rn.eg.db",
                         keyType = "SYMBOL",
                         universe = de_genes$GENE_SYMBOL)

##  Write GO enrichment analysis - BP (Biological Processes) 
genes_up_BP1 <- as.data.frame(genes_up_BP)
write.csv(genes_up_BP1, "genes_up_BP", row.names = TRUE)
rm(genes_up_BP1)

##
barplot(genes_up_BP, showCategory = 10)

##
dotplot(genes_up_BP, showCategory = 15)

##
cnetplot(genes_up_BP)

##
heatplot(genes_up_BP)

##
upsetplot(genes_up_BP)

genes_up_BP2 <- pairwise_termsim(genes_up_BP)

##
emapplot(genes_up_BP2)

##
treeplot(genes_up_BP2)

## Down regulation of gene expression - Enrichment Analysis
#       Biological Process (BP) Analysis
genes_dn_BP <- enrichGO(gene = genes_dn$GENE_SYMBOL,
                         OrgDb = "org.Rn.eg.db",
                         keyType = "SYMBOL",
                         ont = "BP",
                         universe = de_genes$GENE_SYMBOL)

#
setwd(results_path)
genes_dn_BP1 <- as.data.frame(genes_dn_BP)
write.csv(genes_dn_BP1, "genes_dn_BP.csv", row.names = TRUE)
rm(genes_dn_BP1)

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




















