################################################################
#####               Pathway Enrichment Analysis
####                   using cluterProfiler()
##
################################################################
###     Script to perform Over-expression analysis and 
###             Pathway Enrichment Analysis. 
##
##   Author: Carl M. Hurt                Date: 04/11/2025
################################################################
#
#
##  Clear the environment
rm(list = ls(all.names = TRUE))
gc()
options(prompt = "R>: ")

##  Set directory paths.
getwd()

#   Base directory for all related scripts GSE18803 work
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE249643 - DRG_SN Paclitaxel Neuropathy"

#   Location within working directory for data files (data)
data_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE249643 - DRG_SN Paclitaxel Neuropathy/data"

#   Location within working directory for results of analysis
#       files (results/)
results_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE249643 - DRG_SN Paclitaxel Neuropathy/results"

#   Location of the background genes bk_gd_path 
bkgd_genes <- "~/R Programming Workspace/Bioinfo Projects/bkgd_genes"
#   Location of path to working downloaded background genes,

#   Make the above path scripts one line for each before 
#       attempting to execute them. 
setwd(base_path)

#  Libraries Required:
library(clusterProfiler)
library(tidyverse)
library(org.Mm.eg.db)
library(AnnotationDbi)
library("forstringr")

#   Graphic packages:
library(pheatmap)
library(DOSE)
library(enrichplot)
library(ggupset)

##  Read gene annotation files obtained from ?????
#       micro-array or hi-throughput RNA Seq platform.
setwd(results_path)
getwd()

##  Read features data into an object. 
gene_annot <- read.csv("annot_feat.csv") 
head(gene_annot) |> view()
colnames(gene_annot)

##  Subset object, gene_annot, with useful columns like
#       c(ID, Gene Symbol, ENTREZ_GENE_ID, ENSEMBL_ID, REF_SEQ)
gene_annot <- gene_annot[ , -1]
gene_annot <- as.data.frame(gene_annot)
gene_annot |> head(1)

##  Extract ENSEMBL and RefSeq gene ids and SYMBOL IDs 
#       from mrna_assignment. 
gene_annot <- gene_annot |> 
    mutate(
        ENSEMBL = str_extract(gene_annot$mrna_assignment,
                              "ENSMUS\\w+"),
        RefSeq  = str_extract(gene_annot$mrna_assignment,
                              "NM_\\w+"),
    SYMBOL_temp = str_extract(gene_annot$mrna_assignment,
                              "[(]\\w+[)]\\, ")
    )

##  Clean up SYMBOL_temp - Removeing "() and ",". Create a new
##      variable, SYMBOL.
gene_annot <- gene_annot |> 
    mutate(
        SYMBOL  = str_extract(gene_annot$SYMBOL_temp,
                              "\\w+")
    )
##  Remove variable, SYMBOL_temp. 
colnames(gene_annot) 
gene_annot <- gene_annot[ , -5]
gene_annot |> head(1)


##  Read gene expression analysis data sets and adjusts the 
#       column names. 
de_genes <-read_csv("de_genes.csv")
de_genes <- as.data.frame(de_genes)
head(de_genes) |> view()
colnames(de_genes) <- c("ID", "Ptx_SNI_vs_naive_SNI", 
        "Ptx_DRG_vs_naive_DRG","AveExpr", "F", 
        "P.Value", "adj.P.Val")
de_genes |> head()

##  Coefficient 1 is Ptx_SNI vs naive_SNI expression analysis.
de_genes_coef1 <-read_csv("de_genes_coef1.csv")
de_genes_coef1 <- as.data.frame(de_genes_coef1)
head(de_genes_coef1)|> view()
colnames(de_genes_coef1) <- c("ID", "logFC", "AveExpr", "t", 
                              "P.Value", "adj.P.Val", "B")
head(de_genes_coef1)

##  Coefficient 2 is Ptx_DRG vs naive_DRG expression analysis.
de_genes_coef2 <-read_csv("de_genes_coef2.csv")
de_genes_coef2 <- as.data.frame(de_genes_coef2)
head(de_genes_coef2) |> view()
colnames(de_genes_coef2) <- c("ID", "logFC", "AveExpr", "t", 
                              "P.Value", "adj.P.Val", "B")
head(de_genes_coef2)

##
gene_annot |> head() |> view()
gene_annot[which(is.na(gene_annot$SYMBOL)), ] 
gene_annot[which(is.na(gene_annot$RefSeq)), ]  
gene_annot[which(is.na(gene_annot$ENSEMBL)), ] 

count(gene_annot[is.na(gene_annot$SYMBOL), ]) # Returns 1160
count(gene_annot[is.na(gene_annot$RefSeq), ]) # Returns 1702
count(gene_annot[is.na(gene_annot$ENSEMBL), ]) # Returns 415

gene_annot[c(39,60,201,206,210), ]

gene_annot |> head() |> view()

##  Obtain gene symbols from ENSEMBL and RefSeq 
keytypes(org.Mm.eg.db)

mapIds(org.Mm.eg.db, keys = gene_annot$RefSeq, 
       keytype = "REFSEQ", column = "SYMBOL") |> head()

mapIds(org.Mm.eg.db, keys = gene_annot$ENSEMBL, 
       keytype = "ENSEMBL", column = "SYMBOL") |> head()


bitr(gene_annot$RefSeq, fromType = "REFSEQ", 
     toType = "SYMBOL", OrgDb = "org.Mm.eg.db",
     drop = FALSE) |> head() |> view()

bitr(gene_annot$ENSEMBL, fromType = "ENSEMBL", 
     toType = "SYMBOL", OrgDb = "org.Mm.eg.db",
     drop = FALSE) |> head()

##  Join the data frames de_genes and gene annotation
de_genes <- left_join(de_genes, gene_annot, 
                     by = "ID", keep = TRUE)
de_genes <- as.data.frame(de_genes)
which(de_genes$ID.x != de_genes$ID.y) # Verify join correct
de_genes |> head() |> view()
de_genes <- de_genes[ , -9]
nrow(de_genes)

 
"Ptx_DRG_vs_naive_DRG"


##  Join the de_genes_coef1 (Ptx_SNI_vs_naive_SNI) and gene 
#       annot data frames
de_genes_coef1 <- left_join(de_genes_coef1, gene_annot, 
                      by = "ID", keep = TRUE)
de_genes_coef1 <- as.data.frame(de_genes_coef1)
de_genes_coef1 |> head() |> view()
which(de_genes_coef1$ID.x != de_genes_coef1$ID.y) # Verify join 
#       correct
de_genes_coef1 |> head() |> view()
de_genes_coef1 <- de_genes_coef1[ , -9]
de_genes_coef1 |> head() |> view()
nrow(de_genes_coef1)

##  Join the de_genes_coef2 (Ptx_DRG_vs_naive_DRG) and 
#       gene annot data frames
de_genes_coef2 <- left_join(de_genes_coef2, gene_annot, 
                            by = "ID", keep = TRUE)
de_genes_coef2 <- as.data.frame(de_genes_coef2)
de_genes_coef2 |> head() |> view()
which(de_genes_coef2$ID.x != de_genes_coef2$ID.y) # Verify join correct
de_genes_coef2 |> head() |> view()
de_genes_coef2 <- de_genes_coef2[ , -9]
de_genes_coef2 |> head() |> view()
nrow(de_genes_coef2)

##  Obtain the significant genes that are present in the 
#       differentially expressed data set
#
##  Subset de_genes_coef1 (Ptx_SNI_vs_naive_SNI) significant #
#       upward expressing gene.
colnames(de_genes_coef1)
genes_coef1_up <- de_genes_coef1[de_genes_coef1$logFC > 0 &
                    de_genes_coef1$adj.P.Val < 0.05, ] 
is.na(genes_coef1_up$SYMBOL) |> which() 
head(genes_coef1_up)
count(genes_coef1_up[is.na(genes_coef1_up$SYMBOL), ])
nrow(genes_coef1_up)
write.csv(genes_coef1_up, "genes_coef1_up.csv")

##  Subset de_genes_coef1 (Ptx_SNI_vs_naive_SNI) significant 
#       downward expressing gene. 
colnames(de_genes_coef1)
genes_coef1_dn <- de_genes_coef1[de_genes_coef1$logFC < 0 &
                     de_genes_coef1$adj.P.Val < 0.05, ] 
is.na(genes_coef1_dn$SYMBOL) |> which() 
head(genes_coef1_dn) |> view()
count(genes_coef1_dn[is.na(genes_coef1_dn$SYMBOL), ])
nrow(genes_coef1_dn)
write.csv(genes_coef1_dn, "genes_coef1_dn.csv")

##  Subset de_genes_coef2 (Ptx_DRG_vs_naive_DRG) significant 
#       upward expressing gene.
colnames(de_genes_coef2)
genes_coef2_up <- de_genes_coef2[de_genes_coef2$logFC > 0 &
                           de_genes_coef2$adj.P.Val < 0.05, ] 
is.na(genes_coef2_up$SYMBOL) |> which() 
head(genes_coef2_up) |> view()
count(genes_coef2_up[is.na(genes_coef2_up$SYMBOL), ])
nrow(genes_coef2_up)
write.csv(genes_coef2_up, "genes_coef2_up.csv")

##  Subset de_genes_coef2 (Ptx_DRG_vs_naive_DRG) significant 
#       downward expressing gene. 
colnames(de_genes_coef2)
genes_coef2_dn <- de_genes_coef2[de_genes_coef2$logFC < 0 &
                            de_genes_coef2$adj.P.Val < 0.05, ] 
is.na(genes_coef2_dn$SYMBOL) |> which() 
head(genes_coef2_dn)
count(genes_coef2_dn[is.na(genes_coef2_dn$SYMBOL), ])
nrow(genes_coef2_dn)
write.csv(genes_coef2_dn, "genes_coef2_dn.csv")

##  Cluster Profiler - Pathway Enrichment Analysis for
#       Biological Processes (BP).  
#   Note: The data set are derived from rat RNA.
#       Organism data base rat (coded - Rn) - OrgDb.Rn.eg.db 
keytypes(org.Mm.eg.db)

## Up regulation of gene expression - Enrichment Analysis
#       Biological Process Analysis
genes_coef1_up_BP <- enrichGO(gene = genes_coef1_up$SYMBOL,
                         OrgDb = "org.Rn.eg.db",
                         keyType = "SYMBOL",
                         ont = "BP",
                         universe = de_genes$SYMBOL)
##
genes_coef1_up_BP1 <- as.data.frame(genes_coef1_up_BP)
write.csv(genes_up_BP1, "genes_coef1_up_BP.csv")

genes_coef1_up_BP

##
barplot(genes_coef1_up_BP)

##
dotplot(genes_coef1_up_BP, showCategory = 10)

##
cnetplot(genes_coef1_up_BP)

##
heatplot(genes_coef1_up_BP, showCategory = 5)

##
upsetplot(genes_coef1_up_BP)

##
genes_coef1_up_BP2 <- pairwise_termsim(genes_coef1_up_BP)

##
emapplot(genes_coef1_up_BP2)

##
treeplot(genes_coef1_up_BP2)


###
genes_coef1_dn_BP <- enrichGO(gene = genes_coef1_dn$SYMBOL,
                         OrgDb = "org.Rn.eg.db",
                         keyType = "SYMBOL",
                         ont = "BP",
                         universe = de_genes$SYMBOL)

#
genes_coef1_dn_BP1 <- as.data.frame(genes_coef1_dn_BP)
write.csv(genes_coef1_dn_BP1, "genes_coef1_dn_BP.csv")

##
barplot(genes_coef1_dn_BP)

##
dotplot(genes_coef1_dn_BP, showCategory = 15)

##
cnetplot(genes_coef1_dn_BP)

##
heatplot(genes_coef1_dn_BP, showCategory = 4)

##
upsetplot(genes_coef1_dn_BP)

genes_coef1_dn_BP2 <- pairwise_termsim(genes_coef1_dn_BP)

##
emapplot(genes_coef1_dn_BP2)

##
treeplot(genes_coef1_dn_BP2)




















