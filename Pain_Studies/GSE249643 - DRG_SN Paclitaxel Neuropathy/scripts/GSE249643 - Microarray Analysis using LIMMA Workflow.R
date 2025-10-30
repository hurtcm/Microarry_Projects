################################################################
####       Microarray Analysis of Data Set: GSE249643       ####
####                      LIMMA Method                      ####
####                                                        ####
##                                                            ##
##  Author: Carl M. Hurt                                      ##
##  Date: 03-21-2025                                          ##
################################################################
#   Platform: GPL23038 15 Samples;
#       Clariom S Mouse Microarray technology 
#   Downloaded data: CEL 
#   Data Source: Gene Expression Omnibus data base. 
#   Project Titles:Title	Transcriptomic landscape of the 
#       Dorsal Root Ganglia (DRG) and the Sciatic Nerve (SN) 
#       in a mouse model of Paclitaxel-Induced Peripheral 
#       Neuropathy (PIPN)
################################################################   
#   Overall project design: In this study, we chose to use
#       Clariom S Mouse Microarray technology due to its 
#       advantages such as standardization, reproducibility, 
#       the ability to profile the expression of known genes 
#       with approximately 22 probes per transcript, quick and 
#       robust analysis, and well-characterized sensitivity and 
#       dynamic range. We compared the transcriptomes of the 
#       dorsal root ganglia (DRG) and sciatic nerve (SN) 
#       in a mouse model of peripheral neuropathy. The groups 
#       in our study included DRG-Naive, DRG-Ptx, SN-Naive, 
#       and SN-Ptx, with each group consisting of three arrays. 
#       For the analysis of each microarray, RNA was isolated 
#       from six tissue samples, which included both right and 
#       left DRG or SN samples from three mice, resulting in 
#       the pooling of six tissue samples per microarray.
################################################################
#
##  Clear Memory and set options for prompt
rm(list = ls(all.names = TRUE))
gc()
getwd()
options(prompt ="R:> ")

#   Setting working paths:
#   Base directory for all projects.
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies"
#   Location of path to working directory for scripts, 
#       notes, and documents (GSE24963).
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE249643 - DRG_SN Paclitaxel Neuropathy"

#   Location within working directory for data files (/data)
data_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE249643 - DRG_SN Paclitaxel Neuropathy/data"

#   Location within working directory for results of analysis
#       files (results/)
results_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE249643 - DRG_SN Paclitaxel Neuropathy/results"

#   Location of the background genes bk_gd_path 
bkgd_genes <- "~/R Programming Workspace/Bioinfo Projects/bkgd_genes"

setwd(base_path)

#  Libraries Required:
library(GEOquery)
library(pheatmap)
library(tidyverse)
library(ggrepel)
library(limma)
library(umap)

 ################################################################
##  Retrieve GSE249633 dataset using GetGEO(), function
my_data <- "GSE249643"
gse <- getGEO(my_data)
gse # Returns: Large list (GSE249643_series_matrix.txt.gz) 

##  Check the number of platforms used in GSE##### data set.
##      Change gse into an expression set.
length(gse) # Returns: 1 for single platform.
gse <- gse[[1]] # Extraction of the gene data set
gse # Returns: ExpressionSet (storageMode: lockedEnvironment)

##  Extract and save the sub-components of expression set
#       in the data directory with data_path.
GSE249643_pData <- pData(gse) # Returns: Phenotype data  
#   (sample information). Each sample has a GSM###### 
#   for a particular sample that has associated information.
GSE249643_pData
write.csv(GSE249643_pData, file =  "data/GSE249643_pData.csv")

#
GSE249643_fData <- fData(gse) # Returns: Features data 
#   (feature ID and Gene annotations)
GSE249643_fData |> head(10) |> view()
write.csv(GSE249643_fData, file = "data/GSE249643_fdata.csv")

#
GSE249643_exprs <- exprs(gse) # Returns: The expression data set.
GSE249643_exprs
write.csv(GSE249643_exprs, file = "data/GSE249643_exprs.csv")

################################################################
##  Preprocessing analysis of the data to determine if any 
##      normalization as been done to the downloaded data set.
pData(gse)$data_processing[1] # Returns: Each transcript was 
#   measured with a median of 22 probes. Raw microarray data 
#   were analyzed with the Transcriptome Analysis Console (TAC) 
#   Software (ThermoFisher Scientific). Microarray data 
#   containing 22 206 tested transcripts." 

##  Evaluate the dataset expression to insure normalized 
#       by log2 tranformation. 
quantile(exprs(gse), na.rm = TRUE) # Return: 0%: 3.79; 
#   25%: 7.40; 50%: 8.50; 75%: 9.77; 100%: 20.08.
#              
#   Highest quantile is ~20.08 & below 50 so log2 tranformed
#   Run: exprs(gse) <- log2(exprs(gse)) if not log2 tranformed.
#   Verify log2 transformed data expression below 50. 
#
summary(exprs(gse)) # Returns quantile for each sample. No NAs!


#   Graph data to verify normalized with box plot
boxplot(exprs(gse), outline = FALSE) # Omits outliers
boxplot(exprs(gse), outline = TRUE) # Retains outliers

################################################################
##  Obtain sample information about data set. 
sample_info <- pData(gse) # Returns the sample information.
head(sample_info)
sample_info
names(sample_info)
sample_info$title
nrow(sample_info)
sample_info <- sample_info[1:12, ] # Removed last 3 rows. They
#   control cell line. 
sample_info |> head(3)

#   Assign each observation to groups to new variables names.
cond <- "" # Variable 1
tissue <- "" # Variable 2 if needed.
#   Use a for loop to change create groups from data titles
i <- 1
for(i in 1:nrow(sample_info)) {
    if(str_detect(sample_info$title[i], "Ptx")) 
        {cond[i] <- "Ptx"}
    if(str_detect(sample_info$title[i], "Nai"))
        {cond[i] <- "naive" 
    }
    if(str_detect(sample_info$title[i], "DRG")) 
    {tissue[i] <- "DRG"}
    if(str_detect(sample_info$title[i], "SN"))
    {tissue[i] <- "SNI" 
    }
}

##  Experimental data set of DRG and SNI are in the first 
#       12 rows of the 15 rows. Removing the last 3 rows. 
#   Expressions set will have 12 samples
GSE249643_exprs <- GSE249643_exprs[ , 1:12]
ncol(GSE249643_exprs)
GSE249643_exprs |> head() |> view()

#   Create new column and row names for correlation matrix.
head(tissue)
head(cond)
sample_info1 <- cbind(cond, tissue) 
sample_info1

#   Paste pieces together cond and tissue with a "_" as a  
#       separator. 
sample_info2 <- paste(sample_info1[ , 1], sample_info1[ , 2],
                                           sep = "_")
sample_info2 # Composite variable with two components.

################################################################
##                  Quality Control Analysis                  ##
##  Examine correlations between the groups with Heat map  and 
##      PCA grouping. 
cor_matrix <- cor(GSE249643_exprs, use = "c") # Argument use = "c"
#   catches any errors due to missing values allows cor() to 
#   run to completion. 
##  Generate a heat map of the cor_matrix.
pheatmap(cor_matrix, 
         main = "Correlation Heatmap of Gene Expression")

colnames(as.data.frame(cor_matrix))
##  Change column names for pheatmap.
cor_matrix <- data.frame(cor_matrix)
nrow(cor_matrix)
length(sample_info2)
colnames(cor_matrix) <- sample_info2
#rownames(cor_matrix) <- sample_info2
cor_matrix
## Redo heatmap with new column and row names.
pheatmap(cor_matrix, 
         main = "Correlation Heatmap of Gene Expression")

################################################################
## PCA cluster analysis and  graphical presentation  
?prcomp
pca <- prcomp(t(GSE249643_exprs))
pca

##  Conver1 sample_info1 into a data fame and add 
sample_info1 <- data.frame(sample_info1)
pca_sample <- 
    paste(sample_info1$cond, sample_info1$tissue, 
                    sep = "_")
pca_sample
#   Add a variable pca_sample to sample info1
sample_info1$pca_sample <- pca_sample
sample_info1
pca$x |> view() 
dim(pca$x) # Returns: 12 x 12 cluster analysis similar 
#   to correlation matrix with columns assigned as PC1:PC12
#       rows/samples as the 12 GSM numbers fo the samples.

##  PCA cluster analysis with all groups and both ages
#       of rats included.
#   Binding pca_sample to pca$x (maxtrix) and using PC1
#       PC2 for graphing the data set.
#   PCA Graph of PC1 vs PC2 of data set
cbind(sample_info, pca$x) |>  
    ggplot(aes(x = PC1, y=PC2, col = pca_sample, 
               label=paste("", pca_sample))) +
    geom_point() + 
    geom_text_repel()

##  Graphic PCA cluster Analysis with DRG alone. 
cbind(sample_info1, pca$x) |> 
    filter(tissue == "DRG") |>
    ggplot(aes(x = PC1, y=PC2, col = pca_sample, 
               label=paste("", pca_sample))) +
    geom_point() + 
    geom_text_repel()

## PCA Cluster Analysis with SNI alone.
cbind(sample_info1, pca$x) |> 
    filter(tissue == "SNI") |> 
    ggplot(aes(x = PC1, y=PC2, col = pca_sample, 
               label=paste("", pca_sample))) +
    geom_point() + 
    geom_text_repel()

################################################################
###     Differential Expression Analysis Using LIMMA Package.
#
## Requires a design matrix as input into the Linear model
#   lm() function
#   The function model.matrix provide a way to generate a model
#       matrix for the lm() function. 

#####
pca_sample
#
?model.matrix
#   Change sample_info1$pca_sample to a factor with levels. 
pca_sample <- factor(pca_sample, levels = c("naive_DRG", 
        "naive_SNI", "Ptx_DRG", "Ptx_SNI"))
#
sample_info1
sample_info1$cond <- factor(sample_info1$cond, 
                            levels = c("Ptx", "naive"))
sample_info1$tissue <- factor(sample_info1$tissue, 
                            levels = c("SNI", "DRG"))
#   Create design matrix. 
sample_info1
design <- model.matrix(~0 + pca_sample)
design |>  view() # Returns: Very large column names.

#design2 <- model.matrix(~0 + sample_info1$####  sample_info1$####)
#design2 |> view()
colnames(design) # Return list of 4 long variable names
colnames(sample_info1) # Returns list of 12 short variable names

#   Returns a matching set of variable names between design 
#       and and pca_sample. 
colnames(design) <- c("naive_DRG", "naive_SNI", "Ptx_DRG", 
        "Ptx_SNI")
design |> view() # Returns a design matrix with shorter variable names.

################################################################
##  Prepare expression data set for LIMMA analysis.
##      1)  Removing low expressing genes.
##      2)  Removing genes that are only expressed in more 
##              than 2 samples. 
##      3)  Dealing with outlier genes expression. 
##
#
#   1)  Removing low expressing genes based on the median level of
#           expression. 
median(GSE249643_exprs) # Returns: 8.5
mean(GSE249643_exprs) # Returns: 8.767424
#   Note: The median and mean are very close to each other.

#   Create an true/false matrix of gse values > the median. 
med_exprs <- GSE249643_exprs > median(GSE249643_exprs) 
med_exprs
table(med_exprs) # Returns FALSE - 133396;  TRUE - 133076 
ncol(med_exprs)
#   2)  Retaining genes that are expressed in more 
#           than 3 observation across the samples.
#   Using the med_exprs matix of true/falue values to 
#       identify genes present > 3 observations per gene.  
retain_exprs <- rowSums(med_exprs) > 3
head(retain_exprs)
table(retain_exprs) # Returns: FALSE - 8739; TRUE - 13467

#   Indexed to retain a subset of GSE249643_exprs with values 
#       above the median and with more than 3 genes expressed
#       (row) above the median. 
GSE249643_exprs1 <- GSE249643_exprs[retain_exprs, ] 
nrow(GSE249643_exprs1) # Returns 13,467 rows (8,739 removed) 
nrow(GSE249643_exprs)

#   3)  Dealing with Outliers in the expression data set using
#           arrayWeights() function. It assigns a relative 
#           weight to each group with 1 being equal and <1 and
#           >1 being less or more weighted values. 
design
aw <- arrayWeights(GSE249643_exprs1, design)
aw  # Returns error: convergence tolerance not achievable, 
#       stopping prematurely. Will not use.
gse1 <- GSE249643_exprs1
################################################################
##  Estimating the coefficients for expression data set.
?lmFit 
#   The design has all the variables in a matrix to enable lm() 
#       to fit the data.
fit <- lmFit(gse1, design) #, weights = aw Failed calculate
#   results
head(fit$coefficients)# Returns coefficients of all observations
str(fit)

##  Making contrast matrix.
?makeContrasts 
unique(pca_sample) # Returns: the 4 groups for making contrasts.
#   Convert pca_sample into an ordered factor.
levels(pca_sample)
##  Generate a contrast design with makeContrast(), desired
#       contrast, and the original design matrix as levels.
exprs_contrast <- makeContrasts( Ptx_SNI - naive_SNI,
                Ptx_DRG - naive_DRG , levels = design)
exprs_contrast

?eBayes # Given a linear model fit from lmFit, compute moderated
#       t-statistics, moderated F-statistic, and log-odds of 
#       differential expression by empirical Bayes moderation of
#       the standard errors towards a global value
#   eBayes reduces the type I error inherent to generating many 
#       pairwise comparisons. 
fit2 <- contrasts.fit(fit, exprs_contrast)
fit2 <- eBayes(fit2, 0.1)
fit2 # 
str(fit2)
fit2$design

#
setwd(results_path)

topTable(fit2, number = Inf, adjust = "BH") |> head() |> view()
de_genes <- topTable(fit2, number = Inf, adjust = "BH")
write.csv(de_genes, "de_genes.csv") 

topTable(fit2, coef=1, number = Inf, adjust="BH") |> head(10)
de_genes_coef1 <-topTable(fit2, coef=1, number = Inf,
                          adjust="BH")
write.csv(de_genes_coef1, "de_genes_coef1.csv") 

topTable(fit2, coef=2, number = Inf, adjust="BH") |> head(10)
de_genes_coef2 <- topTable(fit2, coef=2, number = Inf,
                           adjust="BH")
write.csv(de_genes_coef2, "de_genes_coef2.csv") 

#   Generate topTable summaries for both contrasts
?decideTests # Identifies which genes are significantly 
#   differentially expressed for each contrast from a fit 
#   object containing p-values and test statistics.

decideTests(fit, adjust.method = "BH")
decideTests(fit2, adjust.method = "BH")

#   Summarizing the origin fit data shows all the tested genes 
#       were differential expressed in a significant positive 
#       direction.
summary(decideTests(fit, adjust.method = "BH"))
#   The fit2 incorporates the eBayes method that moderated the
#       the tests results of the performed fit lm()  results.  

summary(decideTests(fit2, adjust.method = "BH")) # Returns data that is both upwardly 
#       and downwardly differentially expressed as significant. 
table(decideTests(fit2, adjust.method = "BH")) # Final total of the number of genes
#       up/down/no change tallied.

################################################################
##  Gene annotation, features, data 

annot <- GSE249643_fData
head(annot)

names(annot) # Returns: "ID", "ORF","Description", "SPOT_ID"
length(unique(annot$GB_ACC))
# Subset the annot (annotation) data and overwrite
annot |> head() |> view()
annot <- annot[ , c(1, 8)]
names(annot)
annot |> head()

write.csv(annot, "annot_feat.csv")

################################################################
##  Generate a Volcano Plot of the analyzed data.
#   Volcano Plot is a dot plot of the coef = # specified,
#   log2 fold change vs the odd ratio significant genes.  
#

#   Add the annot (annotation) data to the expression fit2 data 
#       set.
fit$genes
fit2$genes <- annot
head(fit2$genes)
str(fit2)

#   topTable returns values used for volcano plot: logFC and 
#       B = log-odds that the gene is differentially expressed
#  Volcano plot1 for coef = 1 (adult sham vs adult sni)   
ggplot(de_genes_coef1,aes(x = logFC, y= B)) + 
    geom_point()
#
#  Volcano plot1 for coef = 2 (p10 sham vs p10 sni)   
ggplot(de_genes_coef2,aes(x = logFC, y= B)) + 
    geom_point()

##  Modify the Volcano plot to identify significant genes and 
#       their log2 fold increase/decrease in expression. 
#   Set the p value cutoff at 0.5 and log2 fold change to 1.
p_cutoff <- 0.05
fc_cutoff <- 1.0

#   Use mutate function to create significant and fc_cutoff 
#       logical variables to create color contrast to plot.
# Create a summary table of de_genes_coef1
de_genes_coef1 %>% 
    mutate(Significant = adj.P.Val < p_cutoff, 
           abs(logFC) > fc_cutoff) |> summary() 
#   Generate a Volcano Plot with colored significance results 1.  


de_genes_coef1 %>% 
    mutate(Significant = adj.P.Val < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

#   Generate a Volcano Plot with colored significance results 2.  
de_genes_coef2 %>% 
    mutate(Significant = adj.P.Val < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

#   Generate of the of the significant results of both
results <- decideTests(fit2)
results
?vennDiagram
vennDiagram(results)
vennDiagram(results, circle.col = c("red", "blue"), cex = 1.4)

################################################################
#   Generate qq-plot of t-statistic after removing 
#       bad probes of value NA.
g_results <- which(!is.na(fit2$F))
length(g_results)
qqt(fit2$t[g_results], fit2$df.total[g_results], 
    main="Moderated t statistic")
################################################################
#   Multi-dimensional Scaling, MD, plot (mean log expression vs 
#       log fold change) highlight statistically significant 
#       (p-adj < 0.05) probes
plotMD(fit2, column= 1, status= results[,1], legend=T, pch=20,
       cex=1)
abline(h=0)
################################################################
##  Remove any NAs if present.
nrow(GSE249643_exprs1) # Returns 13,467
GSE249643_exprs1 <- na.omit(GSE249643_exprs1) # Get rid of NAs
nrow(na.omit(GSE249643_exprs1)) # Returns the same number 1,3467

##  Remove any duplicates if any. 
nrow(GSE249643_exprs1) # Returns 13467
nrow(GSE249643_exprs1[!duplicated(GSE249643_exprs1), ]) # Loss 1
#       Returns 13466 indicating 1 duplicate to remove. 
GSE249643_exprs1 <- GSE249643_exprs1[!duplicated(GSE249643_exprs1), ]
write.csv(GSE249643_exprs1, file = "results/GSE249643_exprs1.csv")

#   Generate UMAP plot of the expression data 
#   UMAP stands for Uniform Manifold Approximation and Projection.
#   UMAP is an algorithm that takes a high-dimensional dataset 
#   (such as a single-cell RNA dataset) and reduces it to a 
#   low-dimensional plot that retains much of the original 
#   information.
#   Eliminate rows with missing values.

?umap
ump <- umap(t(GSE249643_exprs), n_neighbors = 5, random_state = 123)
str(ump)
par(mar=c(3,3,2,6), xpd=TRUE)# default mar = c(5, 4, 4, 2) + 0.1
plot(ump$layout, main="UMAP plot, nbrs=5", xlab="", ylab="",
     col=pca_sample, pch=20, cex=1.5)
legend("topright", inset=c(-0.15,0), legend=levels(pca_sample),
       pch=20, col=1:nlevels(pca_sample), title="Group", 
       pt.cex=1.5)
################################################################
# mean-variance trend, helps to see if precision weights are 
#       needed
plotSA(fit2, main="Mean variance trend, GSE18803")







