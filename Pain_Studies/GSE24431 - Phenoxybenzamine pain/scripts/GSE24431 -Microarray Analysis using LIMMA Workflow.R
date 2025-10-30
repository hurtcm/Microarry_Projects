################################################################
####            Microarray Analysis of Data Set:            ####
####                 GSE24431 LIMMA Method                  ####
####                                                        ####
##                                                            ##
##  Author: Carl M. Hurt                                      ##
##  Date: 03-20-2025                                          ##
################################################################
#   Platform: GPL4135	Agilent-014879 Whole Rat Genome 
#       Microarray 4x44K G4131F (Feature Number version)
#   Downloaded data: CEL 
#   Data Source: Gene Expression Omnibus data base. 
#   Project Titles: Evaluation of phenoxybenzamine in the 
#       CFA model of pain following gene expression studies and
#       connectivity mapping
################################################################   
#   Overall project design: A naive (control) group of rats 
#       (n = 6) and a group of rats injected with CFA (n = 6) 
#       were used for gene expression profiling experiments. 
#       One animal from the control group did not yield 
#       sufficient amount of RNA for microarray and thus was 
#       omitted from further processing. In total, 5 microarrays 
#       each from the 5 animals in the control group, and 
#       6 microarrays each from the 6 animals in the CFA group
#       were analyzed.
################################################################
#
##  Clear Memory
rm(list = ls(all.names = TRUE))
gc()
getwd()

################################################################
#   Working directory path: 
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE24431 - Phenoxybenzamine pain"

#   Directory for data files (data/):
data_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE24431 - Phenoxybenzamine pain/data"

#   Directory for results of analysis files (results/):
results_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE24431 - Phenoxybenzamine pain/results"

#   Directory for Background Genes - PEA and GSEA:
bk_gd_path <- "~/R Programming Workspace/Bioinfo Projects/bkgd_genes"
################################################################

#   Make the above path scripts one line for each before 
#       attempting to execute them. 
setwd(data_path)

#   GSE24431 - Data set
#   Libraries Required:
library(GEOquery)
library(pheatmap)
library(tidyverse)
library(ggrepel)
library(limma)

################################################################
##  Retrieve GSE24431 dataset using GetGEO(), function
my_data <- "GSE24431"
gse <- getGEO(my_data)
gse # Returns: Large list ($GSE64174_series_matrix.txt.gz) 


##  Check the number of platforms used in GSE64174 data set.
##      Change gse into an expression set.
length(gse) # Returns: 1 for single platform.
gse <- gse[[1]] # Extraction of the gene data set
#   
gse #Returns: Gene ExpressionSet (storageMode:lockedEnvironment)

##  Extract and save the sub-components of expression set
#       in the data directory with data_path.
#   Phenotype Data Set
GSE24431_pData <- pData(gse) # Returns: Phenotype data  
#   (sample information). Each sample has a GSM###### 
#   for a particular sample that has associated information.
GSE24431_pData
write.csv(GSE24431_pData, file =  "data/GSE24431_pData.csv")

#   Features Data Set:
GSE24431_fData <- fData(gse) # Returns: Features data 
#   (feature ID and Gene annotations)
GSE24431_fData
write.csv(GSE24431_fData, file = "data/GSE24431_fdata.csv")

#   Gene Expression set 
GSE24431_exprs <- exprs(gse) # Returns: The expression data set.
GSE24431_exprs
write.csv(GSE24431_exprs, file = "data/GSE24431_exprs.csv")
################################################################
##  Preprocessing analysis of the data to determine if any 
##      normalization as been done to the downloaded data set.

pData(gse)$data_processing[1] # Returns: The Agilent Rat whole  
#   Genome was used. "Briefly, signal normalization against a 
#   common sample was performed using a smoothed piecewise 
#   linear curve, trained on the log intensities that differed 
#   by < 10% rank order between two samples.  Local background 
#   subtraction was performed on each array prior to 
#   normalization." Further processsing of naive and CFA was 
#   done. See online data set. 

##  Evaluate the dataset expression to insure normalized 
#       by log2 tranformation. 
quantile(exprs(gse), na.rm = TRUE) # Return: 0%: 3.560000e-04; 
#   25%: 1.201449e+01; 50%: 9.516559e+01; 75%: 7.474333e+02;
#   100%: 3.647190e+05 

#   Highest quantile is 7.474333e+02 & above 50 so the data 
#       is not log2 transformed for normalization.
#   Log2 transform expression set
exprs(gse) <- log2(exprs(gse))

#   Verify log2 transformed data expression below 50. 
summary(exprs(gse)) # Returns quantiles for each sample. 
#   Highest quantile returned was 18.46 which is below 50.

#   Graph data to verifiy normalized with box plot
boxplot(exprs(gse), outline = FALSE) # Omits outliers
boxplot(exprs(gse), outline = TRUE) # Retains outliers

################################################################
##  Obtain sample information about data set
sample_info <- pData(gse) # Returns the sample information.
head(sample_info)
names(sample_info)
sample_info$title

#   Assign each observation to groups to new variables names.

#   Use a for loop to change create groups from data titles
#   Two conditions DRG_naive_rat1 DRG_CFA_rat7: naive and CFA
treatment <- "" # Either "naive" or "CFA" 
i <- 1
for(i in 1:nrow(sample_info)) {
    if(str_detect(sample_info$title[i], "naive")) 
        {treatment[i] <- "naive"}
    if(str_detect(sample_info$title[i], "CFA"))
        {treatment[i] <- "CFA" 
    }
}

treatment # Returns treatment 
#   If biological replicates are used then abbreviate to "R_#".
repl <- sample_info$title
repl <- gsub("DRG_naive_rat", "R_", repl)
repl <- gsub("DRG_CFA_rat", "R_", repl)
repl
#   Create new column and row names for correlation matrix.
sample_info1 <- cbind(treatment, repl)

sample_info1
# paste pieces together with appropriate separator. 
sample_info2 <- paste(sample_info1[ , 1], sample_info1[ , 2],
      sep = "-")
sample_info2
################################################################
##                  Quality Control Analysis                  ##
##
##  Addressing missing values:
nrow(exprs(gse)) # Returns 43379 rows.
gse1 <- exprs(gse)[!rowSums(is.na(exprs(gse))) > 0, ]
nrow(gse1)
nrow(gse1[rowSums(!is.na(gse1)) > 0, ])
nrow(gse1[!rowSums(is.na(gse1)) > 0, ])
#   43379 - 34579 = 8800

##  Examine correlations between the groups with Heat map  and 
##      PCA grouping. 
cor_matrix <- cor(gse1, use = "c") # Argument use = "c"
#   catches any errors due to missing values allows cor() to 
#   run to completion. 
##  Generate a heat map of the cor_matrix.
pheatmap(cor_matrix, 
         main = "Correlation Heatmap of Gene Expression")
colnames(as.data.frame(cor_matrix))
##  Change column names for pheatmap.
colnames(cor_matrix) <- sample_info2
rownames(cor_matrix) <- sample_info2

## Redo heatmap with new column and row names.
pheatmap(cor_matrix, 
         main = "Correlation Heatmap of Gene Expression")

################################################################
## PCA cluster analysis and  graphical presentation  
?prcomp

pca <- prcomp(t(gse1))
pca
##  Conver sample_info1 into a data fame and add 
sample_info1 <- data.frame(sample_info1)
pca_sample <- sample_info1$treat
pca_sample
#   Add a variable pca_sample to sample info1
sample_info1$pca_sample <- pca_sample
sample_info1
pca$x |> view() 
dim(pca$x) # Returns: 11 x 11 cluster analysis similar 
#   to correlation matrix with columns assigned as PC1:PC24
#       rows/samples as the 11 GSM numbers fo the samples.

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

################################################################
###     Differential Expression Analysis Using LIMMA Package.
#
## Requires a design matrix to be inputed into the Linear modele
#   lm() function
#   The function model.matrix provide a way to generate a model
#       matrix for the lm() function. 

#####
pca_sample


?model.matrix
#   Change sample_info1$pca_sample to a factor with levels. 
pca_sample <- factor(pca_sample)
pca_sample

#   Create design matrix. 
sample_info1
design <- model.matrix(~0 + sample_info1$pca_sample)
design |> view() # Returns: matrix with Very large column names.

colnames(design) # Return list of 4 long variable names
colnames(sample_info1) # Returns list of 12 short variable names
pca_sample
#   Change design column names. 
colnames(design)
levels(pca_sample)
colnames(design) <- levels(pca_sample)
design # Returns a design matrix with shorter variable names.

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
median(gse1) # Returns: 7.441828
mean(gse1) # Returns: 7.603972
#   Note: The median and mean are very close to each other.

#   Create an true/false matrix of gse values > the median. 
med_exprs <- gse1 > median(gse1) 
med_exprs
table(med_exprs) # Returns FALSE - 190251;  TRUE - 190250 
nrow(gse1)
nrow(med_exprs)
#   2)  Retaining genes that are expressed in more 
#           than 3 observation across the samples.
#   Using the med_exprs matix of true/falue values to 
#       identify genes present > 3 observations per gene.  
table(rowSums(med_exprs) > 3)
retain_exprs <- rowSums(med_exprs) > 3
head(retain_exprs)
table(retain_exprs)
#   Indexed gse1 retains the subset of gse expression data set
#       with values above the median and with more an gene 
#       expressed more than 2 samples. 
gse1 <- gse[retain_exprs, ] 
nrow(exprs(gse1))
ncol(exprs(gse1))
head(exprs(gse1))
#   3)  Dealing with Outliers in the expression data set using
#           arrayWeights() function. It assigns a relative 
#           weight to each group with 1 being equal and <1 and
#           >1 being less or more weighted values. 
aw <- arrayWeights(exprs(gse1),design)
aw  # Returns weighting factor for each sample of data. 

################################################################
##  Estimating the coefficients for expression data set.
?lmFit 
#   The design has all the variables in a matrix to enable lm() 
#       to fit the data.
fit <- lmFit(exprs(gse1), design,
             weights = aw)
head(fit$coefficients)# Returns coefficients of all observations
str(fit)
summary(fit)

##  Making contrast matrix.
?makeContrasts 
unique(pca_sample) # Returns: the 4 groups for making contrasts.
#   Convert pca_sample into an ordered factor.
levels(pca_sample)
##  Generate a contrast design with makeContrast(), desired
#       contrast, and the original design matrix as levels.
exprs_contrast <- makeContrasts(CFA - naive, levels = design)
exprs_contrast

?eBayes # Given a linear model fit from lmFit, compute moderated
#       t-statistics, moderated F-statistic, and log-odds of 
#       differential expression by empirical Bayes moderation of
#       the standard errors towards a global value
#   eBayes reduces the type I error inherent to generating many 
#       pairwise comparisons. 
fit2 <- contrasts.fit(fit, exprs_contrast)
fit2 <- eBayes(fit2, 0.01)
fit2 # 
str(fit2)
topTable(fit2, coef=1, number = 8500, adjust="BH") |> head(10)

#   Generate topTable summaries for all 8 contrast
topTable1 <- topTable(fit2, coef=1, number = 8500, adjust="BH")
setwd(results_path)
write.csv(topTable1, "de_genes.csv", row.names = TRUE)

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
##  Generate a Volcano Plot of the analyzed data.
#   Volcano Plot is a dot plot of the coef = # specified,
#   log2 fold change vs the odd ratio significant genes.  
#
#   Obtain the annotated data from gse data ste


annot <- fData(gse1)
head(annot)
names(annot) # Returns: "ID", "ORF","Description", "SPOT_ID"
length(unique(annot$GB_ACC))
# Subset the annot (annotation) data and overwrite

annot <- annot[ , c(1, 8, 10, 11, 13)]
names(annot)
annot |> head()

#   Add the annot (annotation) data to the expression data
#       set, gse. 

fit$genes
fit2$genes <- annot
head(fit2$genes)
str(fit2)

# Generate a Volcano Plot from fit2 coef = 1 and 2.
full_results1 <- topTable(fit2, coef=1, number=Inf, 
                          adjust = "BH")
full_results1 |> tail()

#   topTable returns values used for volcano plot: logFC and 
#       B = log-odds that the gene is differentially expressed
#  Volcano plot1 for coef = 1 (CFA vs naive)   
ggplot(full_results1,aes(x = logFC, y= B)) + 
    geom_point()
#

##  Modify the Volcano plot to identify significant genes and 
#       their log2 fold increase/decrease in expression. 
#   Set the p value cutoff at 0.5 and log2 fold change to 1.
p_cutoff <- 0.05
fc_cutoff <- 1.0

#   Use mutate function to create significant and fc_cutoff 
#       logical variables to create color contrast to plot.
# Create a summary table of full_result1
names(full_results1)
full_results1 %>% 
    mutate(Significant = adj.P.Val < p_cutoff, 
           abs(logFC) > fc_cutoff) |> summary() 
#   Generate a Volcano Plot with colored significance results 1.  


full_results1 %>% 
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

#   Generate other figures for the GEO LIMMA analysis.












