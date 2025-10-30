################################################################
####            Microarray Analysis of Data Set:            ####
####                 GSE38859 LIMMA Method                  ####
####                                                        ####
##                                                            ##
##  Author: Carl M. Hurt                                      ##
##  Date: 03-21-2025                                          ##
################################################################
#   Platform: GPL6543 [RaEx-1_0-st] Affymetrix Rat Exon 
#   1.0 ST Array [transcript (gene) version]
#   Downloaded data: CEL 
#   
#   Data Source: Gene Expression Omnibus data base. 
#   Project Titles: Expression data from pain model: 
#       rat L5 sensory ganglia after local inflammation
################################################################   
#   Overall project design: The L5 dorsal root ganglion (DRG) 
#   was locally inflamed with zymosan/Incomplete Freund's 
#   Adjuvant. DRG were isolated 3 days later. Each sample was 
#   RNA extracted from a single DRG. 6 samples from rats with 
#   local DRG inflammation were compared with 6 samples from 
#   sham-operated rats.
################################################################
#
##  Clear Memory
rm(list = ls(all.names = TRUE))
gc()
getwd()
#   Setting working paths: 
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE38859 - Pain model rat L5 ganglia"
#   Location of path to working directory for scripts, 
#       notes, and documents (GSE38859 - #####).
data_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE38859 - Pain model rat L5 ganglia/data"
#   Location within working directory for data files (data/)
results_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE38859 - Pain model rat L5 ganglia/results"
#   Location within working directory for results of analysis
#       files (results/)
bk_gd_path <- "~/R Programming Workspace/Bioinfo Projects/bkgd_genes"
#   Location of path to working downloaded background genes,
getwd()

#   Make the above path scripts one line for each before 
#       attempting to execute them. 
setwd(base_path)
getwd()
#
#   GSE38859 - Data set
#   Installation of Whole Rat Genome:
#   Libraries Required:
library(GEOquery)
library(pheatmap)
library(tidyverse)
library(ggrepel)
library(limma)
library(umap)
 
################################################################
##  Retrieve GSE38859 dataset using GetGEO(), function
my_data <- "GSE38859"
gse <- getGEO(my_data)
gse # Returns: Large list ($GSE38859_series_matrix.txt.gz) 

##  Check the number of platforms used in GSE38859 data set.
##      Change gse into an expression set.
length(gse) # Returns: 1 for single platform.
gse <- gse[[1]] # Extraction of the gene data set
#   
gse # Returns: ExpressionSet (storageMode: lockedEnvironment)

##  Extract and save the sub-components of expression set
#       in the data directory with data_path.
GSE38859_pData <- pData(gse) # Returns: Phenotype data  
#   (sample information). Each sample has a GSM38859 
#   for a particular sample that has associated information.
GSE38859_pData
write.csv(GSE38859_pData, file =  "data/GSE38859_pData.csv")
#
GSE38859_fData <- fData(gse) # Returns: Features data 
#   (feature ID and Gene annotations)
GSE38859_fData
write.csv(GSE38859_fData, file = "data/GSE38859_fdata.csv")

#
GSE38859_exprs <- exprs(gse) # Returns: The expression data set.
GSE38859_exprs
write.csv(GSE38859_exprs, file = "data/GSE38859_exprs.csv")
################################################################
##  Preprocessing analysis of the data to determine if any 
##      normalization as been done to the downloaded data set.

pData(gse)$data_processing[1] # Returns: "Gene-level expression 
#   analysis was conducted using GeneSpring (Agilent 
#   Technologies) version 11.5 for gene-level analysis of core 
#   transcripts. The standard workflow was used to determine 
#   genes whose expression was significantly different between 
#   sham animals and animals with local inflammation of the DRG.
#
##  Evaluate the dataset expression to insure normalized 
#       by log2 tranformation. 
quantile(exprs(gse))# Return: 0%: -2.79721550; 25%: -0.08093369;
#   50%: 0.00000000; 75%: 0.08823204; 100%: 2.76866910
#   Highest quantile is ~ 2.7687 & below 50 so log2 tranformed
#   Run: exprs(gse) <- log2(exprs(gse)) if not log2 tranformed.
#   Verify log2 transformed data expression below 50. 
exprs(gse) |> nrow()
summary(exprs(gse)) # Returns quantile for each sample. 
#   Graph data to verify normalized with box plot
boxplot(exprs(gse), outline = FALSE) # Omits outliers
boxplot(exprs(gse), outline = TRUE) # Retains outliers

################################################################
##  Obtain sample information about data set
sample_info <- pData(gse) # Returns the sample information.
head(sample_info)
names(sample_info)
sample_info$title
sample_info$geo_accession

#   Assign each observation to groups to new variables names.
cond <- ""
#   Use a for loop to change create groups from data titles
i <- 1
for(i in 1:nrow(sample_info)) {
    if(str_detect(sample_info$title[i], "sham")) 
    {cond[i] <- "sham"}
    if(str_detect(sample_info$title[i], "inflamed"))
    {cond[i] <- "inflamed" 
    }
}
cond
#   Adjust sample_info$title replicates "repl #" to "repl#"
repl <- sample_info$title
repl <-  gsub("L5 DRG-sham-biological ", "", repl)
repl <-  gsub("L5 DRG-inflamed-biological ", "", repl)
repl <- gsub("rep ", "rep_", 
             repl)
repl

#   Create new column and row names for correlation matrix.
sample_info1 <- cbind(cond, repl) 
sample_info1
#   If necessary paste pieces together with appropriate 
#       separator. 
sample_info2 <- paste(sample_info1[ , 1], sample_info1[ , 2], 
                      sep = "-")
sample_info2
################################################################
##                  Quality Control Analysis                  ##
##  Examine correlations between the groups with Heat map  and 
##      PCA grouping. 
cor_matrix1 <- cor(exprs(gse), use = "c") # Argument use = "c"
#   catches any errors due to missing values allows cor() to 
#   run to completion. 
##  Generate a heat map of the cor_matrix.
pheatmap(cor_matrix1, 
         main = "Correlation Heatmap of Gene Expression")
colnames(as.data.frame(cor_matrix1))

##  Change column names for pheatmap.
cor_matrix <- cor(exprs(gse), use = "c")
colnames(cor_matrix) <- sample_info2
rownames(cor_matrix) <- sample_info2

## Redo heatmap with new column and row names.
pheatmap(cor_matrix, 
         main = "Correlation Heatmap of Gene Expression")

################################################################
## PCA cluster analysis and  graphical presentation  
?prcomp
pca <- prcomp(t(exprs(gse)))
pca
##  Conver sample_info1 into a data fame and add 
sample_info1 <- data.frame(sample_info1)
pca_sample <- sample_info1$cond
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

################################################################
###     Differential Expression Analysis Using LIMMA Package.
#
## Requires a design matrix to be inputed into the Linear modele
#   lm() function
#   The function model.matrix provide a way to generate a model
#       matrix for the lm() function. 

?eBayes
###
pca_sample

?model.matrix
#   Change sample_info1$pca_sample to a factor with levels. 
pca_sample <- factor(pca_sample, levels = c("sham", "inflamed"))
pca_sample
#   Create design matrix. 
##  Note: This design matrix will generating coefficients
##      (mean log-expression) estimates of both sham and 
#       inflamed parameters. Contrasts will be generated for 
#       the analysis. 

sample_info1
design <- model.matrix(~0 + pca_sample) # Returns matrix. 
design |>  view() # Returns: Very large column names.
#
colnames(design) # Return list of 2 long variable names
colnames(design) <- c("sham", "inflamed") # Shorten colnames.
#   Returns a matching set of variable names between design 
#       and pca_sample. 
colnames(design)
levels(pca_sample)
design # Returns a design matrix with shorter variable names.
 
################################################################
##  Prepare expression data set for LIMMA analysis.
##      1)  Removing low expressing genes.
##      2)  Removing genes that are only expressed in more 
##              than 2 samples. 
##      3)  Dealing with outlier genes expression. 
##
#
#   1)  Removing low expressing genes based on the median level 
#       of expression. 
median(exprs(gse)) # Returns: 0.0
mean(exprs(gse)) # Returns:0.008045377
#   Note: The median and mean are very close to each other.

#   Create an true/false matrix of gse values > the median. 
med_exprs <-exprs(gse) > median(exprs(gse)) 
med_exprs
table(med_exprs) # Returns FALSE - 191082;  TRUE - 191070 

#   2)  Retaining genes that are expressed in more 
#           than 3 observation across the samples.
#   Using the med_exprs matix of true/falue values to 
#       identify genes present > 3 observations per gene.  
retain_exprs <- rowSums(med_exprs) > 4
head(retain_exprs)
table(retain_exprs)
#   Indexed gse1 retains the subset of gse expression data set
#       with values above the median and with more an gene 
#       expressed more than 2 samples. 
gse1 <- gse[retain_exprs, ] 
nrow(exprs(gse1))
ncol(exprs(gse1))
head(exprs(gse1))
nrow(exprs(gse))
#   3)  Dealing with Outliers in the expression data set using
#           arrayWeights() function. It assigns a relative 
#           weight to each group with 1 being equal and <1 and
#           >1 being less or more weighted values. 
gse2 <- gse[complete.cases(exprs(gse)), ]
exprs(gse2) |>  nrow()
exprs(gse1) |> nrow()
exprs(gse) |> nrow()
#   Saving the complete data set for analysis. 
write.csv(gse2, "data/GSE38859_c_exprs.csv",row.names = TRUE) 

################################################################
#   Run with arrayweights used.
aw <- arrayWeights(exprs(gse1),design)
aw  # Returns weighting factor for each sample of data. 
#   Analysis on the complete set:
awb <- arrayWeights(exprs(gse), design)
awb

################################################################
##  Estimating the coefficients for expression data set.
?lmFit 
#   The design has all the variables in a matrix to enable lm() 
#       to fit the data.
fit <- lmFit(exprs(gse2), design, weights = aw) 
#   
#
head(fit$coefficients)# Returns coefficients of all observations
str(fit)
summary(fit)

##  Making contrast matrix to calculate the difference 
#       coefficient (diff of mean log-expressions) parameter.
?makeContrasts 
unique(pca_sample) # Returns: the 2 groups for making contrasts.
#   Convert pca_sample into an ordered factor.
levels(pca_sample)
##  Generate a contrast design with makeContrast(), desired
#       contrast, and the original design matrix as levels.
exprs_contrast <- makeContrasts(inflamed - sham, 
                                levels = design)
exprs_contrast

?eBayes # Given a linear model fit from lmFit, compute moderated
#       t-statistics, moderated F-statistic, and log-odds of 
#       differential expression by empirical Bayes moderation of
#       the standard errors towards a global value
#   eBayes reduces the type I error inherent to generating many 
#       pairwise comparisons. 
fit2 <- contrasts.fit(fit, exprs_contrast)
fit2 <- eBayes(fit2, 0.01)
str(fit2)

#   Generate topTable summary contrast
topTable1 <- topTable(fit2, adjust="fdr", sort.by="B", number=Inf)
colnames(topTable1)
head(topTable1)

##  Write gene expression statistical analysis to a file. 
setwd(results_path)
write.csv(topTable1, "de_genes.csv", row.names = TRUE)
#   topTable1 subset
#topTable1 <- subset(topTable1, select=c("ID","adj.P.Val",
#   "P.Value ","t","B","logFC","GB_LIST","SPOT_ID","RANGE_GB",
#   "RANGE_STRAND","RANGE_START"))

#   Histogram of the basic data 
hist(topTable1$adj.P.Val, col = "blue", border = "white", xlab = "P-adj",
     ylab = "Number of genes", main = "P-adj value distribution")
#
?decideTests # Identifies which genes are significantly 
#   differentially expressed for contrast from a fit 
#   object containing p-values and test statistics.
decideTests(fit, adjust.method = "BH")
decideTests(fit2, adjust.method = "BH") # eBayes adjusted. 
#   Create a object to extract the up/down/no change results
#       of the fit2 analysis as either 1/0/-1 value per gene. 
sig_status <- decideTests(fit2, adjust.method = "BH") # Returns 
sig_status <- as.data.frame(sig_status)# Make into a data frame.
str(sig_status)
sig_status |> head()

table(sig_status)
table(decideTests(fit,adjust.method = "BH"))
table(decideTests(fit2,adjust.method = "BH"))
#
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
names(annot) # Returns: "ID", "GB_ACC "ORF","Description", "SPOT_ID"
# Subset the annot (annotation) data and overwrite

annot <- annot[ , c(1, 2)]
names(annot)
annot |> tail()

#   Add the annot (annotation) data to the expression data
#       set, gse. 

#   Generate a Volcano Plot from fit2 coef = 1 . Filtered
#   to remove all non significant rows. 
full_results1 <- topTable(fit2, number=Inf, 
                          adjust = "BH", p.value = 0.05, lfc = 0)
#   Complete results without any filtering.  
full_results2 <- topTable(fit2, number=Inf, 
                          adjust = "BH")


#   topTable returns values used for volcano plot: logFC and 
#       B = log-odds that the gene is differentially expressed
#  Volcano plot1 for coef = 1 (adult sham vs adult sni)   
#   Complete without filtering out non-significant rows
ggplot(full_results2,aes(x = logFC, y= B)) + 
    geom_point()
#   Filtered with non-significant rows removed.
ggplot(full_results1,aes(x = logFC, y= B)) + 
    geom_point()

##  Modify the Volcano plot to identify significant genes and 
#       their log2 fold increase/decrease in expression. 
#   Set the p value cutoff at 0.5 and log2 fold change to 1.
p_cutoff <- 0.05
fc_cutoff <- 1.0

#   Use mutate function to create significance and fc_cutoff 
#       logical variables to create color contrast to plot.

#   Generate a Volcano Plot with colored significance results 1.  
#   Filtered with non-significant rows removed. 
full_results1 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()
#   Complete without filtering out non-significant rows
#   Generate a Volcano Plot with colored significance results 2.
full_results1 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

#   Generate a Volcano Plot with colored significance results 1.  
full_results2 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = -log10(adj.P.Val),
               col = Significant)) +
    geom_point()
################################################################
#   Assigning up/down/no significance to genes for Venn Diagram. 
results <- decideTests(fit2)
results
?vennDiagram
vennDiagram(results)
vennDiagram(results, circle.col = c("red", "blue"), cex = 1.4)

################################################################
#   Generate qq-plot of t-statistic after removing 
#       bad probes of value NA.
g_results <- which(!is.na(fit2$F))

qqt(fit2$t[g_results], fit2$df.total[g_results], 
    main="Moderated t statistic")
################################################################
#   Multi-dimensional Scaling, MD, plot (log fold change vs mean 
#       log expression) highlight statistically significant 
#       (p-adj < 0.05) probes
plotMD(fit2, column= 1, status= results[,1], legend=T, pch=20,
       cex=1)
abline(h=0)
################################################################
#   Eliminate rows with missing values.
GSE38859_exprs <- na.omit(GSE38859_exprs) # Get rid of NAs
GSE38859_exprs <- GSE38859_exprs[!duplicated(GSE38859_exprs), ]

#   Generate UMAP plot of the expression data 
#   UMAP stands for Uniform Manifold Approximation and Projection.
#   UMAP is an algorithm that takes a high-dimensional dataset 
#   (such as a single-cell RNA dataset) and reduces it to a 
#   low-dimensional plot that retains much of the original 
#   information.
?umap
ump <- umap(t(GSE38859_exprs), n_neighbors = 5, random_state = 123)
str(ump)
par(mar=c(3,3,2,6), xpd=TRUE)
plot(ump$layout, main="UMAP plot, nbrs=5", xlab="", ylab="",
     col=pca_sample, pch=20, cex=1.5)
legend("topright", inset=c(-0.15,0), legend=levels(pca_sample),
       pch=20, col=1:nlevels(pca_sample), title="Group", 
       pt.cex=1.5)
################################################################
# mean-variance trend, helps to see if precision weights are 
#       needed
plotSA(fit2, main="Mean variance trend, GSE38859")




