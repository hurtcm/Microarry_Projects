################################################################
#####       Microarray Analysis of GSE64174 data set:      #####
#####         Cisplatin Treated Dorsal Root Ganglia        #####
###                         LIMMA method                   #####
##                                                            ##
##  Author: Carl M. Hurt                                      ##
##  Date: 03-21-2025                                          ##
################################################################
#   Platform: [Mouse4302_Mm_EntrezG] Affymetrix GeneChip Mouse 
#       Genome 430 2.0 Array [Mouse4302_Mm_ENTREZG_18.0.0]
#
#   Downloaded data: CEL 
#   Data Source: Gene Expression Omnibus data base. 
#   Project Titles: Expression Data for Cisplatin Treated Dorsal 
#       Root Ganglia from A/J and C57BL/6J Mice
################################################################   
#   Overall project design: L4-L5 dorsal root ganglia from 
#       untreated, vehicle treated and cisplatin treated mice 
#       for one and four weeks from A/J and C57BL/6J mice
################################################################
#   
##  Clear Memory
rm(list = ls(all.names = TRUE))
gc()
options(prompt = "R:>")
#

getwd()
################################################################
##  Set Working Directories:
#   Directory for scripts (GSE##### - #####), notes, and 
#       documents:
base_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE64174 - Cisplatin DRG"

#   Directory for data files (data/):
data_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE64174 - Cisplatin DRG/data"

#   Directory for results of analysis files (results/):
results_path <- "~/R Programming Workspace/Bioinfo Projects/Pain Studies/GSE64174 - Cisplatin DRG/results"

#   Directory for Background Genes - PEA and GSEA:
bk_gd_path <- "~/R Programming Workspace/Bioinfo Projects/bkgd_genes"
setwd(base_path)

##  Libraries Required
library(GEOquery)
library(pheatmap)
library(tidyverse)
library(ggrepel)
library(limma)

################################################################
##  Retrieve GSEGSE64174 dataset using GetGEO(), function
my_data <- "GSE64174"
gse <- getGEO(my_data)
gse # Returns: Large list ($GSE64174_series_matrix.txt.gz) 

##  Check the number of platforms used in GSE64174 data set.
##      Change gse into an expression set.
length(gse) # Returns: 1 for single platform.
gse <- gse[[1]] # Conversion to an expression set
#   
gse # Returns: ExpressionSet (storageMode: lockedEnvironment)

##  Examine the subcomponents of expression set
pData(gse) # Returns: Phenotype data (sample information
GSE64174_pData <- pData(gse)
write.csv(GSE64174_pData, file =  "data/GSE64174_pData.csv")

#   Each sample has a GSM###### that has associated information.
fData(gse) # Returns: Features data (feature ID and 
#                      Gene annotation)
GSE64174_fData <- fData(gse)
write.csv(GSE64174_fData, file =  "data/GSE64174_fData.csv")

exprs(gse) # Returns: The expression data set.
GSE64174_exprs <- exprs(gse)
write.csv(GSE64174_exprs, file =  "data/GSE64174_exprs.csv")

################################################################
##  Preprocessing analysis of the data to determine if any 
##      normalization as been done to the downloaded data set.

pData(gse)$data_processing[1] # "The data were analyzed using 
#   the R software suite. Array intensities were normalized with 
#   the robust multichip average method and probe set to gene 
#   mapping was done using the BrainArray Custom CDF version 18 
#   (Dai, M. et al., Evolving gene/transcript definitions 
#   significantly alter the interpretation of GeneChip data. 
#   Nucleic Acids Res 33 (20), 175 (2005)).

##  Evaluate the dataset expression to insure normalized 
#       by log2 tranformation. 
quantile(exprs(gse)) # Return: quantile values - 0, 25, 50, 75, 
#   100% - 2.637129  4.984164  6.821368  8.396914 14.879719 
#   Highest quantile is ~14.9 & below 50 so log2 tranformed
#   Run: exprs(gse) <- log2(exprs(gse)) if not log2 tranformed.
#   Verify log2 transformed data expression below 50. 
summary(exprs(gse)) # Returns quantiles for each sample. 
#   Graph data to verifiy normalized with box plot
boxplot(exprs(gse), outline = FALSE) # Omits outliers
boxplot(exprs(gse), outline = TRUE) # Retains outliers

################################################################
##  Obtain sample information (phenotype data) about data set
sample_info <- pData(gse)
head(sample_info)
sample_info <- select(sample_info, source_name_ch1)
sample_info <- rename(sample_info, sample = "source_name_ch1")
sample_info

##  Assign each observation to 1 of 12 specific groups.
sample_grps <- ""
i <- 1
#
for(i in 1:nrow(sample_info)) {
    if(str_detect(sample_info$sample[i], "A/J") && 
       str_detect(sample_info$sample[i], "1-week") &&
       str_detect(sample_info$sample[i], "NaCl"))
        {sample_grps[i] <- "1wk_NaCl"}
    if(str_detect(sample_info$sample[i], "A/J") && 
       str_detect(sample_info$sample[i], "4-week") &&
       str_detect(sample_info$sample[i], "NaCl"))
    {sample_grps[i] <- "4wk_NaCl"}

    if(str_detect(sample_info$sample[i], "A/J") && 
       str_detect(sample_info$sample[i], "1-week") &&
       str_detect(sample_info$sample[i], "untreated"))
    {sample_grps[i] <- "1wk_utrt"}
    
    if(str_detect(sample_info$sample[i], "A/J") && 
       str_detect(sample_info$sample[i], "4-week") &&
       str_detect(sample_info$sample[i], "untreated"))
    {sample_grps[i] <- "4wk_utrt"}

    if(str_detect(sample_info$sample[i], "A/J") && 
       str_detect(sample_info$sample[i], "1-week") &&
       str_detect(sample_info$sample[i], "cisplatin"))
    {sample_grps[i] <- "1wk_cispl"}
    
    if(str_detect(sample_info$sample[i], "A/J") && 
       str_detect(sample_info$sample[i], "4-week") &&
       str_detect(sample_info$sample[i], "cisplatin"))
    {sample_grps[i] <- "4wk_cispl"}

    if(str_detect(sample_info$sample[i], "C57BL/6J") && 
       str_detect(sample_info$sample[i], "1-week") &&
       str_detect(sample_info$sample[i], "NaCl"))
    {sample_grps[i] <- "1wk_NaCl"}
    
    if(str_detect(sample_info$sample[i], "C57BL/6J") && 
       str_detect(sample_info$sample[i], "4-week") &&
       str_detect(sample_info$sample[i], "NaCl"))
    {sample_grps[i] <- "4wk_NaCl"}
    
    if(str_detect(sample_info$sample[i], "C57BL/6J") && 
       str_detect(sample_info$sample[i], "1-week") &&
       str_detect(sample_info$sample[i], "untreated"))
    {sample_grps[i] <- "1wk_utrt"}
    
    if(str_detect(sample_info$sample[i], "C57BL/6J") && 
       str_detect(sample_info$sample[i], "4-week") &&
       str_detect(sample_info$sample[i], "untreated"))
    {sample_grps[i] <- "4wk_utrt"}
    
    if(str_detect(sample_info$sample[i], "C57BL/6J") && 
       str_detect(sample_info$sample[i], "1-week") &&
       str_detect(sample_info$sample[i], "cisplatin"))
    {sample_grps[i] <- "1wk_cispl"}
    
    if(str_detect(sample_info$sample[i], "C57BL/6J") && 
       str_detect(sample_info$sample[i], "4-week") &&
       str_detect(sample_info$sample[i], "cisplatin"))
    {sample_grps[i] <- "4wk_cispl"}
}
sample_grps

##  Assign each observation to 1 or 2 specific species.
sample_str <- ""
j <- 1

#
for(j in 1:nrow(sample_info)) {
    if(str_detect(sample_info$sample[j], "A/J"))
    {sample_str[j] <- "A_J"}
    
    if(str_detect(sample_info$sample[j], "C57BL/6J"))
    {sample_str[j] <- "C57BL_6J"}
}
sample_str

sample_info$sample <- sample_grps 
sample_info$strain <-sample_str
sample_info 

################################################################
##  Examine correlations between the groups with Heat map 
cor_matrix <- cor(exprs(gse), use = "c") # Argument use = "c"
#   catches any errors due to missing values allows cor() to 
#   run to completion. 
##  Generate a heat map of the cor_matrix.
cor_matrix
pheatmap(cor_matrix, main = "Correlation Heatmap of Gene Expression")

##  Verify row names and column names are the same.
temp <- cbind(colnames(as.data.frame(cor_matrix)), rownames(sample_info))
temp[ ,1] == temp[ ,2]
temp
head(sample_info)
## Redo heatmap with column annotation
pheatmap(cor_matrix, annotation_col = sample_info,
         main = "Correlation Heatmap of Gene Expression")

################################################################
## PCA cluster analysis and  graphical presentation  
?prcomp  
pca <- prcomp(t(exprs(gse)))
pca
## Join the PCs to the sample information
pca_sample <- paste(sample_info$strain, sample_info$sample,
                    sep = "_")
sample_info$pca_sample <- pca_sample
head(sample_info)
str(pca)
pca$x |> view() # Returns: 47 x 47 cluster analysis similar 
#   to correlation matrix with columns assigned as PC1:PC47
#       rows/samples as the 47 GSM numbers fo the samples.

##  PCA cluster analysis with all groups and both strains
#       of mice included.
#   Binding pca_sample to pca$x (maxtrix) and using only PC1
#       PC2 of the data set.
#   PCA Graph of PC1 vs PC2 of data set
cbind(sample_info, pca$x) |>  
    ggplot(aes(x = PC1, y=PC2, col = pca_sample, 
               label=paste("", pca_sample))) +
    geom_point() + 
    geom_text_repel()

##  Graphic PCA cluster Analysis with strain A/J mice alone. 
cbind(sample_info, pca$x) |> 
    filter(strain == "A_J") |>
    ggplot(aes(x = PC1, y=PC2, col = pca_sample, 
               label=paste("", pca_sample))) +
    geom_point() + 
    geom_text_repel()
#   Returns warnign message:
#ggrepel: 14 unlabeled data points (too many overlaps). 
#   Consider increasing max.overlaps

## PCA Cluster Analysis with Strain C57BL/J6 alone.
cbind(sample_info, pca$x) |> 
    filter(strain == "C57BL_6J") |> 
    ggplot(aes(x = PC1, y=PC2, col = pca_sample, 
               label=paste("", pca_sample))) +
    geom_point() + 
    geom_text_repel()
#   Returns Warning message:
#   ggrepel: 16 unlabeled data points (too many overlaps). 
#       Consider increasing max.overlaps
view(gse)
################################################################
###     Differential Expression Analysis Using LIMMA Package.
#
## Requires a design matrix to be inputed into the Linear modele
#   lm() function
#   The function model.matrix provide a way to generate a model
#       matrix for the lm() function. 
?model.matrix
#   The sample_info must be a data frame. 
data.frame(sample_info)
design <- model.matrix(~0 + sample_info$pca_sample)
design |>  view() # Returns: Very large column names.

colnames(design) # Return list of 12 long variable names
unique(pca_sample) # Returns list of 12 short variable names
unique(sort(pca_sample)) # Returns a sorted list of 12 short 
#   variable names matching the order of the design 
#       matrix generated.
paste(colnames(design), unique(sort(pca_sample)), sep = "   ")
#   Returns a matching set of variable names between design 
#       and and pca_sample. 
colnames(design) <- unique(sort(pca_sample))
design # Returns a design matrix with shorter variable names.

################################################################
##  Prepare expression data set for LIMMA analysis.
##      1)  Removing low expressing genes and 
##      2)  Removing genes that are only expressed in more 
##              than 2 samples. 
##      3)  Dealing with outlier genes expression. 
#
#   1)  Removing low expressing genes based on the median level of
#           expression. 
median(exprs(gse)) # Returns: 6.821368
mean(exprs(gse)) # Returns:6.822135
#   Note: The median and mean are very close to each other.
   
#   Create an true/false matrix of gse values > the median. 
med_exprs <-exprs(gse) > median(exprs(gse)) 
med_exprs
table(med_exprs) # Returns FALSE - 412261;  TRUE - 412260

#   2)  Retaining genes that are expressed in more 
#           than 3 observation across the samples.
#   Using the med_exprs matix of true/falue values to 
#       identify genes present > 3 observations per gene.  
retain_exprs <- rowSums(med_exprs) > 3
retain_exprs
table(retain_exprs)
head(med_exprs)
#   gse1 retains the subset of gse expression data set with 
#       values above the median and with more an gend expressed #
#       more than 2 samples. 
gse1 <- gse[retain_exprs, ] 
nrow(exprs(gse1))
ncol(exprs(gse1))
head(exprs(gse1))

#   3)  Dealing with Outliers in the expression data set using
#           arrayWeights() function. It assigns a relative 
#           weight to each group with 1 being equal and <1 and
#           >1 being less or more weighted values. 
aw <- arrayWeights(exprs(gse1), design)
#   Warning:convergence tolerance not achievable, stopping 
#       prematurely
aw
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
#
design # Returns the design matrix
?makeContrasts 
#
##  Generate a contrast design with makeContrast(), desired
#       contrast, and the origeinal design matrix as levels.
exprs_contrast <- makeContrasts(A_J_1wk_NaCl - A_J_1wk_utrt, 
              A_J_1wk_cispl - A_J_1wk_NaCl,
              A_J_4wk_NaCl - A_J_4wk_utrt,
              A_J_4wk_cispl - A_J_4wk_NaCl,
              C57BL_6J_1wk_NaCl - C57BL_6J_1wk_utrt,
              C57BL_6J_1wk_cispl - C57BL_6J_1wk_NaCl,
              C57BL_6J_4wk_NaCl - C57BL_6J_4wk_utrt,
              C57BL_6J_4wk_cispl - C57BL_6J_4wk_NaCl,
              levels = design)
exprs_contrast

?eBayes # Given a linear model fit from lmFit, compute moderated
#       t-statistics, moderated F-statistic, and log-odds of 
#       differential expression by empirical Bayes moderation of
#       the standard errors towards a global value
#   eBayes reduces the type I error inherent to generating many 
#       pairwise comparisons. 
fit2 <- contrasts.fit(fit, exprs_contrast)
fit2 <- eBayes(fit2)
fit2 # 
str(fit2)

topTable(fit2, number = 8500) |> head(10)
topTable(fit2, number = 8500) |>  tail(10)
#   Generatw topTable summaries for all 8 contrast
topTable1 <- topTable(fit2, coef=1)
topTable2 <- topTable(fit2, coef=2)
topTable3 <- topTable(fit2, coef=3)
topTable4 <- topTable(fit2, coef=4)
topTable5 <- topTable(fit2, coef=5)
topTable6 <- topTable(fit2, coef=6)
topTable7 <- topTable(fit2, coef=7)
topTable8 <- topTable(fit2, coef=8)

?decideTests # Identifies which genes are significantly 
#   differentially expressed for each contrast from a fit 
#   object containing p-values and test statistics.
decideTests(fit)
decideTests(fit2)

#   Summarizing the origin fit data shows all the tested genes 
#       were differential expressed in a significant positive 
#       direction.
summary(decideTests(fit))
#   The fit2 incorporates the eBayes method that moderated the
#       the tests results of the performed fit lm()  results.  
summary(decideTests(fit2)) # Returns data that is both upwardly 
#       and downwardly differentially expressed as significant. 
table(decideTests(fit2)) # Final total of the number of genes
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
length(unique(annot$Description))
# Subset the annot (annotation) data and overwrite

annot <- annot[ , 1:3]
names(annot)
annot |> head()

#   Add the annot (annotation) data to the expression data
#       set, gse. 
fit2$genes <- annot
head(fit2$genes)
topTable(fit2, number = 100) 
##        
head(fit2)
str(fit2)

# Generate a Volcano Plot from fit2 and coef = 1 to 8.
full_results1 <- topTable(fit2, coef=1, number=Inf)
full_results2 <- topTable(fit2, coef=2, number=Inf)
full_results3 <- topTable(fit2, coef=3, number=Inf)
full_results4 <- topTable(fit2, coef=4, number=Inf)
full_results5 <- topTable(fit2, coef=5, number=Inf)
full_results6 <- topTable(fit2, coef=6, number=Inf)
full_results7 <- topTable(fit2, coef=7, number=Inf)
full_results8 <- topTable(fit2, coef=8, number=Inf)


full_results1
names(full_results1)
head(full_results1)

#   topTable returns values used for volcano plot: logFC and 
#       B = log-odds that the gene is differentially expressed
#    
ggplot(full_results1,aes(x = logFC, y=B)) + 
    geom_point()

##  Modify the Volcano plot to identify significant genes and 
#       their log2 fold increase/decrease in expression. 
#   Set the p value cutoff at 0.5 and log2 fold change to 1.
p_cutoff <- 0.05
fc_cutoff <- 1.0

#   Use mutate function to create significant and fc_cutoff 
#       logical variables to create color contrast to plot.
# Create a summary table of full_result1

full_results1 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> summary() 
#   Generate a Volcano Plot with colored significance results.  
full_results1 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

full_results2 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

full_results3%>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

full_results4 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

full_results5 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

full_results6 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

full_results7 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

full_results8 %>% 
    mutate(Significant = P.Value < p_cutoff, 
           abs(logFC) > fc_cutoff) |> 
    ggplot(aes(x = logFC, y = B, col = Significant)) +
    geom_point()

































