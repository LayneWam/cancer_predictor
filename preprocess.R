# query transcriptome, somatic mutation, and CNV data from TCGA and preprocess for ML

# install TCGAbiolinks to access NCI GDC
# if (!requireNamespace("BiocManager", quietly=TRUE)){
#   install.packages("BiocManager")
# }
# BiocManager::install("TCGAbiolinks")

library(ggplot2)
library(TCGAbiolinks)
library(dplyr)
library(umap)
library(limma)
# BiocManager::install("limma")
library(SummarizedExperiment)
library(SEtools)
library(edgeR)
library(rsample)
# install.packages("rsample")


setwd("/home/lam.wayn/cancer_driver_mutation_classifier/")

###### query data
datasets <- c("TCGA-BRCA", "TCGA-KIRC", "TCGA-LUAD", "TCGA-THCA")

query1 <- GDCquery(project = datasets,
                  data.category = "Transcriptome Profiling",
                  access = "open",
                  data.type = "Gene Expression Quantification",
                  sample.type = c("Primary Tumor", "Solid Tissue Normal"),
                  platform = "Illumina")
# by 
query2 <- GDCquery(project = datasets,
                  data.category = "Simple Nucleotide Variation",
                  data.type = "Masked Somatic Mutation")
# get normal-tumor counts
rnaseq_results <- getResults(query1)
rnaseq_tumors <- rnaseq_results[rnaseq_results$sample_type == "Primary Tumor",]
rnaseq_normals <- rnaseq_results[rnaseq_results$sample_type == "Solid Tissue Normal",]

# get somatic mutations
maf_results <- getResults(query2)
maf_results$cases.submitter_id <- substr(maf_results$cases, 1, 12)
maf_results$sample.submitter_id <- substr(maf_results$cases, 1, 16)

# get common samples between normal, tumor, and maf samples
rna_samples_intersect <- intersect(rnaseq_normals$cases.submitter_id, rnaseq_tumors$cases.submitter_id)
maf_results <- maf_results %>% filter(cases.submitter_id %in% rna_samples_intersect & sample.submitter_id %in% rnaseq_tumors$sample.submitter_id)
rnaseq_normals <- rnaseq_normals %>% filter(cases.submitter_id %in% maf_results$cases.submitter_id)
rnaseq_tumors <- rnaseq_tumors %>% filter(sample.submitter_id %in% maf_results$sample.submitter_id)

# check that all have same n cases and tumor & maf have same n samples
(n_distinct(rnaseq_normals$cases.submitter_id) == n_distinct(rnaseq_tumors$cases.submitter_id)) & 
  (n_distinct(rnaseq_tumors$cases.submitter_id) == n_distinct(maf_results$cases.submitter_id))
n_distinct(rnaseq_tumors$sample.submitter_id) == n_distinct(maf_results$sample.submitter_id)
maf_results <- maf_results %>% select(-c("cases.submitter_id", "sample.submitter_id"))

# modify queries
query_normal <- GDCquery(project = datasets,
                   data.category = "Transcriptome Profiling",
                   access = "open",
                   data.type = "Gene Expression Quantification",
                   barcode = rnaseq_normals$cases)
query_tumor <- GDCquery(project = datasets,
                         data.category = "Transcriptome Profiling",
                         access = "open",
                         data.type = "Gene Expression Quantification",
                         barcode = rnaseq_tumors$cases)
query_maf <- GDCquery(project = datasets,
                   data.category = "Simple Nucleotide Variation",
                   data.type = "Masked Somatic Mutation",
                   barcode = maf_results$cases)

# check
result_list <- list(rnaseq_normals, rnaseq_tumors, maf_results)
query_list <- list(query_normal, query_tumor, query_maf)
# check if getResults(query) is identical to result
check <- mapply(function(q, r) identical(dplyr::arrange(getResults(q), id), dplyr::arrange(r, id)),
                query_list, result_list)

# GDCdownload(query_normal, method = "api", directory = "GDCdata/normal/") 
# GDCdownload(query_tumor, method = "api", directory = "GDCdata/tumor/") 
# GDCdownload(query_maf, method = "api", directory = "GDCdata/maf/") 
normal_obj <- GDCprepare(query_normal, save = T, directory = "GDCdata/normal")
saveRDS(normal_obj, file = "GDCdata/counts_normal.rds") #0.65 Gb
tumor_obj <- GDCprepare(query_tumor, save = T, directory = "GDCdata/tumor")
saveRDS(tumor_obj, file = "GDCdata/counts_tumor.rds") #0.69 Gb
maf_obj <- GDCprepare(query_maf, save = T, directory = "GDCdata/maf")
saveRDS(maf_obj, file = "GDCdata/maf.rds") #0.08 Gb

##### preprocess RNAseq data (goal 1)
normal <- readRDS("GDCdata/counts_normal.rds")
tumor <- readRDS("GDCdata/counts_tumor.rds")
identical(rownames(normal), rownames(tumor))
# combine into one SE, no rowRanges bc not Ranged
combined <- mergeSEs(list(normal, tumor), do.scale = F, keepRowData = T, commonOnly = T)
combined$condition <- case_when(
  combined$Dataset == 1 ~ "normal",
  combined$Dataset == 2 ~ "tumor")
combined$condition <- as.factor(combined$condition)
combined$patient <- as.factor(combined$patient)

# filter for low expression genes with DESeq2 and normalize
# reorder assays so unstranded is first
assays(combined) <- assays(combined)[c("unstranded", "tpm_unstrand", "fpkm_unstrand", "fpkm_uq_unstrand", "stranded_first", "stranded_second")]
# paired data corrects for interpatient differences, so it can properly learn tumor vs normal
dgelist <- DGEList(combined@assays@data@listData$unstranded)
dgelist$samples$patient <- make.names(combined$patient) %>% as.factor()
dgelist$samples$condition <- combined$condition
dgelist <- calcNormFactors(dgelist)
low_genes_threshold <- 3
keep <- filterByExpr(dgelist$counts, group = dgelist$samples$condition, min.count = low_genes_threshold)
d <- dgelist[keep,] 
patient <- dgelist$samples$patient
condition <- dgelist$samples$condition

# find differentially expressed genes with limma for large dataset, paired data improves feature selection
mm <- model.matrix(~0 + condition + patient)
y <- voom(d, mm, plot = T)
fit <- lmFit(y, mm)
head(coef(fit))
contr <- makeContrasts(conditiontumor - conditionnormal, levels = colnames(coef(fit)))
tmp <- contrasts.fit(fit, contr)
tmp <- eBayes(tmp)
top.table <- topTable(tmp, sort.by = "P", n = Inf)
top.table$id <- rownames(top.table)
top.table <- top.table %>% left_join(gene_id, by=join_by("id"))
pval_threshold <- 0.01
logFC_threshold <- 1
degs <- top.table %>% filter(adj.P.Val < pval_threshold & abs(logFC) > logFC_threshold)
write.csv(degs, file = "degs.csv", row.names = F)
degs <- read.csv("degs.csv", header = T)

# log normalize and standardize tpm counts
normal_tpm <- normal@assays@data@listData$tpm_unstrand
rownames(normal_tpm) <- rownames(normal)
colnames(normal_tpm) <- colnames(normal)
tumor_tpm <- tumor@assays@data@listData$tpm_unstrand
rownames(tumor_tpm) <- rownames(tumor)
colnames(tumor_tpm) <- colnames(tumor)
combined <- cbind(normal_tpm, tumor_tpm)
combined <- combined[rownames(combined) %in% degs$id,]
any(is.na(combined))
combined <- log2(combined + 1)
combined <- as.data.frame(t(combined))

# metadata df
sample <- c(colnames(normal), colnames(tumor))
condition <- c(normal$tissue_type, tumor$tissue_type) 
patient <- c(normal$patient, tumor$patient) 
site <- c(normal$project_id, tumor$project_id) 
pathologic_stage <- c(normal$ajcc_pathologic_stage, tumor$ajcc_pathologic_stage)
race <- c(normal$race, tumor$race)
ethnicity <- c(normal$ethnicity, tumor$ethnicity)
sex <- c(normal$sex_at_birth, tumor$sex_at_birth) 
metadata <- data.frame(sample, patient, condition, site, sex, race, ethnicity, pathologic_stage, stringsAsFactors = T)

# visualize
pca <- prcomp(combined, center = T, scale = T)
pc_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  label = metadata$pathologic_stage,
  row.names = NULL
)

ggplot(pc_df, aes(x = PC1, y = PC2, color = label)) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    x = paste0("PC1"),
    y = paste0("PC2")
  ) +
  theme_minimal()

# save train test matrices, gene-id map, and metadata

gene_id <- data.frame(
  id = normal@rowRanges$gene_id,
  name = normal@rowRanges$gene_name
)
write.csv(gene_id, file = "id_gene_map.csv", row.names = F)
write.csv(metadata, file = "metadata.csv", row.names = F)
write.csv(combined, file = "input_unscaled_unsplit.csv", row.names = T)
combined <- read.csv("input_unscaled_unsplit.csv", header = T, row.names = 1)
gene_id <- read.csv("id_gene_map.csv", header = T)

##### preprocess MAF data (goal 2)
library(maftools)
# BiocManager::install("maftools")

path <- "/home/lam.wayn/cancer_driver_mutation_classifier/GDCdata/maf/TCGA-BRCA/Simple_Nucleotide_Variation/Masked_Somatic_Mutation/03653be8-6434-4427-9881-4d0193f39cc7/7d368704-7f47-47a6-bdc8-9ff3082c6a42.wxs.aliquot_ensemble_masked.maf.gz"
maf <- read.maf(path)




