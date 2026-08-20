Cancer Predictor

This project downloads STAR-counts gene expression data from the NCI Genomic Data Commons (GDC), preprocesses and normalizes it, and trains an L2-regularized logistic regression model to classify samples as tumor or normal based on gene expression profiles.

Requirements
R (≥ 4.5.2)
R packages: TCGAbiolinks, DESeq2, limma, edgeR, SummarizedExperiment, SEtools
Python (≥ 3.9)
Python packages: pandas, numpy, scikit-learn

1. preprocess.R

Query and download matched normal-tumor GDC STAR-Counts gene expression data for your tissues of interest (TCGAbiolinks)
Filters low-expression genes (edgeR)
Finds differentially expressed genes to select for significant genes (limma)
Log-normalizes tpm counts

Output: 
counts_normal.rds - raw data object of normal samples
counts_tumor.rds - raw data object of tumor samples
input_unscaled_unsplit.csv - post-processed data, input for step 2
id_gene_map.csv - mapping of gene ids and gene names
metadata.csv - metadata of all samples

2. part1_cancer_predictor.ipynb

Splits at patient level to keep matched tumor and normal samples in test or train
Scales the data on train to avoid data leakage
Trains L2-regularized logistic regression classifier using DEGs as features
Evaluates performance

Loads the preprocessed train/test data
Trains an L2-regularized logistic regression model with CV
Evaluates accuracy and ROC-AUC on test set
Outputs top predictive genes ranked by model coefficient

Output:
gene_coefficients.csv — ranked gene coefficients
