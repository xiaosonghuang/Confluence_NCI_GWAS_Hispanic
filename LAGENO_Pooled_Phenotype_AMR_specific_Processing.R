rm(list = ls())

file_names <- c("CAMA_Mexico_Oncoarray_Pheno_DataFreeze1.csv","COLUMBUS_2stage_Pheno_DataFreeze1.csv","GuateCancer_Oncoarray_Pheno_DataFreeze1.csv",
                "HCHS_SOL_AffyAxiom_Pheno_DataFreeze1.csv","LACRN_2stage_Pheno_DataFreeze1.csv","MEC_2stage_Pheno_DataFreeze1.csv","PUR_BCGG_AffyAxiom_Pheno_DataFreeze1.csv",
                "SFBCS_NC_BCFR_AffyHuman6_Pheno_DataFreeze1.csv")
output_file_names <- c("CAMA_Mexico_Onco","Columbus","GuateCancer","HCHS_SOL","LACRN","MEC","PUR_BCGG","SFBCS_NC_BCFR")

# dx run app-swiss-army-knife \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/SFBCS_NC_BCFR/SFBCS_NC_BCFR_AffyHuman6_Pheno_DataFreeze1.csv \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/PUR/PUR_BCGG_AffyAxiom_Pheno_DataFreeze1.csv \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/MEC/MEC_2stage_Pheno_DataFreeze1.csv \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/LACRN/LACRN_2stage_Pheno_DataFreeze1.csv \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/HCHS_SOL/HCHS_SOL_AffyAxiom_Pheno_DataFreeze1.csv \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/GuateCancer/GuateCancer_Oncoarray_Pheno_DataFreeze1.csv \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/CAMA_Mexico/CAMA_Mexico_Oncoarray_Pheno_DataFreeze1.csv \
# -iin=project-J052V38429B9KGYffJb6F176:/phenotype_data/existing_gwas/COLUMBUS/COLUMBUS_2stage_Pheno_DataFreeze1.csv \
# -iin=confluence-concept-1-analyses:xiaosonghuang/Scripts/LAGENO_Pooled_Phenotype_Processing.R \
# -iin=confluence-concept-1-analyses:xiaosonghuang/Scripts/LAGENO_Pooled_Phenotype_Processing.sh \
# -icmd="chmod +x LAGENO_Pooled_Phenotype_Processing.sh && bash LAGENO_Pooled_Phenotype_Processing.sh" \
# --destination confluence-concept-1-analyses:xiaosonghuang/Data/ \
# --instance-type mem1_ssd1_v2_x2 \
# -y


for (count in seq_along(file_names)) {
  input_file  <- file_names[count]
  output_file <- output_file_names[count]
  
  Raw_Phenotypes <- read.csv(input_file)
  system(paste0("rm ", input_file))
  
  ## ---- Overall
  overall_phenotypes <- Raw_Phenotypes
  overall_phenotypes$Status <- ifelse(overall_phenotypes$Status > 0, 1, 0)
  overall_phenotypes <- overall_phenotypes[(!is.na(overall_phenotypes$Status))&(overall_phenotypes$Ancestry == 'AMR'), ]
  
  Regenie_Data <- overall_phenotypes[, c("UniqueID", "UniqueID", "Status", paste0("PC", 1:10))]
  colnames(Regenie_Data) <- c("FID", "IID", "Status", paste0("PC", 1:10))
  print(paste0("N = ", formatC(nrow(Regenie_Data), format="d", big.mark=","),
               " (", formatC(sum(Regenie_Data$Status == 1), format="d", big.mark=","), " Cases/",
               formatC(sum(Regenie_Data$Status == 0), format="d", big.mark=","), " Controls)"))
  write.table(Regenie_Data[, c("FID","IID","Status")],
              file = paste0(output_file, "_Overall_Pooled_Phenotypes_AMR.txt"),
              sep = '\t', row.names = FALSE, quote = FALSE)
  write.table(Regenie_Data[, c("FID","IID", paste0("PC", 1:10))],
              file = paste0(output_file, "_Overall_Pooled_Covariates_AMR.txt"),
              sep = '\t', row.names = FALSE, quote = FALSE)
  
  ## ---- ER Negative
  overall_phenotypes <- Raw_Phenotypes
  overall_phenotypes$Status <- ifelse(overall_phenotypes$ER_statusIndex == 0 & overall_phenotypes$Status > 0, 1,
                                      ifelse(overall_phenotypes$Status == 0, 0, NA))
  overall_phenotypes <- overall_phenotypes[(!is.na(overall_phenotypes$Status))&(overall_phenotypes$Ancestry == 'AMR'), ]
  
  Regenie_Data <- overall_phenotypes[, c("UniqueID", "UniqueID", "Status", paste0("PC",1:10))]
  colnames(Regenie_Data) <- c("FID","IID","Status", paste0("PC",1:10))
  print(paste0("N = ", formatC(nrow(Regenie_Data), format="d", big.mark=","),
               " (", formatC(sum(Regenie_Data$Status == 1), format="d", big.mark=","), " Cases/",
               formatC(sum(Regenie_Data$Status == 0), format="d", big.mark=","), " Controls)"))
  write.table(Regenie_Data[, c("FID","IID","Status")],
              file = paste0(output_file, "_ER_Negative_Pooled_Phenotypes_AMR.txt"),
              sep = '\t', row.names = FALSE, quote = FALSE)
  write.table(Regenie_Data[, c("FID","IID", paste0("PC",1:10))],
              file = paste0(output_file, "_ER_Negative_Pooled_Covariates_AMR.txt"),
              sep = '\t', row.names = FALSE, quote = FALSE)
  
  ## ---- ER Positive
  overall_phenotypes <- Raw_Phenotypes
  overall_phenotypes$Status <- ifelse(overall_phenotypes$ER_statusIndex == 1 & overall_phenotypes$Status > 0, 1,
                                      ifelse(overall_phenotypes$Status == 0, 0, NA))
  overall_phenotypes <- overall_phenotypes[(!is.na(overall_phenotypes$Status))&(overall_phenotypes$Ancestry == 'AMR'), ]
  
  Regenie_Data <- overall_phenotypes[, c("UniqueID","UniqueID","Status", paste0("PC",1:10))]
  colnames(Regenie_Data) <- c("FID","IID","Status", paste0("PC",1:10))
  print(paste0("N = ", formatC(nrow(Regenie_Data), format="d", big.mark=","),
               " (", formatC(sum(Regenie_Data$Status == 1), format="d", big.mark=","), " Cases/",
               formatC(sum(Regenie_Data$Status == 0), format="d", big.mark=","), " Controls)"))
  write.table(Regenie_Data[, c("FID","IID","Status")],
              file = paste0(output_file, "_ER_Positive_Pooled_Phenotypes_AMR.txt"),
              sep = '\t', row.names = FALSE, quote = FALSE)
  write.table(Regenie_Data[, c("FID","IID", paste0("PC",1:10))],
              file = paste0(output_file, "_ER_Positive_Pooled_Covariates_AMR.txt"),
              sep = '\t', row.names = FALSE, quote = FALSE)
  
  # ## ---- Triple Negative
  # overall_phenotypes <- Raw_Phenotypes
  # overall_phenotypes$Status <- ifelse(overall_phenotypes$ER_statusIndex == 0 &
  #                                       overall_phenotypes$PR_statusIndex == 0 &
  #                                       overall_phenotypes$HER2_statusIndex == 0 &
  #                                       overall_phenotypes$Status > 0, 1,
  #                                     ifelse(overall_phenotypes$Status == 0, 0, NA))
  # overall_phenotypes <- overall_phenotypes[!is.na(overall_phenotypes$Status), ]
  # 
  # Regenie_Data <- overall_phenotypes[, c("UniqueID","UniqueID","Status", paste0("PC",1:10))]
  # colnames(Regenie_Data) <- c("FID","IID","Status", paste0("PC",1:10))
  # write.table(Regenie_Data[, c("FID","IID","Status")],
  #             file = paste0(output_file, "_TN_Pooled_Phenotypes.txt"),
  #             sep = '\t', row.names = FALSE, quote = FALSE)
  # write.table(Regenie_Data[, c("FID","IID", paste0("PC",1:10))],
  #             file = paste0(output_file, "_TN_Pooled_Covariates.txt"),
  #             sep = '\t', row.names = FALSE, quote = FALSE)
}