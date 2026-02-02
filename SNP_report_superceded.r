#Take the SNP plate and the patient results to generate a report.
#Everything is here
#/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotypingcod

fpga
until qrsh -l mem_requested=8G -pe smp 4; do sleep 2; done
conda activate /home/jiafan/miniconda3/envs/Seuratv5
R

#load libraries
library(dplyr)
library(stringr)

#Set directories
data_dir<-"/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/data"
fig_dir<-"/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/figures"

#Assign files
clinical_path<-"/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/data/clinical_associations.csv"
patient_path<-"/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/data/patient_results.csv"

#Save patient code
# Read in patient identifier from CSV 
patient_df <- read.csv("/directflow/.../patient_code.csv", stringsAsFactors = FALSE)
patient_name <- patient_df$patient_code[1]


#function

load_and_process_data <- function(clinical_path, patient_path) {
  
  # ---- 1. Load Data ----
  clinical_df <- read.csv(
    clinical_path,
    stringsAsFactors = FALSE,
    na.strings = c("NA", "", " "),
    check.names = FALSE
  )
  
  patient_df <- read.csv(
    patient_path,
    stringsAsFactors = FALSE,
    na.strings = c("NA", "", " "),
    check.names = FALSE
  )
  
  # Convert column names to lower case
  names(clinical_df) <- tolower(names(clinical_df))
  names(patient_df) <- tolower(names(patient_df))
  
  # ---- 2. Ensure required columns exist ----
  required_clin_cols <- c("rsid", "colour", "ici", "cancer", "phenotype")
  missing_clin_cols <- setdiff(required_clin_cols, names(clinical_df))
  
  if (length(missing_clin_cols) > 0) {
    stop(paste("Missing required columns in clinical file:", paste(missing_clin_cols, collapse = ", ")))
  }
  
  required_patient_cols <- c("rsid", "colour", "genotype")
  missing_patient_cols <- setdiff(required_patient_cols, names(patient_df))
  
  if (length(missing_patient_cols) > 0) {
    stop(paste("Missing required columns in patient file:", paste(missing_patient_cols, collapse = ", ")))
  }
  
  # ---- 3. Safe text cleaning ----
  clinical_df <- clinical_df %>%
    mutate(
      ici       = ifelse(is.na(ici) | ici == "", "Not Specified", str_trim(ici)),
      cancer    = ifelse(is.na(cancer), "", str_trim(cancer)),
      phenotype = ifelse(is.na(phenotype), "", str_trim(phenotype))
    )
  
  # ---- 4. PRS detection (case-insensitive, NA-safe) ----
  clinical_df <- clinical_df %>%
    mutate(
      cancer_upper = toupper(ifelse(is.na(cancer), "", cancer)),
      prs_weight   = ifelse(str_detect(cancer_upper, "PRS"), 1, 0)
    ) %>%
    select(-cancer_upper)
  
  # ---- 5. Join clinical + patient data ----
  report_data <- patient_df %>%
    inner_join(
      clinical_df,
      by = c("rsid", "colour")
    )
  
  # ---- 6. Reorder for readability ----
  expected_cols <- c(
    "rsid", "colour", "genotype",
    "description", "phenotype", "cancer", "ici",
    "pmid", "abstract_reference", "prs_weight"
  )
  
  # keep only columns that exist, avoid errors  
  cols_present <- intersect(expected_cols, names(report_data))
  
  report_data <- report_data %>%
    select(all_of(cols_present)) %>%
    arrange(rsid)
  
  return(report_data)
}


#Generate report

patient_name<-#need to work this out

generate_patient_report_tsv <- function(report_data, patient_name, output_dir) {
  
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  safe_name <- gsub(" ", "_", patient_name)
  tsv_file  <- file.path(output_dir, paste0("Genetic_Report_", safe_name, ".tsv"))
  
  # ===== 1. Build Header Text Lines =====
  header_lines <- c(
    paste0("Personalised Genetic Findings Report"),
    paste0("Patient Code:\t", patient_name),
    paste0("Date Generated:\t", Sys.Date()),
    "",
    "This report is for research purposes only.",
    "",
    "SECTION:\tIndividual SNP Findings",
    ""
  )
  
  # ===== 2. Individual SNP Table =====
  snp_table <- report_data %>%
    filter(prs_weight == 0) %>%
    mutate(
      Cancer = ifelse(is.na(cancer), "N/A", cancer),
      ICI = ifelse(is.na(ici), "N/A", ici),
      Observed_Clinical_Outcome = ifelse(is.na(phenotype), "N/A", phenotype),
      Reference = ifelse(
        !is.na(pmid) & pmid != "", paste0("PMID ", pmid),
        ifelse(!is.na(abstract_reference) & abstract_reference != "",
               paste0("ABSTRACT ", abstract_reference),
               "Not Available")
      )
    ) %>%
    select(RSID = rsid, Genotype = genotype, Cancer, ICI,
           Observed_Clinical_Outcome, Reference)
  
  # ===== 3. PRS Table =====
  prs_table <- report_data %>%
    filter(prs_weight > 0) %>%
    mutate(
      Observed_Clinical_Outcome = ifelse(is.na(phenotype), "N/A", phenotype),
      Reference = "PRS component"
    ) %>%
    select(RSID = rsid, Genotype = genotype, 
           Observed_Clinical_Outcome, Reference)
  
  total_prs_score <- nrow(prs_table)
  
  # ===== 4. Build PRS Section Header =====
  prs_header <- c(
    "",
    "SECTION:\tPolygenic Risk Score (PRS) Findings",
    paste0("Total PRS Score:\t", total_prs_score),
    ""
  )
  
  # ===== 5. Write everything to a TSV =====
  con <- file(tsv_file, open = "wt")
  
  # Write header text
  writeLines(header_lines, con)
  
  # Write SNP table
  write.table(
    snp_table,
    con,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  # PRS header
  writeLines(prs_header, con)
  
  # Write PRS table
  write.table(
    prs_table,
    con,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  close(con)
  
  return(tsv_file)
}

#print report
report_file <- generate_patient_report_tsv(
  report_data = report_data,
  patient_name = patient_name,
  output_dir = output_dir
)

print(report_file)
