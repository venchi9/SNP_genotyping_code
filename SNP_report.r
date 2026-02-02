#This needs checking

############################
# Load libraries
############################
library(dplyr)
library(stringr)

############################
# Set directories
############################
data_dir <- "/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/data"
fig_dir  <- "/directflow/SCCGGroupShare/projects/venchi/Lung/SNP_genotyping/figures"

############################
# Assign files
############################
clinical_path <- file.path(data_dir, "clinical_associations.csv")
patient_path  <- file.path(data_dir, "LB042/patient_results.csv")
patient_ID    <- file.path(data_dir, "LB042/patient_code.csv")

############################
# Read patient identifier
############################
patient_ID_df <- read.csv(patient_ID, stringsAsFactors = FALSE)
patient_name  <- patient_ID_df$patient_code

############################
# Load CSVs
############################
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

############################
# Normalize column names
############################
names(clinical_df) <- tolower(names(clinical_df))
names(patient_df)  <- tolower(names(patient_df))

############################
# Clean text columns
############################
clinical_df <- clinical_df %>%
  mutate(
    ici       = ifelse(is.na(ici) | ici=="", "Not Specified", str_trim(ici)),
    cancer    = ifelse(is.na(cancer), "", str_trim(cancer)),
    phenotype = ifelse(is.na(phenotype), "", str_trim(phenotype)),
    is_prs    = toupper(phenotype) == "PRS"
  )

############################
# Join patient and clinical data
############################
report_data <- data.frame()

# Loop over each patient rsID
for (i in 1:nrow(patient_df)) {
  this_rsid <- patient_df$rsid[i]
  this_colour <- patient_df$colour[i]
  
  # Filter clinical_df for this rsID and matching colour
  match_rows <- clinical_df %>%
    filter(rsid == this_rsid & colour == this_colour)
  
  # Add to report_data
  report_data <- bind_rows(report_data, match_rows)
}

# View result
report_data

############################
# Separate PRS rows
############################

prs_clinical <- clinical_df %>%
  filter(is_prs == TRUE)

  #Match the colours
prs_matched <- prs_clinical %>%
  rowwise() %>%
  mutate(
    patient_colour = patient_df$colour[match(rsid, patient_df$rsid)]
  ) %>%
  filter(patient_colour %in% c(homo_colour, het_colour, nul_colour)) %>%
  ungroup()

############################
# Compute PRS component score
############################
prs_matched <- prs_matched %>%
  rowwise() %>%
  mutate(
    genotype_score = case_when(
      patient_colour == homo_colour ~ as.numeric(homo_score),
      patient_colour == het_colour  ~ as.numeric(het_score),
      patient_colour == nul_colour  ~ as.numeric(nul_score),
      TRUE                          ~ 0
    ),
    chi_s = as.numeric(chi_s),
    prs_component_score = genotype_score ^ chi_s
  ) %>%
  ungroup()

# ---- 4. Calculate total PRS score and interpretation ----
total_prs_score <- sum(prs_matched$prs_component_score, na.rm = TRUE)

# ----------------------------
# 6. Interpret PRS score
# ----------------------------
prs_interpretation <- ifelse(
  total_prs_score > 25.36,
  "Increased risk of treatment-related toxicity detected",
  "No increased risk of treatment-related toxicity detected"
)

#Generate the genotype table for the PRS
prs_table <- prs_matched %>%
  rowwise() %>%
  mutate(
    Genotype = case_when(
      patient_colour == homo_colour ~ paste0(allele1_vic, allele1_vic), # homo ref
      patient_colour == het_colour  ~ paste0(allele1_vic, allele2_fam), # hetero
      patient_colour == nul_colour  ~ paste0(allele2_fam, allele2_fam), # homo alt
      TRUE                          ~ NA_character_
    )
  ) %>%
  ungroup() %>%
  select(rsID = rsid, Genotype)

############################
# SNP table (non-PRS)
############################
snp_table <- report_data %>%
  filter(!is_prs) %>%
  select(
    RSID = rsid,
    Genotype = genotype,
    Cancer = cancer,
    ICI = ici,
    Observed_Clinical_Outcome = phenotype,
    PMID = pmid
  )

############################
# Write report
############################
safe_name <- gsub(" ", "_", patient_name)
tsv_file <- file.path(fig_dir, paste0("Genetic_Report_", safe_name, ".tsv"))

con <- file(tsv_file, open = "wt")

writeLines(c(
  "Personalised Genetic Findings Report",
  "These results are for research purposes only",
  paste0("Patient Code:\t", patient_name),
  paste0("Date Generated:\t", Sys.Date()),
  "",
  "SECTION:\tIndividual SNP Findings",
  ""
), con)

write.table(snp_table, con, sep="\t", row.names=FALSE, quote=FALSE)

writeLines(c(
  "",
  "SECTION:\tPolygenic Risk Score (PRS) Findings",
  paste0("Total PRS Score:\t", round(total_prs_score, 2)),
  paste0("Interpretation:\t", prs_interpretation),
  ""
), con)

write.table(prs_table, con, sep = "\t", row.names = FALSE, quote = FALSE)

close(con)



print(tsv_file)
