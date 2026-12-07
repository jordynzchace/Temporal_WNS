## ==============================================================================
## Script: spatial_structure_analysis.R
## Project: Comparative temporal genomics reveals divergent evolutionary responses to anthropogenic stressors in bats
##
## Description: Plots results of fastSTRUCTURE
##.             runs PCoA, and Isolation by Distance (IBD) tests
##   
##
## Author: Jordyn Chace
## Created: December 2026
##
##   This script:
##     1. Loads shared sample metadata.
##     2. Defines species-specific input files and analysis parameters.
##     3. Checks that required input files are available.
##     4. Calls spatial_report_template.RMD for each species.
##
##   Spatial analyses and report generation are performed within the
##   accompanying R Markdown template.
##
## Required companion file:
##   spatial_report_template.Rmd
##
## BEFORE RUNNING THIS:
## Run fastSTRUCTURE including chooseK.py on vcf files filtered using the following stacks parameters:
## -R 0.70, -min-mac 2, –write-single-snp, –min-gt-depth 5
##
## Have the vcf files, sample metadata, .meanQ files, and best-k results in the input directory
## 
###############################################################################


## ============================================================================
## 1. USER SETTINGS
## ============================================================================

## ---- Project directories ----

project_dir <- "PATH/TO/PROJECT/DIRECTORY"

input_dir <- file.path(project_dir, "input")
output_dir <- file.path(project_dir, "output")

template <- file.path(
  project_dir,
  "spatial_report_template.Rmd"
)

## ---- Shared metadata ----
## Needs to contain columns: ID, County, Spp (other columns ok if included)
metadata_file <- file.path(
  input_dir,
  "all_county_samples.csv"
)

## ---- Output directories ----

report_dir <- file.path(output_dir, "supplemental_reports")


## ============================================================================
## 2. LOAD SHARED METADATA
## ============================================================================

## Load the sample metadata used by the R Markdown template.
## The template expects an object named all_county_samples.

all_county_samples <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE
)

## Check required metadata columns.
required_columns <- c("ID", "Spp", "County")

missing_columns <- setdiff(
  required_columns,
  names(all_county_samples)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}


## ============================================================================
## 3. SPECIES-SPECIFIC PARAMETERS
## ============================================================================

## Define the input files and analysis settings for each species.
##
## best_k and chooseK_note should reflect the verified chooseK.py results.
## k_range should include the K values available in the fastSTRUCTURE output.

species_params <- list(
  
  EPFU = list(
    species_name = "Eptesicus fuscus",
    species_code = "EPFU",
    vcf_path = file.path(input_dir, "EPFU", "EPFU.vcf"),
    meanQ_dir = file.path(input_dir, "EPFU", "fastSTRUCTURE"),
    k_range = 10,
    best_k = 1,
    chooseK_note = "VERIFY chooseK.py result"
  ),
  
  LABO = list(
    species_name = "Lasiurus borealis",
    species_code = "LABO",
    vcf_path = file.path(input_dir, "LABO", "LABO.vcf"),
    meanQ_dir = file.path(input_dir, "LABO", "fastSTRUCTURE"),
    k_range = 10,
    best_k = 1,
    chooseK_note = "VERIFY chooseK.py result"
  ),
  
  LACI = list(
    species_name = "Lasiurus cinereus",
    species_code = "LACI",
    vcf_path = file.path(input_dir, "LACI", "LACI.vcf"),
    meanQ_dir = file.path(input_dir, "LACI", "fastSTRUCTURE"),
    k_range = 10,
    best_k = 1,
    chooseK_note = "VERIFY chooseK.py result"
  ),
  
  MYLU = list(
    species_name = "Myotis lucifugus",
    species_code = "MYLU",
    vcf_path = file.path(input_dir, "MYLU", "MYLU.vcf"),
    meanQ_dir = file.path(input_dir, "MYLU", "fastSTRUCTURE"),
    k_range = 10,
    best_k = 1,
    chooseK_note = "VERIFY chooseK.py result"
  ),
  
  MYSE = list(
    species_name = "Myotis septentrionalis",
    species_code = "MYSE",
    vcf_path = file.path(input_dir, "MYSE", "MYSE.vcf"),
    meanQ_dir = file.path(input_dir, "MYSE", "fastSTRUCTURE"),
    k_range = 10,
    best_k = 1,
    chooseK_note = "VERIFY chooseK.py result"
  )
)


## ============================================================================
## 4. VALIDATE INPUTS
## ============================================================================

## Check that the report template and metadata file exist.

if (!file.exists(template)) {
  stop("R Markdown template not found: ", template)
}

if (!file.exists(metadata_file)) {
  stop("Sample metadata file not found: ", metadata_file)
}

## Check species-specific VCF and fastSTRUCTURE directories.

for (sp in names(species_params)) {
  
  params <- species_params[[sp]]
  
  if (!file.exists(params$vcf_path)) {
    stop("VCF not found for ", sp, ": ", params$vcf_path)
  }
  
  if (!dir.exists(params$meanQ_dir)) {
    stop(
      "fastSTRUCTURE directory not found for ",
      sp, ": ", params$meanQ_dir
    )
  }
  
  if (!any(grepl(
    "\\.meanQ$",
    list.files(params$meanQ_dir)
  ))) {
    stop("No fastSTRUCTURE .meanQ files found for ", sp)
  }
}


## ============================================================================
## 5. CREATE OUTPUT DIRECTORIES
## ============================================================================

dir.create(
  report_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## ============================================================================
## 6. RENDER SPECIES-SPECIFIC REPORTS
## ============================================================================

## Create an environment containing the shared metadata.
## This makes all_county_samples available to the R Markdown template.

render_env <- new.env(parent = globalenv())
render_env$all_county_samples <- all_county_samples

## Track successful report generation.

render_results <- list()

for (sp in names(species_params)) {
  
  message("\n========================================")
  message("Generating spatial report: ", sp)
  message("========================================")
  
  params <- species_params[[sp]]
  
  output_file <- paste0(
    sp,
    "_spatial_structure_supplement.pdf"
  )
  
  tryCatch({
    
    rmarkdown::render(
      input = template,
      output_file = output_file,
      output_dir = report_dir,
      params = params,
      envir = render_env,
      quiet = FALSE
    )
    
    render_results[[sp]] <- "Success"
    
    message("Completed: ", sp)
    
  }, error = function(e) {
    
    render_results[[sp]] <<- paste(
      "Failed:",
      conditionMessage(e)
    )
    
    message("ERROR generating report for ", sp)
    message(conditionMessage(e))
  })
}


## ============================================================================
## 7. REPORT GENERATION SUMMARY
## ============================================================================

render_summary <- data.frame(
  species = names(render_results),
  status = unlist(render_results),
  stringsAsFactors = FALSE
)

print(render_summary)

write.csv(
  render_summary,
  file = file.path(report_dir, "spatial_report_generation_summary.csv"),
  row.names = FALSE
)

message("\nSpatial structure report generation finished.")
message("Reports saved to: ", report_dir)

