These scripts perform the genomic diversity and spatial structure analyses described in the associated manuscript. The scripts are intended to be run in the following order, with the spatial structure analyses performed separately from the genomic diversity workflow.

## ------------------
## 1. vcf_screener.R
## ------------------
This script takes the vcf output files from Stacks Populations and performs two main duties. A) It allows users to interactively filter the datasets for missing data, ultimately creating cleaned genotype matrices for each species that will be input into the genomic_diversity_analysis.R script. B) It performs rarefaction testing to determine the ideal downsampling size ("Best N") for each species. 

REQUIRED INPUT FILES:
- minimally filtered vcf file (mine were produced in Stacks Populations)
- population maps for each species

## --------------------------------
## 2. genomic_diversity_analysis.R
## --------------------------------
This is the primary analysis script used for this manuscript. It calculates several summary statistics for each sampling strategy (Best N, All Available, N5, and Max Equal). Best N must be set manually based on the results of the vcf_screener.R script. It also generates a null distribution to compare these observations to using a permutation approach. This script uses the cleaned genotype matrices generated in vcf_screener.R as its primary input files. 

REQUIRED INPUT FILES:
-  screener_base: a directory with all the outputs from vcf_screener.R for each species
-  popmap_base: a directory with all species population maps 
-  year_file: temporal information about all species combined with rows for each individual; requires columns: Species, ID, Year

## ---------------------
## 3. plotting_script.R
## ---------------------
This script uses the outputs of genomic_diversity_analysis.R to generate visualizations of the results, including violin plots and histograms for each species, summary statistic, and sampling strategy.

REQUIRED INPUT FILES:
- plotting_inputs.rds: generated at the end of genomic_diversity_analysis.R

## ------------------------------------------------------------------
## 4/5. spatial_structure_analysis.R and spatial_report_template.Rmd
## ------------------------------------------------------------------
These files work together to test for evidence of spatial structure using fastSTRUCTURE, principal coordinates analysis (PCoA), and isolation by distance (IBD) for a single species. It assumes that fastSTRUCTURE chooseK.py has already been run and uses the .meanQ files. You must manually input the best K results from chooseK.py into the driver script. The driver script will call the template to generate a PDF report for each species. 

REQUIRED INPUT FILES:
- metadata_file (all_county_samples.csv): contains information for all species together. Must contain ID, County, Spp columns.
- directory that contains the fastSTRUCTURE outputs, specifically .meanQ (you will manually input best K)
