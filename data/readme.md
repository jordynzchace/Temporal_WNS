## This dataset includes:

## Cleaned genotype matrices
- Used as inputs for vcf_screener.R
- Separated into:
  - het-path (all metrics except for allelic richness calculated with this filtered dataset
  - ar-path (filtered more strictly for allelic richness calculations)

## Population maps
- The population maps used as inputs for vcf_screener.R for each species.

## Metadata
- all_species_by_year.csv: all species combined including Species, ID, Year
- all_county_samples.csv: all species combined including County, Year, PRE/POST, Spp, population, Included in Het-path, Included in AR-path

## Additional larger files coming soon
- These large files are in the process of review with the Illinois Data Repository.
- I will add the corresponding accession numbers and links as soon as they become available.
  - Raw unfiltered fasta files
  - Minimally filtered vcf files (used as input for vcf_screener.R)
