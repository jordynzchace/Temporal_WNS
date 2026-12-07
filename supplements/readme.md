Included supplemental results:

## Spatial Considerations
- For each species, a PDF report generated with spatial_report_template.Rmd
- A composite map (made by Christopher Miller) showing the counties included for each temporal population 

## Supplemental_Data_1.xlsx
- Multi-tab excel file with summary statistic results for all sampling strategies
  - Best N: rarefaction selected best size to downsample
  - All Available: uses all available samples for both temporal populations, not adjusting for sample size imbalance
  - Max Equal: downsamples the larger temporal sample to the size of the smaller temporal sample for each species
  - N_5: downsamples both PRE and POST to n=5


 ## Rarefaction curves generated in the vcf_screener.R script
 - To select the ideal sample size for each species to be downsampled to, rarefaction curves were generated
 - Curves were generated for each species testing:
  - Best N: adding additional individuals and recalculating expected heterozygosity
  - Best X: adding additional replicates at a given Best N to assess if 100 replicates (x=100) are sufficient to reach a fairly stable estimate 

 ## Alternative Sampling Strategy Patchwork Plots
 - The only sampling strategy presented as a patchwork for all metrics showing change over time was Best N
 - Here we present the corresponding plots for other sampling strategies (All Available, Max Equal, N_5)
