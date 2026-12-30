# Quantitating primer-template interactions using deconstructed PCR

Scripts and supporting files for the manuscript *Quantitating primer-template interactions using deconstructed PCR*.

## Data availability

Raw sequence data files are available at the Sequence Read Archive (SRA) of the National Center for Biotechnology Information (NCBI) under BioProjects `PRJNA513137` and `PRJNA1072695`.

## Repository notes

It is expected that the repository files and folders are kept together in a single project directory.

The active scripts resolve their own working directory locally, so manual `wd` editing is not required.

The run-first scripts can rebuild the workflow from FASTQ inputs, but the core `data_tables` files generated from those runs are already included here. Re-running from FASTQ is optional unless you want to recreate the intermediate tables yourself.

The very large generated file `data_tables/raw_long_feature_table.csv` is treated as a rebuildable intermediate and is not tracked in GitHub.

If you want to work from FASTQ files, they should be downloaded from SRA, merged, and renamed appropriately for this workflow. The shell scripts in `data_tables/sh/` are retained as supporting utilities for that preparation step.

## Run order

1. `1a_fastq_2_feature_table.R`
   Builds the feature tables and supporting summary tables from the Quantitating FASTQ files.
2. `1b_fastq_2_error_matrix_A1.R`
   Builds the A01 per-sample error matrices in `error_matrix/`.
3. `2b_error_matrix_2_A1_error_table.R`
   Summarizes the A01 error matrices into `A1_error_table.csv`.
4. `2a_feature_table_2_plots.R`
   Builds the index, mismatch, and long-form tables and exports Figures 3, 4, and 5.
5. `3b_A1_error_table_2_Figure_6_error_rate.R`
   Builds the Figure 6 summaries and error-rate plot from `A1_error_table.csv`.

The compatibility wrapper `remove later fastq_2_A1_error_rate.R` is retained only as a convenience runner for the split A01 workflow.

## Repository structure

```text
Quantitating_primer_template_interactions/
|-- 1a_fastq_2_feature_table.R
|-- 1b_fastq_2_error_matrix_A1.R
|-- 2a_feature_table_2_plots.R
|-- 2b_error_matrix_2_A1_error_table.R
|-- 3b_A1_error_table_2_Figure_6_error_rate.R
|-- _globalStuff.R
|-- helperJ.R
|-- Quantitating primer-template interactions.pdf
|-- Naqib_et_al_Supplemental_Figures_1-16.pdf
|-- Naqib_et_al_Supplemental_Figures_17-18.pdf
|-- FastQ/
|-- data_tables/
|   |-- sh/
|   |-- A1_error_table.csv
|   |-- A1_regional_error_table.csv
|   |-- A1_ttest_primer_n20.csv
|   |-- error_table.csv
|   |-- feature_reference.csv
|   |-- feature_table.csv
|   |-- file_conversion_data.xlsx
|   |-- file_names.csv
|   |-- gBlocks_amplicon.csv
|   |-- index_table.csv
|   |-- long_feature_table.csv
|   |-- mismatch_table.csv
|   |-- new_file_names.csv
|   |-- other_feature_table.csv
|   |-- Pear_Summary.xlsx
|   |-- polygon.csv
|   |-- raw_feature_table.csv
|   |-- reference_data.xlsx
|   |-- synthetic_DNA.csv
|   |-- t_feature_reference.csv
|   `-- ttest_table.csv
|-- error_matrix/
|   `-- em_*.csv
`-- output/
```

## Output handling

The scripts use `set_output()` to direct generated review outputs into:

- `output_data/<script_title>/` for intermediate tables and check files
- `output_plot/<script_title>/` for human-view plot exports

Those output folders are runtime-generated and are typically not committed back to GitHub.

## Publication audit and batch execution

Run `Rscript run_figures.R` to render all retained analysis figure scripts with progress and per-script logs. Uses the supplied processed tables; raw sequencing reconstruction is optional. See [PUBLICATION_VALIDATION.md](PUBLICATION_VALIDATION.md) for verified results and remaining gaps. Fresh figures and the formatted audit workbook are in `output_plot/`; reusable analysis objects are in `output_data/`.

Export mapping: `Fig_5a.png` is published Figure 5A; `Fig_5b.png` is published Figure 5C. The current scripts do not assemble the table panels into the final publication composites.
