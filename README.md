### Negative Binomial Mixture Model for Identification of Noise in Antibody-Antigen Specificity Predictions from Single-Cell Data

<p align="center">
<img width="700" height="250" alt="Picture9" src="https://github.com/user-attachments/assets/a79452c9-b5fd-4e2d-b5a8-a4db3f9b3c7f" />
</p>

#### Wasdin et al., Bioinformatics Advances, 2024.
https://academic.oup.com/bioinformaticsadvances/article/4/1/vbae170/7916500?guestAccessKey=


-------------- 

Code for manuscript demonstrating use of model fitting and predictions on LIBRA-seq dataset with SARS-CoV-2 binding B cells. To fit to new data, adapt code in fig5_model_fitting.ipynb.

Notebooks included:

* fig1_dist_plots.ipynb: distributions of raw data shown in Figure 2
* preprocessing_pipeline.ipynb: basic filtering of raw data and separation of VRC01 cells
* fig4_model_comparison.ipynb: fitting of different types of mixture models for Figure 4
* fig5_model_fitting.ipynb: fitting model to Donor 2 UMI counts, with plots for Figure 5

These notebooks use data from /data directory and import functions from /MM_functions

Python libraries needed include:
* Numpy, Pandas, Seaborn, Matplotlib
* Scipy
* Levenshtein
* Biopython
* Statsmodels
