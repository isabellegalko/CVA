# Execute the complete analysis pipeline for the GOA CVA.
# Author: Isabelle Galko
# Date: December 10, 2026

source("scripts/00_functions.R")

source("scripts/01_sensitivity_analysis.R")
source("scripts/02_load_gfdl_outputs.R")
source("scripts/03_exposure_analysis.R")
source("scripts/04_vulnerability.R")