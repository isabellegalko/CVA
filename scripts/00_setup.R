# Activate renv and ensure all required packages are installed and available.
# Author: Isabelle Galko
# Date: December 10, 2026

options(repos = c(CRAN = "https://cloud.r-project.org"))

if(!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv")
}

if(file.exists("renv/activate.R")) {
  source("renv/activate.R")
}

required_packages <- c(
  "pacman",
  "dplyr",
  "ggplot2",
  "stringr",
  "tidyverse",
  "tidync",
  "ncdf4",
  "lubridate",
  "here",
  "sf",
  "readxl",
  "rnaturalearth",
  "arrow",
  "terra",
  "data.table",
  "grid",
  "gridExtra",
  "egg",
  "ggpubr",
  "cowplot",
  "patchwork",
  "heatwaveR",
  "scales",
  "fs",
  "purrr"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if(length(missing_packages) > 0) {
  if(file.exists("renv.lock")) {
    renv::restore(prompt = FALSE)
  } 
  else{
    renv::install(missing_packages)
  }
}

missing_after_restore <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if(length(missing_after_restore) > 0) {
  stop(
    "Missing required packages after renv restore: ",
    paste(missing_after_restore, collapse = ", "),
    call. = FALSE
  )
}
