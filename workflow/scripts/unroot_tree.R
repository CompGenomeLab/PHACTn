#!/usr/bin/env Rscript

# Set CRAN mirror and load/install ape library
cran_mirror <- "https://cloud.r-project.org"
options(repos = c(CRAN = cran_mirror))
#if (!requireNamespace("ape", quietly = TRUE)) {
  #install.packages("ape", dependencies = TRUE)
#}
library(ape)

# Get command-line arguments
args <- commandArgs(trailingOnly = TRUE)

# Simple argument check
if (length(args) != 2) {
  stop("Usage: Rscript script_name.R <input_tree_file> <output_tree_file>")
}

# file existence check
if (!file.exists(args[1])) {
  stop(paste("Input file not found:", args[1]))
}

# unrooting function 
unroot_tree <- function(tree_file, out_file) {
  tree <- tryCatch(
    read.tree(tree_file),
    error = function(e) stop(paste("Invalid tree file:", e$message))
  )
  
  unrooted_tree <- unroot(tree)
  write.tree(unrooted_tree, file = out_file)
}

# Call function with provided arguments
unroot_tree(tree_file = args[1], out_file = args[2])