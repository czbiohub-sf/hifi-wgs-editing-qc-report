#!/usr/bin/env Rscript

# WGS Depth Plot Generator
# Usage: Rscript plot_depth.R <bed_file> <output_dir> <sample_name> [chromosomes]

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  cat("Usage: Rscript plot_depth.R <bed_file> <output_dir> <sample_name> [chromosomes]\n")
  cat("  bed_file:    Path to mosdepth regions.bed.gz file\n")
  cat("  output_dir:  Directory to save plots\n")
  cat("  sample_name: Sample identifier for plot titles\n")
  cat("  chromosomes: Optional comma-separated list (default: 1,2,3,X)\n")
  quit(status = 1)
}

bed_file <- args[1]
output_dir <- args[2]
sample_name <- args[3]
chromosomes <- if (length(args) > 3) unlist(strsplit(args[4], ",")) else c("1", "2", "3", "X")

# Create output directory
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Check if required packages are installed and install if needed
check_and_install <- function(pkg) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat(paste("Installing package:", pkg, "\n"))
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager", repos = "https://cran.r-project.org/")
    }
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
    library(pkg, character.only = TRUE)
  }
}

# Install required packages
suppressMessages({
  check_and_install("karyoploteR")
  check_and_install("BSgenome")
  check_and_install("GenomeInfoDb")
  check_and_install("GenomicRanges")
})

# Verify packages loaded correctly
if (!require("karyoploteR", quietly = TRUE)) {
  stop("Failed to load karyoploteR package")
}
library("BSgenome")
library("GenomicRanges")
library("GenomeInfoDb")

# Plot parameters
SCALE <- 2
POINTSIZE <- 0.2
POINTGLYPH <- 19
GENOME <- 'hg38'
DEPTH_THRESHOLD <- 10  # Mark regions below this depth in red
MAX_DEPTH <- 100       # Cap depth visualization

# Function to plot depth for a single chromosome
plot_chromosome_depth <- function(depth_data, chromosome, sample_name, output_dir) {
  # Filter data for this chromosome - try both with and without "chr" prefix
  chr_name <- paste0("chr", chromosome)
  chr_data <- depth_data[depth_data$chr == chr_name, ]
  
  # If no data found with "chr" prefix, try without
  if (nrow(chr_data) == 0) {
    chr_data <- depth_data[depth_data$chr == chromosome, ]
    chr_name <- chromosome
  }
  
  if (nrow(chr_data) == 0) {
    cat(paste("No data found for chromosome", chromosome, "(tried both", chr_name, "and", chromosome, ")\n"))
    cat("Available chromosomes in data:", paste(unique(depth_data$chr)[1:min(5, length(unique(depth_data$chr)))], collapse=", "), "...\n")
    return(NULL)
  }
  
  # Create output filename
  output_file <- file.path(output_dir, paste0(sample_name, "_chr", chromosome, "_depth.png"))
  
  cat(paste("Generating plot for chromosome", chromosome, "(", nrow(chr_data), "regions) ...\n"))
  
  # Debug: show sample of data
  cat(paste("Data sample - chr:", chr_data$chr[1], "start:", chr_data$start[1], "depth:", chr_data$depth[1], "\n"))
  
  # Create PNG plot
  png(output_file, width = 1200 * SCALE, height = 600 * SCALE, res = 100)
  
  tryCatch({
    # Create karyotype plot - use working approach from prototype
    cat(paste("Attempting to plot chr_name:", chr_name, "\n"))
    
    # Get default plot parameters
    pp <- getDefaultPlotParams(plot.type = 1)
    
    # Create the plot using chr parameter (not chromosomes)
    kp <- plotKaryotype(
      genome = GENOME, 
      chr = chr_name,
      main = paste(sample_name, "- Chromosome", chromosome, "Depth Coverage (500bp windows)"),
      plot.type = 1,
      cex = SCALE * 0.8
    )
    
    # Separate low coverage regions
    low_coverage <- chr_data[chr_data$depth < DEPTH_THRESHOLD, ]
    normal_coverage <- chr_data[chr_data$depth >= DEPTH_THRESHOLD, ]
    
    # Plot normal coverage points in blue
    if (nrow(normal_coverage) > 0) {
      kpPoints(
        kp, 
        x = normal_coverage$start, 
        y = pmin(normal_coverage$depth, MAX_DEPTH) / MAX_DEPTH,  
        chr = chr_name,
        col = 'steelblue', 
        pch = POINTGLYPH, 
        cex = POINTSIZE * SCALE
      )
    }
    
    # Plot low coverage points in red
    if (nrow(low_coverage) > 0) {
      kpPoints(
        kp, 
        x = low_coverage$start, 
        y = pmin(low_coverage$depth, MAX_DEPTH) / MAX_DEPTH, 
        chr = chr_name,
        col = 'red', 
        pch = POINTGLYPH, 
        cex = POINTSIZE * SCALE * 1.2
      )
    }
    
    # Add depth axis
    kpAxis(
      kp, 
      ymin = 0, 
      ymax = MAX_DEPTH, 
      numticks = 6, 
      cex = SCALE * 0.7,
      col = "gray30"
    )
    
    # Add coverage statistics as text
    mean_depth <- round(mean(chr_data$depth), 1)
    low_coverage_pct <- round(100 * nrow(low_coverage) / nrow(chr_data), 1)
    
    dev.off()
    cat(paste("Saved:", output_file, "\n"))
    return(output_file)
    
  }, error = function(e) {
    dev.off()
    cat(paste("Error plotting chromosome", chromosome, ":", e$message, "\n"))
    return(NULL)
  })
}

# Main execution
tryCatch({
  cat(paste("Loading depth data from:", bed_file, "\n"))
  
  # Read the BED file
  if (!file.exists(bed_file)) {
    stop(paste("Input file not found:", bed_file))
  }
  
  # Determine if file is compressed
  if (grepl("\\.gz$", bed_file)) {
    depth_data <- read.table(gzfile(bed_file), header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  } else {
    depth_data <- read.table(bed_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  }
  
  # Set column names
  colnames(depth_data) <- c("chr", "start", "end", "depth")
  
  cat(paste("Loaded", nrow(depth_data), "depth regions\n"))
  
  # Generate plots for each requested chromosome
  generated_plots <- c()
  for (chrom in chromosomes) {
    plot_file <- plot_chromosome_depth(depth_data, chrom, sample_name, output_dir)
    if (!is.null(plot_file)) {
      generated_plots <- c(generated_plots, plot_file)
    }
  }
  
  cat(paste("Generated", length(generated_plots), "depth plots\n"))
  
  # Return list of generated files
  if (length(generated_plots) > 0) {
    cat("Generated plots:\n")
    for (plot in generated_plots) {
      cat(paste("  ", plot, "\n"))
    }
  }
  
}, error = function(e) {
  cat(paste("Script failed:", e$message, "\n"))
  quit(status = 1)
})

cat("Depth plotting completed successfully\n")
