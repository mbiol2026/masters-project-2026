# chromosome_8_dotplots.R
# Creates focused dot plots for Chromosome 8 across all comparisons

library(ggplot2)
library(dplyr)
library(patchwork)

# ===== FUNCTION TO EXTRACT CHROMOSOME 8 FROM COORDS FILE =====
extract_chr8_data <- function(coords_file, ref_chr_name, qry_chr_name, 
                              ref_label, qry_label, pair_name) {
  
  if (!file.exists(coords_file)) {
    cat("File not found:", coords_file, "\n")
    return(NULL)
  }
  
  # Read file
  all_lines <- readLines(coords_file)
  first_data_line <- which(grepl("^[0-9]", all_lines))[1]
  
  if (is.na(first_data_line)) {
    cat("No data found in:", coords_file, "\n")
    return(NULL)
  }
  
  coords <- read.table(coords_file, 
                       skip = first_data_line - 1,
                       sep = "\t",
                       header = FALSE,
                       fill = TRUE,
                       strip.white = TRUE)
  
  # Assign column names
  if (ncol(coords) >= 13) {
    colnames(coords)[1:13] <- c("qry_start", "qry_end", "ref_start", "ref_end",
                                "len1", "len2", "pct_id", "len_r", "len_q",
                                "cov_r", "cov_q", "chr_ref", "chr_qry")
  } else {
    return(NULL)
  }
  
  # Clean chromosome names
  coords$chr_ref <- trimws(coords$chr_ref)
  coords$chr_qry <- trimws(coords$chr_qry)
  
  # Filter for Chromosome 8 only
  chr8_data <- coords %>%
    filter(chr_ref == ref_chr_name, chr_qry == qry_chr_name) %>%
    filter(!is.na(qry_start), !is.na(ref_start))
  
  if (nrow(chr8_data) == 0) {
    cat("No chr8 alignments found for:", pair_name, "\n")
    return(NULL)
  }
  
  # Add orientation
  chr8_data <- chr8_data %>%
    mutate(
      orientation = case_when(
        (ref_start < ref_end & qry_start < qry_end) ~ "Forward",
        (ref_start > ref_end & qry_start > qry_end) ~ "Forward",
        TRUE ~ "Reverse"
      ),
      ref_mid = (ref_start + ref_end) / 2,
      qry_mid = (qry_start + qry_end) / 2
    )
  
  return(chr8_data)
}

# ===== FUNCTION TO CREATE CHROMOSOME 8 DOT PLOT =====
create_chr8_plot <- function(data, pair_name, ref_label, qry_label) {
  
  if (is.null(data) || nrow(data) == 0) {
    return(NULL)
  }
  
  p <- ggplot(data, aes(x = ref_mid, y = qry_mid, color = orientation)) +
    geom_point(size = 1.2, alpha = 0.7) +
    scale_color_manual(
      values = c("Forward" = "red", "Reverse" = "blue"),
      name = "Orientation"
    ) +
    labs(
      title = paste(pair_name, "- Chromosome 8"),
      subtitle = paste("Alignments:", nrow(data),
                       "| Identity:", round(mean(data$pct_id), 1), "%"),
      x = paste(ref_label, "Chromosome 8 Position"),
      y = paste(qry_label, "Chromosome 8 Position")
    ) +
    theme_bw() +
    theme(
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14, face = "bold"),
      legend.position = "bottom",
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      aspect.ratio = 1
    ) +
    coord_fixed() +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", 
                color = "gray50", alpha = 0.5)
  
  return(p)
}

# ===== DEFINE CHROMOSOME 8 NAMES FOR EACH GENOME =====
# You'll need to find the actual chromosome 8 names from your data
# Based on your previous output:
# FH1: CM108963.1 (chr8 in the mapping)
# FH2: CM108976.1 (estimated - adjust as needed)
# MH1: CM142940.1 (chr8 in the mapping)
# MH2: CM142953.1 (estimated - adjust as needed)

# PLEASE VERIFY THESE NAMES FROM YOUR DATA:
chr8_names <- list(
  FH1 = "CM108963.1",    # Verify this is chr8 in FH1
  FH2 = "CM108976.1",    # Verify this is chr8 in FH2  
  MH1 = "CM142940.1",    # Verify this is chr8 in MH1
  MH2 = "CM142953.1"     # Verify this is chr8 in MH2
)

# ===== PROCESS EACH COMPARISON =====
comparisons <- list(
  list(name = "FH1_vs_FH2", ref = "FH1", qry = "FH2", 
       ref_chr = chr8_names$FH1, qry_chr = chr8_names$FH2,
       ref_label = "FH1", qry_label = "FH2"),
  
  list(name = "FH1_vs_MH1", ref = "FH1", qry = "MH1",
       ref_chr = chr8_names$FH1, qry_chr = chr8_names$MH1,
       ref_label = "FH1", qry_label = "MH1"),
  
  list(name = "FH1_vs_MH2", ref = "FH1", qry = "MH2",
       ref_chr = chr8_names$FH1, qry_chr = chr8_names$MH2,
       ref_label = "FH1", qry_label = "MH2"),
  
  list(name = "FH2_vs_MH1", ref = "FH2", qry = "MH1",
       ref_chr = chr8_names$FH2, qry_chr = chr8_names$MH1,
       ref_label = "FH2", qry_label = "MH1"),
  
  list(name = "FH2_vs_MH2", ref = "FH2", qry = "MH2",
       ref_chr = chr8_names$FH2, qry_chr = chr8_names$MH2,
       ref_label = "FH2", qry_label = "MH2"),
  
  list(name = "MH1_vs_MH2", ref = "MH1", qry = "MH2",
       ref_chr = chr8_names$MH1, qry_chr = chr8_names$MH2,
       ref_label = "MH1", qry_label = "MH2")
)

# Create output directory
output_dir <- "chromosome_8_plots"
dir.create(output_dir, showWarnings = FALSE)

# Store all plots
all_plots <- list()
summary_data <- list()

for (comp in comparisons) {
  cat("\nProcessing:", comp$name, "\n")
  
  # File path
  coords_file <- paste0(comp$name, "_alignment.filtered92.coords")
  
  # Extract chr8 data
  data <- extract_chr8_data(coords_file, 
                            comp$ref_chr, comp$qry_chr,
                            comp$ref_label, comp$qry_label,
                            comp$name)
  
  if (!is.null(data)) {
    # Create plot
    p <- create_chr8_plot(data, comp$name, comp$ref_label, comp$qry_label)
    
    if (!is.null(p)) {
      all_plots[[comp$name]] <- p
      
      # Save individual plot
      plot_file <- file.path(output_dir, paste0(comp$name, "_chr8.png"))
      ggsave(plot_file, p, width = 8, height = 8, dpi = 300)
      cat("  Saved:", plot_file, "\n")
      
      # Store summary data
      summary_data[[comp$name]] <- data.frame(
        Comparison = comp$name,
        Alignments = nrow(data),
        Forward = sum(data$orientation == "Forward"),
        Reverse = sum(data$orientation == "Reverse"),
        Avg_Identity = round(mean(data$pct_id), 1),
        Min_Identity = round(min(data$pct_id), 1),
        Max_Identity = round(max(data$pct_id), 1)
      )
    }
  }
}

# ===== CREATE COMBINED PLOT (All Chr8 comparisons in one figure) =====
if (length(all_plots) >= 2) {
  # Arrange plots in a grid (2x3 or 3x2)
  combined_plot <- wrap_plots(all_plots, ncol = 2, guides = "collect") +
    plot_annotation(
      title = "Chromosome 8 Alignments Across All Comparisons",
      subtitle = "Each panel shows chr8 from reference vs chr8 from query",
      theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
    )
  
  combined_file <- file.path(output_dir, "ALL_CHR8_COMPARISONS.png")
  ggsave(combined_file, combined_plot, width = 16, height = 24, dpi = 300)
  cat("\n✅ Combined plot saved:", combined_file, "\n")
}

# ===== CREATE SUMMARY TABLE =====
summary_table <- do.call(rbind, summary_data)
summary_file <- file.path(output_dir, "chr8_alignments_summary.tsv")
write.table(summary_table, summary_file, sep = "\t", row.names = FALSE, quote = FALSE)

cat("\n========================================\n")
cat("CHROMOSOME 8 ALIGNMENTS SUMMARY\n")
cat("========================================\n")
print(summary_table)

# ===== CREATE DETAILED REPORT =====
report_file <- file.path(output_dir, "chr8_analysis_report.txt")
cat("CHROMOSOME 8 CORRESPONDENCE ANALYSIS REPORT\n", file = report_file)
cat("=========================================\n\n", file = report_file, append = TRUE)
cat(paste("Date:", date()), file = report_file, append = TRUE)
cat("\n\n", file = report_file, append = TRUE)

for (comp in names(summary_data)) {
  df <- summary_data[[comp]]
  cat(paste("\n", comp, ":\n"), file = report_file, append = TRUE)
  cat(paste("  - Total alignments:", df$Alignments), file = report_file, append = TRUE)
  cat(paste("\n  - Forward matches:", df$Forward), file = report_file, append = TRUE)
  cat(paste("\n  - Reverse matches:", df$Reverse), file = report_file, append = TRUE)
  cat(paste("\n  - Average identity:", df$Avg_Identity, "%"), file = report_file, append = TRUE)
  cat(paste("\n  - Identity range:", df$Min_Identity, "-", df$Max_Identity, "%\n"), file = report_file, append = TRUE)
}

cat("\n\n=========================================\n", file = report_file, append = TRUE)
cat("CONCLUSION:\n", file = report_file, append = TRUE)
cat("If chr8 matches chr8 with high identity (>95%) and coverage, they represent the same chromosome.\n", file = report_file, append = TRUE)
cat("If chr8 matches a different chromosome (e.g., chr5), the numbering is inconsistent.\n", file = report_file, append = TRUE)

cat("\n✅ Analysis complete!\n")
cat("Output directory:", output_dir, "\n")
cat("Files created:\n")
cat("  - Individual plots: *_chr8.png\n")
cat("  - Combined plot: ALL_CHR8_COMPARISONS.png\n")
cat("  - Summary table: chr8_alignments_summary.tsv\n")
cat("  - Report: chr8_analysis_report.txt\n")

