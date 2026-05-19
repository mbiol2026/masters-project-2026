
rm(list = ls())
graphics.off()

setwd("~/project/gene_data/")

library(GENESPACE)

load("wd/results/gsParams.rda", verbose = TRUE)

# All genomes
ripDat1 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH1",
  genomeIDs = c("FH1", "FH2", "MH1", "MH2"),
  useOrder = FALSE,
  forceRecalcBlocks = FALSE
)

# Female vs Male H1
ripDat2 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH1",
  genomeIDs = c("FH1", "MH1"),
  useOrder = FALSE,
  syntenyWeight = 0
)

# Female vs Male H2
ripDat3 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH2",
  genomeIDs = c("FH2", "MH2"),
  useOrder = FALSE,
  syntenyWeight = 0
)

# Female comparison
ripDat4 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH1",
  genomeIDs = c("FH1", "FH2"),
  useOrder = FALSE,
  syntenyWeight = 0
)

# Male comparison
ripDat5 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "MH1",
  genomeIDs = c("MH1", "MH2"),
  useOrder = FALSE,
  syntenyWeight = 0
)
