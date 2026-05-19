
rm(list = ls())
graphics.off()

setwd("~/project/gene_data/")

library(GENESPACE)

load("wd/results/gsParams.rda", verbose = TRUE)

pdf("FH1_FH2_MH1_MH2.riparian.pdf", width = 14, height = 10)
ripDat1 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH1",
  genomeIDs = c("FH1", "FH2", "MH1", "MH2"),
  useOrder = FALSE,
  forceRecalcBlocks = FALSE
)
dev.off()

pdf("FH1_MH1.riparian.pdf", width = 12, height = 8)
ripDat2 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH1",
  genomeIDs = c("FH1", "MH1"),
  useOrder = FALSE,
  syntenyWeight = 0,
  forceRecalcBlocks = FALSE
)
dev.off()

pdf("FH2_MH2.riparian.pdf", width = 12, height = 8)
ripDat3 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH2",
  genomeIDs = c("FH2", "MH2"),
  useOrder = FALSE,
  syntenyWeight = 0,
  forceRecalcBlocks = FALSE
)
dev.off()

pdf("FH1_FH2.riparian.pdf", width = 12, height = 8)
ripDat4 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "FH1",
  genomeIDs = c("FH1", "FH2"),
  useOrder = FALSE,
  syntenyWeight = 0,
  forceRecalcBlocks = FALSE
)
dev.off()

pdf("MH1_MH2.riparian.pdf", width = 12, height = 8)
ripDat5 <- plot_riparian(
  gsParam = gsParam,
  refGenome = "MH1",
  genomeIDs = c("MH1", "MH2"),
  useOrder = FALSE,
  syntenyWeight = 0,
  forceRecalcBlocks = FALSE
)
dev.off()
