## Load required packages
library(dplyr)
library(topGO)
library(biomaRt)

# ====== Building GO annotation for Sorghum bicolor (Gene to GO)

#collect gene names from biomart
if (!file.exists("Data/geneID2GO_sbicolor_NCBIv3.rds")) {
  
  # Method 01: Directly downloading from Ensembl
  mart <- biomaRt::useMart(
    biomart = "plants_mart",
    dataset = "sbicolor_eg_gene",
    host = "https://plants.ensembl.org")

  # Get ensembl gene ids and GO terms
  GTOGO <- biomaRt::getBM(
    attributes = c("ensembl_gene_id", "go_id"),
    mart = mart)
  #Remove blank entries
  GTOGO <- GTOGO[GTOGO$go_id != '',]
  # convert from table format to list format
  geneID2GO <- by(GTOGO$go_id,
                  GTOGO$ensembl_gene_id,
                  function(x) as.character(x))

  # # Method 02: Manually making the GO database from the annotation file from phytozyme
  # annotfile <- read.delim("Data/annotation--")
  # GTOGO <- annotfile[,c('locusName','GO')]
  # GTOGO <- GTOGO %>% mutate(across(where(is.character), stringr::str_trim))
  # GTOGO <- GTOGO %>%
  #   tidyr::separate_rows(GO, sep = ",")
  # 
  # #Remove blank entries
  # GTOGO <- GTOGO[GTOGO$GO != '',]
  # # convert from table format to list format
  # geneID2GO <- split(GTOGO$GO, GTOGO$locusName)
  
  saveRDS(geneID2GO, "Data/geneID2GO_sbicolor_NCBIv3.rds")
  
} else {
  geneID2GO <- readRDS("Data/geneID2GO_sbicolor_NCBIv3.rds")
}

# Functions for gene selection
# topDiffGenes <- function(allScore) {
#   return(allScore < 0.01)
# }
geneSel <- function(x) x == 1

#Function to get GO level
get_GO_level_BP <- function(go_id) {
  ancestors <- tryCatch(
    GOBPANCESTOR[[go_id]],
    error = function(e) NULL)
  if (is.null(ancestors)) {
    return(NA_integer_)}
  # level = number of ancestors + 1 (the term itself)
  as.integer(length(ancestors) + 1)
}
# ====== Running GO enrichment 
# statistic - options:  Kolmogorov-Smirnov ("ks"), Fisher ("fisher")
# Kolmogorov-Smirnov test directly compares two probability distributions based on their maximum distance.
testStat <- "fisher"
# algorithm options: 'weight01' (default), "elim"
#elim penalizes more general GO terms and leaves only more specific ones 
algorithmSelected <- "elim"

topGoBPAnalysis <- function(genesToTest, backgroundGenes) {
  
  stopifnot(all(genesToTest %in% backgroundGenes))
  
  # ===== making gene list ========
  genesToTest <- gsub("Sobic.","SORBI_3",genesToTest)
  backgroundGenes <- gsub("Sobic.","SORBI_3",backgroundGenes)
  geneList <- factor(as.integer(backgroundGenes %in% genesToTest), levels = c(0, 1))
  names(geneList) <- backgroundGenes

  sum(geneSel(geneList)) # number of DEGs against the background
  # nodeSize - prune the GO hierarchy from the terms which have less than nodeSize annotated genes
  # geneSel - function to select the genes for enrichment against the background
  # annot - map genes identifiers to GO terms
  GOdata <- new("topGOdata", 
                description = "BP enrichment", ontology = "BP",
                allGenes = geneList, geneSel = geneSel,
                nodeSize = 10,
                annot = annFUN.gene2GO, gene2GO = geneID2GO)
  
  if (length(usedGO(GOdata)) == 0) return(NULL)
  
  # define test using the weight01 algorithm (default) with fisher
  # ── run both algorithms with Fisher ───────────────────────────────────────
  res_elim    <- runTest(GOdata, algorithm = "elim",     statistic = "fisher")
  res_weight  <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
  
  # generate a table of results: we can use the GenTable function to generate a summary table with the results from tests applied to the topGOdata object.
  allRes <- GenTable(GOdata, 
                     elim     = res_elim,
                     weight01 = res_weight,
                     orderBy  = "elim",
                     topNodes=length(usedGO(GOdata)))
  
  # performing BH correction on our p values
  # note: topGO p-values are already somewhat corrected by the algorithm
  allRes$p.adj.elim   <- round(p.adjust(as.numeric(allRes$elim),   method = "BH"), 4)
  allRes$p.adj.weight <- round(p.adjust(as.numeric(allRes$weight01), method = "BH"), 4)
  
  # flag terms significant under both algorithms (high confidence hits)
  allRes$sig_both <- allRes$elim < 0.05 & allRes$weight01 < 0.05
  
  # Get genes that belong to each GO term
  sig_genes <- names(geneList)[geneList == 1]
  
  allRes$Genes <- sapply(allRes$GO.ID, function(go_term) {
    
    # all genes annotated to this GO term
    term_genes <- genesInTerm(GOdata, go_term)[[1]]
    # retain only the genes that were tested
    overlap_genes <- intersect(term_genes, sig_genes)
    # convert back to Sobic format
    overlap_genes <- gsub("SORBI_3","Sobic.",overlap_genes)
    paste(overlap_genes, collapse = ", ")
  })
  
  allRes <- allRes[order(allRes$p.adj.elim),]
  
  # add heirarchy level
  allRes$GOlevel <- sapply(allRes$GO.ID, get_GO_level_BP)
  
  return(allRes)
  
}
