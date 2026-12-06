library(dplyr)
library(KEGGREST)
library(clusterProfiler)

# ====== Building KEGG annotation for Sorghum bicolor

if (!file.exists("Data/kegg_sbicolor_pathways.rds")) {
  
  # KEGG organism code for Sorghum bicolor is "sbi"
  # verify with: KEGGREST::keggList("organism") 
  
  # get all KEGG pathways for sorghum
  sbi_pathways <- KEGGREST::keggList("pathway", "sbi")
  pathway_ids  <- names(sbi_pathways)
  
  cat("Found", length(pathway_ids), "KEGG pathways for Sorghum bicolor\n")
  
  # get gene-to-pathway mapping
  # KEGGREST limits queries to 10 entries at a time so we chunk it
  gene2pathway <- list()
  #  === rebuild gene2pathway using Sobic IDs ===
  # but first map NCBI -> Sobic via biomaRt 
  if (!file.exists("Data/ncbi_to_sobic_map.rds")) {
    
    mart <- biomaRt::useMart(
      biomart = "plants_mart",
      dataset = "sbicolor_eg_gene",
      host    = "https://plants.ensembl.org"
    )
    
    # check available ID types with: listFilters(mart)
    # entrezgene_id is the NCBI gene ID
    id_map <- biomaRt::getBM(
      attributes = c("entrezgene_id", "ensembl_gene_id"),
      mart       = mart
    ) %>%
      dplyr::filter(!is.na(entrezgene_id), ensembl_gene_id != "") %>%
      dplyr::mutate(
        entrezgene_id  = as.character(entrezgene_id),
        # convert SORBI_3001G000100 -> Sobic.001G000100 to match your format
        Sobic_ID = gsub("SORBI_3", "Sobic.", ensembl_gene_id)
      )
    
    saveRDS(id_map, "Data/ncbi_to_sobic_map.rds")
    cat("Mapped", nrow(id_map), "NCBI IDs to Sobic IDs\n")
    
  } else {
    id_map <- readRDS("Data/ncbi_to_sobic_map.rds")
  }
  
  ncbi_to_sobic <- setNames(id_map$Sobic_ID, id_map$entrezgene_id)
  
  chunks <- split(pathway_ids, ceiling(seq_along(pathway_ids) / 10))
  
  for (i in seq_along(chunks)) {
    if (i %% 10 == 0) cat("Fetching pathway chunk", i, "of", length(chunks), "\n")
    tryCatch({
      res <- KEGGREST::keggGet(chunks[[i]])
      for (entry in res) {
        pw_id   <- entry$ENTRY
        pw_genes <- entry$GENE  # KEGG gene IDs
        # keep only numeric IDs, drop KO terms like "[KO:K18584]"
        pw_genes <- pw_genes[grepl("^[0-9]+$", pw_genes)]
        # map  ncbi IDs to sobic
        pw_genes <- ncbi_to_sobic[pw_genes]
        if (!is.null(pw_genes)) {
          for (g in pw_genes) {
            gene2pathway[[g]] <- c(gene2pathway[[g]], pw_id)
          }
        }
      }
      Sys.sleep(0.3)  # be polite to KEGG API
    }, error = function(e) {
      cat("Error in chunk", i, ":", conditionMessage(e), "\n")
    })
  }
  
  # also build pathway ID to name mapping
  pathway_info <- data.frame(
    PathwayID   = names(sbi_pathways),
    PathwayName = as.character(sbi_pathways),
    stringsAsFactors = FALSE
  )
  
  kegg_data <- list(gene2pathway = gene2pathway,
                    pathway_info = pathway_info)
  
  saveRDS(kegg_data, "Data/kegg_sbicolor_pathways.rds")
  cat("KEGG annotation saved\n")
  
} else {
  kegg_data <- readRDS("Data/kegg_sbicolor_pathways.rds")
}

gene2pathway  <- kegg_data$gene2pathway
pathway_info  <- kegg_data$pathway_info

# ====== KEGG enrichment function (mirrors topGoBPAnalysis structure) ──────────

keggPathwayAnalysis <- function(genesToTest, backgroundGenes) {
  
  stopifnot(all(genesToTest %in% backgroundGenes))
  
  # map to pathways using clusterProfiler's enricher (works with custom annotation)
  # build term2gene and term2name data frames for enricher
  term2gene <- stack(gene2pathway) %>%
    dplyr::rename(GeneID = ind, PathwayID = values) %>%
    dplyr::select(PathwayID, GeneID) %>%
    dplyr::filter(GeneID %in% backgroundGenes)   # restrict to background
  
  term2name <- pathway_info %>%
    dplyr::rename(PathwayID = PathwayID, PathwayName = PathwayName) %>%
    dplyr::mutate(PathwayName = gsub(" - Sorghum bicolor \\(sorghum\\)", "", PathwayName))
  
  if (nrow(term2gene) == 0) {
    cat("No KEGG annotations found for background genes\n")
    return(NULL)
  }
  
  result <- clusterProfiler::enricher(
    gene          = genesToTest,
    universe      = backgroundGenes,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name,
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,      # return all, filter later (mirrors topGO approach)
    qvalueCutoff  = 1,
    minGSSize     = 10,     # mirrors nodeSize = 10 in topGO
    maxGSSize     = 500
  )
  
  if (is.null(result) || nrow(as.data.frame(result)) == 0) return(NULL)
  
  allRes <- as.data.frame(result) %>%
    dplyr::rename(
      PathwayID   = ID,
      PathwayName = Description,
      p.val       = pvalue,
      p.adj       = p.adjust
    ) %>%
    # parse gene counts from GeneRatio and BgRatio (format: k/n)
    tidyr::separate(GeneRatio, into = c("k", "n"), sep = "/", convert = TRUE) %>%
    tidyr::separate(BgRatio,   into = c("M", "N"), sep = "/", convert = TRUE) %>%
    dplyr::mutate(
      GeneRatio     = k / n,
      FoldEnrichment = (k / n) / (M / N),
      # convert gene IDs back to Sobic. format
      Genes = gsub("sbi:", "", geneID)
    ) %>%
    dplyr::select(PathwayID, PathwayName, k, n, M, N,
                  GeneRatio, FoldEnrichment, p.val, p.adj, Genes) %>%
    dplyr::arrange(p.adj)
  
  return(allRes)
}

# ====== example usage (mirrors topGO script) ─────────────────────────────────

# single gene set
# kegg_results <- keggBPAnalysis(genesToTest   = my_deg_list,
#                                backgroundGenes = background_genes)

# across multiple groups (mirrors the loop pattern from your topGO script)
# GOresults <- data.frame()
# for (index in 1:length(all_overlap_genes)) {
#   setRes <- keggBPAnalysis(all_overlap_genes[[index]], backgroundGenes)
#   if (is.null(setRes)) next
#   setRes <- if (nrow(setRes[setRes$p.adj <= 0.05, ]) < 10) setRes[1:10, ] \
#             else setRes[setRes$p.adj <= 0.05, ]
#   setRes$Group    <- names(all_overlap_genes)[index]
#   setRes$numGenes <- length(all_overlap_genes[[index]])
#   GOresults <- rbind.data.frame(GOresults, setRes)
# }