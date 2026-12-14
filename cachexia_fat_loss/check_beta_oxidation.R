#!/usr/bin/env Rscript
# Re-run the pre-existing 29-pathway family on the three prespecified sample
# subsets, and optionally check the main beta-oxidation result across all GO BP.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
stopifnot(length(file_arg) == 1L)
setwd(dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% "--whole-bp-only"))
local_lib <- Sys.getenv("GSE174128_R_LIB")
if (nzchar(local_lib)) .libPaths(c(normalizePath(local_lib, mustWork = TRUE), .libPaths()))
source("../inputs/analysis/enrichment.R")
read_tab <- function(path, ...) read.delim(path, check.names = FALSE, quote = "", comment.char = "", ...)
write_tab <- function(x, file) {
  dir.create("tables", showWarnings = FALSE)
  write.table(x, file.path("tables", file), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
main <- read_tab("../inputs/lipid_metabolism/tables/lipid_pathway_GSEA_CAMERA.tsv")
eligible <- main$id[main$test_status == "tested"]
stopifnot(length(eligible) == 29L, !anyDuplicated(eligible))
focus <- c("GO:0006635", "GO:0019433", "GO:0019432", "REACTOME_TRIGLYCERIDE_BIOSYNTHESIS",
           "REACTOME_TRIGLYCERIDE_CATABOLISM", "GO:0006633")
stopifnot(all(focus %in% eligible))
primary_rank <- read_tab("../inputs/tables/mrna_hallmark_rank.tsv", colClasses = c(NCBI_GeneID = "character"))
stopifnot(nrow(primary_rank) == 15095L, !anyDuplicated(primary_rank$NCBI_GeneID))

gsea <- function(sets, scores, bp_scan = FALSE) {
  stopifnot(!anyDuplicated(names(scores)), all(is.finite(scores)))
  set.seed(174128L)
  params <- if (bp_scan) BiocParallel::MulticoreParam(2L) else BiocParallel::SerialParam()
  if (bp_scan) {
    # The lower P limit only affects far smaller P values than the focal result.
    result <- fgsea::fgseaMultilevel(sets, scores, minSize = 10L, maxSize = 500L,
                                     eps = 1e-8, sampleSize = 101L, nPermSimple = 5000L, BPPARAM = params)
  } else {
    result <- fgsea::fgseaMultilevel(sets, scores, minSize = 10L, maxSize = 500L,
                                     eps = 0, sampleSize = 201L, nPermSimple = 10000L, BPPARAM = params)
  }
  as.data.frame(result)
}

if ("--whole-bp-only" %in% args) {
  universe <- primary_rank$NCBI_GeneID
  bp_sets <- go_collections(universe)[["GO BP"]]$sets
  bp_sets <- bp_sets[lengths(bp_sets) >= 10L & lengths(bp_sets) <= 500L]
  scores <- setNames(primary_rank$wald_z, universe)
  results <- gsea(bp_sets, scores, bp_scan = TRUE)
  stopifnot(setequal(results$pathway, names(bp_sets)))
  result <- results[results$pathway == "GO:0006635", ]
  stopifnot(nrow(result) == 1L, result$size == main$DESeq2_size[main$id == result$pathway],
            abs(result$ES - main$DESeq2_ES[main$id == result$pathway]) < 1e-8)
  write_tab(data.frame(model = "primary_DESeq2", pathway = result$pathway, rank_genes = length(scores),
                       pathway_genes = result$size, tested_GO_BP = nrow(results),
                       nonmissing_p = sum(is.finite(results$pval)), ES = result$ES, NES = result$NES,
                       p_value = result$pval, GO_BP_BH_FDR = result$padj,
                       log2_error = result$log2err), "beta_oxidation_all_GO_BP.tsv")
} else {
  go_ids <- intersect(eligible, main$id[main$collection == "GO BP"])
  mapping <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, go_ids, "ENTREZID", "GOALL"))
  go_sets <- lapply(split(mapping$ENTREZID[!is.na(mapping$ENTREZID)],
                          mapping$GOALL[!is.na(mapping$ENTREZID)]), unique)
  sets <- c(go_sets, gmt_sets("../inputs/data/reference/h.all.v2025.1.Hs.entrez.gmt", 50L),
            gmt_sets("../inputs/data/reference/c2.cp.kegg_legacy.v2025.1.Hs.entrez.gmt", 186L),
            gmt_sets("../inputs/lipid_metabolism/data/c2.cp.reactome.v2025.1.Hs.entrez.gmt", 1787L))[eligible]
  stopifnot(identical(names(sets), eligible), all(lengths(sets) > 0L))
  models <- data.frame(model = c("primary", "2021_only", "2022_only", "without_CAC2"),
                       n_CAC = c(6L, 3L, 3L, 5L), n_NCAC = c(5L, 3L, 2L, 5L),
                       design = c("~ submission + group", "~ group", "~ group", "~ submission + group"))
  summaries <- lapply(seq_len(nrow(models)), function(i) {
    model <- models[i, ]
    if (model$model == "primary") {
      d <- main[match(focus, main$id), ]
      return(data.frame(model[rep(1L, length(focus)), ], id = focus, ranked_genes = nrow(primary_rank),
                        pathway_genes = d$DESeq2_size, ES = d$DESeq2_ES, NES = d$DESeq2_NES,
                        p_value = d$DESeq2_p_value, panel_FDR = d$DESeq2_FDR,
                        panel_family = length(eligible), panel_testable = length(eligible)))
    }
    path <- sprintf("../inputs/tables/mrna_DESeq2_%s.tsv", model$model)
    x <- read_tab(path, colClasses = c(NCBI_GeneID = "character"))
    # Each model has its own valid Wald tests. Apply the original official
    # symbol / baseMean / feature ID tie-breaking rule within each model.
    x <- deduplicate_entrez(x[is.finite(x$wald_z) & is.finite(x$p_value), ])
    x <- x[order(-x$wald_z, x$NCBI_GeneID), ]
    scores <- setNames(x$wald_z, x$NCBI_GeneID)
    result <- gsea(sets, scores)
    stopifnot(!anyDuplicated(result$pathway), all(is.finite(result$pval)))
    sizes <- lengths(lapply(sets, intersect, y = names(scores)))
    testable <- eligible[sizes >= 10L & sizes <= 500L]
    stopifnot(setequal(result$pathway, testable), all(focus %in% testable))
    # Keep the original family size in BH even if a small pathway drops out
    # of a particular subset (treat the untestable hypothesis conservatively).
    result$panel_FDR <- p.adjust(result$pval, "BH", n = length(eligible))
    r <- result[match(focus, result$pathway), ]
    data.frame(model[rep(1L, length(focus)), ], id = focus, ranked_genes = length(scores),
               pathway_genes = r$size, ES = r$ES, NES = r$NES, p_value = r$pval,
               panel_FDR = r$panel_FDR, panel_family = length(eligible), panel_testable = length(testable))
  })
  result <- do.call(rbind, summaries)
  write_tab(result[result$id == "GO:0006635", ], "beta_oxidation_sensitivity.tsv")
  write_tab(result[result$id != "GO:0006635", ], "direct_lipid_pathway_sensitivity.tsv")
}
