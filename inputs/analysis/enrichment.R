map_gene_symbols <- function(symbols) {
  org <- org.Hs.eg.db::org.Hs.eg.db
  map_unique <- function(keys, column, keytype) {
    if (!length(keys)) return(setNames(character(), character()))
    suppressMessages(AnnotationDbi::mapIds(org, keys, column, keytype, multiVals = "asNA"))
  }
  official <- map_unique(intersect(symbols, AnnotationDbi::keys(org, "SYMBOL")), "ENTREZID", "SYMBOL")
  official_entrez <- unname(official[symbols])
  left <- symbols[is.na(official_entrez)]
  alias <- map_unique(intersect(left, AnnotationDbi::keys(org, "ALIAS")), "ENTREZID", "ALIAS")
  entrez <- official_entrez
  entrez[is.na(entrez)] <- unname(alias[left])
  canonical <- map_unique(unique(na.omit(entrez)), "SYMBOL", "ENTREZID")
  data.frame(feature_id = symbols, NCBI_GeneID = entrez, current_symbol = unname(canonical[entrez]),
             mapping = ifelse(!is.na(official_entrez), "official_symbol",
                              ifelse(!is.na(entrez), "unique_alias", "no_unique_match")))
}

gmt_sets <- function(file, expected) {
  lines <- strsplit(readLines(file, warn = FALSE), "\t", fixed = TRUE)
  stopifnot(length(lines) == expected, all(lengths(lines) >= 4L))
  ids <- vapply(lines, `[[`, character(1L), 1L)
  sets <- setNames(lapply(lines, function(line) unique(line[-c(1L, 2L)])), ids)
  stopifnot(!anyDuplicated(ids), all(grepl("^[0-9]+$", unlist(sets, use.names = FALSE))))
  sets
}

deduplicate_entrez <- function(x) {
  x <- x[!is.na(x$NCBI_GeneID), ]
  x <- x[order(x$mapping != "official_symbol", -x$baseMean, x$feature_id), ]
  x[!duplicated(x$NCBI_GeneID), ]
}

go_collections <- function(universe) {
  org <- org.Hs.eg.db::org.Hs.eg.db
  mappings <- suppressMessages(AnnotationDbi::select(org, keys = universe, keytype = "ENTREZID",
                                                      columns = c("GOALL", "ONTOLOGYALL")))
  mappings <- unique(mappings[, c("ENTREZID", "GOALL", "ONTOLOGYALL")])
  go <- GO.db::GO.db
  term_ids <- intersect(na.omit(mappings$GOALL), AnnotationDbi::keys(go, "GOID"))
  titles <- suppressMessages(AnnotationDbi::mapIds(go, keys = term_ids, column = "TERM", keytype = "GOID"))
  setNames(lapply(c("BP", "CC", "MF"), function(type) {
    x <- mappings[which(mappings$ONTOLOGYALL == type & mappings$GOALL %in% names(titles)), ]
    pathways <- split(x$ENTREZID, x$GOALL)
    list(sets = pathways, terms = titles[names(pathways)])
  }), c("GO BP", "GO CC", "GO MF"))
}

readable_name <- function(x, prefix) {
  cleaned <- tolower(gsub("_", " ", sub(paste0("^", prefix, "_"), "", x)))
  paste0(toupper(substr(cleaned, 1L, 1L)), substring(cleaned, 2L))
}

over_representation <- function(sets, terms, tested, direction, collection) {
  universe <- intersect(tested$NCBI_GeneID, unique(unlist(sets, use.names = FALSE)))
  pathways <- lapply(sets, intersect, y = universe)
  pathways <- pathways[lengths(pathways) >= 10L & lengths(pathways) <= 500L]
  query <- intersect(universe, tested$NCBI_GeneID[tested$direction == direction])
  hits <- lapply(pathways, intersect, y = query)
  k <- lengths(hits)
  m <- lengths(pathways)
  n <- length(query)
  N <- length(universe)
  p <- phyper(k - 1L, m, N - m, n, lower.tail = FALSE)
  stopifnot(length(pathways) > 0L, all(is.finite(p)), all(p[k == 0L] == 1))
  names_by_entrez <- setNames(tested$feature_id, tested$NCBI_GeneID)
  result <- data.frame(
    collection = collection, direction = direction, term_id = names(pathways),
    term = unname(terms[names(pathways)]), overlap = unname(k), set_size = unname(m),
    query_size = n, universe_size = N, fold_enrichment = if (n > 0L) unname((k / n) / (m / N)) else NA_real_,
    p_value = unname(p), FDR = unname(p.adjust(p, "BH")),
    hit_symbols = vapply(hits, function(ids) paste(names_by_entrez[ids], collapse = ","), character(1L)),
    row.names = NULL
  )
  result[order(result$FDR, result$p_value, -result$overlap, result$term_id), ]
}

run_hallmark <- function(hallmark, ranked) {
  ranked <- ranked[order(-ranked$wald_z, ranked$NCBI_GeneID), ]
  stats <- setNames(ranked$wald_z, ranked$NCBI_GeneID)
  symbols <- setNames(ranked$feature_id, ranked$NCBI_GeneID)
  set.seed(174128)
  fg <- as.data.frame(fgsea::fgseaMultilevel(pathways = hallmark, stats = stats, sampleSize = 201L,
                                              minSize = 15L, maxSize = 500L, eps = 0,
                                              nPermSimple = 10000L, BPPARAM = BiocParallel::SerialParam()))
  fg <- fg[order(fg$padj, fg$pval, -abs(fg$NES), na.last = TRUE), ]
  gsea <- data.frame(
    term_id = fg$pathway, term = readable_name(fg$pathway, "HALLMARK"), size = fg$size,
    ES = fg$ES, NES = fg$NES, p_value = fg$pval, FDR = fg$padj, log2_error = fg$log2err,
    leading_edge_Entrez = vapply(fg$leadingEdge, paste, character(1L), collapse = ","),
    leading_edge_symbols = vapply(fg$leadingEdge, function(ids) paste(symbols[ids], collapse = ","), character(1L))
  )
  list(gsea = gsea, stats = stats)
}

run_enrichment <- function(mrna, edger) {
  tested <- deduplicate_entrez(mrna[mrna$status == "tested", ])
  ranked <- deduplicate_entrez(mrna[!is.na(mrna$p_value) & is.finite(mrna$wald_z), ])
  ranked <- ranked[order(-ranked$wald_z, ranked$NCBI_GeneID), ]
  write_tsv(ranked[, c("NCBI_GeneID", "feature_id", "current_symbol", "wald_z", "baseMean")],
            "mrna_hallmark_rank.tsv")
  write_tsv(tested[, c("NCBI_GeneID", "feature_id", "current_symbol", "direction")],
            "mrna_ora_input_universe.tsv")

  collections <- go_collections(tested$NCBI_GeneID)
  kegg <- gmt_sets("data/reference/c2.cp.kegg_legacy.v2025.1.Hs.entrez.gmt", 186L)
  collections[["KEGG Legacy"]] <- list(sets = kegg, terms = setNames(readable_name(names(kegg), "KEGG"),
                                                                  names(kegg)))
  ora <- do.call(rbind, lapply(names(collections), function(name) {
    x <- collections[[name]]
    rbind(over_representation(x$sets, x$terms, tested, "Higher in CAC", name),
          over_representation(x$sets, x$terms, tested, "Lower in CAC", name))
  }))
  write_tsv(ora, "mrna_GO_KEGG_ORA_all.tsv")
  write_tsv(ora[ora$FDR < fdr_cutoff, ], "mrna_GO_KEGG_ORA_FDR05.tsv")

  hallmark <- gmt_sets("data/reference/h.all.v2025.1.Hs.entrez.gmt", 50L)
  primary <- run_hallmark(hallmark, ranked)
  gsea <- primary$gsea
  stats <- primary$stats
  edger$baseMean <- edger$logCPM
  edger$wald_z <- sign(edger$log2FC) * sqrt(edger$QL_F)
  alternative <- run_hallmark(hallmark, deduplicate_entrez(edger[is.finite(edger$wald_z), ]))$gsea
  a <- match(gsea$term_id, alternative$term_id)
  overlap <- data.frame(term_id = gsea$term_id, term = gsea$term,
                        DESeq2_NES = gsea$NES, DESeq2_FDR = gsea$FDR,
                        edgeR_NES = alternative$NES[a], edgeR_FDR = alternative$FDR[a],
                        same_direction = sign(gsea$NES) == sign(alternative$NES[a]))
  write_tsv(gsea, "mrna_hallmark_GSEA_all.tsv")
  write_tsv(gsea[which(gsea$FDR < fdr_cutoff), ], "mrna_hallmark_GSEA_FDR05.tsv")
  write_tsv(alternative, "mrna_hallmark_GSEA_edgeR_ranks.tsv")
  write_tsv(overlap, "mrna_hallmark_GSEA_comparison.tsv")
  write_tsv(data.frame(
    FDR_available_source_genes = sum(mrna$status == "tested"),
    unique_entrez_for_ORA = nrow(tested),
    ranked_source_genes = sum(!is.na(mrna$p_value) & is.finite(mrna$wald_z)),
    unique_entrez_ranked = length(stats),
    tied_rank_entries_beyond_first = sum(duplicated(stats)),
    hallmark_sets_tested = nrow(gsea),
    hallmark_sets_FDR05 = sum(gsea$FDR < fdr_cutoff, na.rm = TRUE)
  ), "mrna_enrichment_input_summary.tsv")
  write_tsv(AnnotationDbi::metadata(org.Hs.eg.db::org.Hs.eg.db), "OrgDb_annotation_version.tsv")
  list(ora = ora, gsea = gsea, stats = stats, hallmark = hallmark)
}
