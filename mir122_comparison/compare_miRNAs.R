#!/usr/bin/env Rscript

# Reproduce the six-sample comparison from the deposited mature-miRNA counts.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script) == 1L)
setwd(dirname(normalizePath(script)))
lib <- Sys.getenv("GSE174128_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(ggplot2)
  library(patchwork)
})
dir.create("tables", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
read_tsv <- function(path) read.delim(path, check.names = FALSE, quote = "", comment.char = "")
write_tsv <- function(x, filename) {
  write.table(x, file.path("tables", filename), sep = "\t", row.names = FALSE, na = "NA",
              quote = FALSE, fileEncoding = "UTF-8")
}

target <- "hsa-miR-122-5p"
input <- read_tsv("../inputs/data/source/GSE174128_original_counts_with_annotation.tsv")
meta <- subset(read_tsv("../inputs/tables/sample_manifest.tsv"), miRNA_included)
meta$group <- factor(meta$group, c("NCAC", "CAC"))
meta <- meta[order(meta$group, meta$gsm), ]
rownames(meta) <- meta$label
counts <- as.matrix(input[, tolower(meta$GEO_title)])
rownames(counts) <- input$miRNA_id
colnames(counts) <- meta$label
stopifnot(!anyDuplicated(rownames(counts)), all(is.finite(counts)), all(counts >= 0),
          all(counts == floor(counts)), nrow(meta) == 6L, all(table(meta$group) == 3L),
          identical(sort(meta$gsm), paste0("GSM", seq(5287691L, 5287696L))),
          identical(as.character(meta$stage), ifelse(meta$group == "CAC", "III", "II")),
          input$Sequence[match(target, input$miRNA_id)] == "TGGAGTGTGACAATGGTGTTTG")

# The primary model matches the original whole-library analysis. The BH
# correction is applied before any literature or display panel is selected.
keep <- filterByExpr(counts, group = meta$group, min.count = 10, min.total.count = 15)
dds <- DESeqDataSetFromMatrix(counts[keep, ], meta, ~ group)
dds <- estimateSizeFactors(dds, type = "poscounts")
fit <- DESeq(dds, test = "Wald", minReplicatesForReplace = Inf, quiet = TRUE)
coef_name <- "group_CAC_vs_NCAC"
primary <- results(fit, name = coef_name, alpha = 0.05)
shrunk <- lfcShrink(fit, coef = coef_name, res = primary, type = "normal", quiet = TRUE)
d <- data.frame(miRNA = rownames(primary), log2FC = primary$log2FoldChange,
                log2FC_shrunk = shrunk$log2FoldChange,
                CI95_low = primary$log2FoldChange - qnorm(0.975) * primary$lfcSE,
                CI95_high = primary$log2FoldChange + qnorm(0.975) * primary$lfcSE,
                p_value = primary$pvalue, FDR = primary$padj)
previous <- read_tsv("../inputs/tables/mirna_DESeq2_all.tsv")
idx <- match(d$miRNA, previous$feature_id)
stopifnot(!anyNA(idx), identical(is.na(d$FDR), is.na(previous$FDR[idx])),
          isTRUE(all.equal(d$log2FC, previous$log2FC[idx], tolerance = 1e-7)),
          isTRUE(all.equal(d$FDR, previous$FDR[idx], tolerance = 1e-7)))

# A second count model estimates how sensitive the inference is to the method.
design <- model.matrix(~ group, meta)
y <- DGEList(counts[keep, ], group = meta$group)
y <- normLibSizes(y, method = "TMM")
y <- estimateDisp(y, design, robust = TRUE)
fit_edger <- glmQLFit(y, design, robust = TRUE)
tab <- topTags(glmQLFTest(fit_edger, coef = "groupCAC"), n = Inf, sort.by = "none")$table
i <- match(d$miRNA, rownames(tab))
stopifnot(!anyNA(i), all(is.finite(tab$FDR)))
d$edgeR_log2FC <- tab$logFC[i]
d$edgeR_FDR <- tab$FDR[i]
eligible <- is.finite(d$FDR)
d$rank_FDR <- rank(d$FDR, ties.method = "min", na.last = "keep")
d$rank_abs_log2FC <- NA_integer_
d$rank_abs_log2FC[eligible] <- rank(-abs(d$log2FC[eligible]), ties.method = "min")
d <- d[order(d$rank_FDR, d$p_value, d$miRNA, na.last = TRUE), ]
write_tsv(d, "all_miRNA_ranks.tsv")

# Include Sun et al.'s full Table S5. Two previously studied adipose miRNAs
# supply biological comparators. miR-151b is the runner-up in absolute effect
# among the entries with a primary FDR and is labelled as a data-selected comparator.
sun <- paste0("hsa-miR-", c("122-5p", "1-3p", "337-3p", "323a-3p", "329-3p",
                            "485-3p", "431-5p", "411-3p", "495-3p", "548ay-5p", "410-3p"))
kulyte <- c("hsa-miR-378a-3p", "hsa-miR-483-5p")
comparators <- data.frame(miRNA = c(sun, kulyte, "hsa-miR-151b"),
                          basis = rep(c("Sun et al. 2021, Table S5", "Kulyte et al. 2014, adipose tissue",
                                        "Second-largest primary absolute log2FC among FDR-eligible entries"),
                                      c(length(sun), length(kulyte), 1L)))
panel <- c(target, "hsa-miR-1-3p", "hsa-miR-151b", "hsa-miR-410-3p", kulyte)
comparators$in_figure <- comparators$miRNA %in% panel
j <- match(comparators$miRNA, d$miRNA)
stopifnot(!anyNA(j), !anyDuplicated(comparators$miRNA))
comparators <- cbind(comparators, d[j, -1L])
write_tsv(comparators, "literature_and_effect_comparators.tsv")

all_samples <- expand.grid(miRNA = unique(c(comparators$miRNA, "hsa-miR-122-3p")),
                           sample = meta$label, stringsAsFactors = FALSE)
ind <- match(all_samples$sample, meta$label)
all_samples$gsm <- meta$gsm[ind]
all_samples$group <- meta$group[ind]
all_samples$stage <- meta$stage[ind]
all_samples$raw_count <- counts[cbind(match(all_samples$miRNA, rownames(counts)), ind)]
all_samples$size_factor <- sizeFactors(fit)[ind]
all_samples$normalized_count <- all_samples$raw_count / all_samples$size_factor
all_samples$library_CPM <- 1e6 * all_samples$raw_count / colSums(counts)[ind]
write_tsv(all_samples, "sample_expression.tsv")

samples <- subset(all_samples, miRNA == target)
tested <- d[is.finite(d$FDR), ]
tgt <- d[d$miRNA == target, ]
sig <- tested[tested$FDR < .05, ]
check <- data.frame(n_input = nrow(counts), n_modeled = sum(keep), n_with_primary_FDR = nrow(tested),
                    n_down_FDR05 = sum(sig$log2FC < 0), n_up_FDR05 = sum(sig$log2FC > 0),
                    target_rank_FDR = tgt$rank_FDR, target_rank_abs_log2FC = tgt$rank_abs_log2FC,
                    target_FC = 2^tgt$log2FC, target_FC_CI95_low = 2^tgt$CI95_low,
                    target_FC_CI95_high = 2^tgt$CI95_high, edgeR_FDR_family = nrow(tab))
write_tsv(check, "ranking_summary.tsv")
stopifnot(tgt$rank_FDR == 1L, tgt$rank_abs_log2FC == 1L,
          d$rank_abs_log2FC[d$miRNA == "hsa-miR-151b"] == 2L,
          max(samples$normalized_count[samples$group == "CAC"]) < min(samples$normalized_count[samples$group == "NCAC"]))

source("plot_comparison.R")
body_md <- knitr::knit(text = readLines("研究引入.Rmd", encoding = "UTF-8"),
                       envir = environment(), quiet = TRUE)
body_html <- commonmark::markdown_html(body_md, extensions = "table")
figure_path <- "figures/miR122_comparison.png"
figure_src <- base64enc::dataURI(file = figure_path, mime = "image/png")
body_html <- sub(paste0('src="', figure_path, '"'), paste0('src="', figure_src, '"'), body_html, fixed = TRUE)
style <- paste("body{max-width:980px;margin:30px auto;padding:0 24px 36px;color:#203843;",
               "font:16px/1.7 'PingFang SC','Noto Sans CJK SC',sans-serif}h1{font-size:29px}",
               "h2{margin-top:1.3em;font-size:21px}img{max-width:100%;height:auto}a{color:#006a65}",
               "table{border-collapse:collapse;display:block;overflow-x:auto}td,th{padding:5px 10px;",
               "border-bottom:1px solid #cddcd8}th{background:#f1f6f4}blockquote{border-left:3px solid #006a65;",
               "margin:8px 0;padding:2px 18px;background:#f2f7f5}li{margin:.5em 0}")
writeLines(c('<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width, initial-scale=1">',
             '<title>miR-122-5p 与胃癌恶病质皮下脂肪</title>', paste0("<style>", style, "</style></head><body>"),
             body_html, "</body></html>"), "研究引入.html", useBytes = TRUE)
writeLines(capture.output(sessionInfo()), "tables/R_session_info.txt")
