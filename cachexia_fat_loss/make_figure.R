#!/usr/bin/env Rscript

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script) == 1L)
setwd(dirname(normalizePath(script)))
lib <- Sys.getenv("GSE174128_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
read_tsv <- function(dir, file) {
  read.delim(file.path(dir, file), quote = "", comment.char = "", stringsAsFactors = FALSE)
}
general <- "../inputs/tables"
lipid <- "../inputs/lipid_metabolism/tables"
de <- read_tsv(general, "mrna_DESeq2_all.tsv")
ql <- read_tsv(general, "mrna_edgeR_all.tsv")
ranked <- read_tsv(general, "mrna_hallmark_rank.tsv")
r_ql <- match(ranked$feature_id, ql$feature_id)
ranked <- ranked[is.finite(ranked$wald_z) & is.finite(ql$QL_F[r_ql]) & is.finite(ql$log2FC[r_ql]), ]
stats <- sort(setNames(ranked$wald_z, ranked$NCBI_GeneID), decreasing = TRUE)
stopifnot(length(stats) == 15095L, !anyDuplicated(names(stats)))

path <- read_tsv(lipid, "lipid_pathway_GSEA_CAMERA.tsv")
path <- subset(path, id == "GO:0006635")
stopifnot(nrow(path) == 1L, path$DESeq2_NES > 0)
members <- unique(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = path$id,
                                        keytype = "GOALL", columns = "ENTREZID")$ENTREZID)
curve <- fgsea::plotEnrichmentData(members, stats)
peak <- curve$curve[which.max(curve$curve$ES), ]
ticks <- as.data.frame(curve$ticks)
ticks$id <- names(stats)[ticks$rank]
leading <- strsplit(path$DESeq2_leading_edge_Entrez, ",", fixed = TRUE)[[1L]]
ticks$leading <- ticks$id %in% leading
stopifnot(nrow(ticks) == path$DESeq2_size,
          setequal(ticks$id[ticks$rank <= peak$rank], leading),
          abs(peak$ES - path$DESeq2_ES) < 1e-6)
genes <- ranked[match(ticks$id, ranked$NCBI_GeneID), c("feature_id", "NCBI_GeneID")]
genes$effect <- de$log2FC[match(genes$feature_id, de$feature_id)]
genes$leading <- ticks$leading
genes <- genes[order(-genes$effect, genes$feature_id), ]
genes$index <- seq_len(nrow(genes))
stopifnot(all(is.finite(genes$effect)), nrow(genes) == 72L)

samples <- subset(read_tsv(lipid, "lipid_marker_sample_counts.tsv"), gene == "SORL1")
samples$group <- factor(samples$group, c("NCAC", "CAC"))
samples$submission <- factor(samples$submission)
stopifnot(identical(as.integer(table(samples$group)), c(5L, 6L)), !anyDuplicated(samples$sample))
cross <- read_tsv(lipid, "transcriptome_FDR05_lipid_annotated.tsv")
cross <- subset(cross, feature_id == "SORL1")
stopifnot(nrow(cross) == 1L)
datasets <- list(de, ql, read_tsv(general, "mrna_DESeq2_2021_only.tsv"),
                 read_tsv(general, "mrna_DESeq2_2022_only.tsv"),
                 read_tsv(general, "mrna_DESeq2_without_CAC2.tsv"))
effects <- do.call(rbind, lapply(datasets, function(tbl) {
  g <- tbl[tbl$feature_id == "SORL1", , drop = FALSE]
  stopifnot(nrow(g) == 1L)
  if (!"CI95_low" %in% names(g)) g$CI95_low <- g$CI95_high <- NA_real_
  g[, c("log2FC", "CI95_low", "CI95_high", "FDR")]
}))
effects$row <- 5:1
effects$label <- c("DESeq2 · 全部", "edgeR · 全部", "仅 2021 年", "仅 2022 年", "剔除 CAC2")
effects$fdr_label <- formatC(effects$FDR, digits = 3, format = "g")
effects$fdr_label[effects$FDR > 0.999] <- formatC(effects$FDR[effects$FDR > 0.999],
                                                    digits = 4, format = "f")
stopifnot(isTRUE(all.equal(effects$log2FC,
                           as.numeric(cross[1, c("log2FC", "edgeR_log2FC", "cohort_2021_log2FC",
                                                "cohort_2022_log2FC", "without_CAC2_log2FC")]))))

font <- Sys.getenv("GSE174128_PLOT_FONT", "Hiragino Sans GB")
ink <- "#152F40"
muted <- "#51636B"
oxid <- "#1A736D"
rust <- "#AC5632"
grey <- "#B2C0C2"
groups <- c(NCAC = "#51738B", CAC = rust)
theme_set(theme_minimal(base_size = 11, base_family = font) +
  theme(text = element_text(colour = ink), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "#DFE5E6", linewidth = .3),
        axis.title = element_text(size = 9.5), axis.text = element_text(size = 9, colour = muted),
        plot.title = element_text(face = "bold", size = 14, hjust = 0, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 10, colour = muted, margin = margin(b = 10)),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.caption = element_text(size = 8, hjust = 0, colour = muted),
        plot.margin = margin(11, 12, 9, 12), legend.position = "none"))
path_note <- sprintf("DESeq2 排序   NES %+.2f   ·   FDR %.5f", path$DESeq2_NES, path$DESeq2_FDR)
a <- ggplot(as.data.frame(curve$curve), aes(rank, ES)) +
  annotate("rect", xmin = 0, xmax = peak$rank, ymin = 0, ymax = Inf,
           fill = "#EAF4F1") +
  geom_hline(yintercept = 0, colour = "#899DA2", linewidth = .35) +
  geom_line(colour = oxid, linewidth = .78) +
  geom_point(data = as.data.frame(peak), colour = oxid, size = 2) +
  geom_segment(data = ticks, aes(x = rank, xend = rank, y = -.11, yend = -.078, colour = leading),
               inherit.aes = FALSE, linewidth = .34) +
  scale_colour_manual(values = c("TRUE" = oxid, "FALSE" = "#839496")) +
  scale_y_continuous(breaks = c(0, .2, .4), limits = c(-.12, .54)) +
  scale_x_continuous(breaks = c(1L, 5000L, 10000L, length(stats)),
                     labels = c("1", "5,000", "10,000", "15,095"), expand = expansion(mult = c(.02, .03))) +
  labs(title = "A   脂肪酸 β 氧化基因集向恶病质组富集",
       subtitle = path_note, x = "Wald 统计量排序（左端为恶病质组高表达）", y = "运行富集分数",
       caption = sprintf("GO:0006635。短线为通路成员。阴影区含 %d 个核心富集基因。", length(leading)))

b <- ggplot(genes, aes(index, effect)) +
  geom_hline(yintercept = 0, colour = "#758B90", linewidth = .4) +
  geom_col(aes(fill = leading), width = .86) +
  scale_fill_manual(values = c("TRUE" = oxid, "FALSE" = grey)) +
  scale_x_continuous(breaks = c(1, 20, 40, 60, nrow(genes)), expand = expansion(mult = c(.02, .02))) +
  scale_y_continuous(expand = expansion(mult = c(.05, .29))) +
  ggrepel::geom_text_repel(data = subset(genes, feature_id %in% c("ETFB", "HADHB", "ECI2")),
                           aes(label = feature_id), nudge_y = .26, nudge_x = 3,
                           segment.colour = "#698C8A", min.segment.length = 0, segment.size = .30,
                           family = font, size = 3, seed = 274L, box.padding = .28, max.overlaps = Inf) +
  labs(title = "B   β 氧化通路成员的表达变化",
       subtitle = sprintf("%d 个通路基因中，%d 个在恶病质组效应估计为正", nrow(genes), sum(genes$effect > 0)),
       y = "log2FC（恶病质 / 非恶病质）", x = "通路基因（按 log2FC 降序）",
       caption = "深绿色为核心富集基因。ETFB、HADHB 和 ECI2 的单基因 FDR 均大于 0.05。")

c <- ggplot(samples, aes(group, log2_normalized_count_plus_1)) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar",
               width = .57, colour = muted, linewidth = .32) +
  geom_point(aes(fill = group), shape = 21, stroke = .4, colour = "white", size = 3.5,
             position = position_jitter(width = .12, height = 0, seed = 174128L)) +
  scale_fill_manual(values = groups) +
  scale_x_discrete(labels = c(NCAC = "非恶病质", CAC = "恶病质")) +
  facet_wrap(~ submission, labeller = labeller(submission = function(x) paste0(x, " 年提交"))) +
  theme(strip.text = element_text(colour = ink, size = 10),
        strip.background = element_rect(fill = "#EBEFEF", colour = NA),
        panel.spacing.x = grid::unit(12, "pt")) +
  labs(title = "C   恶病质组皮下脂肪的 SORL1 表达较低",
       subtitle = "每个点代表一名患者，横线为各组中位数", x = NULL, y = "log2（标准化计数 + 1）",
       caption = "全部为胃癌患者。恶病质组 6 人均为 III 期，非恶病质组 5 人均为 II 期。")

intervals <- subset(effects, is.finite(CI95_low))
q_col <- max(0, intervals$CI95_high) + .3
d <- ggplot(effects, aes(log2FC, row)) +
  geom_vline(xintercept = 0, linewidth = .4, linetype = "dashed", colour = "#8A9A9D") +
  geom_segment(data = intervals, aes(x = CI95_low, xend = CI95_high, yend = row),
               colour = "#637A80", linewidth = .55) +
  geom_point(aes(fill = row == 5), shape = 21, colour = rust, stroke = .65, size = 2.9) +
  scale_fill_manual(values = c("TRUE" = rust, "FALSE" = "white")) +
  geom_text(aes(x = q_col, label = fdr_label), family = font, hjust = .5, size = 3.15, colour = ink) +
  annotate("text", x = q_col, y = 5.7, label = "FDR", family = font, size = 3.15, fontface = "bold") +
  scale_y_continuous(breaks = effects$row, labels = effects$label, limits = c(.6, 5.96), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(-3, 1), limits = c(min(intervals$CI95_low) - .12, q_col + .33)) +
  theme(panel.grid.major.y = element_blank()) +
  labs(title = "D   SORL1 在不同分析中的效应估计",
       subtitle = sprintf("主模型 log2FC %.2f   ·   95%% CI [%.2f, %.2f]", cross$log2FC,
                          cross$CI95_low, cross$CI95_high),
       x = "log2FC（恶病质 / 非恶病质）", y = NULL,
       caption = "横线为 DESeq2 的 95% Wald 区间。edgeR 以点表示估计值。")

sens <- read_tsv("tables", "beta_oxidation_sensitivity.tsv")
sens <- sens[match(c("2021_only", "2022_only", "without_CAC2"), sens$model), ]
stopifnot(all(is.finite(sens$NES)), all(is.finite(sens$panel_FDR)))
gsea_note <- sprintf("β 氧化的 edgeR 排序 GSEA 为 NES %+.2f（FDR %.5f）。考虑基因间相关性的 CAMERA 检验 FDR 为 %.2f。主模型校正提交批次。",
                     path$edgeR_NES, path$edgeR_FDR, path$CAMERA_FDR)
sens_note <- sprintf("DESeq2 分层排序中，2021 年提交样本 NES %+.2f（FDR %.5f），2022 年 NES %+.2f（FDR %.3f），剔除 CAC2 后 NES %+.2f（FDR %.3f）。",
                     sens$NES[1], sens$panel_FDR[1], sens$NES[2], sens$panel_FDR[2], sens$NES[3], sens$panel_FDR[3])

figure <- (a + b) / (c + d) + plot_layout(heights = c(1.04, 1)) +
  plot_annotation(title = "胃癌恶病质患者皮下脂肪的脂质代谢转录特征",
                  subtitle = "GSE174128  ·  腹部皮下脂肪  ·  组间效应方向为恶病质相对非恶病质",
                  caption = paste(gsea_note, sens_note, sep = "\n"),
                  theme = theme(plot.title = element_text(family = font, face = "bold", size = 19, colour = ink),
                                plot.subtitle = element_text(family = font, colour = muted, size = 11,
                                                             margin = margin(t = 3, b = 4)),
                                plot.caption = element_text(family = font, colour = muted, size = 9, hjust = 0,
                                                            margin = margin(t = 5)),
                                plot.margin = margin(12, 15, 12, 15)))
dir.create("figures", showWarnings = FALSE)
ggsave("figures/cachexia_evidence.pdf", figure, device = cairo_pdf, width = 12, height = 8.2, bg = "white")
ggsave("figures/cachexia_evidence.png", figure, device = function(...) png(..., type = "cairo", units = "in", res = 300),
       width = 12, height = 8.2, bg = "white")
