# Inputs are produced by compare_miRNAs.R.
font <- Sys.getenv("GSE174128_PLOT_FONT", "Hiragino Sans GB")
ink <- "#203843"
muted <- "#4E646B"
teal <- "#006A65"
slate <- "#496E85"
rust <- "#A3532B"
faint <- "#ADBBBB"
q_label <- function(x) ifelse(x < .01, sprintf("%.4f", x), sprintf("%.3f", x))
short <- function(x) sub("^hsa-", "", x)
base_theme <- theme_minimal(base_size = 11.5, base_family = font) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = muted),
        axis.title = element_text(colour = ink, size = 10.5),
        axis.title.x = element_text(margin = margin(t = 5)),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#E6ECEA", linewidth = .32),
        plot.title = element_text(size = 14, face = "bold", margin = margin(b = 3)),
        plot.subtitle = element_text(size = 10.5, colour = muted, margin = margin(b = 9)),
        legend.position = "none", plot.margin = margin(8, 13, 6, 5))

tested$height <- -log10(tested$FDR)
points_highlighted <- tested[tested$miRNA %in% c(target, "hsa-miR-1-3p", "hsa-miR-410-3p"), ]
colour_by_id <- setNames(c(teal, slate, rust), c(target, "hsa-miR-1-3p", "hsa-miR-410-3p"))
points_highlighted$label <- short(points_highlighted$miRNA)
volcano <- ggplot(tested, aes(log2FC, height)) +
  geom_hline(yintercept = -log10(.05), linewidth = .4, linetype = "dashed", colour = "#788B91") +
  geom_vline(xintercept = 0, linewidth = .32, colour = "#CFDAD7") +
  geom_point(colour = faint, size = 1.4, alpha = .65) +
  geom_point(data = points_highlighted, aes(fill = miRNA), shape = 21, colour = "white",
             size = 3.9, stroke = .55) +
  scale_fill_manual(values = colour_by_id) +
  geom_text(data = subset(points_highlighted, log2FC < 0),
            aes(label = label, colour = miRNA), nudge_x = .12, nudge_y = .08,
            hjust = 0, size = 3.3, family = font) +
  geom_text(data = subset(points_highlighted, log2FC > 0),
            aes(label = label, colour = miRNA), nudge_x = -.13, nudge_y = -.08,
            hjust = 1, size = 3.3, family = font) +
  scale_colour_manual(values = colour_by_id) +
  annotate("text", x = 3.56, y = -log10(.05) + .10, label = "FDR 0.05", hjust = 1,
           size = 2.9, family = font, colour = muted) +
  scale_x_continuous(limits = c(-3.85, 3.65), breaks = seq(-3, 3)) +
  scale_y_continuous(limits = c(-.025, max(tested$height) + .26), breaks = seq(0, 2.5, .5)) +
  labs(title = "A   全库差异表达",
       subtitle = sprintf("%d 个有 FDR 的条目，%d 个显著下调", nrow(tested), sum(sig$log2FC < 0)),
       x = "log2FC（恶病质 / 非恶病质）", y = "-log10(FDR)") + base_theme

samples$x <- as.integer(samples$group) + rep(c(-.12, 0, .12), 2L)
med <- aggregate(normalized_count ~ group, samples, median)
med$x <- as.integer(med$group)
sample_plot <- ggplot(samples, aes(x, normalized_count)) +
  geom_segment(data = med, aes(x = x - .23, xend = x + .23,
                              y = normalized_count, yend = normalized_count),
               linewidth = .7, colour = "#637C80", inherit.aes = FALSE) +
  geom_point(aes(fill = group), shape = 21, size = 4.1, stroke = .55, colour = "white") +
  scale_fill_manual(values = c(NCAC = slate, CAC = teal)) +
  scale_x_continuous(limits = c(.48, 2.52), breaks = c(1, 2),
                     labels = c("非恶病质胃癌\n(n = 3)", "恶病质胃癌\n(n = 3)")) +
  scale_y_log10(limits = c(12, 3000), breaks = c(20, 50, 100, 250, 500, 1000, 2500),
                labels = c("20", "50", "100", "250", "500", "1,000", "2,500")) +
  labs(title = "B   miR-122-5p 的逐例表达", subtitle = "每点为一名患者，横线为组内中位数",
       x = NULL, y = "DESeq2 归一化计数（对数轴）") + base_theme

forest <- comparators[match(panel, comparators$miRNA), ]
forest$row <- rev(seq_len(nrow(forest)))
forest$point_colour <- ifelse(forest$miRNA == target, teal,
                              ifelse(forest$FDR < .05, slate, "#718489"))
row_labels <- paste(short(forest$miRNA), c("研究候选", "另一项显著差异", "效应量次位",
                                          "脂肪细胞分化", "脂解参照", "皮下脂肪文献参照"), sep = "   ")
intervals <- ggplot(forest) +
  geom_vline(xintercept = 0, linewidth = .55, linetype = "dashed", colour = "#74898A") +
  geom_segment(aes(x = CI95_low, xend = CI95_high, y = row, yend = row, colour = point_colour),
               linewidth = .9) +
  geom_point(aes(x = log2FC, y = row, colour = point_colour), size = 3) +
  scale_colour_identity() +
  geom_text(aes(x = 5.82, y = row, label = sprintf("%+.2f", log2FC)), size = 3.2,
            family = font, colour = ink) +
  geom_text(aes(x = 7.2, y = row, label = q_label(FDR)), size = 3.2, family = font, colour = ink) +
  annotate("text", x = c(5.82, 7.2), y = max(forest$row) + .55,
           label = c("log2FC", "全库 FDR"), size = 3.1, family = font, fontface = "bold", colour = ink) +
  scale_y_continuous(breaks = forest$row, labels = row_labels, limits = c(.55, max(forest$row) + .73),
                     expand = expansion(mult = 0)) +
  scale_x_continuous(breaks = seq(-6, 4, 2), limits = c(-7.05, 7.93), expand = expansion(mult = 0)) +
  labs(title = "C   五种成熟 miRNA 与 miR-122-5p 的比较",
       subtitle = "点为未收缩 log2FC，横线为 95% Wald 置信区间",
       x = "log2FC（恶病质 / 非恶病质）", y = NULL) + base_theme +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#E6ECEA", linewidth = .32),
        axis.text.y = element_text(hjust = 1, size = 10.2))

top_row <- wrap_elements(full = (volcano | sample_plot), clip = FALSE)
fig <- (top_row / intervals) + plot_layout(heights = c(1.06, 1)) +
  plot_annotation(
    title = "胃癌恶病质患者皮下脂肪中的 miR-122-5p 下调",
    subtitle = "GSE174128  ·  腹部皮下脂肪小 RNA 测序  ·  恶病质与非恶病质胃癌患者各 3 例",
    caption = sprintf("主图采用 DESeq2 与全库 BH 校正。使用 edgeR 复核，miR-122-5p 的 log2FC 为 %.2f，FDR 为 %.3f。\n恶病质组均为 III 期，非恶病质组均为 II 期。",
                      tgt$edgeR_log2FC, tgt$edgeR_FDR),
    theme = theme(plot.title = element_text(family = font, size = 18.5, face = "bold", colour = ink),
                  plot.subtitle = element_text(family = font, size = 11, colour = muted, margin = margin(t = 2, b = 7)),
                  plot.caption = element_text(family = font, size = 9, colour = muted, hjust = 0, margin = margin(t = 5)),
                  plot.margin = margin(12, 16, 12, 12)))
ggsave("figures/miR122_comparison.pdf", fig, width = 11.2, height = 8.4,
       device = grDevices::cairo_pdf, bg = "white")
ggsave("figures/miR122_comparison.png", fig, width = 11.2, height = 8.4,
       device = "png", type = "cairo", dpi = 300, bg = "white")
