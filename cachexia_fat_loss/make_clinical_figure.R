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

ct <- read.delim("data/clinical_CT_summary.tsv")
circ <- read.delim("tables/circPTK2_samples.tsv")
levels_group <- c("NCAC", "CAC")
ct$group <- factor(ct$group, levels_group)
ct <- ct[order(ct$group), ]
circ$group <- factor(circ$group, levels_group)
stopifnot(identical(ct$n, c(48L, 42L)), all(is.finite(ct$mean_cm2)), all(ct$sd_cm2 > 0),
          all(circ$circbase_id == "hsa_circ_0005982"), all(is.finite(circ$plot_value)),
          !anyDuplicated(circ$sample), length(circ$sample) == 11L,
          identical(as.integer(table(circ$group, circ$submission)), c(3L, 3L, 2L, 3L)))

ink <- "#152F40"
muted <- "#51636B"
cols <- c(NCAC = "#51738B", CAC = "#AC5632")
font <- Sys.getenv("GSE174128_PLOT_FONT", "Hiragino Sans GB")
group_names <- c(NCAC = "非恶病质", CAC = "恶病质")
n_labels <- function(group_sizes) paste0(group_names, "\n(n = ", group_sizes, ")")
theme_set(theme_minimal(base_size = 11, base_family = font) +
  theme(text = element_text(colour = ink), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "#DFE5E6", linewidth = .3),
        axis.title = element_text(size = 10), axis.text = element_text(size = 9.5, colour = muted),
        plot.title = element_text(face = "bold", size = 14, margin = margin(b = 4)),
        plot.subtitle = element_text(size = 10, colour = muted, margin = margin(b = 12)),
        plot.title.position = "plot", plot.caption.position = "plot",
        legend.position = "none", plot.margin = margin(11, 12, 7, 12)))
relative_difference <- 100 * (1 - ct$mean_cm2[2] / ct$mean_cm2[1])
ct$group_index <- as.integer(ct$group)
area <- ggplot(ct, aes(group_index, mean_cm2, colour = group)) +
  geom_errorbar(aes(ymin = mean_cm2 - sd_cm2, ymax = mean_cm2 + sd_cm2), width = .16, linewidth = .72) +
  geom_point(size = 3.55) +
  geom_text(aes(label = sprintf("%.2f", mean_cm2)), nudge_x = .1, hjust = 0,
            colour = ink, family = font, size = 3.3) +
  scale_colour_manual(values = cols) +
  scale_x_continuous(breaks = ct$group_index, labels = n_labels(ct$n), limits = c(.53, 2.56)) +
  scale_y_continuous(limits = c(0, 200), breaks = seq(0, 200, 50), expand = expansion(mult = c(.02, .035))) +
  labs(title = "A   L3 皮下脂肪面积", subtitle = sprintf("恶病质组的平均面积低 %.1f%%", relative_difference),
       x = NULL, y = expression("L3 横截面积 ("*cm^2*")"))

expression_panel <- function(year, tag, unit, subtitle) {
  d <- circ[circ$submission == year, ]
  stopifnot(all(d$plot_unit == unit))
  # Spread points horizontally within each group without altering their y values.
  d <- d[order(d$group, d$plot_value, d$sample), ]
  d$x <- as.integer(d$group) + ave(d$plot_value, d$group,
                                   FUN = function(y) seq(-.11, .11, length.out = length(y)))
  means <- data.frame(x = 1:2, y = as.numeric(tapply(d$plot_value, d$group, mean)))
  ggplot(d, aes(x, plot_value)) +
    geom_segment(data = means, aes(x = x - .21, xend = x + .21, y = y, yend = y), inherit.aes = FALSE,
                 colour = "#51636B", linewidth = .6) +
    geom_point(aes(fill = group), shape = 21, stroke = .4, colour = "white", size = 3.55) +
    scale_fill_manual(values = cols) +
    scale_x_continuous(breaks = 1:2, labels = n_labels(table(d$group)), limits = c(.53, 2.56)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(.025, .11))) +
    labs(title = paste(tag, "  circPTK2 表达"), subtitle = subtitle, x = NULL, y = paste0("circPTK2（", unit, "）"))
}
early <- expression_panel(2021L, "B", "RPM", "2021 年提交 · 作者提供的 RPM")
late <- expression_panel(2022L, "C", "TMM CPM", "2022 年提交 · 计数经 TMM 标准化")
figure <- area + early + late + plot_layout(nrow = 1) +
  plot_annotation(title = "肿瘤恶病质患者的皮下脂肪面积与 circPTK2 表达",
                  subtitle = "原研究临床队列 90 人  ·  GSE174128 胃癌皮下脂肪测序样本 11 人",
                  caption = paste(
                    "A  数据来自 Ding 等补充表 S1，点为组均值，误差线为 ±1 个标准差。",
                    "B、C  每个点代表一名患者，横线为组内均值。两批使用各自的表达单位。可用数据仅支持组间比较，缺少 CT 与表达的患者级配对记录。",
                    sep = "\n"),
                  theme = theme(plot.title = element_text(family = font, face = "bold", size = 19, colour = ink),
                                plot.subtitle = element_text(family = font, size = 11, colour = muted,
                                                             margin = margin(t = 3, b = 4)),
                                plot.caption = element_text(family = font, colour = muted, size = 9, hjust = 0,
                                                            lineheight = 1.25, margin = margin(t = 7)),
                                plot.margin = margin(12, 15, 12, 15)))
dir.create("figures", showWarnings = FALSE)
ggsave("figures/phenotype_circptk2.pdf", figure, device = cairo_pdf, width = 12, height = 4.9, bg = "white")
ggsave("figures/phenotype_circptk2.png", figure, device = function(...) png(..., type = "cairo", units = "in", res = 300),
       width = 12, height = 4.9, bg = "white")
