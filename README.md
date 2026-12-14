# GSE174128 · 皮下脂肪消耗与 miRNA 比较

- 分析助手为 `gpt-6.2-astra`
- 产出主题为皮下脂肪消耗、脂质氧化、circPTK2 及 miR-122-5p 的表达比较

[脂肪消耗报告 PDF](cachexia_fat_loss/恶病质皮下脂肪研究报告.pdf) · [网页版](cachexia_fat_loss/报告.html) · [miRNA 比较报告](mir122_comparison/研究引入.html) · [逐样本表达](mir122_comparison/tables/sample_expression.tsv)

分析脚本和报告引用了[基础项目](https://github.com/Ma-Jt/gse174128-bulk-r)的数据、分组和共用脚本。共用脚本和所需输入已收录至 [inputs](inputs/)，可在本仓库内独立运行。[原表与分组复核](https://github.com/Ma-Jt/gse174128-bulk-r/blob/main/mir122_comparison/%E5%8E%9F%E8%A1%A8%E5%A4%8D%E6%A0%B8.md)由 `gpt-6.2-sol` 完成。

## 复算所需的基因集

报告、图表和表达矩阵可以直接阅读。重新运行涉及 KEGG 的富集分析时，请按 [MSigDB 使用条款](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)从原始来源取得 [KEGG Legacy 2025.1.Hs](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/c2.cp.kegg_legacy.v2025.1.Hs.entrez.gmt)，保存到 `inputs/data/reference/c2.cp.kegg_legacy.v2025.1.Hs.entrez.gmt`。原文件的 MD5 为 `b5a62bc5b05e31761d6e3cfdb0f6c72c`。

Hallmark 和 Reactome 基因集来自 [MSigDB 2025.1.Hs](https://www.gsea-msigdb.org/gsea/msigdb/)，按原文件提供。© 2004–2025 Broad Institute, Inc., Massachusetts Institute of Technology 和 Regents of the University of California。[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。KEGG Legacy © 1995–2017 Kanehisa Laboratories，适用原提供方的附加条款。
