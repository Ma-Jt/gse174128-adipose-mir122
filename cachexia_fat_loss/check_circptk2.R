#!/usr/bin/env Rscript
# Reassess the exact back-splice junction prespecified by Ding et al. (2021).
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
setwd(dirname(normalizePath(script, mustWork = TRUE)))
lib <- Sys.getenv("GSE174128_R_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(edgeR))
dir.create("tables", showWarnings = FALSE)
write_tsv <- function(x, name) {
  write.table(x, file.path("tables", name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

manifest <- read.delim("../inputs/tables/sample_manifest.tsv", check.names = FALSE)
manifest <- subset(manifest, mRNA_included)
manifest <- manifest[order(manifest$submission, manifest$gsm), ]
files <- list.files("data/circrna", pattern = "\\.txt\\.gz$", full.names = TRUE)
stopifnot(length(files) == nrow(manifest), !anyDuplicated(sub("_.*$", "", basename(files))))
files <- files[match(manifest$gsm, sub("_.*$", "", basename(files)))]
source_list <- read.delim("../inputs/data/source/GSE174128_GEO_supplement_filelist.txt", check.names = FALSE)
size_expected <- source_list$Size[match(basename(files), source_list$Name)]
stopifnot(all(file.size(files) == size_expected), !anyNA(files))

circ_id <- "hsa_circ_0005982"
junction <- "Chr8:140818277_140890769_-"
sources <- lapply(files, function(path) read.delim(path, quote = "", check.names = FALSE))
samples <- data.frame(sample = manifest$label, group = manifest$group, submission = manifest$submission,
                      gsm = manifest$gsm, circbase_id = circ_id, junction = junction, source_value = NA_real_)
names(sources) <- samples$sample
early <- samples$submission == 2021
key <- function(tab) sub("^.*\\|", "", tab$circRNA_id)
for (i in seq_along(sources)) {
  tab <- sources[[i]]
  hits <- which(key(tab) == junction)
  stopifnot(length(hits) == 1, names(tab)[2] == tolower(manifest$GEO_title[i]))
  if (early[i]) stopifnot(identical(which(tab$circbase_id == circ_id), hits))
  samples$source_value[i] <- tab[[2]][hits]
}
samples$unit <- ifelse(early, "RPM", "count")
samples$plot_value <- samples$source_value
samples$plot_unit <- ifelse(early, "RPM", "TMM CPM")

# The six original libraries provide RPM. Enumerate all 20 allocations of 3/6
# to test the absolute mean difference under the exchangeable-label null.
rpm <- samples$source_value[early]
g1 <- which(samples$group[early] == "CAC")
delta <- function(idx) mean(rpm[idx]) - mean(rpm[-idx])
observed <- delta(g1)
all_deltas <- combn(seq_along(rpm), length(g1), FUN = delta)
exact_p <- mean(abs(all_deltas) >= abs(observed) - 1e-12)

# The additional five libraries provide integer counts. Map the junction by its
# two endpoints and strand and perform inference within this submission only.
later <- sources[!early]
# One unrelated junction is listed twice in the 2022 deposit. Omit junctions
# with ambiguous rows from every library before estimation of library sizes.
ambiguous <- unique(unlist(lapply(later, function(tab) {
  k <- key(tab)
  k[duplicated(k)]
})))
stopifnot(!(junction %in% ambiguous))
later <- lapply(later, function(tab) tab[!(key(tab) %in% ambiguous), , drop = FALSE])
ids <- key(later[[1]])
stopifnot(!anyDuplicated(ids), all(vapply(later, function(tab) {
  k <- key(tab)
  !anyDuplicated(k) && setequal(k, ids)
}, logical(1))))
counts <- vapply(later, function(tab) tab[[2]][match(ids, key(tab))], numeric(length(ids)))
rownames(counts) <- ids
stopifnot(all(counts >= 0), all(counts == floor(counts)), identical(colnames(counts), samples$sample[!early]))
grp <- factor(samples$group[!early], c("NCAC", "CAC"))
design <- model.matrix(~grp)
y <- DGEList(counts, group = grp)
keep <- filterByExpr(y, design = design)
stopifnot(keep[match(junction, ids)])
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
test <- glmQLFTest(fit, coef = "grpCAC")
effects <- topTags(test, n = Inf, sort.by = "none")$table
est <- effects[junction, ]
samples$plot_value[!early] <- cpm(y, normalized.lib.sizes = TRUE)[junction, ]
stopifnot(all(is.finite(samples$plot_value)), sum(early) == 6L, sum(!early) == 5L)

write_tsv(samples, "circPTK2_samples.tsv")
write_tsv(data.frame(
  submission = c(2021, 2022), n_CAC = c(sum(early & samples$group == "CAC"), sum(grp == "CAC")),
  n_NCAC = c(sum(early & samples$group == "NCAC"), sum(grp == "NCAC")),
  mean_CAC = tapply(samples$plot_value[samples$group == "CAC"], samples$submission[samples$group == "CAC"], mean),
  mean_NCAC = tapply(samples$plot_value[samples$group == "NCAC"], samples$submission[samples$group == "NCAC"], mean),
  mean_unit = c("deposited RPM", "TMM-normalized CPM"),
  contrast = c("difference in mean RPM", "edgeR log2FC"), estimate = c(observed, est$logFC),
  test = c("two-sided exact permutation; all 20 group assignments","two-sided edgeR robust quasi-likelihood F test"),
  p_value = c(exact_p, est$PValue), BH_FDR = c(NA_real_, est$FDR), BH_family_size = c(NA_integer_, nrow(effects))
), "circPTK2_models.tsv")
source_urls <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/", substr(manifest$gsm, 1, 7),
                      "nnn/", manifest$gsm, "/suppl/", basename(files))
write_tsv(data.frame(gsm = manifest$gsm, file = files, bytes = file.size(files),
                     md5 = unname(tools::md5sum(files)), source_url = source_urls), "circPTK2_inputs.tsv")
