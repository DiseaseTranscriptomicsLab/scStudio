# Compare two scStudio sessions from the same input (cells matched by barcode)
# Usage: Rscript compare_sessions.R <session_dir_A> <session_dir_B> <out.csv>
suppressMessages(library(Matrix))
a <- commandArgs(TRUE)[1]; b <- commandArgs(TRUE)[2]; out <- commandArgs(TRUE)[3]
rd <- function(d, f) readRDS(file.path(d, paste0(f, ".rds")))
ma <- rd(a, "metadata"); mb <- rd(b, "metadata")
idA <- setNames(ma$cell_id, ma$barcodes); idB <- setNames(mb$cell_id, mb$barcodes)
bc <- intersect(names(idA), names(idB))
res <- list(); add <- function(item, value, detail = "") res[[length(res) + 1]] <<- data.frame(item, value = as.character(value), detail)
add("cells A / B / shared", sprintf("%d / %d / %d", length(idA), length(idB), length(bc)))
ca <- rd(a, "countMatrices"); cb <- rd(b, "countMatrices")
for (m in intersect(names(ca), names(cb))) {
  g <- intersect(rownames(ca[[m]]), rownames(cb[[m]]))
  A <- as.matrix(ca[[m]][g, idA[bc]]); B <- as.matrix(cb[[m]][g, idB[bc]])
  add(paste0("matrix ", m), sprintf("max |diff| = %.3g", max(abs(A - B))), sprintf("%d genes; genes only in A/B: %d/%d", length(g), nrow(ca[[m]]) - length(g), nrow(cb[[m]]) - length(g)))
}
ha <- rd(a, "hvgs"); hb <- rd(b, "hvgs")
for (h in intersect(names(ha), names(hb))) add(paste0("HVGs ", h), sprintf("%d shared of %d / %d", length(intersect(ha[[h]], hb[[h]])), length(ha[[h]]), length(hb[[h]])))
da <- rd(a, "dimred"); db <- rd(b, "dimred")
for (p in intersect(names(da$pca), names(db$pca))) {
  xa <- da$pca[[p]]$x[idA[bc], ]; xb <- db$pca[[p]]$x[idB[bc], ]
  r <- sapply(1:25, function(i) abs(cor(xa[, i], xb[, i])))
  add(paste0("PCA ", p, " PC1-25 |r|"), sprintf("min %.4f", min(r)), sprintf("sdev max rel diff %.2g", max(abs(da$pca[[p]]$sdev[1:25] / db$pca[[p]]$sdev[1:25] - 1))))
}
knn <- function(x, k = 15) { d <- as.matrix(dist(x)); t(apply(d, 1, function(r) order(r)[2:(k + 1)])) }
for (u in intersect(names(da$umap), names(db$umap))) {
  ua <- as.matrix(da$umap[[u]][idA[bc], 1:2]); ub <- as.matrix(db$umap[[u]][idB[bc], 1:2])
  ka <- knn(ua); kb <- knn(ub)
  ov <- mean(sapply(seq_len(nrow(ka)), function(i) length(intersect(ka[i, ], kb[i, ])) / 15))
  add(paste0("UMAP ", u), sprintf("max |coord diff| = %.3g", max(abs(ua - ub))), sprintf("mean 15-NN overlap %.3f", ov))
}
ari <- function(x, y) { t <- table(x, y); n <- sum(t); s <- function(v) sum(choose(v, 2))
  e <- s(rowSums(t)) * s(colSums(t)) / choose(n, 2); (s(t) - e) / ((s(rowSums(t)) + s(colSums(t))) / 2 - e) }
cla <- rd(a, "clusters"); clb <- rd(b, "clusters")
for (k in intersect(names(cla), names(clb))) {
  v <- sapply(colnames(cla[[k]]), function(r) ari(cla[[k]][idA[bc], r], clb[[k]][idB[bc], r]))
  add(paste0("clusters ", k, " ARI"), sprintf("min %.4f over %d resolutions", min(v), length(v)), paste(sprintf("%s=%.3f", sub("res_", "", names(v)), v), collapse = " "))
}
ea <- rd(a, "dea"); eb <- rd(b, "dea")
for (k in intersect(names(ea), names(eb))) {
  x <- merge(ea[[k]], eb[[k]], by = "Gene", suffixes = c(".a", ".b"))
  sa <- ea[[k]]$Gene[ea[[k]][["Adjusted p-value"]] < 0.05]; sb <- eb[[k]]$Gene[eb[[k]][["Adjusted p-value"]] < 0.05]
  ta <- head(ea[[k]]$Gene[order(ea[[k]][["Adjusted p-value"]])], 100); tb <- head(eb[[k]]$Gene[order(eb[[k]][["Adjusted p-value"]])], 100)
  add(paste0("DEA ", k), sprintf("max |diff| adj p %.3g; log2FC %.3g", max(abs(x[["Adjusted p-value.a"]] - x[["Adjusted p-value.b"]])), max(abs(x[["Log2FC (mean).a"]] - x[["Log2FC (mean).b"]]))),
      sprintf("%d genes; FDR<0.05: %d / %d (%d shared); top-100 overlap %d", nrow(x), length(sa), length(sb), length(intersect(sa, sb)), length(intersect(ta, tb))))
}
res <- do.call(rbind, res); print(res, right = FALSE); write.csv(res, out, row.names = FALSE)
