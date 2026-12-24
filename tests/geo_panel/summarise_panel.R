# Writes results/geo_pass_fail.csv: one row per GEO accession with its latest load result.
# A series run more than once (e.g. re-run after a fix) keeps only its last attempt.
# Usage (from tests/geo_panel): Rscript summarise_panel.R
x <- read.csv("results/geo_panel.csv", stringsAsFactors = FALSE)
x <- x[order(x$load_start_utc), ]
x <- x[!duplicated(x$gse, fromLast = TRUE), ]
out <- data.frame(geo_id = x$gse, result = ifelse(x$load_ok %in% c(TRUE, "TRUE"), "pass", "fail"))
write.csv(out, "results/geo_pass_fail.csv", row.names = FALSE, quote = FALSE)
cat(nrow(out), "series:", sum(out$result == "pass"), "pass,", sum(out$result == "fail"), "fail\n")
