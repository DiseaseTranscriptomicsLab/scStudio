# Writes results/geo_pass_fail.csv: one row per GEO accession with its latest load result.
# Series listed in results/excluded_not_single_cell.csv are left out.
# A series run more than once (e.g. re-run after a fix) keeps only its last attempt.
# Usage (from tests/geo_panel): Rscript summarise_panel.R
x <- read.csv("results/geo_panel.csv", stringsAsFactors = FALSE)
x <- x[order(x$load_start_utc), ]
x <- x[!duplicated(x$gse, fromLast = TRUE), ]
# leave out series that turned out not to be single-cell data (bulk or pseudobulk); see the reasons file
excl <- "results/excluded_not_single_cell.csv"
if (file.exists(excl)) x <- x[!x$gse %in% read.csv(excl)$geo_id, ]
# a pass needs the loaded datasets listed with their cells; rows from before the timeout fix
# could be marked ok after a load that never finished
cells <- suppressWarnings(as.numeric(sub("-.*", "", x$cells_listed)))
passed <- x$load_ok %in% c(TRUE, "TRUE") & !is.na(cells) & cells > 0
out <- data.frame(geo_id = x$gse, result = ifelse(passed, "pass", "fail"))
write.csv(out, "results/geo_pass_fail.csv", row.names = FALSE, quote = FALSE)
cat(nrow(out), "series:", sum(out$result == "pass"), "pass,", sum(out$result == "fail"), "fail\n")
