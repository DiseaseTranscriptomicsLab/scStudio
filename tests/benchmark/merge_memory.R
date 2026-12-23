# Combine the browser step log (results/steps.csv) with the server's container log
# (docker stats every ~2 s, see SERVER_MEMORY_LOGGING.md) into one row per step:
# container used, memory before the step, peak memory during it, CPU-busy end time.
#
# Usage: Rscript merge_memory.R <scstudio_mem.csv> <label> [<label> ...]
# Output: results/step_memory_<first label>.csv, columns:
#   label, step, module   which run and step (from results/steps.csv)
#   browser_seconds       time from clicking the step's button to its result appearing in the
#                         browser; background jobs (PCA, UMAP, DEA) are rounded up to the app's
#                         30 s refresh, so use cpu_seconds for those
#   container             the module container this session used (the one with the most CPU
#                         during the step)
#   mem_before_MiB        that container's memory at the last reading before the step started
#   peak_MiB              highest memory reading of that container during the step
#   cpu_end_utc           last reading with >20% CPU during the step, i.e. when the work ended
#   cpu_seconds           step start (browser click) to cpu_end_utc
#   samples               number of memory readings of that container within the step window
#                         (step start - 5 s to step end + 5 s). Readings are ~6 s apart, so for
#                         steps with few samples (< ~10) peak_MiB may miss a short spike and
#                         should be read as a lower bound.

args <- commandArgs(trailingOnly = TRUE)
mem <- read.csv(args[1], stringsAsFactors = FALSE)
labels <- args[-1]

to_mib <- function(x) {
  v <- as.numeric(sub("^([0-9.]+).*", "\\1", x)); u <- sub("^[0-9.]+", "", x)
  v * c(B = 1 / 2^20, KiB = 1 / 1024, MiB = 1, GiB = 1024, kB = 1 / 1024, MB = 1, GB = 1024)[u]
}
mem$t <- as.POSIXct(mem$time, tz = "UTC", format = "%Y-%m-%dT%H:%M:%S")
mem$mib <- to_mib(trimws(sub(" /.*", "", mem$mem_usage)))
mem$host_gib <- to_mib(trimws(sub(".*/ ", "", mem$mem_usage))) / 1024
mem$cpu <- as.numeric(sub("%", "", mem$cpu))
module_image <- c(DATA = "selectdata", QC = "qc", NORM = "normalization", DIMRED = "dimred",
                  CLUSTER = "clustering", DEA = "dea")

steps <- read.csv("results/steps.csv", stringsAsFactors = FALSE)
steps <- steps[steps$label %in% labels, ]
steps$t0 <- as.POSIXct(steps$start_utc, tz = "UTC", format = "%Y-%m-%dT%H:%M:%OS")
steps$t1 <- as.POSIXct(steps$end_utc, tz = "UTC", format = "%Y-%m-%dT%H:%M:%OS")
interval <- median(diff(sort(unique(mem$t))))

out <- do.call(rbind, lapply(seq_len(nrow(steps)), function(i) {
  s <- steps[i, ]
  m <- mem[grepl(module_image[[s$module]], mem$image), ]
  win <- m[m$t >= s$t0 - 5 & m$t <= s$t1 + 5, ]
  if (!nrow(win)) return(data.frame(s[c("label", "step", "module", "seconds")], container = NA,
                                    mem_before_MiB = NA, peak_MiB = NA, cpu_end_utc = NA,
                                    cpu_seconds = NA, samples = 0))
  # the container that worked hardest during the step is the one this session used
  busiest <- names(which.max(tapply(win$cpu, win$container, sum)))
  w <- win[win$container == busiest, ]
  before <- m[m$container == busiest & m$t <= s$t0, ]
  busy <- w[w$cpu > 20, ]
  data.frame(label = s$label, step = s$step, module = s$module, browser_seconds = s$seconds,
             container = busiest,
             mem_before_MiB = if (nrow(before)) round(tail(before$mib, 1)) else NA,
             peak_MiB = round(max(w$mib)),
             cpu_end_utc = if (nrow(busy)) format(max(busy$t), "%H:%M:%S") else NA,
             cpu_seconds = if (nrow(busy)) round(as.numeric(difftime(max(busy$t), s$t0, units = "secs"))) else NA,
             samples = nrow(w))
}))
cat(sprintf("sampling interval ~%.1f s; host RAM %.1f GiB\n", as.numeric(interval), max(mem$host_gib, na.rm = TRUE)))
print(out, row.names = FALSE)
write.csv(out, sprintf("results/step_memory_%s.csv", labels[1]), row.names = FALSE)
