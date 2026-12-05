# The Weight demo's tumour volumes (CODE_REVIEW.md R24.3).
# Run from the package root, then data-raw/create_datasets.R:
#   Rscript data-raw/weight_demo_volumes.R
#
# The volumes started at 0.6 mm3 (the day-0 median) and grew 780-fold in two
# weeks, to 486 mm3 in DMSO; the median of all volumes was 5.4 mm3. No real
# study looks like that: tumours are enrolled at about 100 mm3, and the
# analyses rightly warned that the volumes sat at the 2 mm3 zero floor.
#
# Each volume v becomes 100 * (v / 0.625)^0.35, rounded to 0.1 mm3. The day-0
# median (0.625) maps to 100 mm3, and DMSO's day-14 median to about 1,000 mm3:
# a doubling time of about 4 days. A power of the old volume keeps every
# animal's curve, the arms' order and the scatter between animals; on the log
# scale every growth rate is multiplied by 0.35. The body weights are not
# changed (data-raw/weight_demo_toxicity.R sets them).

path <- "data-raw/weight_synthetic_data.csv"
d <- utils::read.csv(path, check.names = FALSE, colClasses = "character")
v <- as.numeric(d[["Tumor Volume"]])
day0 <- d$Date == "March 1"
if (stats::median(v[day0]) > 10) stop("The volumes have already been rescaled.")

new <- 100 * (v / 0.625)^0.35
d[["Tumor Volume"]] <- sprintf("%.1f", new)

utils::write.csv(d, path, row.names = FALSE, quote = FALSE)   # as the file was
file.copy(path, "inst/sample_data/weight_synthetic_data.csv", overwrite = TRUE)
cat("Day-0 median", stats::median(new[day0]), "mm3; DMSO on 15 March",
    stats::median(new[d$Date == "March 15" & d$Treatment == "DMSO"]), "mm3\n")
