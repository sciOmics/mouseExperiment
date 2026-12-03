# The Weight demo's tumours: each animal its own growth rate (CODE_REVIEW.md
# R24.13). Run from the package root, after weight_demo_volumes.R, then
# data-raw/create_datasets.R:
#   Rscript data-raw/weight_demo_growth.R
#
# Within each arm every tumour grew at the same rate, to within 1 % (the
# coefficient of variation of the animals' log-scale growth rates was 0.5 % in
# DMSO and Drug A). Real tumours in one arm differ by tens of percent. With
# rates that alike, Drug A's 1 % faster growth than DMSO's was separated
# perfectly animal by animal: the randomisation test of Drug A against DMSO
# gave p = 0.04 while the model gave p = 0.60.
#
# Each animal's growth is now multiplied by one of 0.85, 0.93, 1.00, 1.07 and
# 1.15 (a coefficient of variation of about 12 %), in a different order in each
# arm, on the log scale from its first measurement:
#   log v_new(t) = log v(day 0) + m * (log v(t) - log v(day 0)).
# Every arm's middle animal and every day-0 volume are unchanged, so the arms'
# mean rates, their order and R24.3's starting volumes stay as they were.
# Volumes are rounded to 0.1 mm3. The body weights are not changed.

path <- "data-raw/weight_synthetic_data.csv"
d <- utils::read.csv(path, check.names = FALSE, colClasses = "character")
dates <- c("March 1", "March 4", "March 8", "March 11", "March 15")
stopifnot(all(d$Date %in% dates))
v   <- as.numeric(d[["Tumor Volume"]])
day <- c(0, 3, 7, 10, 14)[match(d$Date, dates)]
key <- paste(d$Treatment, d[["Ear Tag"]])

# Run once: stop if the rates already differ within the arms.
rate <- vapply(split(data.frame(day, lv = log(v)), key),
               function(x) stats::coef(stats::lm(lv ~ day, x))[[2]], numeric(1))
arm  <- sub(" [^ ]+$", "", names(rate))
cv   <- tapply(rate, arm, function(r) stats::sd(r) / mean(r))
if (max(cv) > 0.05) stop("The animals' growth rates already differ; nothing done.")

mult <- list(
  "DMSO"       = c(N = 1.07, L = 0.93, R = 1.15, LR = 0.85, LL = 1.00),
  "Drug A"     = c(N = 0.93, L = 1.15, R = 1.00, LR = 1.07, LL = 0.85),
  "Drug B"     = c(N = 1.00, L = 0.85, R = 1.07, LR = 1.15, LL = 0.93),
  "Drug A + B" = c(N = 1.15, L = 1.00, R = 0.85, LR = 0.93, LL = 1.07))
m  <- mapply(function(a, t) mult[[a]][[t]], d$Treatment, d[["Ear Tag"]])
v0 <- ave(ifelse(day == 0, v, NA), key, FUN = function(x) x[!is.na(x)][1])
d[["Tumor Volume"]] <- sprintf("%.1f", exp(log(v0) + m * (log(v) - log(v0))))

utils::write.csv(d, path, row.names = FALSE, quote = FALSE)   # as the file was
file.copy(path, "inst/sample_data/weight_synthetic_data.csv", overwrite = TRUE)
new_rate <- vapply(split(data.frame(day, lv = log(as.numeric(d[["Tumor Volume"]]))), key),
                   function(x) stats::coef(stats::lm(lv ~ day, x))[[2]], numeric(1))
print(round(tapply(new_rate, arm, function(r) stats::sd(r) / mean(r)), 3))
