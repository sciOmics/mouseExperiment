# The Excel workbook the tests read (CODE_REVIEW.md F25.1, F25.2):
# inst/extdata/study_workbook.xlsx, also read_study_excel()'s example. Run once from the package root;
# needs openxlsx, which the package does not use.
library(openxlsx)

wb <- createWorkbook()

# 1. "Volumes": a title above the header, one row per animal, a column per day.
addWorksheet(wb, "Volumes")
writeData(wb, "Volumes", "Study X-12: tumor volumes (mm3)", startRow = 1)
vol <- data.frame(
  ID = sprintf("M%02d", 1:8),
  Treatment = rep(c("Vehicle", "Drug A"), each = 4),
  Cage = rep(c("C1", "C2", "C3", "C4"), each = 2),
  "Day 0"  = c(102, 98, 110, 95, 101, 99, 104, 97),
  "Day 3"  = c(160, 150, 171, 149, 120, 118, 125, 117),
  "Day 7"  = c(310, 290, 330, NA, 150, 140, 160, 139),
  "Day 10" = c(600, 560, NA, NA, 180, 170, 190, 166),
  check.names = FALSE)
writeData(wb, "Volumes", vol, startRow = 3)

# 2. "Weights": date cells as the day columns' names.
addWorksheet(wb, "Weights")
writeData(wb, "Weights", data.frame(a = "ID", b = "Treatment", c = "Cage"),
          colNames = FALSE, startRow = 1)
days <- as.Date("2025-03-24") + c(0, 3, 7)
for (k in seq_along(days)) {
  writeData(wb, "Weights", days[k], startCol = 3 + k, startRow = 1, colNames = FALSE)
}
writeData(wb, "Weights", data.frame(vol[1:3], w1 = 20 + (1:8) / 10, w2 = 20.5 + (1:8) / 10,
                                    w3 = 21 + (1:8) / 10),
          colNames = FALSE, startRow = 2)

# 3. "Long": date cells, text IDs with leading zeros, an all-"F" sex column,
#    a volume column with one text cell, and an empty row in the middle.
addWorksheet(wb, "Long")
long <- data.frame(ID = c("007", "007", "008", "008"),
                   Treatment = c("Vehicle", "Vehicle", "Drug A", "Drug A"),
                   Sex = "F",
                   Date = as.Date(c("2025-03-24", "2025-03-27", "2025-03-24", "2025-03-27")),
                   Volume = c("100.5", "150", "<50", "120"))
writeData(wb, "Long", long[1:2, ], startRow = 1)
writeData(wb, "Long", long[3:4, ], startRow = 5, colNames = FALSE)
# Numbers as number cells, except the text cell "<50" (row 5).
writeData(wb, "Long", 100.5, startCol = 5, startRow = 2, colNames = FALSE)
writeData(wb, "Long", 150, startCol = 5, startRow = 3, colNames = FALSE)
writeData(wb, "Long", 120, startCol = 5, startRow = 6, colNames = FALSE)

saveWorkbook(wb, "inst/extdata/study_workbook.xlsx", overwrite = TRUE)
