# Data format

The data the dashboard accepts, the column-detection logic, and the validation rules.

The dashboard reads CSV files in **long format**: one row per `(animal, timepoint)` observation. This document is the canonical reference for what columns the dashboard recognizes, how it auto-detects them, and what it does when columns are missing or malformed.

If you're a user uploading data: read sections 1-3.
If you're adding a new analysis module: read sections 4-5.

---

## 1. File format

| Extension | Notes |
|---|---|
| `.csv`, `.tsv`, `.txt` | Comma-, semicolon- or tab-separated, read by `read_study_csv()`. First row is the header |
| `.xlsx`, `.xls`, `.xlsm` | One sheet, read by `read_study_excel()` (the readxl package). A workbook with several sheets offers a choice of sheet |
| `.rda`, `.RData` and other files | Not supported. Export an R data frame with `write.csv()` first |

Files up to 30 MB are accepted (`run_dashboard()` sets `shiny.maxRequestSize`).

**CSV files.** Each column's decimal mark is decided from its own values (§5), in UTF-8, Windows-1252 or UTF-16. A row whose number of fields differs from the header is reported with its line number; quote any value that contains the delimiter.

**Workbooks.** Cells are read as Excel stores them: numbers as numbers, date cells as dates (YYYY-MM-DD), so there is no decimal mark or date format to guess. Rows above the header (a title, a blank line) are skipped: the header is the first row at least half as full as the fullest. An Excel workbook saved with a `.csv` name is read as a workbook.

### Wide format

A sheet with one row per animal and a column per day is turned into one row per measurement (`wide_to_long()`), and Data Upload says so. Untick "One row per animal with a column per day" to use the sheet as it is.

- **The day columns** are three or more columns whose names give a day or a date, and whose values are numbers:
  - **Day numbers**, with or without "Day" or "D": `Day 0`, `D7`, `day_14`, `21`. `D-1` is day -1.
  - **Dates**: `2025-03-24`, `24/03/2025`, `24-Mar`, or a date cell in Excel.
- **The measure.** Whatever else a name says is what the column holds: `Day 0 L` and `Day 0 W` are a length and a width (then calculate the volume as usual), and `Vol D7` is a volume. Units in the name are ignored. Columns that say nothing else hold what "The day columns hold" is set to: tumor volume by default, or body weight, length or width.
- **The other columns** (ID, treatment, cage, dose, ...) are repeated on each of the animal's rows.
- **Empty cells**, after an animal leaves the study, give no row. Text in a day cell ("dead") is left out, with a note.

In R:

```r
wide <- read_study_csv("calipers.csv")     # or read_study_excel("calipers.xlsx")
long <- wide_to_long(wide)                  # finds the day columns
long <- wide_to_long(wide, value_name = "Weight")   # columns of body weights
```

The R script of an analysis replays the same steps from the uploaded file.

---

## 2. Required vs optional columns

The Data Upload tab maps columns interactively, so the column names in your file don't have to match a fixed set — they just need to *exist*. The auto-detection logic (section 4) makes a best guess; you can override every guess in the dropdowns.

### Required for every analysis

| Concept | What it means | Default name candidates |
|---|---|---|
| **ID** | Unique identifier per animal | `ID`, `Mouse_ID`, `Animal_ID`, `Subject`, `mouse tag`, `ear tag`, `tag` |
| **Treatment** | Treatment-group label | `Treatment`, `Group`, `Treatment_Group` |
| **Time** (one of) | Either Day numeric or Date | `Day`, `Time`, `Timepoint`, `Day_Number` (numeric) — OR — `Date`, `Measurement_Date` |
| **Outcome** | Tumor volume **or** length + width | `Volume`, `Tumor_Volume`, `Tumor Volume`, `TV` — OR — `Length`/`Width`-like columns |

### Optional (used by specific analyses)

| Concept | When you need it | Default name candidates |
|---|---|---|
| **Cage** | Mixed-effects models with cage as a random intercept | `Cage`, `Cage_ID` |
| **Dose** | Dose-response analysis | `Dose`, `Dose_Level`, `Concentration`, `Conc` |
| **Weight** | Toxicity analysis (body weight) | `Weight`, `Mass`, `Body_Weight`, `Animal_Weight`, `Animal Mass` |
| **Survival event** | Survival analysis | `Survival_Censor`, `Event`, `Censor`, `Survival_Event` |
| **Necrotic** | Necrosis handling in TG (exclude / covariate / none) | `Necrotic` (binary 0/1 or TRUE/FALSE) |
| **Sex** | Toxicity covariate | `Sex`, `Gender` |

### The data template

The Data tab's **Download data template** (or `data_template()` in R, since v0.64.0) gives a CSV with every column the dashboard reads, named so that each is detected, filled in for eight example animals: `ID`, `Treatment`, `Day`, `Volume` (the required columns, first), then `Date`, `Length`, `Width`, `Cage`, `Dose`, `Weight`, `Sex`, `Necrotic`, `Survival_Censor` and `Removal_Reason`. Delete the columns a study does not record. Help, "Collecting and recording data", has the practices that keep a study's records analysable (CODE_REVIEW.md R24.7, issue #51).

### Example minimal valid input

For a basic tumor-growth analysis:

| ID | Day | Volume | Treatment | Cage |
|---|---|---|---|---|
| Mouse_01 | 0 | 45 | Control | A1 |
| Mouse_01 | 7 | 63 | Control | A1 |
| Mouse_02 | 0 | 41 | DrugA | A2 |
| Mouse_02 | 7 | 45 | DrugA | A2 |

The same mouse appears once per timepoint (long format). Treatment and Cage repeat for each row of a given mouse (constant per animal).

---

## 3. How the dashboard handles common data shapes

### Date columns → study day conversion

When the time comes from a Date column ("Calculate from Date column" on Data Upload), `study_days()` in `R/helpers_data.R` reads the dates. Study day is the number of days since the **reference date**, entered as YYYY-MM-DD. The box starts at the earliest date in the column (a demo's own date where it has one); change it to the day of implantation or randomization if that is Day 0. For dates without a year, or whose day/month order is not yet decided, it starts empty. `mouseExperiment::calculate_dates()` then computes Day from unambiguous YYYY-MM-DD values.

The whole column is read, not just the first row (R20.D1):

| Layout | Examples | How it is read |
|---|---|---|
| YYYY-MM-DD | `2025-03-15`, `2025/03/15`, `2025-03-15 09:30` | Unambiguous; a trailing time is ignored |
| Day and month as numbers | `15/03/2025`, `03/15/2025`, `15.03.2025`, `15-03-2025` | See below |
| Month name with year | `15-Mar-2025`, `March 15, 2025` | Unambiguous (English month names) |
| Month name, no year | `15-Mar`, `March 15` | Takes the year that puts the date nearest the reference date |

**Day and month as numbers.** A value whose first number is above 12 (`15/03/2025`) can only be DD/MM/YYYY, and one whose second number is above 12 (`03/15/2025`) can only be MM/DD/YYYY; either decides the order for the whole column. When no value decides it (every number is 12 or less), the **Date order** selector under the date column decides; left at "Detect from the data", the tab asks you to choose. A column with values that fit only DD/MM and others that fit only MM/DD is an error, and so is a declared order that the data contradict.

Under the reference date, Data Upload says how the dates were read ("Dates read as DD/MM/YYYY ('15/03/2025' can only be DD/MM/YYYY)"), and it warns when:
- values could not be read as dates (those rows get no Day and are left out);
- measurements fall before the reference date (negative days);
- the first measurement is more than 100 days after the reference date (a reference date from another year or study);
- year-less dates were placed in a different year (the study crosses New Year);
- the column mixes layouts.

### Volume calculation from length + width

When `Length` and `Width` columns are mapped but `Volume` isn't, the dashboard runs `mouseExperiment::calculate_volume()` with one of six formulas:

| Formula | Equation | When to use |
|---|---|---|
| Ellipsoid (default) | V = (L × W² × π) / 6 | Standard solid-tumor estimate |
| Modified Ellipsoid | V = (L × W²) / 2 | "Rounded down" ellipsoid; used in some legacy preclinical SOPs |
| Ellipsoid (3-axis) | V = (π / 6) × L × W × H | When a height was measured (without a height column, H = W) |
| Cylinder | V = (π × W² × L) / 4 | Tumors that are clearly elongated rather than spherical |
| Sphere | V = (π × W³) / 6 | When the tumor is roughly spherical; uses the shorter of the two measurements |
| Box | V = L × W × H | A rectangular approximation (without a height column, H = W) |

Dimensions are auto-corrected so the longer measurement is always L (handles "I measured them in the wrong order" data). The pre-correction values are preserved in the original columns; only the derived Volume reflects the corrected geometry.

### Missing values

Per-row NA handling depends on the analysis:

| Analysis | NA handling |
|---|---|
| TG LME4 | Rows with a missing volume are dropped; every animal stays in the model, however few its measurements. The per-animal growth rates (`growth_rates`) need 3 measurements |
| TG AUC | NA volumes are dropped. The AUC is integrated from each arm's fitted curve, so a missing measurement does not remove the animal |
| Survival | NA in `Time` or `Event` drops the mouse from the survival fit |
| Toxicity | NA in weight at baseline drops the mouse (no baseline ⇒ no % change) |
| Dose-Response | A missing dose in the control arm is read as 0; elsewhere a row with no dose is left out of the curve fit |

A row with no treatment is left out of the analysis, with a warning; the data check lists it as a problem.

### Treatment-name normalization

The dashboard does not normalize treatment names automatically. `"Control"`, `"control"`, and `"CTRL"` are three different groups; the data check reports names that differ only in case or spaces. If you have mixed-case data, normalize before upload:

```r
df$Treatment <- tolower(df$Treatment)
```

The control group is chosen once, in the **Study Design** panel (below). Its default is the first treatment whose name contains `vehicle`, `control`, `IgG` or `DMSO` (case-insensitive), or else the first treatment alphabetically.

### Study design (set once on Data Upload)

The Study Design panel below the column mapping holds the settings every tab uses (R20-D.H). They replace the reference and cage selectors each tab used to have:

| Setting | What it does |
|---|---|
| **Tumour volume units** (mm³ / cm³) | The units of the volume column, or of the volume calculated from length and width (millimetres give mm³). The Toxicity tab's tumour-mass correction needs them and will not run while they are undeclared. The demos, and uploads whose volume is calculated, start at mm³. An upload with a volume column starts undeclared. |
| **Control group** | The reference arm for every comparison. With a dose column mapped, Tumour Growth, Survival and Synergy label arms "Treatment Dose", and the control maps to its own dose label (e.g. "Vehicle 0"). Each tab states the reference it used. If the control is excluded by the subset filter, the tab says which group stands in for it. |
| **Treatment was assigned to** (individual animals / whole cages) | Shown when a cage column is mapped. "Whole cages" makes Survival compare arms by a cage-level permutation log-rank and makes the tumour-growth randomisation test permute cages. With 2 cages per arm no p-value can fall below 1/3, and with 3 below 0.1. |

**Evaluable days.** An arm is evaluable on a day when at least 50 % of its enrolled animals, and at least 3, are still on study (measured on that day or later; maintainer decision R20-K). Synergy, the therapeutic window, dose-response and the tumour-growth AUC use only days on which every arm they compare is evaluable. By default they use the last such day, and their day selectors list only evaluable days. Each result names the day it used and lists the days and arms the rule excluded. The rule is fixed, not a setting; the panel states it.

**One animal, one key.** Everywhere the dashboard identifies an animal (survival records, the subset filter, the tumour-growth drill-down), it uses treatment + ID + cage. An ear tag reused in another arm or cage is therefore a different animal.

### Cage assignment

Cage should be constant per animal across all timepoints. An animal recorded in one cage and later in another (the same arm and ID) is read as one animal that moved, and keeps its first cage throughout, with a warning; a row with no cage takes the animal's cage (§5, "How the analyses read animals").

---

## 4. Column auto-detection logic

`detect_columns()` in `R/helpers_data.R` runs at upload time. Each column name is read as words: lower case, split at spaces, underscores, dots and other punctuation, and at camelCase (`MouseID` is "mouse id"); a trailing unit is ignored (`Length_mm`, `Tumor Volume (mm3)`, `Body Weight (g)`). For each role it tries these names:

| Role | Names tried |
|---|---|
| ID | `id`, `mouse id`, `animal id`, `mouse`, `animal`, `subject`, `subject id`, `mouse tag`, `ear tag`, `tag` |
| Day | `day`, `days`, `study day`, `time`, `timepoint`, `day number` |
| Volume | `volume`, `tumor volume`, `tumour volume`, `tv` |
| Length | `length`, `tumor length` |
| Width | `width`, `tumor width` |
| Treatment | `treatment`, `group`, `treatment group`, `arm`, `treatment arm` |
| Cage | `cage`, `cage id` |
| Date | `date`, `measurement date` |
| Dose | `dose`, `dose level`, `concentration`, `conc` |
| Survival event | `survival event`, `event`, `survival censor`, `censor` |
| Weight | `weight`, `body weight`, `mouse weight`, `mass`, `body mass`, `bw` |
| Sex | `sex`, `gender`, `m/f` |
| Necrotic | `necrotic`, `necrosis`, `necr`, `is necrotic`, `necrotic flag` |
| Removal reason | `removal reason`, `reason`, `cause of death`, `fate` |

Names that match exactly are taken first, for every role. Then a role still open takes a column whose name contains one of its names as whole words (`Final Tumor Length` for Length; `Width` is never the ID). A column takes one role at most. A role found from a word within a longer name is listed on Data Upload as a suggestion to check, and its box is marked "please check" until you choose a column.

The result can always be changed in the Data Upload tab's column-mapping boxes; you don't have to rename your data.

---

## 5. Validation rules

### Reading the file

`read_study_csv()` in `R/prepare_study.R` reads a CSV file, and `read_study_excel()` a workbook (§1). What they decide is listed under the upload message.

| Case | Behavior |
|---|---|
| File extension | `.csv`, `.tsv` or `.txt` is read as delimited text; `.xlsx`, `.xls` or `.xlsm` as a workbook. Other extensions are rejected with a message asking for a CSV file or a workbook |
| An Excel workbook named `.csv` | Read as a workbook (`read_study_csv()` itself stops and points to `read_study_excel()`) |
| Separator | Comma, semicolon or tab, from the file |
| Encoding | UTF-8 when the whole file is valid UTF-8, otherwise Windows-1252 (Excel's) |
| Missing values | Empty cells, `NA`, `N/A`, `n/a`, `#N/A`, `na`, `NaN`, `-`, `NULL` |
| Decimal mark | Decided for each column from its values (`101,5` or `0.25`); a column such as `1,234`, which could be either, follows the rest of the file and is listed |
| A column that is mostly numbers, with some text (`<50`) | Read as text and listed; the analyses say which values are not numbers, and stop when most are not |
| IDs such as `007` | Kept as text |
| Empty rows and unnamed empty columns | Dropped (empty rows are counted) |
| Non-empty | Must have ≥ 1 row of data after the header |

### Column-level (per analysis)

| Analysis | Required columns mapped |
|---|---|
| TG, all model types | ID, Day (or Date), Volume (or Length + Width), Treatment |
| Survival | ID, Treatment, Day (or Date), Survival event column OR a volume threshold to derive events |
| Toxicity | ID, Day, Treatment, Weight |
| Dose-Response | ID, Day, Treatment, Volume, Dose |
| Synergy | ID, Day, Treatment, Volume; treatment groups must include the named drug A, drug B, combo, and control |
| Power Analysis | None (purely simulation-based) |

### Dates

Dates are read in the formats listed in section 3, the day/month order decided from the whole column. A column of numbers (Excel's serial dates, such as `45740`) is rejected with a message saying how to save it as dates. The Reference Date box starts at the earliest date in the column (a demo's own date where it has one); a first measurement more than 100 days after it is reported.

### Cells and rows

Nothing is rejected at upload beyond the file checks above. The **Data check** on Data Upload (`check_study_data()`) lists what is probably wrong, with each row's line in the file:

| Severity | Finding |
|---|---|
| Problem | Arm names differing only in case or spaces (`Vehicle`, `vehicle`, `Vehicle `): they are read as separate arms |
| Problem | Missing ID, arm or day (empty rows are not counted) |
| Problem | A value in a numeric column that is not a number |
| Problem | Duplicate measurement: one animal twice on one day |
| Problem | Negative volume; body weight of zero or below |
| Problem | Animal changes cage: the same arm and ID in one cage, then another |
| Problem | Animal changes arm: the same ID (and cage) in one arm, then another, while both arms were on study |
| Check | No volume; no cage; an event value other than 0 or 1; a large jump (including one value a tenth of its neighbors); width above length; weight drop; measured after its event; a single measurement; a missed measurement |
| Note | Day before 0; volumes that look like cm3 or weights that look like kilograms; staggered start; small arm; IDs reused across arms; cage labels reused across arms; a cage holding several arms |

### How the analyses read animals

An animal is its arm, ID and cage. The analyses apply two rules, with a warning each time:

| Case | Behavior |
|---|---|
| The same arm and ID in two cages, one after the other in time | One animal moved between cages: it keeps its first cage throughout. The same arm and ID in two cages on the same days is two animals sharing an ear tag |
| A row with no cage, for an animal whose other rows have one | The row takes the animal's cage |
| The same ID in two arms | Two animals (the data check reports an ID that moves from one arm to another) |
| Rows with a measurement but no day | Left out, with a count |
| Duplicate measurements | Counted as found; `tumor_growth_statistics()` warns |

---

## 6. Subset filter (post-upload)

After upload, the **Subset Filter** panel on the Data Upload tab lets you exclude animals, treatments, or cages without re-uploading. Animals are listed as "ID (arm, cage C)" and excluded by treatment + ID + cage, so excluding ear tag 3 in one arm leaves animal 3 in the other arms. The exclusion lists are applied at the start of every analysis via `apply_subset_filter(df, rv)` (in `R/helpers_data.R`).

Exclusion lists are session-local: they are not part of the F.7 cookie-keyed registry. The settings preset saves them together with the column mappings, methods and study design. Load a preset after uploading the dataset it describes (CODE_REVIEW.md F.5).

---

## 7. Example datasets

The dashboard ships sample datasets in `inst/sample_data/` for testing without uploading your own data:

| Demo name | File | Description |
|---|---|---|
| Combo Treatment | `combo_treatment_synthetic_data.csv` | Two-drug combination with tumor + weight + survival columns |
| Dose Levels | `dose_levels_synthetic_data.csv` | Multiple doses of a single drug |
| Weight | `weight_synthetic_data.csv` | Body-weight trajectories |
| All Features | `all_features_synthetic_data.csv` | Every optional column: six arms (vehicle, a three-dose series, a second drug and their combination), length/width/height, weight, dose, cage, necrosis flag, survival event and removal reason |

Load them from the Data Upload tab's "Try Demo Data" list, or read directly in R via `system.file("sample_data/combo_treatment_synthetic_data.csv", package = "mouseExperiment")`.

---

## See also

- `R/helpers_data.R::detect_columns()`, `detect_date_format()`, `prepare_upload()`, `apply_subset_filter()` — the dashboard's side
- `R/mod_data_upload.R` — the Data tab's upload + mapping UI
- [`ARCHITECTURE.md`](ARCHITECTURE.md) — how the data flows from Data Upload to each analysis module
- The package's preparation functions, which the dashboard calls and its R script replays: `read_study_csv()`, `apply_exclusions()`, `label_cages()`, `study_days()` (dates to days, the whole column deciding the day/month order), `calculate_volume()`, `label_arms()`, `survival_events()`
