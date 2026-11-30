## Rebuilds the data set rainfall of the package dpdscale from a csv file with
## the columns of the resource "Sub Divisional Monthly Rainfall from 1901 to
## 2017" (subdivision, year and the twelve months). The package already
## contains the data of rainfall.csv, the file used in the article, so this
## script is only needed if the data are replaced, for example by the official
## file rainfall_oficial.csv after running compare_rainfall_files.R.
##
## It saves data/rainfall.rda and removes data/rainfall.R, so that the
## package keeps a single version of the data set. Then the package has to be
## installed again and the tests of test-rainfall.R checked.
##
## The full paths are written here for the two computers in which the scripts
## are run (users NMA and nimar). The first one which exists is used.

name <- "rainfall_oficial.csv"          # file to be used
folders <- c(
  r"(C:\Users\NMA\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic)",
  r"(C:\Users\nimar\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic)")
folder <- folders[dir.exists(folders)][1]
if (is.na(folder)) stop("The data folder has not been found in this computer.")
file <- file.path(folder, name)
pkg  <- file.path(folder, "dpdscale")
if (!file.exists(file)) stop(name, " has not been found in ", folder)
if (!dir.exists(pkg)) stop("The folder dpdscale has not been found in ", folder)

d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
cat("Columns of the file:", paste(names(d), collapse = ", "), "\n")

## Identification of the columns, as in rainfall_scales.R
months <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP",
            "OCT", "NOV", "DEC")
nm <- toupper(trimws(names(d)))
col.month <- sapply(months, function(m)
  which(substr(nm, 1, 3) == m & !grepl("-", nm, fixed = TRUE))[1])
col.year <- which(grepl("YEAR", nm))[1]
col.sub  <- which(grepl("SUBDIV|SUB-DIV|SUB_DIV|SUB DIV", nm))[1]
stopifnot(!is.na(col.sub), !is.na(col.year), !any(is.na(col.month)))

rainfall <- data.frame(SUBDIVISION = toupper(trimws(d[[col.sub]])),
                       YEAR = as.integer(d[[col.year]]),
                       stringsAsFactors = FALSE)
for (j in seq_along(months))
  rainfall[[months[j]]] <- suppressWarnings(as.numeric(d[[col.month[j]]]))
rainfall <- rainfall[!is.na(rainfall$YEAR), ]
rainfall <- rainfall[order(rainfall$SUBDIVISION, rainfall$YEAR), ]
rownames(rainfall) <- NULL

cat("\nRows:", nrow(rainfall), " subdivisions:", length(unique(rainfall$SUBDIVISION)),
    " years:", range(rainfall$YEAR), "\n")
a <- rainfall[rainfall$YEAR >= 1951 & rainfall$YEAR <= 2014, ]
npos <- sapply(months, function(m) tapply(a[[m]], a$SUBDIVISION,
                                          function(x) sum(!is.na(x) & x > 0)))
cat("Rows 1951-2014:", nrow(a), " (2301 in the article)\n")
cat("Series with at least 30 positive values:", sum(npos >= 30), " (420 in the article)\n")
cat("Subdivisions:\n"); print(sort(unique(rainfall$SUBDIVISION)))

save(rainfall, file = file.path(pkg, "data", "rainfall.rda"), compress = "xz")
old <- file.path(pkg, "data", "rainfall.R")
if (file.exists(old)) file.remove(old)
cat("\nSaved data/rainfall.rda. The names of the subdivisions may differ from the\n",
    "ones of rainfall.csv, and then test-rainfall.R and the examples of\n",
    "man/rainfall.Rd have to be adapted.\n")
