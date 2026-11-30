## Comparison of the rainfall file used in the article with the official file
## "Sub Divisional Monthly Rainfall from 1901 to 2017" of the India
## Meteorological Department, downloaded from the Open Government Data
## Platform India:
##   https://www.data.gov.in/resource/sub-divisional-monthly-rainfall-1901-2017
## Save the official file, as csv, with the name rainfall_oficial.csv in the
## same folder as rainfall.csv. No packages are required.
##
## Expected: the two files have the same subdivisions and years, and no
## monthly value differs. In that case the analyses of the article do not
## have to be repeated, and the official source can be cited.

## Data folder, with its full path in the two computers in which the scripts
## are run (users NMA and nimar). The first one which exists is used.
folders <- c(
  r"(C:\Users\NMA\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic)",
  r"(C:\Users\nimar\OneDrive - Universidad Complutense de Madrid (UCM)\rayleigh\log-logistic)")
folder <- folders[dir.exists(folders)][1]
if (is.na(folder)) stop("The data folder has not been found in this computer.")
used     <- file.path(folder, "rainfall.csv")
official <- file.path(folder, "rainfall_oficial.csv")
cat("Data folder:", folder, "\n")
if (!file.exists(used)) stop("rainfall.csv has not been found in the data folder.")
if (!file.exists(official))
  stop("rainfall_oficial.csv has not been found in the data folder. Download it from\n",
       "https://www.data.gov.in/resource/sub-divisional-monthly-rainfall-1901-2017\n",
       "and save it there, as csv, with that name.")

months <- c("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP",
            "OCT", "NOV", "DEC")
## Reads a file and returns subdivision, year and the twelve months, with
## the names of the columns and of the subdivisions in a common form.
leer <- function(file) {
  d <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  nm <- toupper(trimws(names(d)))
  cat("\nFile:", basename(file), " rows:", nrow(d), "\nColumns:", paste(names(d), collapse = ", "), "\n")
  col.month <- sapply(months, function(m)
    which(substr(nm, 1, 3) == m & !grepl("-", nm, fixed = TRUE))[1])
  col.year <- which(grepl("YEAR", nm))[1]
  col.sub  <- which(grepl("SUBDIV|SUB-DIV|SUB_DIV|SUB DIV", nm))[1]
  if (is.na(col.sub)) col.sub <- which(sapply(d, is.character))[1]
  stopifnot(!is.na(col.sub), !is.na(col.year), !any(is.na(col.month)))
  out <- data.frame(sub = toupper(trimws(d[[col.sub]])),
                    year = suppressWarnings(as.numeric(d[[col.year]])),
                    stringsAsFactors = FALSE)
  for (j in seq_along(months))
    out[[months[j]]] <- suppressWarnings(as.numeric(d[[col.month[j]]]))
  out <- out[!is.na(out$year), ]
  out$sub <- gsub("[^A-Z0-9]+", " ", out$sub)        # only letters and digits
  out$sub <- trimws(gsub(" +", " ", out$sub))
  out[order(out$sub, out$year), ]
}
a <- leer(used); b <- leer(official)

cat("\n===== 1. Subdivisions and years =====\n")
cat("Subdivisions: used", length(unique(a$sub)), " official", length(unique(b$sub)), "\n")
cat("Only in the file used:    ", paste(setdiff(unique(a$sub), unique(b$sub)), collapse = "; "), "\n")
cat("Only in the official file:", paste(setdiff(unique(b$sub), unique(a$sub)), collapse = "; "), "\n")
cat("Years: used", range(a$year), " official", range(b$year), "\n")

cat("\n===== 2. Monthly values, all the years =====\n")
m <- merge(a, b, by = c("sub", "year"), suffixes = c(".u", ".o"))
cat("Rows in common:", nrow(m), " (used", nrow(a), ", official", nrow(b), ")\n")
comparar <- function(m) {
  U <- as.matrix(m[paste0(months, ".u")]); O <- as.matrix(m[paste0(months, ".o")])
  dif <- abs(U - O) > 1e-8; dif[is.na(dif)] <- FALSE
  na.dif <- is.na(U) != is.na(O)
  cat("Cells compared:", length(U), "\n")
  cat("Cells with different values:", sum(dif), "\n")
  cat("Cells missing in only one of the files:", sum(na.dif), "\n")
  if (sum(dif) > 0) {
    cat("Largest absolute difference:", max(abs(U - O)[dif]), "\n")
    w <- which(dif, arr.ind = TRUE)
    w <- w[seq_len(min(nrow(w), 20)), , drop = FALSE]
    print(data.frame(subdivision = m$sub[w[, 1]], year = m$year[w[, 1]],
                     month = months[w[, 2]], used = U[w], official = O[w]),
          row.names = FALSE)
  }
  invisible(sum(dif) + sum(na.dif))
}
n.all <- comparar(m)

cat("\n===== 3. Monthly values, years 1951-2014 (the ones of the article) =====\n")
m2 <- m[m$year >= 1951 & m$year <= 2014, ]
cat("Rows:", nrow(m2), " (the article uses 2301)\n")
n.art <- comparar(m2)

cat("\n===== Conclusion =====\n")
if (n.art == 0 && nrow(m2) == sum(a$year >= 1951 & a$year <= 2014)) {
  cat("For 1951-2014 the two files coincide: the analyses do not have to be repeated.\n")
} else {
  cat("The files differ for 1951-2014: change the path in rainfall_scales.R and in\n",
      "rainfall_trend_selection_v2.R to rainfall_oficial.csv and run them again.\n")
}
