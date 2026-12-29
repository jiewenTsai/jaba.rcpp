library(testthat)
library(jaba.rcpp)

# All test files, or a part of them: JABA_TEST_PART="2/4" runs the second of four parts (.github/workflows).
part <- as.integer(strsplit(Sys.getenv("JABA_TEST_PART", "1/1"), "/", fixed = TRUE)[[1]])
files <- sort(sub("^test-(.*)[.]R$", "\\1", list.files("testthat", "^test-.*[.]R$")), method = "radix")

# The files that take longest, slowest first. They are dealt out before the others: 1 2 3 4 4 3 2 1 1 2 ...
slow <- c("ecm", "gallery", "gibbs-grid", "mixing", "rt", "mvn", "rt-model", "likelihoods", "own_steps", "ordered-prior", "sbc", "geweke")
files <- c(intersect(slow, files), setdiff(files, slow))
deal <- rep_len(c(seq_len(part[2]), rev(seq_len(part[2]))), length(files))

test_check("jaba.rcpp", filter = paste0("^(", paste(files[deal == part[1]], collapse = "|"), ")$"))
