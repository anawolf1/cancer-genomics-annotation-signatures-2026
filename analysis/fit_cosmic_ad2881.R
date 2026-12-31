# Fit COSMIC v3.2 (GRCh38) SBS signatures to the AD2881 SBS96 profile with MutationalPatterns:
#   fit_to_signatures         all 60 signatures (as for the nine example samples)
#   fit_to_signatures_strict  backward selection: signatures are removed as long as the cosine
#                             similarity drops by less than max_delta (limits overfitting)
# Outputs (results/ad2881/signatures/): cosmic_fit_all.tsv, cosmic_fit_strict.tsv, cosmic_fit_qc.txt

library(MutationalPatterns)

# Paths come from scripts/config.sh (exported environment variables)
out <- file.path(Sys.getenv("RESULTS"), "ad2881/signatures")
x <- as.matrix(read.delim(file.path(out, "sbs96_AD2881.tsv"), row.names = 1, check.names = FALSE))
storage.mode(x) <- "numeric"

# COSMIC reference with channel labels built from Type/Subtype (as in fit_cosmic_signatures.R)
reference <- read.delim(Sys.getenv("COSMIC_REF38"), check.names = FALSE, stringsAsFactors = FALSE)
labels <- paste0(substr(reference$Subtype, 1, 1), "[", reference$Type, "]", substr(reference$Subtype, 3, 3))
signatures <- as.matrix(reference[, grepl("^SBS", names(reference))])
rownames(signatures) <- labels
stopifnot(nrow(x) == 96, setequal(rownames(x), labels))
x <- x[labels, , drop = FALSE]

cosine <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))

fit_all <- fit_to_signatures(x, signatures)
strict <- fit_to_signatures_strict(x, signatures, max_delta = 0.004)
fit_strict <- strict$fit_res

save_fit <- function(fit, file) {
    contribution <- fit$contribution[, 1]
    contribution <- sort(contribution[contribution > 0], decreasing = TRUE)
    table <- data.frame(signature = names(contribution),
                        mutations = round(contribution, 1),
                        fraction = round(contribution / sum(contribution), 3))
    write.table(table, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)
    table
}
all_table <- save_fit(fit_all, "cosmic_fit_all.tsv")
strict_table <- save_fit(fit_strict, "cosmic_fit_strict.tsv")

qc <- c(
    sprintf("SNVs in profile: %d", sum(x)),
    sprintf("All signatures:  %d used, cosine similarity %.3f", nrow(all_table),
            cosine(x[, 1], fit_all$reconstructed[, 1])),
    sprintf("Strict fit:      %d used, cosine similarity %.3f", nrow(strict_table),
            cosine(x[, 1], fit_strict$reconstructed[, 1]))
)
writeLines(qc, file.path(out, "cosmic_fit_qc.txt"))
cat(qc, sep = "\n")
cat("\n== Strict fit\n"); print(strict_table, row.names = FALSE)
cat("\n== All signatures (top 10)\n"); print(head(all_table, 10), row.names = FALSE)
