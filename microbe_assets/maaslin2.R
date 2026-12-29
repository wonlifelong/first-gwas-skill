args <- commandArgs(trailingOnly=TRUE)
library(Maaslin2)
stopifnot(as.character(packageVersion("Maaslin2")) == args[1])
cat(R.version.string, "Maaslin2", args[1], "\n")
read_input <- function(path) {
    read.delim(path, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
}
features <- read_input("community.tsv")
metadata <- read_input("design.tsv")
stopifnot(identical(rownames(features), rownames(metadata)))
fixed <- grep("^x", names(metadata), value=TRUE)
random <- grep("^r", names(metadata), value=TRUE)
if (!length(random)) random <- NULL
result <- Maaslin2(input_data=features, input_metadata=metadata, output="maaslin",
         save_models=!is.null(random), fixed_effects=fixed, random_effects=random, normalization=args[2],
         transform=args[3], min_prevalence=0, min_variance=-1,
         standardize=FALSE, correction="BH", plot_heatmap=FALSE, plot_scatter=FALSE)

# Keep boundary singularity independent of optimizer/derivative checks.
diagnose <- function(id, fit) {
    row <- data.frame(feature=id, singular=NA, convergence="unassessed",
                      optimizer_code="", lme4_code="", detail="", stringsAsFactors=FALSE)
    if (inherits(fit, "try-error") || identical(fit, NA)) {
        row$convergence <- "fit_failed"
        row$detail <- "MaAsLin 2 returned a failed fit"
        return(row)
    }
    if (!inherits(fit, "merMod")) return(row)
    row$singular <- tryCatch(lme4::isSingular(fit, tol=1e-4), error=function(e) NA)
    tryCatch({
        info <- fit@optinfo
        opt <- info$conv$opt
        code <- info$conv$lme4$code
        messages <- as.character(info$conv$lme4$messages)
        boundary <- grepl("^boundary \\(singular\\) fit", messages)
        row$optimizer_code <- paste(opt, collapse=",")
        row$lme4_code <- paste(code, collapse=",")
        row$detail <- paste(c(messages, unlist(info$warnings)), collapse=" | ")
        if (any(opt != 0, na.rm=TRUE) || any(code != 0, na.rm=TRUE) || any(!boundary)) {
            row$convergence <- "nonconverged"
        } else if (length(opt) == 1 && isTRUE(opt == 0) && !anyNA(code) &&
                   !length(info$warnings)) {
            row$convergence <- "converged"
        }
        row
    }, error=function(e) row)
}

if (!is.null(random)) {
    checks <- do.call(rbind, lapply(colnames(features), function(id) {
        diagnose(id, result$fits[[id]])
    }))
    checks$detail <- gsub("[\t\r\n]+", " ", checks$detail)
    write.table(checks[c("feature", "singular")], "singularity.tsv",
                sep="\t", quote=FALSE, row.names=FALSE)
    write.table(checks, "convergence.tsv", sep="\t", quote=FALSE,
                row.names=FALSE, fileEncoding="UTF-8")
}
