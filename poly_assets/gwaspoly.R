args <- commandArgs(trailingOnly=TRUE)
library(GWASpoly)
stopifnot(as.character(packageVersion("GWASpoly")) == args[2])
cat(R.version.string, "GWASpoly", args[2], "\n")
data <- read.GWASpoly(ploidy=as.integer(args[1]), pheno.file="traits.tsv",
                     geno.file="markers.tsv", format="numeric", n.traits=1, delim="\t")
n <- nrow(data@geno)
stopifnot(identical(rownames(data@geno), paste0("s", seq_len(n))))
model <- set.K(data, LOCO=TRUE, n.core=1)
stopifnot(length(model@K) >= 2)
for (k in model@K) {
    stopifnot(nrow(k) == n, ncol(k) == n, all(is.finite(k)))
}
fixed <- names(data@fixed)
params <- set.params(fixed=fixed, fixed.type=rep("numeric", length(fixed)))
# Python already defined the family. Disable the default 1-5/N genotype filter.
params$min.MAF <- 0
params$max.geno.freq <- 1
fit <- GWASpoly(model, models="additive", traits="trait", params=params, n.core=1)
score <- fit@scores[[1]]
effect <- fit@effects[[1]]
stopifnot(identical(rownames(score), rownames(effect)), nrow(fit@geno) == n)
output <- data.frame(marker=rownames(score), score=sprintf("%.17g", score$additive),
                     beta=sprintf("%.17g", effect$additive), n=n)
write.table(output, "scores.tsv", sep="\t", quote=FALSE, row.names=FALSE)
