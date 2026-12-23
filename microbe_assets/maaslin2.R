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
Maaslin2(input_data=features, input_metadata=metadata, output="maaslin",
         fixed_effects=fixed, random_effects=random, normalization=args[2],
         transform=args[3], min_prevalence=0, min_variance=-1,
         standardize=FALSE, correction="BH", plot_heatmap=FALSE, plot_scatter=FALSE)
