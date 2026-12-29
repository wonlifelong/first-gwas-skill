# Rebuild the fixture's leave-one-chromosome-out covariance without GWASpoly.
# Share rrBLUP's variance estimator, then use whitened ordinary least squares
# and a two-sided t test instead of GWASpoly's marker scoring code.
markers <- read.delim("markers.tsv", check.names=FALSE)
traits <- read.delim("traits.tsv", check.names=FALSE)
calls <- t(as.matrix(markers[, -(1:5)]))
stopifnot(identical(rownames(calls), traits$id), length(unique(markers$Chrom)) == 2L)
y <- traits$trait
X <- model.matrix(~ x0, traits)
out <- lapply(unique(markers$Chrom), function(chr) {
    outside <- markers$Chrom != chr
    centered <- scale(calls[, outside, drop=FALSE], scale=FALSE)
    K <- tcrossprod(centered)
    K <- K / mean(diag(K))
    stopifnot(all(is.finite(K)), any(abs(K[row(K) != col(K)]) > 1e-6))
    null <- rrBLUP::mixed.solve(y, X=X, K=K, return.Hinv=TRUE)
    W <- chol(null$Hinv)
    do.call(rbind, lapply(which(!outside), function(i) {
        design <- cbind(X, dose=calls[, i])
        whitened <- W %*% design
        fit <- lm.fit(whitened, drop(W %*% y))
        beta <- unname(fit$coefficients[3])
        df <- fit$df.residual
        se <- sqrt(sum(fit$residuals^2)/df * solve(crossprod(whitened))[3, 3])
        data.frame(marker=markers$Marker[i], beta=beta, p=2*pt(-abs(beta/se), df),
                   ols=unname(lm.fit(design, y)$coefficients[3]))
    }))
})
write.table(do.call(rbind, out), "reference.tsv", sep="\t", quote=FALSE, row.names=FALSE)
