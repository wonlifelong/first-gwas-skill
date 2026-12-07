args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript examples/plot_examples.R MAIZE_EFFECTS.csv CALIBRATION.csv OUTPUT_DIR")
}
maize <- read.csv(args[1])
calibration <- read.csv(args[2])
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)

ink <- "#1F2B36"
gray <- "#596772"
teal <- "#11766E"
blue <- "#35698F"

png(file.path(args[3], "maize-sensitivity.png"),
    width = 9.4, height = 4.4, units = "in", res = 180)
par(mfrow = c(1, length(unique(maize$marker))), mar = c(3, 4.3, 3.0, 1),
    oma = c(4.1, 0, 3.4, 0), fg = ink, col.axis = gray, col.main = ink, las = 1)
limits <- range(c(maize$random_low, maize$random_high, maize$deleted_beta,
                  maize$baseline_beta, 0), na.rm = TRUE)
for (marker in unique(maize$marker)) {
  d <- maize[maize$marker == marker, ]
  y <- rev(seq_len(nrow(d)))
  plot(NA, xlim = limits, ylim = c(0.6, nrow(d) + 0.4),
       xlab = "", ylab = "", yaxt = "n", bty = "n")
  axis(2, at = y, labels = sub("PC1_", "Tertile ", d$group), tick = FALSE, cex.axis = 0.83)
  abline(v = 0, col = "#E0E5E8")
  abline(v = d$baseline_beta[1], col = gray, lty = 2, lwd = 1.5)
  segments(d$random_low, y, d$random_high, y, col = blue, lwd = 4, lend = 1)
  points(d$deleted_beta, y, pch = 21, col = "white", bg = teal, cex = 1.45)
  mtext(marker, side = 3, line = 1.4, font = 2, col = ink, cex = 0.9)
  mtext(paste(d$baseline_n[1], "complete lines"), side = 3, line = 0.2, col = gray, cex = 0.75)
}
mtext("Maize ear height after leaving out each PC1 tertile", side = 3, outer = TRUE,
      line = 1.7, font = 2, cex = 1.28, col = ink)
mtext("Estimated change in ear height per counted allele", side = 1, outer = TRUE,
      line = 0.1, cex = 0.92, col = ink)
mtext("Dot: leave-one-tertile-out estimate    |    Dashed: full fit    |    Bar: random deletion range",
      side = 1, outer = TRUE, line = 1.55, cex = 0.79, col = gray)
draw_label <- sprintf("%s matched-size deletions per comparison. Bars span the 2.5th to 97.5th percentiles.",
                      format(maize$draws[1], big.mark = ","))
mtext(draw_label, side = 1, outer = TRUE, line = 2.8, cex = 0.77, col = gray)
dev.off()

png(file.path(args[3], "deletion-calibration.png"),
    width = 8, height = 4.5, units = "in", res = 180)
par(mar = c(6, 5.1, 4.4, 1.7), fg = ink, col.axis = gray, col.main = ink, las = 1)
rates <- xtabs(rate ~ reference + extra_group_effect, calibration) * 100
rates <- rates[c("individual", "whole_family"), , drop = FALSE]
locations <- barplot(rates, beside = TRUE, ylim = c(0, 100), col = c(blue, teal),
                     border = NA, ylab = "Simulations outside the range (%)",
                     names.arg = c("Equal slopes", "Different slope in one group"),
                     main = "How often does the deleted-group estimate fall outside the range?")
text(locations, rates + 4, labels = sprintf("%.0f%%", rates), col = ink, cex = 0.9)
legend("topleft", legend = c("Random individuals", "Random whole families"),
       fill = c(blue, teal), border = NA, bty = "n", text.col = ink, cex = 0.9)
mtext(sprintf("Simulation benchmark: %d repeats and %d draws per method and scenario.",
              calibration$simulations[1], calibration$draws[1]),
      side = 1, line = 4.05, col = gray, cex = 0.82)
dev.off()
