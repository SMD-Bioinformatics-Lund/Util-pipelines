read_table <- function(path, separator, required) {
    data <- read.table(
        path, header = TRUE, sep = separator, quote = "\"",
        colClasses = "character", na.strings = character(),
        check.names = FALSE, comment.char = "", fileEncoding = "UTF-8-BOM"
    )
    if (anyDuplicated(names(data)) || !all(required %in% names(data))) {
        stop(path, " must have unique headers including ", paste(required, collapse = ", "), call. = FALSE)
    }
    data
}

coverage <- read_table("coverage.csv", ",", c("label", "achieved_depth"))
metrics <- read_table("metrics.tsv", "\t", c("label", "sample", "stage", "f1"))
if (any(!nzchar(coverage$label)) || anyDuplicated(coverage$label)) {
    stop("Coverage labels must be nonempty and unique", call. = FALSE)
}

matched <- match(metrics$label, coverage$label)
if (anyNA(matched)) {
    missing <- unique(metrics$label[is.na(matched)])
    stop("No coverage row for benchmark label(s): ", paste(head(missing, 10), collapse = ", "), call. = FALSE)
}

depth_fields <- intersect(c("achieved_depth", "source_label", "source_depth", "mode", "requested", "seed", "fraction"),
                          names(coverage))
keys <- c("label", "sample", "stage")
report <- cbind(metrics[keys], coverage[matched, depth_fields, drop = FALSE], metrics[setdiff(names(metrics), keys)])
depths <- suppressWarnings(as.numeric(report$achieved_depth))
f1 <- suppressWarnings(as.numeric(report$f1))
if (any(!is.finite(depths) | depths < 0)) {
    stop("Achieved depths must be finite nonnegative numbers", call. = FALSE)
}
if (any(nzchar(report$f1) & (!is.finite(f1) | f1 < 0 | f1 > 1))) {
    stop("F1 must be blank or a number between 0 and 1", call. = FALSE)
}

write.table(report[order(depths, report$stage, report$label), ], "depth_vs_f1.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

visible <- is.finite(f1)
svg("depth_vs_f1.svg", width = 8, height = 4.8, bg = "white")
par(mar = c(4.5, 4.5, if (any(visible)) 3.2 else 1, 1), las = 1, bty = "l")
depth_range <- range(depths)
padding <- max(1, diff(depth_range) * 0.06)
plot(depths, f1, type = "n", xlab = "Achieved mean depth (x)", ylab = "F1",
     xlim = c(max(0, depth_range[1] - padding), depth_range[2] + padding),
     ylim = c(0, 1), yaxt = "n")
ticks <- seq(0, 1, by = 0.2)
axis(2, at = ticks)
abline(h = ticks, col = "#e0e5ea")

colours <- c(bench = "#245a91", refine = "#ae561a")
symbols <- c(bench = 1L, refine = 17L)
point_sizes <- c(bench = 1.45, refine = 1)
stage_names <- c(bench = "Truvari bench", refine = "POA refinement")
if (any(visible)) {
    points(depths[visible], f1[visible], col = colours[report$stage[visible]],
           pch = symbols[report$stage[visible]], cex = point_sizes[report$stage[visible]], lwd = 1.4)
    stages <- intersect(names(stage_names), report$stage[visible])
    legend("top", inset = c(0, -0.16), xpd = NA, horiz = TRUE, bty = "n",
           legend = stage_names[stages], col = colours[stages],
           pch = symbols[stages], pt.cex = point_sizes[stages])
} else {
    text(mean(depth_range), 0.5, "No defined F1 values", col = "#444444")
}
invisible(dev.off())
