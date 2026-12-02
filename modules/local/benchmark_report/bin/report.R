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

score <- function(values, column) {
    numbers <- suppressWarnings(as.numeric(values))
    if (any(nzchar(values) & (!is.finite(numbers) | numbers < 0 | numbers > 1))) {
        stop(column, " must be blank or a number between 0 and 1", call. = FALSE)
    }
    numbers
}

join_coverage <- function(metrics) {
    coverage <- read_table("coverage.csv", ",", c("label", "achieved_depth"))
    if (any(!nzchar(coverage$label)) || anyDuplicated(coverage$label)) {
        stop("Coverage labels must be nonempty and unique", call. = FALSE)
    }

    matched <- match(metrics$label, coverage$label)
    if (anyNA(matched)) {
        missing <- unique(metrics$label[is.na(matched)])
        stop("No coverage row for benchmark label(s): ", paste(head(missing, 10), collapse = ", "), call. = FALSE)
    }

    fields <- c("achieved_depth", "source_label", "source_depth", "mode", "requested", "seed", "fraction")
    keys <- c("label", "sample", "stage")
    report <- cbind(metrics[keys], coverage[matched, intersect(fields, names(coverage)), drop = FALSE],
                    metrics[setdiff(names(metrics), keys)])
    depths <- suppressWarnings(as.numeric(report$achieved_depth))
    if (any(!is.finite(depths) | depths < 0)) {
        stop("Achieved depths must be finite nonnegative numbers", call. = FALSE)
    }

    write.table(report[order(depths, report$stage, report$label), ], "depth_vs_f1.tsv",
                sep = "\t", quote = FALSE, row.names = FALSE)
    report$achieved_depth <- depths
    report
}

plot_depth <- function(report) {
    depths <- report$achieved_depth
    f1 <- report$f1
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
}

plot_bars <- function(metrics) {
    metrics <- metrics[rev(order(metrics$stage, metrics$technology, metrics$label, metrics$callset)), ]
    labels <- paste(metrics$label, metrics$callset, sep = " / ")
    if (length(unique(metrics$stage)) > 1) {
        labels <- paste(labels, metrics$stage, sep = " / ")
    }
    bar_colours <- c("#245a91", "#a45129", "#31756a")
    left_margin <- max(1.7, max(nchar(labels)) * 0.084)
    svg("metric_bars.svg", width = left_margin + 6, height = max(4.2, nrow(metrics) * 0.26 + 1.6), bg = "white")
    par(mai = c(0.65, left_margin, 0.6, 0.3), las = 1, bty = "n")
    barplot(t(as.matrix(metrics[c("f1", "recall", "precision")])), beside = TRUE, horiz = TRUE,
            names.arg = labels, col = rev(bar_colours), border = NA, cex.names = 0.75,
            xlim = c(0, 1), xaxt = "n")
    axis(1, at = seq(0, 1, 0.2))
    legend(x = 0.5, y = grconvertY(1 - 0.1 / par("din")[2], "ndc", "user"), xjust = 0.5,
           legend = c("Precision", "Recall", "F1"),
           horiz = TRUE, xpd = NA, bty = "n", fill = bar_colours)
    invisible(dev.off())
}

plot_precision_recall <- function(metrics) {
    callsets <- sort(unique(metrics$callset))
    colours <- setNames(hcl.colors(length(callsets), "Dark 3"), callsets)
    symbols <- setNames(rep(c(16, 17, 15, 18, 19, 8), length.out = length(callsets)), callsets)
    panels <- split(metrics, interaction(metrics$technology, metrics$stage, drop = TRUE))
    ncols <- min(length(panels), 2)
    nrows <- ceiling(length(panels) / ncols)
    svg("precision_recall.svg", width = 6 * ncols, height = 5 * nrows, bg = "white")
    par(mfrow = c(nrows, ncols), mar = c(4.5, 4.3, 3.5, 1.2), las = 1, bty = "l")
    for (panel in panels) {
        plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "Recall", ylab = "Precision",
             main = paste(panel$technology[1], panel$stage[1], sep = " / "))
        abline(h = seq(0, 1, 0.2), v = seq(0, 1, 0.2), col = "#e0e5ea")
        drawn <- panel[is.finite(panel$precision) & is.finite(panel$recall), , drop = FALSE]
        if (nrow(drawn) == 0) {
            text(0.5, 0.5, "No defined precision and recall pairs", col = "#444444")
            next
        }
        if ("achieved_depth" %in% names(drawn)) {
            keys <- intersect(c("callset", "sample", "source_label", "seed"), names(drawn))
            for (series in split(drawn, interaction(drawn[keys], drop = TRUE))) {
                trajectory <- aggregate(cbind(recall, precision) ~ achieved_depth, series, mean)
                trajectory <- trajectory[order(trajectory$achieved_depth), ]
                colour <- colours[series$callset[1]]
                lines(trajectory$recall, trajectory$precision, col = colour, lwd = 1.4)
                ends <- unique(c(1, nrow(trajectory)))
                text(trajectory$recall[ends], trajectory$precision[ends],
                     paste0(round(trajectory$achieved_depth[ends], 1), "x"),
                     col = colour, pos = 3, cex = 0.65, xpd = NA)
            }
        }
        points(drawn$recall, drawn$precision, col = colours[drawn$callset],
               pch = symbols[drawn$callset], cex = 1.1)
        shown <- sort(unique(drawn$callset))
        legend("bottomleft", legend = shown, col = colours[shown], pch = symbols[shown],
               bty = "n", cex = 0.8, ncol = ceiling(length(shown) / 5))
    }
    invisible(dev.off())
}

metrics <- read_table("metrics.tsv", "\t", c("label", "sample", "stage", "caller", "technology", "precision", "recall", "f1"))
coverage <- file.exists("coverage.csv")
report <- if (coverage) join_coverage(metrics) else metrics
for (column in c("precision", "recall", "f1")) {
    report[[column]] <- score(report[[column]], column)
}
if (coverage) {
    plot_depth(report)
}
if (identical(commandArgs(trailingOnly = TRUE)[1], "true")) {
    report$caller[!nzchar(report$caller)] <- "Callset"
    report$technology[!nzchar(report$technology)] <- "Unspecified technology"
    report$callset <- report$caller
    if ("settings" %in% names(report)) {
        labelled <- nzchar(report$settings)
        report$callset[labelled] <- paste(report$caller[labelled], report$settings[labelled], sep = " / ")
    }
    plot_bars(report)
    plot_precision_recall(report)
}
