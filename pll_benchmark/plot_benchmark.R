#!/usr/bin/env Rscript
#
# Throughput figure for the BEAGLE vs libpll-2 full-traversal benchmark.
#
#   Rscript plot_benchmark.R results/sweep_<host>_<stamp>.csv [more.csv ...] [--out DIR]
#
# Input: CSV files written by run_sweep.sh: sweep_*.csv (JC69, 4 states) or
# sweep_codon_*.csv (GY94, 61 states; recognized by their kappa column). All files
# of one call must use the same model and the same number of taxa. Older CSVs with
# an experiment column are accepted; only their site sweep (experiment A) is used.
# Output (default: results/figures, or results/figures_codon for codon CSVs):
#   fig_sites.pdf  post-order partials entries/s (log y) vs sites (log x), panels
#                  "No scaling" and "Default scaling"; sites >= 32 only
#
# Both libraries run SSE kernels on one thread. Scaling conditions:
#   none    no scale buffers in either library;
#   scaled  BEAGLE: BEAST's default dynamic scaling (scale factors computed once
#           in setup, then re-applied on every traversal); libpll: per-site
#           threshold scalers updated inside the update-partials call.
# Rows from older CSVs with other scaling modes (always, dynamic) are dropped with
# a warning.
#
# Throughput uses the partials stage only (partials_best: the update-partials
# call); the root lnL is left out. Each point is the median, across repeated
# processes, of each process's best time; the thin vertical bars span the min and
# max across repeats. The lnL is not checked, so every run is plotted, including
# runs whose lnL underflowed (scaling "none" on large trees).

suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(ggplot2)
    library(scales)
    library(ggrepel)
    library(khroma)
})

args <- commandArgs(trailingOnly = TRUE)
take_opt <- function(flag, default) {
    if (!(flag %in% args)) return(default)
    i <- which(args == flag)
    val <- args[i + 1]
    args <<- args[-c(i, i + 1)]
    val
}
out_dir <- take_opt("--out", NA)
if (length(args) == 0)
    stop("usage: Rscript plot_benchmark.R sweep.csv [more.csv ...] [--out DIR]")

# ---- read; the model follows from the columns -------------------------------
read_sweep <- function(f) {
    x <- read_csv(f, show_col_types = FALSE)
    # older sweeps had a site sweep (experiment A) and a taxa sweep (B); keep A
    if ("experiment" %in% names(x))
        x <- x[x$experiment == "A", ]
    x$model <- if ("kappa" %in% names(x)) "GY94" else "JC69"
    x %>% select(model, lib, impl, scaling, taxa, sites, cats, partials_best)
}
d <- bind_rows(lapply(args, read_sweep))
model <- unique(d$model)
if (length(model) != 1)
    stop("mixed JC69 and codon CSVs; plot each model separately")
states <- c(JC69 = 4, GY94 = 61)[[model]]
# current sweeps use one rate category; older ones used 4 (+G4)
cats <- unique(d$cats)
if (length(cats) != 1)
    stop("CSVs with different numbers of rate categories (", paste(cats, collapse = ", "),
         "): older +G4 sweeps are not comparable with current single-category ones")
if (is.na(out_dir))
    out_dir <- if (model == "GY94") "results/figures_codon" else "results/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

keep <- d$scaling %in% c("none", "scaled")
if (any(!keep))
    warning(sprintf("dropped %d rows from older sweeps (scaling: %s)", sum(!keep),
                    paste(setdiff(unique(d$scaling), c("none", "scaled")), collapse = ", ")))
d <- d[keep, ]
if ("libpll-sse+pattern_tip" %in% d$impl[d$model == "GY94"])
    warning("codon CSV with libpll PATTERN_TIP runs: their libpll times are not ",
            "comparable with the current benchmark (impl libpll-sse)")
if (nrow(d) == 0)
    stop("no rows with scaling none/scaled")
taxa <- unique(d$taxa)
if (length(taxa) != 1)
    stop("CSVs with several taxa counts (", paste(sort(taxa), collapse = ", "),
         "); plot one tree size per call")

# ---- aggregate: throughput per series, scaling and site count ---------------
# Partials entries per traversal, as in the benchmark: (taxa - 1) internal nodes x
# sites x categories x states (unpadded); throughput over the partials stage only.
# The figure starts at 32 sites (older sweeps also have 2..16).
min_sites_fig <- 32
series_levels <- c("BEAGLE SSE", "libpll SSE")
# "Default scaling": each library runs its own default (BEAGLE dynamic, libpll threshold)
facet_labels <- c(none = "No scaling", scaled = "Default scaling")

a <- d %>%
    filter(sites >= min_sites_fig) %>%
    mutate(series = ifelse(lib == "beagle", "BEAGLE SSE", "libpll SSE"),
           partials_per_s = (taxa - 1) * sites * cats * states / (partials_best * 1e-6)) %>%
    group_by(series, scaling, sites) %>%
    summarise(med = median(partials_per_s), lo = min(partials_per_s),
              hi = max(partials_per_s), .groups = "drop") %>%
    mutate(series = factor(series, series_levels),
           facet = factor(facet_labels[scaling], facet_labels))
if (nrow(a) == 0)
    stop("no rows with at least ", min_sites_fig, " sites")

# ---- figure: thin marks, recessive grid, text in ink colors -----------------
# Colors come from khroma's Paul Tol "bright" palette (colour-blind safe):
# slot 1 blue = BEAGLE SSE, slot 2 red = libpll SSE. The scale's limits are fixed
# to series_levels, so the mapping holds even if a series is missing from the
# data. Both series use circles; each also has a direct label.
ink <- "#0b0b0b"; ink2 <- "#52514e"
theme_bench <- theme_minimal(base_size = 9) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = ink2),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "#e6e5e1", linewidth = 0.3),
          strip.text = element_text(face = "bold", hjust = 0, colour = ink),
          legend.position = "top",
          legend.title = element_blank(),
          legend.text = element_text(colour = ink),
          panel.spacing = unit(1.2, "lines"),
          plot.margin = margin(6, 70, 6, 6))

# every other power of two, starting at the panel's first data point
pow2_breaks <- function(lims) 2^seq(ceiling(log2(lims[1]) - 0.01), floor(log2(lims[2])), by = 2)

# direct labels at the right end of each line, last panel only
last <- a %>% group_by(facet, series) %>% filter(sites == max(sites)) %>%
    filter(facet == tail(levels(droplevels(a$facet)), 1))

p <- ggplot(a, aes(x = sites, y = med, colour = series)) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.3, show.legend = FALSE) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2.2, stroke = 0.4, colour = "white", shape = 21,
               fill = "white", show.legend = FALSE) +   # surface ring under each marker
    geom_point(size = 1.8) +
    # spread vertically so converging lines do not stack their labels
    geom_text_repel(data = last, aes(label = series), colour = ink2, size = 2.6,
                    direction = "y", hjust = 0, nudge_x = 0.35,
                    xlim = c(NA, Inf), segment.colour = "#c3c2b7",
                    segment.size = 0.25, min.segment.length = 0,
                    box.padding = 0.15, seed = 1, show.legend = FALSE) +
    scale_x_continuous(name = "Alignment sites (log scale)", trans = "log2",
                       breaks = pow2_breaks, labels = label_number(big.mark = ","),
                       expand = expansion(mult = c(0.03, 0.03))) +
    scale_y_log10(name = "Post-order partials entries per second (log scale)",
                  breaks = breaks_log(n = 6),
                  labels = label_number(scale_cut = cut_short_scale())) +
    scale_colour_bright(limits = series_levels) +
    facet_wrap(~ facet, nrow = 1) +
    coord_cartesian(clip = "off") +
    theme_bench

out <- file.path(out_dir, "fig_sites.pdf")
ggsave(out, p, width = 9, height = 3.4)
cat("Wrote", out, "\n")
