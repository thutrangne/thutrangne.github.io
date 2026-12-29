# Trang Nguyen | lifespan | Standalone R analysis
# Run: Rscript lifespan.R [input-directory] [output-directory]
# Input file: lifespan-3.xlsx (default directory: current working directory)
# Packages: ggplot2, readxl. Results are written to assets/ by default.

# Life expectancy, 2000–2015.
# Shared helpers for the portfolio analyses.
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args)) args[[1]] else Sys.getenv("PORTFOLIO_DATA_DIR", ".")
output_dir <- if (length(args) >= 2L) args[[2]] else "assets"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

input <- function(name) {
  path <- file.path(path.expand(data_dir), name)
  if (!file.exists(path)) stop("Missing input: ", path)
  path
}
need <- function(pkgs) {
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install R package: ", pkg)
  }
}
need("ggplot2")
library(ggplot2)
ink <- "#25483a"
sage <- "#829d87"
paper <- "#f8f5ed"
muted <- "#69736b"
rust <- "#a16d50"
base_theme <- theme_minimal(base_size = 13) +
  theme(plot.background = element_rect(fill = paper, colour = NA),
        panel.background = element_rect(fill = paper, colour = NA),
        plot.title = element_text(face = "bold", colour = ink, size = 17),
        plot.subtitle = element_text(colour = muted, size = 11),
        axis.title = element_text(colour = ink), axis.text = element_text(colour = ink),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#dedfd3"),
        legend.position = "bottom", plot.margin = margin(14, 18, 14, 18))
saveplot <- function(name, p, w = 8, h = 4.8) {
  ggsave(file.path(output_dir, name), plot = p, width = w, height = h, dpi = 160, bg = paper)
}
savecsv <- function(name, d) write.csv(d, file.path(output_dir, name), row.names = FALSE)

need("readxl")

# The original STAT 206 report attributes the health data to the WHO Global
# Health Observatory and the economic indicators to the United Nations.
raw <- as.data.frame(readxl::read_excel(input("lifespan-3.xlsx")))
years <- 2000:2015
keys <- c("Country", "Year")
outcome <- "Life.expectancy"
predictors <- c("Adult.Mortality", "Schooling", "GDP", "Income")
stopifnot(all(c(keys, outcome, predictors) %in% names(raw)))
raw$Country <- trimws(raw$Country)
raw <- raw[complete.cases(raw[keys]) & raw$Year %in% years, ]
stopifnot(!anyDuplicated(raw[keys]), all(nzchar(raw$Country)))

# First use all observed outcomes. The predictor requirement is a separate
# sensitivity analysis, because the descriptive question needs no predictors.
observed <- raw[!is.na(raw[[outcome]]), ]
complete <- observed[complete.cases(observed[predictors]), ]
balanced <- function(d) {
  coverage <- table(d$Country)
  keep <- names(coverage)[coverage == length(years)]
  d[d$Country %in% keep, ]
}
panel <- balanced(observed)
restricted <- balanced(complete)
stopifnot(nrow(panel) > 0, nrow(restricted) > 0)

# Pair by name so that row ordering in the workbook cannot change the result.
changes <- function(d) {
  first <- d[d$Year == min(years), c("Country", outcome)]
  last <- d[d$Year == max(years), c("Country", outcome)]
  pairs <- merge(first, last, by = "Country", suffixes = c("_start", "_end"))
  stopifnot(nrow(pairs) == length(unique(d$Country)))
  # Observations are recorded to tenths of a year.
  round(pairs$Life.expectancy_end - pairs$Life.expectancy_start, 1)
}

# A change in annual medians and a median of paired changes answer different questions.
summary_row <- function(d, label) {
  delta <- changes(d)
  start <- median(d$Life.expectancy[d$Year == min(years)])
  end <- median(d$Life.expectancy[d$Year == max(years)])
  data.frame(sample = label, countries = length(delta), country_years = nrow(d),
             start_median = start, end_median = end, median_shift = round(end - start, 2),
             median_paired_change = median(delta), increases = sum(delta > 0),
             unchanged = sum(delta == 0), decreases = sum(delta < 0))
}
result <- rbind(summary_row(panel, "All years with outcome"),
                summary_row(restricted, "All years with outcome and predictors"))
print(result)
savecsv("lifespan-comparison.csv", result)

# Preserve the earlier yearly series for the original regression sample.
annual <- aggregate(Life.expectancy ~ Year, complete, median)
annual$all_outcomes_panel <- aggregate(Life.expectancy ~ Year, panel, median)[[2]]
annual$complete_panel <- aggregate(Life.expectancy ~ Year, restricted, median)[[2]]
savecsv("lifespan-year.csv", annual)

# Plot every country's change, ordered by size. No population weighting.
delta <- sort(changes(panel))
gains <- data.frame(rank = seq_along(delta), change = delta)
mid <- median(delta)
n <- length(delta)
p <- ggplot(gains, aes(rank, change)) +
  geom_hline(yintercept = 0, linewidth = .45, colour = muted) +
  geom_segment(aes(xend = rank, y = 0, yend = change, colour = change < 0),
               linewidth = .55) +
  scale_colour_manual(values = c("FALSE" = ink, "TRUE" = rust), guide = "none") +
  geom_point(data = subset(gains, change == 0), size = 1.2, colour = muted) +
  geom_hline(yintercept = mid, linetype = "dashed", colour = rust, linewidth = .6) +
  annotate("text", x = 1, y = mid + 2.6, hjust = 0, colour = rust, fontface = "bold",
           size = 4.6, label = sprintf("Median gain   +%.1f years", mid)) +
  scale_y_continuous(breaks = seq(-10, 20, 5), expand = expansion(mult = .06)) +
  scale_x_continuous(breaks = NULL, expand = expansion(mult = .008)) +
  labs(title = sprintf("Life expectancy rose in %d of %d countries", sum(delta > 0), n),
       subtitle = "Change from 2000 to 2015, in years",
       x = "Each mark represents one country, ordered by change", y = NULL) +
  base_theme + theme(plot.title.position = "plot", axis.title.x = element_text(size = 11),
                     panel.grid.major.x = element_blank())
saveplot("lifespan-change.png", p, 8, 4.7)

# Optional extension of the original regression exercise. This specification
# estimates within-country associations conditional on year and country effects.
# Repeated observations within one country may have correlated errors.
if (requireNamespace("sandwich", quietly = TRUE) &&
    requireNamespace("lmtest", quietly = TRUE)) {
  fit <- lm(Life.expectancy ~ Adult.Mortality + Schooling + log1p(GDP) + Income +
              factor(Country) + factor(Year), data = complete)
  vc <- sandwich::vcovCL(fit, cluster = complete$Country)
  print(lmtest::coeftest(fit, vcov. = vc)[1:5, ])
}

# Portfolio follow-up. Track both questions from a common baseline.
# The unique key and complete calendar checks are essential before reshaping.
panel <- panel[order(panel$Country, panel$Year), ]
stopifnot(all(table(panel$Country, panel$Year) == 1))
values <- matrix(panel$Life.expectancy, ncol = length(years), byrow = TRUE,
                 dimnames = list(unique(panel$Country), years))
from_start <- round(sweep(values, 1, values[, 1], "-"), 1)
series <- data.frame(year = years,
                     annual_median = apply(values, 2, median),
                     median_gain = apply(from_start, 2, median),
                     countries_above_start = colSums(from_start > 0))
series$shift <- round(series$annual_median - series$annual_median[1], 1)
series$gap <- round(series$median_gain - series$shift, 1)
stopifnot(tail(series$median_gain, 1) == result$median_paired_change[1],
          tail(series$shift, 1) == result$median_shift[1],
          all(series$annual_median == annual$all_outcomes_panel))
print(series)
print(quantile(delta, probs = c(.25, .5, .75)))
savecsv("lifespan-since-2000.csv", series)

# Use a large change in either direction as a sensitivity screen. It could be
# genuine or a reporting issue. Nothing is changed in the input or main sample.
jump <- values[, -1] - values[, -ncol(values)]
flag <- rowSums(abs(jump) > 5) > 0
print(c(flagged_records = sum(abs(jump) > 5), flagged_countries = sum(flag)))
sensitivity <- summary_row(subset(panel, !Country %in% rownames(values)[flag]),
                           "No annual change exceeding five years in magnitude")
print(sensitivity)
savecsv("lifespan-sensitivity.csv", sensitivity)

lines <- rbind(data.frame(year = series$year, change = series$median_gain,
                          measure = "Median of country gains"),
               data.frame(year = series$year, change = series$shift,
                          measure = "Change in annual median"))
ends <- subset(lines, year == max(years))
p2 <- ggplot(lines, aes(year, change, colour = measure, shape = measure)) +
  geom_line(linewidth = 1.05) + geom_point(size = 2.6) +
  geom_text(data = ends, aes(label = sprintf("+%.1f", change)), nudge_x = .58,
            hjust = 0, show.legend = FALSE, fontface = "bold", size = 4.6) +
  scale_colour_manual(values = c("Change in annual median" = rust,
                                 "Median of country gains" = ink)) +
  scale_shape_manual(values = c("Change in annual median" = 17,
                                "Median of country gains" = 16)) +
  scale_x_continuous(breaks = seq(2000, 2015, 3), limits = c(2000, 2017.5),
                     expand = expansion(mult = c(.025, .005))) +
  scale_y_continuous(breaks = 0:4, limits = c(0, 4)) +
  labs(title = "Two ways to measure change since 2000",
       subtitle = "The same 183 countries contribute to every point.",
       x = NULL, y = "Years gained", colour = NULL, shape = NULL) +
  base_theme + theme(panel.grid.major.x = element_blank(), plot.title.position = "plot")
saveplot("lifespan-since-2000.png", p2, 8, 4.65)
