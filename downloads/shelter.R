# Trang Nguyen | shelter | Standalone R analysis
# Run: Rscript shelter.R [input-directory] [output-directory]
# Input file: Shelter.csv (default directory: current working directory)
# Packages: ggplot2. Results are written to assets/ by default.

# Revisit the duration filter in the Austin shelter coursework extract.
# The exports are group summaries. No names, locations or IDs are written.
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

d <- read.csv(input('Shelter.csv'), check.names = FALSE)
fields <- c('Animal ID', 'Animal_Type_intake', 'Days', 'Days_in_shelter',
            'DateTime_intake', 'DateTime_outcome')
stopifnot(all(fields %in% names(d)))
id <- d[['Animal ID']]
type <- d$Animal_Type_intake
stopifnot(!anyNA(id), all(nzchar(id)), !anyNA(type))

# Treat the clock readings consistently without local DST conversions.
timestamp <- function(x) as.POSIXct(x, format = '%Y-%m-%d %H:%M:%S', tz = 'UTC')
started <- timestamp(d$DateTime_intake)
ended <- timestamp(d$DateTime_outcome)
days <- floor(as.numeric(difftime(ended, started, units = 'days')))
stopifnot(!anyNA(days), all(days == d$Days_in_shelter), all(abs(days) == d$Days))
print(range(started))
original <- type != 'Livestock' & d$Days > 1
forward <- type != 'Livestock' & days > 1
# Identify singletons before filtering to avoid hiding other records for an ID.
once <- !duplicated(id) & !duplicated(id, fromLast = TRUE)
eligible <- forward & once
stopifnot(all(!eligible | forward), !anyDuplicated(id[eligible]))
cat('Backwards records passing original filter:', sum(original & days < 0), '\n')

compare <- function(keep, duration, rule) {
  data.frame(rule = rule, rows = sum(keep), ids = length(unique(id[keep])),
             dog_median = median(duration[keep & type == 'Dog']),
             cat_median = median(duration[keep & type == 'Cat']))
}
checks <- rbind(compare(original, d$Days, 'Original absolute durations'),
                compare(forward, days, 'Forward records only'),
                compare(eligible, days, 'Forward and ID appears once'))
print(checks)
savecsv('shelter-checks.csv', checks)

groups <- split(days[eligible], type[eligible])
agg <- do.call(rbind, lapply(groups, function(x) {
  data.frame(n = length(x), median = median(x),
             q1 = unname(quantile(x, .25)), q3 = unname(quantile(x, .75)))
}))
agg$type <- rownames(agg)
rownames(agg) <- NULL
stopifnot(sum(agg$n) == sum(eligible))
print(agg)
savecsv('shelter-summary.csv', agg)
agg$type <- reorder(agg$type, agg$median)
p <- ggplot(agg, aes(median, type)) +
  geom_segment(aes(x = q1, xend = q3, yend = type), linewidth = 2.5, colour = sage) +
  geom_point(size = 3.6, colour = ink) +
  geom_text(aes(label = paste(median, 'days')), vjust = -1.1, colour = ink, size = 3.7) +
  scale_x_continuous(limits = c(0, 42), breaks = seq(0, 40, 10)) +
  labs(title = 'Time in the shelter', subtitle = 'Median and middle 50% of stays for animals with one record',
       x = 'Whole days between intake and outcome', y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank())
saveplot('shelter-stays.png', p, 8, 4.6)

# Portfolio follow-up. Count the distinct intake and outcome times for every ID.
# With unique pairs, a row count equal to the product implies every combination
# is present. This identifies a matching problem but cannot establish its origin.
n_times <- function(...) tabulate(match(id[!duplicated(data.frame(id, ...))], unique(id)),
                                  nbins = length(unique(id)))
n_in <- n_times(started)
n_out <- n_times(ended)
n_pairs <- n_times(started, ended)
n_rows <- tabulate(match(id, unique(id)))
repeated <- n_rows > 1
all_pairs <- n_rows == n_pairs & n_pairs == n_in * n_out
two_by_two <- n_in == 2 & n_out == 2 & all_pairs
audit <- data.frame(rows = length(id), animal_ids = length(unique(id)),
                    repeated_ids = sum(repeated),
                    all_pairs_once_among_repeats = sum(repeated & all_pairs),
                    complete_two_by_two = sum(two_by_two))
print(audit)
savecsv("shelter-pairs.csv", audit)

# Change only the minimum duration. Keep the same single-record criterion
# and nonnegative elapsed times. A floor of zero includes partial days.
single <- once & type != "Livestock" & ended >= started
all_stays <- compare(single, days, "One row per ID, including short stays")
short <- rbind(compare(eligible, days, "At least two whole days"), all_stays)
short$dogs <- c(sum(eligible & type == "Dog"), sum(single & type == "Dog"))
short$cats <- c(sum(eligible & type == "Cat"), sum(single & type == "Cat"))
print(short)
savecsv("shelter-short.csv", short)
stopifnot(all(!eligible | single), !anyDuplicated(id[single]))

# For dogs, compare the fraction of stays in each duration band with the
# fraction of recorded whole days contributed by that band. Partial days
# and visits still open at the end of observation are not counted as days.
dog_days <- days[single & type == "Dog"]
duration <- cut(dog_days, breaks = c(-1, 1, 6, 29, Inf),
                labels = c("0–1", "2–6", "7–29", "30+"))
bands <- data.frame(whole_days = levels(duration),
                    stays = as.integer(table(duration)),
                    total_days = as.numeric(tapply(dog_days, duration, sum)))
bands$pct_stays <- round(100 * bands$stays / length(dog_days), 2)
bands$pct_days <- round(100 * bands$total_days / sum(dog_days), 2)
stopifnot(sum(bands$stays) == length(dog_days), sum(bands$total_days) == sum(dog_days))
print(bands)
savecsv("shelter-duration.csv", bands)

# Check sensitivity to a few unusually long durations.
for (limit in c(Inf, 365, 180)) {
  y <- dog_days[dog_days <= limit]
  print(c(limit_days = limit, retained = length(y),
          pct_stays_30plus = 100 * mean(y >= 30),
          pct_days_30plus = 100 * sum(y[y >= 30]) / sum(y)))
}

# Draw a pair of bars for each stay length, with explicit percentages.
shares <- rbind(data.frame(band = bands$whole_days, metric = "Stays", pct = bands$pct_stays),
                data.frame(band = bands$whole_days, metric = "Whole days", pct = bands$pct_days))
shares$band <- factor(shares$band, levels = bands$whole_days)
bars <- ggplot(shares, aes(band, pct, fill = metric)) +
  geom_col(position = position_dodge(.74), width = .64) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), size = 3.5, vjust = -.52,
            position = position_dodge(.74), colour = ink) +
  scale_fill_manual(values = c("Stays" = ink, "Whole days" = rust)) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, .14))) +
  labs(title = "Which stays account for the most days?",
       subtitle = "Dogs with one record and a nonnegative duration",
       x = "Length of stay in whole days", y = NULL, fill = NULL) +
  base_theme + theme(panel.grid.major.x = element_blank(), plot.title.position = "plot")
saveplot("shelter-duration.png", bars, 8, 4.9)
