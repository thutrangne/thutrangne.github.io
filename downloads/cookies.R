# Trang Nguyen | cookies | Standalone R analysis
# Run: Rscript cookies.R [input-directory] [output-directory]
# Input file: cookie.csv (default directory: current working directory)
# Packages: ggplot2. Results are written to assets/ by default.

# Replicated two-level factorial experiment with Long Tran.
# The original 4.0-5.8 measurements are unchanged. Centimeters are assumed.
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

d <- read.csv(input('cookie.csv'))
stopifnot(nrow(d) == 24, all(table(d$Flour, d$Fat, d$Sugar, d$Rep) == 1))
for (v in c('Flour', 'Fat', 'Sugar')) stopifnot(all(d[[v]] %in% c(-1, 1)))
d$Rep <- factor(d$Rep)
fit <- lm(Diameter ~ Rep + Flour * Fat * Sugar, data = d)
print(anova(fit))
# Under -1/+1 coding, a factorial effect is twice its coefficient.
print(2 * coef(fit)[grep('Flour|Fat|Sugar', names(coef(fit)))])
d$flour <- factor(d$Flour, levels = c(-1, 1), labels = c('Whole wheat', 'All-purpose'))
d$sugar <- factor(d$Sugar, levels = c(-1, 1), labels = c('Granulated', 'Brown'))
means <- aggregate(Diameter ~ flour + sugar, d, mean)
print(means)
savecsv('cookie-means.csv', means)
# Switching sugar within each flour, averaging over fat type and replicate.
sugar_change <- with(d, tapply(Diameter, list(flour, sugar), mean))
difference <- sugar_change[, 'Brown'] - sugar_change[, 'Granulated']
print(difference)
print(difference[['All-purpose']] - difference[['Whole wheat']])
# In the I=ABC half fraction, C and AB always take the same value.
half <- subset(d, Flour * Fat * Sugar == 1)
stopifnot(nrow(half) == 12, all(half$Sugar == half$Flour * half$Fat))
print(coef(lm(Diameter ~ Rep + Flour + Fat + Sugar, data = half)))

p <- ggplot(d, aes(sugar, Diameter, colour = flour, group = flour)) +
  geom_point(position = position_jitter(width = .09, height = 0, seed = 123),
             alpha = .50, size = 2.3) +
  stat_summary(fun = mean, geom = 'line', linewidth = 1.35) +
  stat_summary(fun = mean, geom = 'point', size = 3.5) +
  scale_colour_manual(values = c(rust, ink)) +
  labs(title = 'Switching to brown sugar', subtitle = 'Each dot is one cookie. Lines connect the means for each flour.',
       x = NULL, y = 'Diameter (cm, assumed)', colour = 'Flour') +
  base_theme
saveplot('cookie-effects.png', p, 7.5, 4.5)

# Portfolio follow-up. Break down the sugar contrast by fat as well as flour.
# The coding and ingredient names come from the original experiment slides.
d$fat <- factor(d$Fat, levels = c(-1, 1), labels = c('Butter', 'Oil'))
cells <- with(d, tapply(Diameter, list(flour, fat, sugar), mean))
contrasts_by_recipe <- expand.grid(flour = levels(d$flour), fat = levels(d$fat))
contrasts_by_recipe$granulated <- as.vector(cells[, , 'Granulated'])
contrasts_by_recipe$brown <- as.vector(cells[, , 'Brown'])
contrasts_by_recipe$change <- with(contrasts_by_recipe, brown - granulated)
print(contrasts_by_recipe)
savecsv('cookie-recipes.csv', contrasts_by_recipe)

# A difference of two sugar differences spans 2 coded units on each axis.
# Thus the contrast averaged over fat is 4 times the Flour:Sugar coefficient.
# Student t intervals here assume independent errors with constant variance
# and normal residuals after accounting for replicate and treatment effects.
term <- 'Flour:Sugar'
contrast <- 4 * unname(coef(fit)[term])
interval <- 4 * confint(fit, term, level = 0.95)
stopifnot(isTRUE(all.equal(contrast, unname(diff(difference)))),
          isTRUE(all.equal(mean(contrasts_by_recipe$change), 2 * unname(coef(fit)['Sugar']))))
by_round <- sapply(split(d, d$Rep), function(rows) {
  avg <- with(rows, tapply(Diameter, list(flour, sugar), mean))
  unname(diff(avg[, 'Brown'] - avg[, 'Granulated']))
})
print(c(estimate = contrast, lower = interval[1], upper = interval[2]))
print(by_round)
stopifnot(isTRUE(all.equal(mean(by_round), contrast)))
