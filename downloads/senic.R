# Trang Nguyen | senic | Standalone R analysis
# Run: Rscript senic.R [input-directory] [output-directory]
# Input file: SENIC.csv (default directory: current working directory)
# Packages: ggplot2. Results are written to assets/ by default.

# Hospital-level examples from two Kenyon College group projects.
# Regression: Trang Nguyen, Ha Vu and Long Tran.
# Bayesian and frequentist inference: Trang Nguyen, Khanh Mai and Hoan Nguyen.
# Data: 113 US hospitals in the 1975–76 SENIC study. INFRISK is expressed in %.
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


d <- read.csv(input("SENIC.csv"))
required <- c("INFRISK", "LOS", "CULT", "XRAY", "FACS", "MEDSCHL")
stopifnot(nrow(d) == 113, all(required %in% names(d)),
          all(vapply(d[required], is.numeric, logical(1))),
          !anyNA(d[required]), all(d$MEDSCHL %in% c(1, 2)))

# 1. Refit the model selected in the original regression project.
# Intervals condition on this choice of model, and all four predictors.
reg <- lm(INFRISK ~ LOS + CULT + XRAY + FACS, data = d)
print(summary(reg))
print(anova(update(reg, . ~ . - XRAY), reg))

# The profile is hypothetical. LOS is in days, CULT and XRAY are the study's
# routine test ratios, and FACS is the percentage of listed services provided.
profile <- data.frame(LOS = 10, CULT = 16, XRAY = 82, FACS = 43)
level <- 0.95
mean_ci <- predict(reg, profile, interval = "confidence", level = level)
new_pi  <- predict(reg, profile, interval = "prediction", level = level)
bounds <- rbind(mean_ci, new_pi)
rownames(bounds) <- c("Mean for this profile", "One new hospital")
print(bounds)

# 2. Cross-check both intervals using the design matrix and fitted residual
# variance. The extra 1 in the second variance accounts for one new residual.
X <- model.matrix(reg)
x0 <- model.matrix(delete.response(terms(reg)), profile)
h0 <- drop(x0 %*% solve(crossprod(X), t(x0)))
mse <- deviance(reg) / df.residual(reg)
center <- drop(x0 %*% coef(reg))
critical <- qt((1 + level) / 2, df.residual(reg))
half_width <- critical * sqrt(mse * c(h0, 1 + h0))
stopifnot(max(abs(bounds[, "fit"] - center)) < 1e-9,
          max(abs(bounds[, "lwr"] - (center - half_width))) < 1e-9,
          max(abs(bounds[, "upr"] - (center + half_width))) < 1e-9)

intervals <- data.frame(target = rownames(bounds), estimate = bounds[, "fit"],
                        lower = bounds[, "lwr"], upper = bounds[, "upr"])
savecsv("senic-prediction.csv", intervals)
intervals$target <- factor(intervals$target, levels = rev(intervals$target))
p <- ggplot(intervals, aes(estimate, target, colour = target)) +
  geom_vline(xintercept = center, colour = sage, linetype = "dotted") +
  geom_segment(aes(x = lower, xend = upper, yend = target),
               linewidth = 1.7, lineend = "round") +
  geom_point(size = 3.5) +
  geom_text(aes(x = lower, label = sprintf("%.2f%%", lower)),
            hjust = 1.15, colour = ink, size = 4.2) +
  geom_text(aes(x = upper, label = sprintf("%.2f%%", upper)),
            hjust = -0.15, colour = ink, size = 4.2) +
  scale_colour_manual(values = c(rust, ink)) +
  scale_x_continuous(limits = c(1.6, 7.25), breaks = 2:7) +
  labs(title = "Same fitted risk, different intervals",
       subtitle = sprintf("Both 95%% intervals center on %.2f%%", center),
       x = "Estimated infection risk (%)", y = NULL) +
  base_theme + theme(legend.position = "none", panel.grid.major.y = element_blank())
saveplot("senic-prediction.png", p, 8, 3.8)

# Portfolio follow-up. How much can one observation move a fitted mean?
# Select the comparison profile by leverage (predictors only), before examining
# the leave-one-out changes. Keep both targets fixed across all 113 refits.
edge <- which.max(hatvalues(reg))
profiles <- rbind(profile, d[edge, names(profile), drop = FALSE])
profile_names <- sprintf("%g-day profile", profiles$LOS)
rownames(profiles) <- profile_names
X0 <- model.matrix(delete.response(terms(reg)), profiles)
baseline <- predict(reg, profiles)
refits <- vapply(seq_len(nrow(d)), function(i) {
  model_i <- lm(formula(reg), data = d[-i, , drop = FALSE])
  predict(model_i, profiles)
}, numeric(nrow(profiles)))
shift <- sweep(refits, 1, baseline, "-")

# Check every result against the exact linear-model deletion identity.
# For row i, the change in the prediction at x0 is
# -x0' (X'X)^(-1) xi * residual_i / (1 - leverage_i).
cross_weights <- X0 %*% solve(crossprod(X), t(X))
analytic <- -sweep(cross_weights, 2, residuals(reg) / (1 - hatvalues(reg)), "*")
leverage <- diag(X0 %*% solve(crossprod(X), t(X0)))
stopifnot(max(abs(shift - analytic)) < 1e-9,
          abs(leverage[1] - h0) < 1e-9,
          abs(leverage[2] - max(hatvalues(reg))) < 1e-9)
sensitivity <- data.frame(
  profile = profile_names, leverage = unname(leverage),
  full_fit_pct = unname(baseline), refit_min_pct = apply(refits, 1, min),
  refit_max_pct = apply(refits, 1, max),
  max_change_pp = apply(abs(shift), 1, max)
)
print(profiles)
print(sensitivity)
savecsv("senic-sensitivity.csv", sensitivity)

# Vertical jitter only. Every dot remains at its exact horizontal change.
changes <- data.frame(profile = factor(rep(profile_names, ncol(shift)),
                                       levels = rev(profile_names)),
                      change = as.vector(shift))
largest <- changes[(seq_len(nrow(shift)) +
                    nrow(shift) * (apply(abs(shift), 1, which.max) - 1)), ]
largest$label <- sprintf("%+.3f", largest$change)
p <- ggplot(changes, aes(change, profile)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = muted) +
  geom_point(position = position_jitter(width = 0, height = .16, seed = 42),
             size = 2, colour = ink, alpha = .4) +
  geom_text(data = largest, aes(label = label),
            position = position_nudge(y = .32), size = 4.2,
            colour = ink, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = .1)) +
  labs(title = "How much does one hospital change the estimate?",
       subtitle = "Each dot omits one hospital. Labels mark the largest shifts in either direction.",
       x = "Change in fitted mean (percentage points)", y = NULL) +
  base_theme + theme(panel.grid.major.y = element_blank(), plot.title.position = "plot")
saveplot("senic-sensitivity.png", p, 8.2, 4)

# 3. Separate question from the Bayesian project: the overall mean across
# hospitals, without conditioning on any of the four predictors.
x <- d$INFRISK
n <- length(x)
xb <- mean(x)
s <- sd(x)
tt <- t.test(x, mu = 5)
mu0 <- 4.5
tau0 <- 2
# Normal model with sample SD plugged in for the unknown population SD.
precision <- n / s^2 + 1 / tau0^2
mu <- (n * xb / s^2 + mu0 / tau0^2) / precision
post_sd <- sqrt(1 / precision)
ci <- qnorm(c(.025, .975), mu, post_sd)
ms <- data.frame(
  method = c("Frequentist t interval", "Bayesian normal approximation"),
  estimate = c(xb, mu),
  lower = c(tt$conf.int[1], ci[1]),
  upper = c(tt$conf.int[2], ci[2])
)
print(ms)
savecsv("senic-mean.csv", ms)

# Sensitivity analysis: integrate unknown variance using a conjugate prior.
# mu | sigma^2 ~ Normal(mu0, variance = sigma^2 / k0)
# sigma^2 ~ Inverse-Gamma(shape = nu0 / 2, scale = nu0 * s20 / 2)
k0 <- .01
nu0 <- 2
s20 <- 4
kn <- k0 + n
nun <- nu0 + n
mun <- (k0 * mu0 + n * xb) / kn
s2n <- (nu0 * s20 + (n - 1) * s^2 + k0 * n / kn * (xb - mu0)^2) / nun
print(c(unknown_variance_mean = mun, mun + qt(c(.025, .975), nun) * sqrt(s2n / kn)))

ms$method <- factor(ms$method, levels = rev(ms$method))
p <- ggplot(ms, aes(estimate, method, colour = method)) +
  geom_segment(aes(x = lower, xend = upper, yend = method), linewidth = 1.4) +
  geom_point(size = 3) +
  scale_colour_manual(values = c(ink, sage)) +
  labs(title = "Two ways to quantify uncertainty",
       subtitle = "95% confidence interval vs. 95% credible interval",
       x = "Estimated mean hospital infection risk (%)", y = NULL) +
  base_theme + theme(legend.position = "none", panel.grid.major.y = element_blank())
saveplot("senic-intervals.png", p, 8, 3.7)

grid <- seq(0, 10, length.out = 1000)
dens <- rbind(
  data.frame(x = grid, density = dnorm(grid, mu0, tau0), distribution = "Prior"),
  data.frame(x = grid, density = dnorm(grid, mu, post_sd), distribution = "Posterior")
)
p <- ggplot(dens, aes(x, density, colour = distribution)) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = c("Prior" = sage, "Posterior" = ink)) +
  labs(title = "Updating a prior with observed hospital data",
       subtitle = "Normal approximation using the sample standard deviation",
       x = "Population mean infection risk (%)", y = "Density", colour = NULL) +
  base_theme
saveplot("senic-posterior.png", p, 8, 4.4)

# 4. Medical-school affiliation: Wilson interval and beta posterior.
# The project used a benchmark proportion of .25 and a Beta(5,15) prior.
k <- sum(d$MEDSCHL == 1)
freq <- prop.test(k, n, correct = FALSE)
exact <- binom.test(k, n, p = .25, alternative = "less")
ap <- 5 + k
bp <- 15 + n - k
p_summary <- data.frame(
  method = c("Frequentist (Wilson)", "Bayesian (Beta posterior)"),
  estimate = c(k / n, ap / (ap + bp)),
  lower = c(freq$conf.int[1], qbeta(.025, ap, bp)),
  upper = c(freq$conf.int[2], qbeta(.975, ap, bp))
)
print(p_summary)
print(exact)
print(pbeta(.25, ap, bp, lower.tail = FALSE))
savecsv("senic-proportion.csv", p_summary)

# Portfolio follow-up. Keep the prior mean at .25 and vary concentration.
# The middle row reproduces the original Beta(5, 15) analysis.
weight <- c(4, 20, 80)
a <- .25 * weight
b <- .75 * weight
prior_check <- data.frame(
  prior_a = a, prior_b = b,
  prior_weight = weight / (weight + n),
  posterior_mean = (a + k) / (weight + n),
  prob_over_quarter = pbeta(.25, a + k, b + n - k, lower.tail = FALSE)
)
weighted <- prior_check$prior_weight * .25 + (1 - prior_check$prior_weight) * k / n
stopifnot(max(abs(weighted - prior_check$posterior_mean)) < 1e-12,
          abs(prior_check$posterior_mean[2] - p_summary$estimate[2]) < 1e-12)
print(prior_check)
savecsv("senic-priors.csv", prior_check)
