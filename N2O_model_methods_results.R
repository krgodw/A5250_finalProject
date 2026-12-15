# =============================================================================
# Cumulative N2O response to N source and rate (2025-2026)
# Reproduces every model comparison in the Methods and every value in the
# Results of "Methods: N2O Response to N Source and Rate".
#
# Final model: exponential on the log scale
#   log(y) = year intercept + (year x source) slope * N + block + whole plot + e
# Tools from nlraa (femiguez): IC_tab, R2M, simulate_lme, IA_tab
# emmeans: slope comparisons among N sources by Fisher's LSD (no adjustment)
# =============================================================================

library(readr)
library(dplyr)
library(ggplot2)
library(nlme)
library(nlraa)
library(emmeans)

# ---- 0. Data -----------------------------------------------------------------
n2o_file <- "C:/Users/godwin/Documents/1_csm/project/tables/n2o_cumulative_2526.csv"
out_dir  <- dirname(n2o_file)

n2o <- read_csv(n2o_file, show_col_types = FALSE) %>%
  mutate(fert    = factor(fert, levels = c("URE", "ESN", "SNH3", "FNH3")),
         year    = factor(crop_year),
         block   = factor(paste(crop_year, plot %/% 100, sep = "-")),        #block within year
         wp      = factor(paste(crop_year, fert, plot %/% 100, sep = "-")),  #whole plot
         trt     = factor(paste(crop_year, fert, sep = "_"),
                          levels = c("2025_URE", "2025_ESN", "2025_SNH3",
                                     "2026_URE", "2026_ESN", "2026_SNH3", "2026_FNH3")),
         rate100 = rate_kg_ha / 100,                                         #N in 100 kg N/ha
         y       = n2o_total_g_ha) %>%
  as.data.frame()

# Jacobian of the log transform: adds to a log-scale AIC to put it on the raw scale
J <- 2 * sum(log(n2o$y))

# =============================================================================
# METHODS
# =============================================================================

# ---- M1. Error scale: SD vs mean ---------------------------------------------
mv <- n2o %>% group_by(trt, rate_kg_ha) %>%
  summarise(m = mean(y), s = sd(y), .groups = "drop")
mv_slope <- coef(lm(log(s) ~ log(m), data = mv))[2]
cat("\nM1. Slope of log(SD) on log(mean), 35 cells:", round(mv_slope, 2), "\n")

# ---- M2. Response function and error scale (Table: function comparison) ------
# all five: year intercept, year x source slope, block / whole-plot random intercepts
f_lin   <- lme(y ~ year + trt:rate100, random = ~ 1 | block / wp, data = n2o, method = "ML")
f_linVP <- update(f_lin, weights = varPower())
f_log   <- lme(log(y) ~ year + trt:rate100, random = ~ 1 | block / wp, data = n2o, method = "ML")
f_exp   <- nlme(y ~ SSexpf(rate100, a, c),
                fixed  = list(a ~ year, c ~ trt - 1),
                random = a ~ 1 | block / wp,
                start  = c(exp(fixef(f_log)[1]), fixef(f_log)[2], fixef(f_log)[3:9]),
                data = n2o, method = "ML")
f_expVP <- update(f_exp, weights = varPower())

# IC_tab needs models on the same response, so the raw-scale ones go through IC_tab
# and the log-scale model is added with the Jacobian correction
fn_tab <- data.frame(
  model = c("Exponential, log scale (multiplicative error)",
            "Linear, raw scale + variance power", "Exponential, raw scale + variance power",
            "Linear, raw scale", "Exponential, raw scale"),
  parameters = sapply(list(f_log, f_linVP, f_expVP, f_lin, f_exp), function(m) attr(logLik(m), "df")),
  AIC = c(AIC(f_log) + J, AIC(f_linVP), AIC(f_expVP), AIC(f_lin), AIC(f_exp)))
fn_tab$dAIC <- fn_tab$AIC - min(fn_tab$AIC)
cat("\nM2. Response function and error scale\n"); print(fn_tab, digits = 5)
print(IC_tab(f_lin, f_linVP, f_exp, f_expVP))   #raw-scale models among themselves

# ---- M3. Model development (Table: stepwise) ---------------------------------
s1 <- gls(log(y) ~ year + year:rate100, data = n2o, method = "ML")          #exponential, by year
s2 <- gls(log(y) ~ year + trt:rate100,  data = n2o, method = "ML")          #+ source on slope
s3 <- lme(log(y) ~ year + trt:rate100, random = ~ 1 | block,      data = n2o, method = "ML")
s4 <- lme(log(y) ~ year + trt:rate100, random = ~ 1 | block / wp, data = n2o, method = "ML")

step_tab <- anova(s1, s2, s3, s4)          #likelihood-ratio test of each step vs the one before
step_tab <- data.frame(step      = 1:4,
                       component = c("Exponential on log scale; year intercept and slope",
                                     "N source effect on the slope, within year",
                                     "Block within year, random intercept",
                                     "Whole plot within block, random intercept"),
                       AIC   = round(step_tab$AIC + J, 1),
                       chisq = round(step_tab$L.Ratio, 2),
                       df    = c(NA, diff(step_tab$df)),
                       P     = signif(step_tab$`p-value`, 3))
cat("\nM3. Model development\n"); print(step_tab)
cat("\nBlock and whole-plot variances (estimated near zero):\n"); print(VarCorr(s4))

# lack of fit: exponential vs cell means (N rate as a factor)
s_cell <- update(s4, fixed = log(y) ~ trt:factor(rate_kg_ha) - 1)
cat("\nM3. Lack of fit vs cell means\n"); print(anova(s4, s_cell))

# ---- M4. Terms tested and not retained ---------------------------------------
# quadratic for every year x source (predicts falling emission for 2026 SNH3)
t_quad <- update(s4, fixed = log(y) ~ year + trt:rate100 + trt:I(rate100^2))
# quadratic for the other six combinations only
n2o$quad6 <- ifelse(n2o$trt == "2026_SNH3", 0, n2o$rate100^2)
n2o$trt6  <- factor(ifelse(n2o$trt == "2026_SNH3", "2026_URE", as.character(n2o$trt)))  #placeholder level; quad6 = 0 there
t_quad6 <- update(s4, fixed = log(y) ~ year + trt:rate100 + trt6:quad6, data = n2o)
t_var   <- update(s4, weights = varIdent(form = ~ 1 | year))               #variance by year
t_int   <- update(s4, fixed = log(y) ~ trt + trt:rate100)                  #source on intercept
t_rslp  <- update(s4, random = list(block = ~ 1, wp = pdDiag(~ rate100)))  #random slope

lrt <- function(m0, m1, term) {
  a <- anova(m0, m1)
  data.frame(term = term, chisq = round(a$L.Ratio[2], 2), df = diff(a$df), P = signif(a$`p-value`[2], 3))
}
drop_tab <- rbind(lrt(s4, t_quad,  "Quadratic in N, every year x source"),
                  lrt(s4, t_quad6, "Quadratic in N, all but 2026 SNH3"),
                  lrt(s4, t_var,   "Separate residual variance by year"),
                  lrt(s4, t_int,   "N source effect on the intercept"),
                  lrt(s4, t_rslp,  "Whole-plot random effect on the slope"))
cat("\nM4. Terms tested and not retained\n"); print(drop_tab)

t_yr <- lme(log(y) ~ trt:rate100, random = ~ 1 | year / block / wp, data = n2o, method = "ML")
cat("\nYear as a random effect: variance\n"); print(VarCorr(t_yr)[2, "Variance"])

# =============================================================================
# RESULTS
# =============================================================================

# ---- R1. Likelihood-ratio test of N source -----------------------------------
s4_none <- update(s4, fixed = log(y) ~ year + year:rate100)    #one slope per year
cat("\nR1. N source effect on the slope\n"); print(lrt(s4_none, s4, "Slope"))

# ---- R2. Final model by REML, R2 ---------------------------------------------
fin <- update(s4, method = "REML")
cat("\nR2. Final model\n"); print(summary(fin)$tTable, digits = 3)
print(R2M(fin))

# ---- R3. Fold change per 100 kg N, contrasts with URE ------------------------
emt <- emtrends(fin, ~ trt | year, var = "rate100")
fold_tab <- as.data.frame(emt) %>%
  transmute(year, trt, fold = exp(rate100.trend), lower = exp(lower.CL), upper = exp(upper.CL))
slope_ct <- as.data.frame(contrast(emt, "trt.vs.ctrl", ref = 1, adjust = "none"))   #vs URE within year, unadjusted (LSD)
cat("\nR3. Fold change per 100 kg N/ha\n"); print(fold_tab, digits = 3)
print(slope_ct[, c("contrast", "year", "estimate", "SE", "p.value")], digits = 3)

# ---- R4. Ratio to URE at set rates -------------------------------------------
# ratio = exp(slope difference x N); its P is the slope contrast above
rates <- c(140, 196, 252, 336)
ratio_tab <- slope_ct %>% select(contrast, year, estimate, p.value)
for (r in rates) ratio_tab[[paste0("N", r)]] <- round(exp(ratio_tab$estimate * r / 100), 2)
cat("\nR4. Ratio of predicted emission to URE\n"); print(ratio_tab, digits = 3)

# ---- R5. Sensitivity: plot 410 and FNH3 --------------------------------------
d410 <- subset(n2o, !(crop_year == 2025 & plot == 410))
cat("\nR5. Without plot 410\n")
print(lrt(update(s4_none, data = d410), update(s4, data = d410), "Slope, no plot 410"))
fold_410 <- exp(as.data.frame(emtrends(update(fin, data = d410), ~ trt | year, var = "rate100"))$rate100.trend)
fin_noF  <- update(fin, data = droplevels(subset(n2o, fert != "FNH3")))
fold_noF <- exp(as.data.frame(emtrends(fin_noF, ~ trt | year, var = "rate100"))$rate100.trend)
print(data.frame(fold_tab[, 1:2], fold = round(fold_tab$fold, 2), no_plot410 = round(fold_410, 2), no_FNH3 = round(c(fold_noF, NA), 2)))

# ---- R6. Residual diagnostics --------------------------------------------------
r_std <- resid(fin, type = "normalized")
cat("\nR6. Standardized residuals beyond 2:", sum(abs(r_std) > 2), " beyond 3:", sum(abs(r_std) > 3), "\n")
print(n2o[abs(r_std) > 2, c("crop_year", "fert", "rate_kg_ha", "plot", "y")])
plot(fin, resid(., type = "n") ~ fitted(.) | trt, abline = 0)
qqnorm(fin, ~ resid(., type = "n"))

# ---- R7. Pairwise N source comparisons of the slope, Fisher's protected LSD ---
# all pairs within year, unadjusted t-tests on the log-scale slope = LSD.
# Interpret only because the R1 likelihood-ratio test of N source is significant.
# exp(estimate) = ratio of fold change per 100 kg N/ha between the two sources
lsd_ct <- as.data.frame(pairs(emt, adjust = "none")) %>%
  mutate(ratio_per100N = exp(estimate))
lsd_tab <- as.data.frame(multcomp::cld(emt, adjust = "none", Letters = letters)) %>%
  transmute(year, trt, fold = exp(rate100.trend), lower = exp(lower.CL),
            upper = exp(upper.CL), group = trimws(.group)) %>% arrange(year, trt)
cat("\nR7. LSD comparisons of the slope among N sources, within year (alpha = 0.05)\n")
print(lsd_ct[, c("contrast", "year", "estimate", "SE", "t.ratio", "p.value", "ratio_per100N")], digits = 3)
print(lsd_tab, digits = 3)

# save tables
write_csv(fn_tab,    file.path(out_dir, "M2_function_comparison.csv"))
write_csv(step_tab,  file.path(out_dir, "M3_model_development.csv"))
write_csv(drop_tab,  file.path(out_dir, "M4_terms_not_retained.csv"))
write_csv(fold_tab,  file.path(out_dir, "R3_fold_change.csv"))
write_csv(ratio_tab, file.path(out_dir, "R4_ratio_to_URE.csv"))
write_csv(lsd_ct,    file.path(out_dir, "R7_slope_LSD_pairs.csv"))
write_csv(lsd_tab,   file.path(out_dir, "R7_slope_LSD_letters.csv"))

# =============================================================================
# FIGURES
# =============================================================================

# ---- F1. Observed vs simulated -----------------------------------------------
# simulate_lme (psim = 2): new data from the fitted model, including residual
# error, 1000 times; back-transformed and summarized per plot
set.seed(101)
sims <- exp(simulate_lme(fin, nsim = 1000, psim = 2))
n2o$sim_med <- apply(sims, 1, median)
n2o$sim_lwr <- apply(sims, 1, quantile, probs = 0.05)
n2o$sim_upr <- apply(sims, 1, quantile, probs = 0.95)

ia <- IA_tab(obs = log(n2o$y), sim = log(n2o$sim_med))   #agreement on the log scale
print(ia)

p_ovs <- ggplot(n2o, aes(x = sim_med, y = y, color = fert)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_errorbarh(aes(xmin = sim_lwr, xmax = sim_upr), alpha = 0.3, height = 0) +
  geom_point() +
  scale_x_log10(labels = scales::label_comma()) + scale_y_log10(labels = scales::label_comma()) +
  facet_wrap(~ year) +
  labs(x = expression(Simulated~N[2]*O~(g~N[2]*O*"-"*N~ha^{-1})),
       y = expression(Observed~N[2]*O~(g~N[2]*O*"-"*N~ha^{-1})),
       color = "Source") +
  theme_bw()
p_ovs
ggsave(file.path(out_dir, "n2o_observed_vs_simulated.png"), p_ovs, width = 8, height = 4, dpi = 300)

# ---- F2. Fitted curves with IPCC 1% EF ---------------------------------------
pred <- expand.grid(rate100 = seq(0, 3.36, length.out = 100), trt = levels(n2o$trt)) %>%
  mutate(trt  = factor(trt, levels = levels(n2o$trt)),
         year = factor(sub("_.*", "", trt)),
         fert = factor(sub(".*_", "", trt), levels = levels(n2o$fert)),
         rate_kg_ha = rate100 * 100)
pred$fit <- exp(predict(fin, newdata = pred, level = 0))      #back-transformed = median

ef_line <- data.frame(rate_kg_ha = c(0, 336), ef_fit = c(0, 336) * 0.01 * 1000)   #1% of N applied

p_fit <- ggplot(n2o, aes(rate_kg_ha, y, color = fert)) +
  geom_point() +
  geom_line(data = pred, aes(y = fit), linewidth = 1) +
  geom_line(data = ef_line, aes(x = rate_kg_ha, y = ef_fit, linetype = "IPCC EF1 (1%)"),
            inherit.aes = FALSE, color = "black") +
  scale_linetype_manual(values = c("IPCC EF1 (1%)" = "dashed"), name = NULL) +
  facet_wrap(~ year) +
  labs(x = "N rate (kg N/ha)",
       y = expression(Cumulative~N[2]*O~(g~N[2]*O*"-"*N~ha^{-1})),
       color = "Source") +
  theme_bw()
p_fit
ggsave(file.path(out_dir, "n2o_final_fit.png"), p_fit, width = 8, height = 4, dpi = 300)