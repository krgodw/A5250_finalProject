## Yield response to N source and rate (6 site-years, 2025-2026)
## Prints every comparison in the Methods and every value in the Results of
## "Methods: Yield Response to N Source and Rate". nlraa tools (femiguez):
## SSquadp3xs, SSlinp, SSexpfp, IC_tab, R2M, predict_nlme, simulate_nlme, IA_tab;
## emmeans for LSD comparisons of curve parameters
library(readr); library(dplyr); library(ggplot2); library(nlme); library(nlraa); library(emmeans)

## ---- 0. Data -----------------------------------------------------------------
yield_file <- "C:/Users/godwin/Documents/data/yield_master_2526.csv"
out_dir    <- dirname(yield_file)

yield <- as.data.frame(read_csv(yield_file, show_col_types = FALSE)) %>%
  mutate(rate_kg_ha = round(rate_kg_ha),
         fert = factor(fert, levels = c("URE", "ESN", "SNH3", "FNH3")),
         siteyear = factor(siteyear), location = factor(location),
         blk = factor(paste(siteyear, plot %/% 100, sep = "-")),        ## block within site-year
         wp  = factor(paste(siteyear, fert, plot %/% 100, sep = "-")),  ## whole plot within block
         trt = factor(paste(siteyear, fert, sep = "_"))) %>%            ## site-year x N source
  arrange(siteyear, blk, wp, rate_kg_ha)        ## nlme's group order, so fitted() matches rows
print(table(yield$siteyear, yield$fert))        ## 510 plots, 17 combinations

## likelihood-ratio test, one row
lrt <- function(m0, m1) {
  a <- anova(m0, m1)
  c(chisq = round(a$L.Ratio[2], 1), df = diff(a$df), P = signif(a$`p-value`[2], 2))
}

## ======================= METHODS ==============================================
## ---- M1. Separate fits for each combination (NWRF ESN excluded) -------------
ys <- droplevels(subset(yield, !trt %in% c("NWRF2025_ESN", "NWRF2026_ESN")))
fn <- list(qp = yield_Mg_ha_dry ~ SSquadp3xs(rate_kg_ha, a, b, xs),
           lp = yield_Mg_ha_dry ~ SSlinp(rate_kg_ha, a, b, xs),
           ep = yield_Mg_ha_dry ~ SSexpfp(rate_kg_ha, a, c, xs),
           as = yield_Mg_ha_dry ~ SSasymp(rate_kg_ha, Asym, R0, lrc))

## self-start; if it fails, bound xs at 336. LP and QP are restarted from join
## points of 60-260 kg N/ha and the lowest RSS kept (local optima in xs)
fit_one <- function(form, d, restart = FALSE) {
  best <- tryCatch(nls(form, data = d), error = function(e)
    tryCatch(nls(form, data = d, start = getInitial(form, data = d), algorithm = "port",
                 upper = c(Inf, Inf, 336)), error = function(e) NULL))
  if (restart) for (x0 in seq(60, 260, 20)) {
    f <- tryCatch(nls(form, data = d, start = c(a = mean(d$yield_Mg_ha_dry[d$rate_kg_ha == 0]),
                                                b = 0.05, xs = x0)), error = function(e) NULL)
    if (!is.null(f) && (is.null(best) || deviance(f) < deviance(best))) best <- f
  }
  best
}
sep <- lapply(names(fn), function(m)
  lapply(split(ys, ys$trt), fit_one, form = fn[[m]], restart = m %in% c("qp", "lp")))
names(sep) <- names(fn)

## lack of fit vs cell means; one gnls AIC per function (common residual variance)
lof <- sapply(sep, function(f) mapply(function(m, d)
  anova(m, lm(yield_Mg_ha_dry ~ factor(rate_kg_ha), data = d))$`Pr(>F)`[2], f, split(ys, ys$trt)))
st <- lapply(sep, function(f) as.vector(t(sapply(f, coef))))
g.qp <- gnls(fn$qp, data = ys, params = a + b + xs ~ trt - 1, start = st$qp)
g.lp <- gnls(fn$lp, data = ys, params = a + b + xs ~ trt - 1, start = st$lp)
g.ep <- gnls(fn$ep, data = ys, params = a + c + xs ~ trt - 1, start = st$ep)
g.as <- gnls(fn$as, data = ys, params = Asym + R0 + lrc ~ trt - 1, start = st$as)
cat("\nM1. Separate fits\n"); print(IC_tab(g.qp, g.as, g.lp, g.ep))
cat("Combinations without lack of fit (P > 0.05), of 15:\n"); print(colSums(lof > 0.05))

## ---- M2. Mixed models, site-year random effects on every parameter ----------
L.qp <- nlsList(yield_Mg_ha_dry ~ SSquadp3xs(rate_kg_ha, a, b, xs) | siteyear, data = yield)
L.lp <- nlsList(yield_Mg_ha_dry ~ SSlinp(rate_kg_ha, a, b, xs) | siteyear, data = yield)
L.ep <- nlsList(yield_Mg_ha_dry ~ SSexpfp(rate_kg_ha, a, c, xs) | siteyear, data = yield)
L.as <- nlsList(yield_Mg_ha_dry ~ SSasymp(rate_kg_ha, Asym, R0, lrc) | siteyear, data = yield)
m.qp <- nlme(L.qp, random = pdDiag(a + b + xs ~ 1))
m.lp <- nlme(L.lp, random = pdDiag(a + b + xs ~ 1))
m.ep <- nlme(L.ep, random = pdDiag(a + c + xs ~ 1))
m.as <- nlme(L.as, random = pdDiag(Asym + R0 + lrc ~ 1))
cat("\nM2. Mixed models\n"); print(IC_tab(m.qp, m.lp, m.ep, m.as))

## ---- M3. Failed fits for each of the 85 whole plots (not used) --------------
cat("\nM3. Failed whole-plot fits\n")
print(sapply(fn, function(f) sum(sapply(split(yield, yield$wp), function(d)
  is.null(tryCatch(nls(f, data = d), error = function(e) NULL))))))

## ---- M4. Model development --------------------------------------------------
fit1 <- m.qp                                                          ## 1. site-year
fe   <- fixef(fit1)
fit2 <- update(fit1, fixed = list(a ~ 1, b + xs ~ fert),              ## 2. N source on b, xs
               start = c(fe[1], fe[2], 0, 0, 0, fe[3], 0, 0, 0))
fit3 <- update(fit2, random = list(siteyear = pdDiag(a + b + xs ~ 1), blk = pdDiag(a ~ 1)),
               groups = ~ siteyear/blk)                               ## 3. block
fit4 <- update(fit3, random = list(siteyear = pdDiag(a + b + xs ~ 1), blk = pdDiag(a ~ 1),
                                   wp = pdDiag(a ~ 1)), groups = ~ siteyear/blk/wp)  ## 4. whole plot
fit5 <- update(fit4, weights = varIdent(form = ~ 1 | siteyear))       ## 5. variance by site-year
fe5  <- fixef(fit5)
src  <- grep("fert", names(fe5), value = TRUE)
cat("\nM4. Model development\n")
print(cbind(AIC = sapply(list(fit1, fit2, fit3, fit4, fit5), AIC),
            rbind(NA, lrt(fit1, fit2), lrt(fit2, fit3), lrt(fit3, fit4), lrt(fit4, fit5))))

## ---- M5. Whole plot retained; terms tested and not retained -----------------
fit5_nowp <- update(fit3, weights = varIdent(form = ~ 1 | siteyear))
cat("\nM5. Change in N source estimates and SEs without whole plot\n")
print(cbind(d_est = fixef(fit5_nowp)[src] - fe5[src],
            d_SE  = sqrt(diag(vcov(fit5_nowp)))[src] - sqrt(diag(vcov(fit5)))[src]), digits = 2)

re5 <- list(siteyear = pdDiag(a + b + xs ~ 1), blk = pdDiag(a ~ 1), wp = pdDiag(a ~ 1))
fit5a <- update(fit5, fixed = list(a + b + xs ~ fert), start = c(fe5[1], 0, 0, 0, fe5[-1]))
fit5l <- update(fit5, random = c(list(location = pdDiag(a + b + xs ~ 1)), re5),
                groups = ~ location/siteyear/blk/wp, start = fe5)
fit5c <- update(fit5, random = list(siteyear = pdSymm(a + b + xs ~ 1), blk = pdDiag(a ~ 1),
                                    wp = pdDiag(a ~ 1)), start = fe5,
                control = nlmeControl(maxIter = 100, msMaxIter = 300, pnlsMaxIter = 20))
fit5w <- update(fit5, random = list(siteyear = pdDiag(a + b + xs ~ 1), blk = pdDiag(a ~ 1),
                                    wp = pdDiag(a + b ~ 1)), start = fe5)
cat("\nM5. Terms not retained: N source on a, location, correlated site-year\n")
print(rbind(a_source = lrt(fit5, fit5a), location = lrt(fit5, fit5l), correlated = lrt(fit5, fit5c)))
print(VarCorr(fit5w)[c("a", "b.(Intercept)"), ])     ## whole-plot variance on b ~ 0
print(round(cbind(final = fe5, correlated = fixef(fit5c)), 4))

## ---- M6. Full structure: quadratic-plateau vs Mitscherlich ------------------
fa  <- fixef(m.as)
as5 <- update(m.as, fixed = list(R0 ~ 1, Asym + lrc ~ fert),
              start = c(fa["R0"], fa["Asym"], 0, 0, 0, fa["lrc"], 0, 0, 0),
              random = list(siteyear = pdDiag(Asym + R0 + lrc ~ 1),
                            blk = pdDiag(R0 + Asym ~ 1), wp = pdDiag(R0 + Asym ~ 1)),
              groups = ~ siteyear/blk/wp, weights = varIdent(form = ~ 1 | siteyear))
cat("\nM6. Full structure\n"); print(IC_tab(fit5, as5))

## ======================= RESULTS ==============================================
## ---- R1. N source tests (likelihood ratio) and contrasts with URE -----------
fit5.b  <- update(fit5, fixed = list(a + b ~ 1, xs ~ fert), start = fe5[-(3:5)])
fit5.xs <- update(fit5, fixed = list(a ~ 1, b ~ fert, xs ~ 1), start = fe5[-(7:9)])
fit5.0  <- update(fit5, fixed = list(a + b + xs ~ 1), start = fe5[c(1, 2, 6)])
cat("\nR1. N source tests\n")
print(rbind(b_and_xs = lrt(fit5.0, fit5), b = lrt(fit5.b, fit5), xs = lrt(fit5.xs, fit5)))
print(summary(fit5)$tTable, digits = 3)               ## Wald tests shown, not used
print(R2M(fit5))

## ---- R2. Without FNH3 (AEA 2026 only) ---------------------------------------
fit5_noF <- update(fit5, data = droplevels(subset(yield, fert != "FNH3")), start = fe5[c(1:4, 6:8)])
k <- c("b.fertESN", "b.fertSNH3", "xs.fertESN", "xs.fertSNH3")
cat("\nR2. ESN and SNH3 contrasts without FNH3\n")
print(round(cbind(all = fe5[k], no_FNH3 = fixef(fit5_noF)[k], diff = fixef(fit5_noF)[k] - fe5[k]), 4))

## ---- R3. Mitscherlich sensitivity -------------------------------------------
fe.as <- fixef(as5)
as5.A <- update(as5, fixed = list(R0 + Asym ~ 1, lrc ~ fert), start = fe.as[-(3:5)])
as5.l <- update(as5, fixed = list(R0 ~ 1, Asym ~ fert, lrc ~ 1), start = fe.as[-(7:9)])
as5.0 <- update(as5, fixed = list(R0 + Asym + lrc ~ 1), start = fe.as[c(1, 2, 6)])
cat("\nR3. Mitscherlich N source tests\n")
print(rbind(Asym_and_lrc = lrt(as5.0, as5), Asym = lrt(as5.A, as5), lrc = lrt(as5.l, as5)))
print(summary(as5)$tTable[c("Asym.fertSNH3", "lrc.fertSNH3"), ], digits = 3)   ## descriptive

## ---- R4. Residual diagnostics -----------------------------------------------
yield$r_std <- resid(fit5, type = "normalized")
cat("\nR4. Standardized residuals beyond +/-3\n")
print(subset(yield, abs(r_std) > 3, c(siteyear, plot, fert, rate_kg_ha, yield_Mg_ha_dry, r_std)))
plot(fit5, resid(., type = "n") ~ fitted(.), abline = 0)
plot(fit5, siteyear ~ resid(., type = "n"), abline = 0)

## ---- R5. Join point and plateau for each combination ------------------------
## fixed effects + predicted site-year random effects
re  <- ranef(fit5, level = 1)
par <- function(p, f) fe5[paste0(p, ".(Intercept)")] + ifelse(f == "URE", 0, fe5[paste0(p, ".fert", f)])
cmb <- yield %>% distinct(siteyear, fert) %>% arrange(siteyear, fert) %>%
  mutate(a  = fe5["a"] + re[as.character(siteyear), "a"],
         b  = sapply(as.character(fert), par, p = "b")  + re[as.character(siteyear), "b.(Intercept)"],
         xs = sapply(as.character(fert), par, p = "xs") + re[as.character(siteyear), "xs.(Intercept)"],
         plateau = a + 0.5 * b * xs,
         join_point = ifelse(xs > 336, "no plateau within 0-336", round(xs)))
cat("\nR5. Join point and plateau yield\n"); print(cmb, digits = 4)
write_csv(cmb, file.path(out_dir, "R5_joinpoint_plateau.csv"))

## ---- R6. Pairwise N source comparisons, Fisher's protected LSD --------------
## emmeans on each nlme parameter (param =), unadjusted pairwise t-tests = LSD.
## Interpret a parameter's pairs only if its R1 likelihood-ratio test is significant.
## a is common to all sources (zero-N plots get no source), so only b and xs.
lsd <- function(p) {
  em <- emmeans(fit5, ~ fert, param = p)
  cat("\n", p, "\n"); print(pairs(em, adjust = "none"), digits = 3)
  as.data.frame(multcomp::cld(em, adjust = "none", Letters = letters)) %>%
    mutate(param = p, .group = trimws(.group))
}
cat("\nR6. LSD comparisons among N sources (alpha = 0.05)\n")
lsd_tab <- bind_rows(lsd("b"), lsd("xs")) %>%
  select(param, fert, emmean, SE, lower.CL, upper.CL, .group) %>% arrange(param, fert)
print(lsd_tab, digits = 3)
write_csv(lsd_tab, file.path(out_dir, "R6_source_LSD.csv"))

## ======================= FIGURES ==============================================
## ---- F1. Observed vs simulated, by N source ---------------------------------
## site-year level: each environment's curve for that source, without block and
## whole-plot effects. psim = 1 draws the fixed effects (nlraa allows residual
## error only at the deepest level), so bars show uncertainty in the curve.
set.seed(101)
sims <- simulate_nlme(fit5, nsim = 1000, psim = 1, level = 1)
yield <- yield %>% mutate(sim = apply(sims, 1, median),
                          lwr = apply(sims, 1, quantile, 0.05), upr = apply(sims, 1, quantile, 0.95))
cat("\nF1. Observed vs simulated agreement\n")
for (f in levels(yield$fert)) {
  cat(f, "\n"); d <- subset(yield, fert == f); print(IA_tab(obs = d$yield_Mg_ha_dry, sim = d$sim))
}
p_ovs <- ggplot(yield, aes(sim, yield_Mg_ha_dry)) +
  geom_abline(linetype = "dashed") +
  geom_errorbarh(aes(xmin = lwr, xmax = upr), alpha = 0.2, height = 0) +
  geom_point(alpha = 0.6) +
  facet_wrap(~ fert, nrow = 1) + coord_equal() +
  labs(x = expression(Simulated~yield~(Mg~ha^{-1})), y = expression(Observed~yield~(Mg~ha^{-1}))) +
  theme_bw()
p_ovs
ggsave(file.path(out_dir, "yield_observed_vs_simulated.png"), p_ovs, width = 10, height = 3.6, dpi = 300)

## ---- F2. Average response by N source, 95% band -----------------------------
## predict_nlme: fixed effects only (level 0), band from 1000 draws of the fixed effects
pop <- expand.grid(rate_kg_ha = 0:336, fert = levels(yield$fert)) %>%
  mutate(fert = factor(fert, levels = levels(yield$fert)))
pop <- cbind(pop, predict_nlme(fit5, interval = "confidence", newdata = pop))
p_pop <- ggplot(pop, aes(rate_kg_ha, Estimate, color = fert, fill = fert)) +
  geom_ribbon(aes(ymin = Q2.5, ymax = Q97.5), alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  labs(x = expression(N~rate~(kg~N~ha^{-1})), y = expression(Yield~(Mg~ha^{-1})),
       color = "Source", fill = "Source") +
  theme_bw()
p_pop
ggsave(file.path(out_dir, "yield_average_response.png"), p_pop, width = 6, height = 4, dpi = 300)

## ---- F3. Curve for each site-year x N source (17 panels) --------------------
sy <- merge(cmb, data.frame(N = 0:336)) %>%
  mutate(fit = ifelse(N < xs, a + b * N - b / (2 * xs) * N^2, plateau))   ## quadratic-plateau
p_sy <- ggplot(yield, aes(rate_kg_ha, yield_Mg_ha_dry)) +
  geom_point(alpha = 0.5) +
  geom_line(data = sy, aes(N, fit), linewidth = 1, color = "steelblue") +
  geom_vline(data = subset(cmb, xs <= 336), aes(xintercept = xs), linetype = "dashed") +
  facet_wrap(~ siteyear + fert, ncol = 4, labeller = label_wrap_gen(multi_line = FALSE)) +
  labs(x = expression(N~rate~(kg~N~ha^{-1})), y = expression(Yield~(Mg~ha^{-1}))) +
  theme_bw()
p_sy
ggsave(file.path(out_dir, "yield_siteyear_source_curves.png"), p_sy, width = 10, height = 9, dpi = 300)