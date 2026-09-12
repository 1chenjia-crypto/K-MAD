# PHASE 2-3 + 5: reproduce the revised TCGA-LIHC survival analysis from the frozen
# sample-level data. Historical/frozen files are read-only; all output goes to tables/.
suppressMessages(library(survival))
options(stringsAsFactors = FALSE)

C4  <- "${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c4"
OUT <- "${KMAD_PROJECT_ROOT}/bib-kmad/revision_figures/figure8_revision"
d <- read.delim(file.path(C4, "tcga_module_scores_with_clinical_enhanced.tsv"), check.names = FALSE)

MODS <- c("Cell_cycle_execution_module","checkpoint_brake_module","Chemokine_recruitment_module",
          "Stress_responsive_transcription_module","ECM_fibrosis_invasion_module",
          "Oncofetal_MET_module","GH_IGF_JAK_STAT_signaling_module","CYP_detoxification_module",
          "Amino_acid_metabolism_module","Lipoprotein_cholesterol_module",
          "Bile_acid_sterol_transport_module","Glycerolipid_module")

# cohort: primary tumour with valid OS, then complete case on the prespecified covariates
pt <- d[!is.na(d$OS_time) & !is.na(d$OS_status) & d$OS_time > 0, ]
pt <- pt[grepl("primary", tolower(pt$sample_type)) | pt$group == "primary_tumor_OS_cohort", ]
cc <- pt[!is.na(pt$age) & !is.na(pt$sex) & !is.na(pt$stage) & !is.na(pt$grade), ]
cc$sex   <- factor(cc$sex);  cc$stage <- factor(cc$stage);  cc$grade <- factor(cc$grade)
cat(sprintf("cohort: primary tumour n=%d events=%d | complete case n=%d events=%d\n",
            nrow(pt), sum(pt$OS_status), nrow(cc), sum(cc$OS_status)))
stopifnot(nrow(pt) == 365, sum(pt$OS_status) == 130, nrow(cc) == 339, sum(cc$OS_status) == 114)

cox <- data.frame(); phd <- data.frame(); cov <- data.frame()
for (m in MODS) {
  cc$z <- as.numeric(scale(cc[[m]]))                       # 1-SD within the analysis cohort
  fit <- coxph(Surv(OS_time, OS_status) ~ z + age + sex + stage + grade, data = cc)
  s <- summary(fit); ci <- s$conf.int["z", ]
  cox <- rbind(cox, data.frame(module = m, n = fit$n, events = fit$nevent,
    beta = unname(coef(fit)["z"]), HR_per_1SD = unname(ci["exp(coef)"]),
    CI_low = unname(ci["lower .95"]), CI_high = unname(ci["upper .95"]),
    p_raw = unname(s$coefficients["z", "Pr(>|z|)"])))
  z <- cox.zph(fit)
  phd <- rbind(phd, data.frame(module = m,
    module_PH_p = unname(z$table["z", "p"]), global_PH_p = unname(z$table["GLOBAL", "p"])))
  co <- as.data.frame(s$coefficients); co$term <- rownames(co); co$module <- m
  cov <- rbind(cov, co)
}
cox$p_BH <- p.adjust(cox$p_raw, method = "BH")             # BH across the 12 module tests
phd$flag_PH_violation <- phd$module_PH_p < 0.05
write.table(cox[, c("module","n","events","HR_per_1SD","CI_low","CI_high","p_raw","p_BH","beta")],
            file.path(OUT, "tables/figure8_multivariable_cox_all12.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(phd, file.path(OUT, "tables/figure8_ph_diagnostics.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(cov, file.path(OUT, "tables/figure8_clinical_covariate_coefficients.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- Kaplan-Meier, fixed median split of the SAME complete-case cohort -----------
cc$cc_z <- as.numeric(scale(cc$Cell_cycle_execution_module))
med <- median(cc$cc_z)
cc$grp <- factor(ifelse(cc$cc_z > med, "High", "Low"), levels = c("Low", "High"))
sf <- survfit(Surv(OS_time, OS_status) ~ grp, data = cc)
lr <- survdiff(Surv(OS_time, OS_status) ~ grp, data = cc)
lr_p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
km <- data.frame(time = sf$time, n.risk = sf$n.risk, n.event = sf$n.event,
                 n.censor = sf$n.censor, surv = sf$surv, lower = sf$lower, upper = sf$upper,
                 strata = rep(names(sf$strata), sf$strata))
km$strata <- sub("grp=", "", km$strata)
write.table(km, file.path(OUT, "tables/figure8_km_curve_points.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
grid <- seq(0, 3650, by = 365.25)
ar <- do.call(rbind, lapply(c("Low","High"), function(g) {
  s <- survfit(Surv(OS_time, OS_status) ~ 1, data = cc[cc$grp == g, ])
  data.frame(strata = g, time = grid,
             n.risk = summary(s, times = grid, extend = TRUE)$n.risk)
}))
write.table(ar, file.path(OUT, "tables/figure8_km_at_risk.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(cutoff = "fixed median of the analysis cohort", median_z = med,
                       n_low = sum(cc$grp == "Low"), n_high = sum(cc$grp == "High"),
                       events_low = sum(cc$OS_status[cc$grp == "Low"]),
                       events_high = sum(cc$OS_status[cc$grp == "High"]),
                       logrank_chisq = lr$chisq, logrank_p = lr_p, cohort_n = nrow(cc),
                       cohort_events = sum(cc$OS_status)),
            file.path(OUT, "tables/figure8_km_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("KM: Low n=%d High n=%d log-rank p=%.4g\n",
            sum(cc$grp == "Low"), sum(cc$grp == "High"), lr_p))

# ---- time-varying (log-time) and 3-year piecewise, Cell-cycle execution ---------
tv <- coxph(Surv(OS_time, OS_status) ~ cc_z + tt(cc_z) + age + sex + stage + grade, data = cc,
            tt = function(x, t, ...) x * log(t))
b <- coef(tv)[c("cc_z", "tt(cc_z)")]; V <- vcov(tv)[c("cc_z", "tt(cc_z)"), c("cc_z", "tt(cc_z)")]
tg <- seq(90, 2555, length.out = 120)
lg <- log(tg)
est <- b[1] + b[2] * lg
se <- sqrt(V[1, 1] + lg^2 * V[2, 2] + 2 * lg * V[1, 2])
tvv <- data.frame(analysis = "time_varying_cox_log_time", time_days = tg,
                  time_years = tg / 365.25, HR = exp(est),
                  CI_low = exp(est - 1.96 * se), CI_high = exp(est + 1.96 * se))
inter_p <- summary(tv)$coefficients["tt(cc_z)", "Pr(>|z|)"]

CUT <- 3 * 365.25
sp <- survSplit(Surv(OS_time, OS_status) ~ ., data = cc, cut = CUT, episode = "period")
sp$period_label <- factor(ifelse(sp$period == 1, "0-3y", ">3y"), levels = c("0-3y", ">3y"))
pw <- coxph(Surv(tstart, OS_time, OS_status) ~ cc_z:period_label + age + sex + stage + grade,
            data = sp)
# formal test that the late-period effect differs from the early period
pwi <- coxph(Surv(tstart, OS_time, OS_status) ~ cc_z * period_label + age + sex + stage + grade,
             data = sp)
ii <- grep("cc_z:period_label", rownames(summary(pwi)$coefficients), value = TRUE)[1]
ic <- summary(pwi)$conf.int[ii, ]; ip <- summary(pwi)$coefficients[ii, "Pr(>|z|)"]
sp_s <- summary(pw)$conf.int
pwv <- data.frame(analysis = "piecewise_cox_3year", period = sub(".*period_label", "", rownames(sp_s)),
                  HR = sp_s[, "exp(coef)"], CI_low = sp_s[, "lower .95"], CI_high = sp_s[, "upper .95"])
pwv <- pwv[grepl("0-3y|>3y", pwv$period), ]
pwv$p_raw <- summary(pw)$coefficients[rownames(pwv), "Pr(>|z|)"]
out <- rbind(
  data.frame(analysis = "time_varying_interaction_test", period = "log(time) interaction",
             HR = NA, CI_low = NA, CI_high = NA, p_raw = inter_p),
  pwv[, c("analysis","period","HR","CI_low","CI_high","p_raw")],
  data.frame(analysis = "piecewise_cox_3year", period = "interaction late vs early",
             HR = unname(ic["exp(coef)"]), CI_low = unname(ic["lower .95"]),
             CI_high = unname(ic["upper .95"]), p_raw = unname(ip)))
write.table(out, file.path(OUT, "tables/figure8_cellcycle_timevarying.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(tvv, file.path(OUT, "tables/figure8_cellcycle_HRt_curve.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("time-varying: log(time) interaction p=%.4g | piecewise cut=%.2f days\n", inter_p, CUT))
print(out)
