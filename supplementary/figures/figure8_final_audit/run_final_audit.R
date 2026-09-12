suppressMessages(library(survival)); options(stringsAsFactors=FALSE)
C4 <- "${KMAD_PROJECT_ROOT}/bib-kmad/benchmark/revision_c4"
OUT <- "${KMAD_PROJECT_ROOT}/bib-kmad/revision_figures/figure8_final_audit"
d <- read.delim(file.path(C4,"tcga_module_scores_with_clinical_enhanced.tsv"), check.names=FALSE)
MODS <- c("Cell_cycle_execution_module","checkpoint_brake_module","Chemokine_recruitment_module",
 "Stress_responsive_transcription_module","ECM_fibrosis_invasion_module","Oncofetal_MET_module",
 "GH_IGF_JAK_STAT_signaling_module","CYP_detoxification_module","Amino_acid_metabolism_module",
 "Lipoprotein_cholesterol_module","Bile_acid_sterol_transport_module","Glycerolipid_module")
pt <- d[!is.na(d$OS_time)&!is.na(d$OS_status)&d$OS_time>0,]
pt <- pt[grepl("primary",tolower(pt$sample_type))|pt$group=="primary_tumor_OS_cohort",]
cc <- pt[!is.na(pt$age)&!is.na(pt$sex)&!is.na(pt$stage)&!is.na(pt$grade),]
cc$sex<-factor(cc$sex); cc$stage<-factor(cc$stage); cc$grade<-factor(cc$grade)
cat(sprintf("Q2.1 cohort n=%d events=%d unique=%d\n",nrow(cc),sum(cc$OS_status),length(unique(cc$patient_id))))
cat(sprintf("Q2.4 event coding: OS_status values=%s ; deceased rows=%d\n",
    paste(sort(unique(cc$OS_status)),collapse="/"), sum(toupper(cc$vital_status)=="DECEASED")))
cat(sprintf("Q2.5 OS_time unit=days range %.0f-%.0f\n", min(cc$OS_time), max(cc$OS_time)))

## ---------------- Q3: same-339 univariate + adjusted ----------------
uni<-data.frame(); adj<-data.frame()
for(m in MODS){
  cc$z <- as.numeric(scale(cc[[m]]))
  f1 <- coxph(Surv(OS_time,OS_status)~z, data=cc); s1<-summary(f1); c1<-s1$conf.int["z",]
  uni <- rbind(uni,data.frame(module=m,n=f1$n,events=f1$nevent,HR=unname(c1["exp(coef)"]),
     CI_low=unname(c1["lower .95"]),CI_high=unname(c1["upper .95"]),
     p=unname(s1$coefficients["z","Pr(>|z|)"]),beta=unname(coef(f1)["z"])))
  f2 <- coxph(Surv(OS_time,OS_status)~z+age+sex+stage+grade,data=cc); s2<-summary(f2); c2<-s2$conf.int["z",]
  adj <- rbind(adj,data.frame(module=m,HR=unname(c2["exp(coef)"]),CI_low=unname(c2["lower .95"]),
     CI_high=unname(c2["upper .95"]),p=unname(s2$coefficients["z","Pr(>|z|)"]),beta=unname(coef(f2)["z"])))
}
uni$BH <- p.adjust(uni$p,"BH"); adj$BH <- p.adjust(adj$p,"BH")
write.table(uni[,c("module","n","events","HR","CI_low","CI_high","p","BH","beta")],
  file.path(OUT,"figure8_samecohort_univariate.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cmp <- data.frame(module=uni$module,univ_HR=uni$HR,univ_CI_low=uni$CI_low,univ_CI_high=uni$CI_high,
  univ_p=uni$p,univ_BH=uni$BH,adjusted_HR=adj$HR,adjusted_CI_low=adj$CI_low,
  adjusted_CI_high=adj$CI_high,adjusted_p=adj$p,adjusted_BH=adj$BH,
  delta_logHR=adj$beta-uni$beta)
cmp$pct_change_logHR <- 100*(adj$beta-uni$beta)/abs(uni$beta)
# Descriptive labels. Stated rule: |change in log HR| < 10% of the univariate log HR =
# "little change"; otherwise attenuated/strengthened by |log HR|. A sign flip is only
# called a direction change when at least one estimate is not near-null, where near-null
# is defined as |log HR| < 0.1 with a 95% CI containing 1 in BOTH models.
near_null <- abs(uni$beta) < 0.1 & abs(adj$beta) < 0.1 &
             uni$CI_low < 1 & uni$CI_high > 1 & adj$CI_low < 1 & adj$CI_high > 1
cmp$interpretation <- ifelse(sign(adj$beta)!=sign(uni$beta) & near_null,
  "little change (both estimates near null; sign flip not meaningful)",
  ifelse(sign(adj$beta)!=sign(uni$beta),"direction changed",
  ifelse(abs(cmp$pct_change_logHR)<10,"little change after adjustment",
  ifelse(abs(adj$beta)<abs(uni$beta),"attenuated after adjustment","strengthened after adjustment"))))
write.table(cmp,file.path(OUT,"figure8_samecohort_univariate_vs_adjusted.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cat("\nQ3 same-339 univariate BH<0.05:",paste(uni$module[uni$BH<0.05],collapse=", "),"\n")
cat("Q3 adjusted BH<0.05:",paste(adj$module[adj$BH<0.05],collapse=", "),"\n")

## ---------------- Q2: piecewise implementation ----------------
cc$cc_z <- as.numeric(scale(cc$Cell_cycle_execution_module))
for(CUT in c(1095, 3*365.25)){
  sp <- survSplit(Surv(OS_time,OS_status)~., data=cc, cut=CUT, episode="period")
  sp$period_label <- factor(ifelse(sp$period==1,"0-3y",">3y"),levels=c("0-3y",">3y"))
  m1 <- coxph(Surv(tstart,OS_time,OS_status)~cc_z:period_label+age+sex+stage+grade,data=sp)
  ci <- summary(m1)$conf.int; pv <- summary(m1)$coefficients
  m2 <- coxph(Surv(tstart,OS_time,OS_status)~cc_z*period_label+age+sex+stage+grade,data=sp)
  ii <- grep("cc_z:period_label",rownames(summary(m2)$coefficients),value=TRUE)[1]
  ic <- summary(m2)$conf.int[ii,]
  m3 <- coxph(Surv(tstart,OS_time,OS_status)~cc_z*period_label+age+sex+stage+grade,
              data=sp, cluster=sp$patient_id)
  ir <- summary(m3)$conf.int[ii,]
  cat(sprintf("\nQ2 cutoff=%.2f days | rows after split=%d (subjects=%d) | events kept=%d\n",
      CUT,nrow(sp),length(unique(sp$patient_id)),sum(sp$OS_status)))
  cat(sprintf("   0-3y HR=%.6f [%.6f,%.6f] p=%.4g\n",ci["cc_z:period_label0-3y","exp(coef)"],
      ci["cc_z:period_label0-3y","lower .95"],ci["cc_z:period_label0-3y","upper .95"],
      pv["cc_z:period_label0-3y","Pr(>|z|)"]))
  cat(sprintf("   >3y  HR=%.6f [%.6f,%.6f] p=%.4g\n",ci["cc_z:period_label>3y","exp(coef)"],
      ci["cc_z:period_label>3y","lower .95"],ci["cc_z:period_label>3y","upper .95"],
      pv["cc_z:period_label>3y","Pr(>|z|)"]))
  cat(sprintf("   interaction (single model) HR=%.6f [%.6f,%.6f] p=%.4g\n",ic["exp(coef)"],
      ic["lower .95"],ic["upper .95"],summary(m2)$coefficients[ii,"Pr(>|z|)"]))
  cat(sprintf("   interaction with cluster(patient) robust SE: HR=%.6f [%.6f,%.6f] p=%.4g\n",
      ir["exp(coef)"],ir["lower .95"],ir["upper .95"],summary(m3)$coefficients[ii,"Pr(>|z|)"]))
  cat(sprintf("   naive HR ratio (0.797/1.797) = %.6f  <- for comparison only\n",
      ci["cc_z:period_label>3y","exp(coef)"]/ci["cc_z:period_label0-3y","exp(coef)"]))
  ev_early <- sum(sp$OS_status[sp$period==1]); ev_late <- sum(sp$OS_status[sp$period==2])
  cat(sprintf("   events: early=%d late=%d ; subjects contributing a late row=%d\n",
      ev_early,ev_late,length(unique(sp$patient_id[sp$period==2]))))
}

## ---------------- Q4: PH diagnostics ----------------
cat("\nQ4 PH diagnostics\n")
zc <- NULL
for(m in c("Cell_cycle_execution_module","Lipoprotein_cholesterol_module")){
  cc$z <- as.numeric(scale(cc[[m]]))
  f <- coxph(Surv(OS_time,OS_status)~z+age+sex+stage+grade,data=cc)
  z1 <- cox.zph(f)
  cat(sprintf("  %-34s module P=%.6g  GLOBAL P=%.6g  transform=%s\n",m,
      z1$table["z","p"], z1$table["GLOBAL","p"], attr(z1,"transform")))
  if(m=="Cell_cycle_execution_module") zc <- z1
}
for(tr in c("km","rank","identity","log")){
  cc$z <- as.numeric(scale(cc$Cell_cycle_execution_module))
  f <- coxph(Surv(OS_time,OS_status)~z+age+sex+stage+grade,data=cc)
  z1 <- cox.zph(f,transform=tr)
  cat(sprintf("  cell-cycle cox.zph transform=%-9s module P=%.6g GLOBAL P=%.6g\n",tr,
      z1$table["z","p"],z1$table["GLOBAL","p"]))
}
cc$z <- as.numeric(scale(cc$Cell_cycle_execution_module))
tv <- coxph(Surv(OS_time,OS_status)~z+tt(z)+age+sex+stage+grade,data=cc,
            tt=function(x,t,...) x*log(t))
cat(sprintf("  log(time) interaction: coef=%.6f p=%.6g\n",coef(tv)["tt(z)"],
    summary(tv)$coefficients["tt(z)","Pr(>|z|)"]))
ph <- read.delim(file.path(C4,"tcga_ph_diagnostics_all_modules.tsv"))
cat(sprintf("  frozen table: any BH column? %s\n",
    paste(grep("bh|fdr|adj",tolower(names(ph)),value=TRUE),collapse=",") ))
