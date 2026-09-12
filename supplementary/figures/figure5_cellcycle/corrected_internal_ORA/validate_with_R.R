# Step 3: independent validation of the corrected hypergeometric ORA with R phyper.
# P = phyper(k-1, K, N-K, n, lower.tail=FALSE)  is the upper tail, identical to
# scipy.stats.hypergeom.sf(k-1, N, K, n).
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], stringsAsFactors=FALSE, check.names=FALSE)
set.seed(42)
idx <- if (nrow(d) > 400) sort(sample(seq_len(nrow(d)), 400)) else seq_len(nrow(d))
s <- d[idx, ]
p_r <- phyper(s$k_overlap - 1, s$K_term_size_in_background,
              s$N_background - s$K_term_size_in_background,
              s$n_module_detected_in_background, lower.tail=FALSE)
rel <- ifelse(s$raw_P > 0, abs(p_r - s$raw_P)/s$raw_P, abs(p_r - s$raw_P))
cat(sprintf("terms validated with R phyper : %d\n", nrow(s)))
cat(sprintf("max absolute difference       : %.3e\n", max(abs(p_r - s$raw_P))))
cat(sprintf("max relative difference       : %.3e\n", max(rel)))
cat(sprintf("agree within 1e-10 relative   : %s\n", all(rel < 1e-10)))
out <- data.frame(module_id=s$module_id, database=s$database, term=s$term,
                  k=s$k_overlap, K=s$K_term_size_in_background,
                  n=s$n_module_detected_in_background, N=s$N_background,
                  P_scipy_hypergeom_sf=s$raw_P, P_R_phyper=p_r,
                  abs_diff=abs(p_r - s$raw_P), rel_diff=rel)
write.table(out, args[2], sep="\t", row.names=FALSE, quote=FALSE)
