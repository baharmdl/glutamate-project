# Step 3 - 03: one mixed model per parcel x feature x pipeline (2 x 3 x 13 = 78 models)
#   d_log_feature ~ session + (1 | subject)
#   session categorical with sum (effects) coding -> intercept = average MSL-MEC effect,
#   each of the 5 sessions weighted equally; REML; Satterthwaite df (lmerTest)
# Benjamini-Hochberg across the 13 parcels within each pipeline x feature family,
# separately for the average effect and for the session ANOVA test.
# Run from this folder: Session > Set Working Directory > To Source File Location
library(lmerTest)

d <- read.csv("final/step3_dlog_features.csv")
d$session <- factor(d$session)
d$subject <- factor(d$subject)
contrasts(d$session) <- contr.sum(5)
dir.create("final", showWarnings = FALSE)

# Parcel order for tables and figures: grouped by network, left then right hemisphere
parcels <- c("LH_SomMotA_1", "LH_SomMotA_2", "RH_SomMotA_1", "RH_SomMotA_2", "RH_SomMotA_3",
             "RH_SomMotA_4", "LH_DorsAttnB_PostC_1", "LH_DorsAttnB_PostC_2", "LH_DorsAttnB_PostC_3",
             "RH_DorsAttnB_PostC_1", "RH_DorsAttnB_PostC_2", "LH_DefaultA_pCunPCC_1",
             "RH_DefaultA_pCunPCC_1")
stopifnot(setequal(parcels, unique(d$region)))
pct <- function(x) 100 * (exp(x) - 1)     # back-transform: % difference MSL vs MEC

rows <- list()
for (pipe in c("GSR", "noGSR")) for (feat in c("ALFF", "mALFF", "CV")) for (parc in parcels) {
  s <- d[d$pipeline == pipe & d$feature == feat & d$region == parc, ]
  msgs <- character(0)                    # keep any message or warning from the fit
  m <- withCallingHandlers(
    lmer(d_log_feature ~ session + (1 | subject), data = s, REML = TRUE),
    message = function(e) { msgs <<- c(msgs, conditionMessage(e)); invokeRestart("muffleMessage") },
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  co <- summary(m)$coefficients["(Intercept)", ]
  ci <- co[["Estimate"]] + c(-1, 1) * qt(0.975, co[["df"]]) * co[["Std. Error"]]
  a  <- anova(m, type = 3)               # session omnibus test
  if (length(msgs)) cat(pipe, feat, parc, ":", trimws(msgs), "\n")
  rows[[length(rows) + 1]] <- data.frame(
    pipeline = ifelse(pipe == "noGSR", "no-GSR", "GSR"), feature = feat, parcel = parc,
    n_obs = nobs(m),
    estimate_log = co[["Estimate"]], CI95_low_log = ci[1], CI95_high_log = ci[2],
    percent_change = pct(co[["Estimate"]]), percent_CI95_low = pct(ci[1]), percent_CI95_high = pct(ci[2]),
    p = co[["Pr(>|t|)"]],
    session_F = a$`F value`, session_num_df = a$NumDF, session_den_df = a$DenDF, session_p = a$`Pr(>F)`,
    subject_SD = as.data.frame(VarCorr(m))$sdcor[1], residual_SD = sigma(m),
    singular_fit = ifelse(isSingular(m), "yes", "no"))
}
res <- do.call(rbind, rows)

# BH within each of the 6 pipeline x feature families (13 parcels each), mean and session separately
fam <- paste(res$pipeline, res$feature)
res$q13 <- ave(res$p, fam, FUN = function(p) p.adjust(p, method = "BH"))
res$session_q13 <- ave(res$session_p, fam, FUN = function(p) p.adjust(p, method = "BH"))
res <- res[, c("pipeline", "feature", "parcel", "n_obs", "estimate_log", "CI95_low_log", "CI95_high_log",
               "percent_change", "percent_CI95_low", "percent_CI95_high", "p", "q13",
               "session_F", "session_num_df", "session_den_df", "session_p", "session_q13",
               "subject_SD", "residual_SD", "singular_fit")]
write.csv(res, "final/table3_full_model_results.csv", row.names = FALSE)   # full precision

# Table 3.1: one row per family
t31 <- do.call(rbind, lapply(split(res, factor(fam, levels = unique(fam))), function(r) data.frame(
  pipeline = r$pipeline[1], feature = r$feature[1],
  median_percent_change = round(median(r$percent_change), 1),
  range_min_percent = round(min(r$percent_change), 1), range_max_percent = round(max(r$percent_change), 1),
  number_p_below_05 = sum(r$p < 0.05),
  minimum_p = round(min(r$p), 3), minimum_q13 = round(min(r$q13), 3))))
write.csv(t31, "final/table3_1_family_summary.csv", row.names = FALSE)

cat("\nTotal fitted models:", nrow(res), "(2 pipelines x 3 features x 13 parcels)\n")
cat("Observations per model:", paste(unique(res$n_obs), collapse = ", "), "\n")
cat("Singular fits:", sum(res$singular_fit == "yes"), "of", nrow(res), "\n")
cat("Models with p < .05 (average effect):", sum(res$p < 0.05), "| with q13 < .05:", sum(res$q13 < 0.05), "\n")
cat("Models with session p < .05:", sum(res$session_p < 0.05), "| with session q13 < .05:",
    sum(res$session_q13 < 0.05), "\n\nTable 3.1\n")
print(t31, row.names = FALSE)
