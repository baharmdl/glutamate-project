# Step 3 - 02: d_log_feature = log(feature_MSL / feature_MEC) and data checks
# One value per pipeline x feature x ROI x subject x session (same session number for MSL and MEC).
# Run after step3_01:  python step3_02_dlog.py
# Writes final/step3_dlog_features.csv (the derived analysis dataset) and step3_counts.csv.
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
f = pd.read_csv(os.path.join(HERE, "step3_features.csv"))

# Long format: one row per subject x condition x session x ROI x pipeline x feature
long = f.melt(id_vars=["subject", "condition", "session", "region"],
              value_vars=[c for c in f.columns if c.split("_")[0] in ("ALFF", "mALFF", "CV")],
              var_name="name", value_name="value")
long[["feature", "pipeline"]] = long["name"].str.split("_", expand=True)

# Check 1: every feature value entering the log ratio is positive and finite
bad = long[~np.isfinite(long.value) | (long.value <= 0)]
print("Feature values entering the log ratio:", len(long), "| non-positive or non-finite:", len(bad))

# Pair MSL with MEC of the same subject, session, ROI, pipeline and feature
w = long.pivot_table(index=["pipeline", "feature", "region", "subject", "session"],
                     columns="condition", values="value").reset_index()
w = w.rename(columns={"MSL": "feature_MSL", "MEC": "feature_MEC"})
w = w.dropna(subset=["feature_MSL", "feature_MEC"])            # only matched pairs (none expected missing)
w["d_log_feature"] = np.log(w.feature_MSL / w.feature_MEC)    # full precision, natural log
w["percent_MSL_vs_MEC"] = 100 * (np.exp(w.d_log_feature) - 1)  # same value as a % change, for reading only
w = w.sort_values(["pipeline", "feature", "region", "subject", "session"])
os.makedirs(os.path.join(HERE, "final"), exist_ok=True)
w.to_csv(os.path.join(HERE, "final", "step3_dlog_features.csv"), index=False)

# Check 2: number of matched observations per model (expected 6 subjects x 5 sessions = 30)
n = w.groupby(["pipeline", "feature", "region"]).size().rename("n_obs").reset_index()
n.to_csv(os.path.join(HERE, "step3_counts.csv"), index=False)
print("\nModels (pipeline x feature x ROI):", len(n), "(expected 2 x 3 x 13 = 78)")
print("Observations per model: min", n.n_obs.min(), "max", n.n_obs.max(), "(expected 30)")
print("Models with fewer than 30:", int((n.n_obs < 30).sum()))
print("Subjects x sessions in every model:",
      w.groupby(["pipeline", "feature", "region"]).apply(
          lambda d: d.subject.nunique() * 10 + d.session.nunique(), include_groups=False).unique(),
      "(65 = 6 subjects, 5 sessions)")

# Check 3: the log ratios themselves are finite
print("\nNon-finite d_log_feature values:", int((~np.isfinite(w.d_log_feature)).sum()))

# Descriptive look at d (no test): spread per pipeline x feature, as % change
print("\nd_log_feature as % (MSL vs MEC), per pipeline x feature, over all ROIs, subjects, sessions:")
print(w.groupby(["pipeline", "feature"]).percent_MSL_vs_MEC.describe()[
    ["count", "min", "25%", "50%", "75%", "max"]].round(1).to_string())
print("\nFive most extreme d values (absolute), all families:")
print(w.reindex(w.d_log_feature.abs().sort_values(ascending=False).index).head(5)[
    ["pipeline", "feature", "region", "subject", "session", "feature_MSL", "feature_MEC",
     "percent_MSL_vs_MEC"]].round(4).to_string(index=False))
