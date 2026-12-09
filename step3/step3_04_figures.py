# Step 3 - 04: Figure 3.1 (parcel effects by feature and pipeline) and the GSR / no-GSR heatmaps
# Run after step3_03_models.R:  python step3_04_figures.py
# Effects are shown as 100 x (exp(beta) - 1): % difference after MSL compared with MEC.
# No parcel is selected, highlighted or marked by its p-value.
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
r = pd.read_csv(os.path.join(HERE, "final", "table3_full_model_results.csv"))
FEATURES = ["ALFF", "mALFF", "CV"]
PIPES = {"GSR": ("#257de0", "o"), "no-GSR": ("#f47230", "s")}   # colour + marker shape
INK, INK2 = "#191919", "#666666"
parcels = list(dict.fromkeys(r.parcel))                          # order used in the table

# ---- Figure 3.1 --------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 5))
offsets = np.linspace(-0.12, 0.12, 13)                           # fixed spread of the 13 parcels
for i, feat in enumerate(FEATURES):
    for k, (pipe, (col, mk)) in enumerate(PIPES.items()):
        v = r[(r.feature == feat) & (r.pipeline == pipe)].set_index("parcel").loc[parcels, "percent_change"]
        x = i + (-0.2 if k == 0 else 0.2) + offsets
        ax.scatter(x, v, s=40, color=col, marker=mk, edgecolor="white", linewidth=1, zorder=3,
                   label=pipe if i == 0 else None)
        ax.plot([x.min() - 0.03, x.max() + 0.03], [v.median()] * 2, color=INK, lw=2, zorder=4)
ax.axhline(0, color=INK2, lw=1, zorder=1)
ax.set_xticks(range(3), FEATURES)
ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Average MSL vs MEC effect, 100 × (exp(β) − 1)  (%)", color=INK)
ax.set_title("Figure 3.1  Model-estimated average MSL−MEC effect in the 13 parcels,\n"
             "by activity feature and preprocessing pipeline", fontsize=11, color=INK)
ax.plot([], [], color=INK, lw=2, label="median of the 13 parcels")
ax.legend(frameon=False, fontsize=9, loc="upper left")
ax.grid(axis="y", color="#e5e5e5", lw=0.8, zorder=0)
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(colors=INK2)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "final", "figure3_1_effects_by_feature_pipeline.png"), dpi=200)

# ---- Heatmaps (same colour scale for GSR and no-GSR) -------------------------
cmap = LinearSegmentedColormap.from_list("div", ["#1757ac", "#84b9f3", "#efefef", "#f3a0a0", "#c62f30"])
lim = np.ceil(r.percent_change.abs().max())
for n, (pipe, fname) in enumerate([("GSR", "figure3_2_heatmap_GSR.png"), ("no-GSR", "figure3_3_heatmap_noGSR.png")]):
    m = r[r.pipeline == pipe].pivot(index="parcel", columns="feature", values="percent_change").loc[parcels, FEATURES]
    fig, ax = plt.subplots(figsize=(5.6, 6.4))
    im = ax.imshow(m.values, cmap=cmap, vmin=-lim, vmax=lim, aspect="auto")
    for (i, j), val in np.ndenumerate(m.values):
        ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=8, color=INK)
    ax.set_xticks(range(3), FEATURES)
    ax.set_yticks(range(len(parcels)), parcels, fontsize=8)
    for b in (5.5, 10.5):                                          # separate the three networks
        ax.axhline(b, color="white", lw=3)
    ax.set_title(f"Figure 3.{n + 2}  {pipe}: average MSL−MEC effect (%)\nper parcel and activity feature",
                 fontsize=10, color=INK)
    cb = fig.colorbar(im, ax=ax, shrink=0.7)
    cb.set_label("100 × (exp(β) − 1)  (%)", color=INK2)
    ax.tick_params(length=0, colors=INK)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "final", fname), dpi=200)
print("Saved Figure 3.1 and the GSR and no-GSR heatmaps in final/ (shared colour scale ±", lim, "%)")
