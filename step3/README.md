# Step 3: Overall resting-state activity change

Scientific question: does resting-state fMRI activity change overall between MSL and MEC?

For each pipeline (GSR, no-GSR), activity feature (ALFF, mALFF, CV), parcel (13 preselected Schaefer-2018 parcels), subject and session: `d_log_feature = log(feature_MSL / feature_MEC)`.

Inputs (not in this repository) are expected next to this folder: `simple_lp-0.09_fwhm-6/` (no GSR) and `simple-gsr_lp-0.09_fwhm-6/` (GSR). Run the scripts from this folder, in this order:

| Script | What it does | Output |
|---|---|---|
| `step3_01_features.py` | ALFF, mALFF and CV per scan and parcel (first 331 volumes; ALFF = mean one-sided Fourier amplitude in 0.01–0.08 Hz; mALFF over all 100 parcels; CV = sample SD / mean) | `step3_features.csv` |
| `step3_02_dlog.py` | Log ratios MSL/MEC, checks of n (30 per model) and feature validity | `final/step3_dlog_features.csv`, `step3_counts.csv` |
| `step3_03_models.R` | 78 models `d_log_feature ~ session + (1 \| subject)` (sum coding, REML, Satterthwaite df), BH q13 per pipeline × feature family | `final/table3_full_model_results.csv`, `final/table3_1_family_summary.csv` |
| `step3_04_figures.py` | Figure 3.1 and the GSR / no-GSR heatmaps | `final/figure3_1_effects_by_feature_pipeline.png`, `final/figure3_2_heatmap_GSR.png`, `final/figure3_3_heatmap_noGSR.png` |

Requirements: Python with `numpy`, `pandas`, `matplotlib`; R with `lmerTest`.
