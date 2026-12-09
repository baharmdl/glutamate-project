# Step 3 - 01: ALFF, mALFF and CV for every resting-state scan
# Operational definitions (Obai, Dec 8 2026 email; new_plan Step 3):
#   - use the first 331 volumes of each scan (TR = 1.8 s), in both pipelines
#   - ALFF  = mean of the one-sided Fourier amplitudes within 0.01-0.08 Hz, after demeaning
#   - mALFF = ALFF / mean ALFF across all 100 parcels of the same scan
#   - CV    = sample standard deviation / original signal mean (baseline kept)
# Run from anywhere:  python step3_01_features.py
# Reads the two fMRI folders in new_plan/ (next to this folder), writes step3_features.csv here.
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)                                   # new_plan/
PIPELINES = {"noGSR": "simple_lp-0.09_fwhm-6",                 # no global signal regression
             "GSR":   "simple-gsr_lp-0.09_fwhm-6"}             # with global signal regression
SUBJECTS = [f"sub-{i:02d}" for i in range(2, 8)]                # sub-02 ... sub-07
SCANS = [(c, s) for c in ("MEC", "MSL") for s in range(1, 6)]  # Sessions 1-5 (msl06 not used)
PATTERNS = ("DefaultA_pCunPCC", "SomMotA", "DorsAttnB_PostC")  # the 13 parcels (Obai, Sept 4 2025)
N_VOL, TR, BAND = 331, 1.8, (0.01, 0.08)

freqs = np.fft.rfftfreq(N_VOL, d=TR)                           # one-sided frequencies (Hz)
in_band = (freqs >= BAND[0]) & (freqs <= BAND[1])              # 42 frequencies, 0.0101-0.0789 Hz

rows = {}
for pipe, folder in PIPELINES.items():
    labels = [l.strip() for l in open(os.path.join(BASE, folder, "labels.txt")) if l.strip()]
    rois = [l for l in labels if any(p in l for p in PATTERNS)]   # select parcels by NAME
    assert len(labels) == 100 and len(rois) == 13
    for sub in SUBJECTS:
        for cond, ses in SCANS:
            f = os.path.join(BASE, folder, f"{sub}_ses-{cond.lower()}{ses:02d}.csv")
            x = pd.read_csv(f, header=None).to_numpy()            # time points x 100 parcels
            assert x.shape[0] >= N_VOL and x.shape[1] == 100 and not np.isnan(x).any()
            x = x[:N_VOL]                                          # first 331 volumes
            mean = x.mean(axis=0)                                  # original signal mean (baseline)
            amp = 2 * np.abs(np.fft.rfft(x - mean, axis=0)) / N_VOL  # one-sided Fourier amplitudes
            alff = amp[in_band].mean(axis=0)                       # mean amplitude in 0.01-0.08 Hz
            malff = alff / alff.mean()                             # / mean ALFF of all 100 parcels
            cv = x.std(axis=0, ddof=1) / mean                      # sample SD / original mean
            for r in rois:
                j = labels.index(r)
                key = (sub, cond, ses, r.replace("17Networks_", ""))
                rows.setdefault(key, {}).update({f"signal_mean_{pipe}": mean[j], f"ALFF_{pipe}": alff[j],
                                                 f"mALFF_{pipe}": malff[j], f"CV_{pipe}": cv[j]})

out = pd.DataFrame([dict(subject=k[0], condition=k[1], session=k[2], region=k[3], **v)
                    for k, v in rows.items()])
out.to_csv(os.path.join(HERE, "step3_features.csv"), index=False)   # full precision

print("Volumes used per scan:", N_VOL, "| TR:", TR, "s")
print(f"Frequencies in band: {in_band.sum()} ({freqs[in_band].min():.4f} to {freqs[in_band].max():.4f} Hz)")
print("Rows (subject x condition x session x parcel):", len(out), "(expected 6 x 2 x 5 x 13 = 780)")
feat = [c for c in out.columns if c.split("_")[0] in ("ALFF", "mALFF", "CV")]
print("\nFeature ranges (all 780 rows):")
print(out[feat].describe().T[["min", "50%", "max"]].to_string())
print("\nNon-positive or non-finite feature values:",
      int((~np.isfinite(out[feat]) | (out[feat] <= 0)).sum().sum()))
