"""One composition and population per input. Resample independent runs within T."""
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

if len(sys.argv) < 2:
    raise SystemExit("Usage: python fit.py runs/*/trajectory_D.csv")
data = pd.concat([pd.read_csv(name) for name in sys.argv[1:]], ignore_index=True)
if data.duplicated(["T_K", "replicate"]).any() or data.isna().any().any():
    raise ValueError("Supply a unique replicate per temperature and no missing values")
if not np.isfinite(data[["T_K","D_cm2_s"]]).all().all() or (data.T_K <= 0).any():
    raise ValueError("Check temperatures and diffusivities")
groups = data.groupby("T_K").D_cm2_s
means = groups.mean()
if len(means) < 3 or (groups.size() != 10).any() or (data.D_cm2_s <= 0).any():
    raise ValueError("Need at least three temperatures and ten independent positive estimates per T. Investigate unresolved slopes before fitting.")
x = 1000 / means.index.to_numpy()
slope, intercept = np.polyfit(x, np.log(means), 1)
kb = 8.617333262145e-5  # eV/K
rng = np.random.default_rng(42)
draws = [rng.choice(v.to_numpy(), (100000, len(v))).mean(axis=1) for _, v in groups]
samples = -1000 * kb * np.polyfit(x, np.log(draws), 1)[0]
groups.agg(["count", "mean", "std"]).to_csv("diffusivity_by_T.csv")
pd.DataFrame([{"Ea_meV": -1e6*kb*slope, "bootstrap_sd_meV": 1000*samples.std(ddof=1),
               "D0_cm2_s": np.exp(intercept)}]).to_csv("fit.csv", index=False)
plt.errorbar(x, means, yerr=groups.std(), fmt="o", capsize=3)
plt.plot(x, np.exp(slope*x + intercept))
plt.yscale("log")
plt.xlabel("1000 K / T")
plt.ylabel("D (cm²/s)")
plt.tight_layout()
plt.savefig("arrhenius.png", dpi=180)
