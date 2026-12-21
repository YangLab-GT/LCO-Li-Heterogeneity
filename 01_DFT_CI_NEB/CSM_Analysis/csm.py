"""Calculate local and global octahedral continuous symmetry measures. Edit the parameters below before running."""

import csv
import numpy as np
from pymatgen.core import Structure
from pymatgen.analysis.chemenv.coordination_environments.coordination_geometry_finder import LocalGeometryFinder
from pymatgen.analysis.chemenv.coordination_environments.structure_environments import LightStructureEnvironments
from pymatgen.analysis.chemenv.coordination_environments.chemenv_strategies import MultiWeightsChemenvStrategy

INPUT_FILE = "../NEB_Inputs/Reference_Paths/x0.67/00/POSCAR"
LOCAL_SITE = 7
HOP_SITES = {LOCAL_SITE}  # Add all other Li sites directly involved in this event.
OUTPUT_CSV = "site_CSM.csv"
OUTPUT_TXT = "CSM_summary.txt"
# =======================================================

structure = Structure.from_file(INPUT_FILE)
li_indices = []
for index, site in enumerate(structure):
    if site.specie.symbol == "Li":
        li_indices.append(index)

local_index = LOCAL_SITE - 1
if local_index not in li_indices:
    raise ValueError("Select a Li site")

finder = LocalGeometryFinder()
finder.setup_parameters(centering_type="centroid", include_central_site_in_centroid=True)
finder.setup_structure(structure)
environments = finder.compute_structure_environments(
    only_cations=False,
    only_indices=li_indices,
    only_symbols=["O:6"],
    maximum_distance_factor=1.4,
)
strategy = MultiWeightsChemenvStrategy.stats_article_weights_parameters()
result = LightStructureEnvironments.from_structure_environments(
    strategy=strategy,
    structure_environments=environments,
)

rows = []
for index in li_indices:
    entries = result.coordination_environments[index] or []
    weighted_sum = 0.0
    total_weight = 0.0

    for entry in entries:
        if entry.get("ce_symbol") == "O:6":
            value = entry.get("csm", np.nan)
            weight = entry.get("ce_fraction", 0.0)
            if np.isfinite(value):
                weighted_sum += value * weight
                total_weight += weight

    csm = np.nan
    if total_weight > 0:
        csm = weighted_sum / total_weight
    rows.append({"site_1based": index + 1, "CSM_O6": csm})

local_csm = next(row["CSM_O6"] for row in rows if row["site_1based"] == LOCAL_SITE)
if not np.isfinite(local_csm):
    raise ValueError("Missing local octahedral CSM")

if LOCAL_SITE not in HOP_SITES or not HOP_SITES.issubset({i + 1 for i in li_indices}):
    raise ValueError("Check all participating Li site indices")
global_values = []
for row in rows:
    if row["site_1based"] in HOP_SITES:
        continue
    if np.isfinite(row["CSM_O6"]):
        global_values.append(row["CSM_O6"])

if not global_values:
    raise ValueError("No global CSM values")
global_mean = np.mean(global_values)
global_std = 0.0
if len(global_values) > 1:
    global_std = np.std(global_values, ddof=1)

with open(OUTPUT_CSV, "w", newline="") as output:
    writer = csv.DictWriter(output, fieldnames=["site_1based", "CSM_O6"])
    writer.writeheader()
    writer.writerows(rows)
with open(OUTPUT_TXT, "w") as output:
    output.write(f"Local site (1-based): {LOCAL_SITE}\n")
    output.write(f"Local CSM: {local_csm:.8f}\n")
    output.write(f"Global mean CSM: {global_mean:.8f}\n")
    output.write(f"Global standard deviation: {global_std:.8f}\n")
    output.write(f"Sites excluded from global CSM: {sorted(HOP_SITES)}\n")
    output.write(f"Valid sites in global mean: {len(global_values)}\n")
    output.write(f"Li sites without valid O:6 CSM: {sum(not np.isfinite(row['CSM_O6']) for row in rows)}\n")
import matplotlib.pyplot as plt
plt.hist(global_values, bins="auto")
plt.axvline(local_csm, color="tab:red", label="Selected Li")
plt.xlabel("Octahedral CSM")
plt.ylabel("Li site count")
plt.legend()
plt.tight_layout()
plt.savefig("csm.png", dpi=180)
print(f"Local CSM = {local_csm:.6f}")
print(f"Global CSM = {global_mean:.6f} ± {global_std:.6f}")
