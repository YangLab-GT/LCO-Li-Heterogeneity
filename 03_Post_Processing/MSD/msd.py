"""Calculate in-plane Li mean squared displacement from a trajectory. Edit the parameters below before running."""

from pathlib import Path
from io import StringIO
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from ase.io import read
from scipy.stats import linregress

T_K = 800
REPLICATE = 1  # Unique run identifier at this temperature
DUMP_FILE = "dump.lammpstrj"
LI_IDS = list(range(37, 70))
TIMESTEP_PS = 0.001         # 1 fs = 0.001 ps
START_PS = 0.0
END_PS = 200.0
FIT_START_PS = 50.0
FIT_END_PS = 200.0
OUTPUT_CSV = "msd.csv"
OUTPUT_TXT = "diffusivity.txt"
OUTPUT_FIGURE = "msd.png"
# =======================================================

times = []
msd_values = []
reference_xy = None
first_step = None
previous_step = None
if not START_PS <= FIT_START_PS < FIT_END_PS <= END_PS:
    raise ValueError("Fit outside analysis interval")

with open(DUMP_FILE) as dump:
    while True:

        header = [dump.readline() for i in range(9)]
        if not header[0]:
            break
        if header[0].strip() != "ITEM: TIMESTEP":
            raise ValueError("Invalid frame header")
        columns = header[8].split()[2:]
        if columns != ["id", "type", "xu", "yu", "zu"]:
            raise ValueError("Expected id type xu yu zu")
        step = int(header[1])
        if previous_step is not None and step <= previous_step:
            raise ValueError("Timesteps must increase")
        previous_step = step
        n_atoms = int(header[3])
        atom_lines = [dump.readline() for i in range(n_atoms)]
        atom_ids = np.array([int(line.split()[0]) for line in atom_lines])
        if len(set(atom_ids)) != n_atoms:
            raise ValueError("Repeated atom ID")

        frame = read(
            StringIO("".join(header + atom_lines)),
            format="lammps-dump-text", index=0,
            order=True, specorder=["Li", "Co", "O"],
        )
        atom_ids = np.sort(atom_ids)
        if first_step is None:
            first_step = step
            first_cell = frame.cell.array.copy()
            first_ids = atom_ids.copy()
        if not np.array_equal(atom_ids, first_ids):
            raise ValueError("Atom IDs changed")
        if not np.allclose(frame.cell.array, first_cell, atol=1e-6, rtol=0):
            raise ValueError("Fixed cell required")

        time_ps = (step - first_step) * TIMESTEP_PS
        if time_ps > END_PS + 1e-8:
            break
        if time_ps < START_PS - 1e-8:
            continue

        selected = np.isin(atom_ids, LI_IDS)
        if selected.sum() != len(LI_IDS):
            raise ValueError("Missing selected IDs")
        if any(symbol != "Li" for symbol in np.array(frame.get_chemical_symbols())[selected]):
            raise ValueError("Selection includes non-Li atoms")
        xy = frame.positions[selected, :2]
        if reference_xy is None:
            reference_xy = xy.copy()

        displacement = xy - reference_xy
        squared_displacement = np.sum(displacement ** 2, axis=1)
        times.append(time_ps)
        msd_values.append(np.mean(squared_displacement))

times = np.array(times)
msd_values = np.array(msd_values)
if len(times) < 3 or not np.isclose(times[0], START_PS, atol=1e-7, rtol=0) or not np.isclose(times[-1], END_PS, atol=1e-7, rtol=0):
    raise ValueError("Incomplete trajectory interval")
fit_mask = (times >= FIT_START_PS) & (times <= FIT_END_PS)
if fit_mask.sum() < 3:
    raise ValueError("At least three fit samples required")
fit = linregress(times[fit_mask], msd_values[fit_mask])
if fit.slope <= 0:
    print("Check the fit. A nonpositive slope does not resolve diffusion.")

D_cm2_s = fit.slope / 4 * 1e-4

pd.DataFrame([{"T_K": T_K, "replicate": REPLICATE, "D_cm2_s": D_cm2_s}]).to_csv(
    "trajectory_D.csv", index=False)
pd.DataFrame({"time_ps": times, "MSD_A2": msd_values}).to_csv(OUTPUT_CSV, index=False)
with open(OUTPUT_TXT, "w") as output:
    output.write(f"Li atom IDs: {LI_IDS}\n")
    output.write(f"Reference time: {times[0]} ps\n")
    output.write(f"Fit window: {times[fit_mask][0]} to {times[fit_mask][-1]} ps\n")
    output.write(f"Slope: {fit.slope:.8g} A^2/ps\n")
    output.write(f"D: {D_cm2_s:.8g} cm^2/s\n")
    output.write(f"Fit R^2: {fit.rvalue ** 2:.6f}\n")
print(f"D = {D_cm2_s:.6g} cm²/s")

plt.plot(times, msd_values, label="MSD")
plt.plot(times[fit_mask], fit.intercept + fit.slope * times[fit_mask], "--", label="Linear fit")
plt.xlabel("Time (ps)")
plt.ylabel("In-plane MSD (Å²)")
plt.legend()
plt.tight_layout()
plt.savefig(OUTPUT_FIGURE, dpi=300)
plt.close()
