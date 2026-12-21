"""Calculate the distribution of in-plane Li displacements. Edit the parameters below before running."""

from pathlib import Path
from io import StringIO
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from ase.io import read
from scipy.ndimage import gaussian_filter1d

DUMP_FILE = "dump.lammpstrj"
LI_IDS = list(range(37, 69))  # Neq3, x = 0.889
TIMESTEP_PS = 0.001
START_PS = 50.0
END_PS = 200.0
N_BINS = 300
MAX_DISPLACEMENT_A = 6.0
SMOOTH_SIGMA = 3.0
OUTPUT_CSV = "displacement.csv"
OUTPUT_TXT = "displacement_summary.txt"
OUTPUT_FIGURE = "displacement.png"
# =======================================================

all_displacements = []
times = []
reference_xy = None
first_step = None
previous_step = None
if not 0 <= START_PS < END_PS:
    raise ValueError("Invalid time interval")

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
        lengths = np.sqrt(np.sum(displacement ** 2, axis=1))
        all_displacements.extend(lengths)
        times.append(time_ps)

if len(times) < 2 or not np.isclose(times[0], START_PS, atol=1e-7, rtol=0) or not np.isclose(times[-1], END_PS, atol=1e-7, rtol=0):
    raise ValueError("Missing time window endpoints")
# Map endpoint vectors onto the initial unwrapped coordinates.
plt.quiver(*reference_xy.T, *displacement.T, lengths, angles="xy",
           scale_units="xy", scale=1)
plt.axis("equal")
plt.xlabel("Initial x (Å)")
plt.ylabel("Initial y (Å)")
plt.colorbar(label="Endpoint displacement (Å)")
plt.tight_layout()
plt.savefig("vectors.png", dpi=180)
plt.close()
values = np.array(all_displacements)
if N_BINS < 1 or MAX_DISPLACEMENT_A <= 0 or SMOOTH_SIGMA < 0:
    raise ValueError("Invalid histogram parameters")
if values.max() > MAX_DISPLACEMENT_A:
    raise ValueError("Increase MAX_DISPLACEMENT_A")

counts, edges = np.histogram(values, bins=N_BINS, range=(0, MAX_DISPLACEMENT_A))
frequency = counts / counts.sum()
centers = (edges[:-1] + edges[1:]) / 2
smoothed_frequency = frequency.copy()
if SMOOTH_SIGMA > 0:
    smoothed_frequency = gaussian_filter1d(frequency, SMOOTH_SIGMA)
    smoothed_frequency = smoothed_frequency / smoothed_frequency.sum()

pd.DataFrame({
    "displacement_A": centers,
    "normalized_frequency": frequency,
    "smoothed_frequency": smoothed_frequency,
}).to_csv(OUTPUT_CSV, index=False)
with open(OUTPUT_TXT, "w") as output:
    output.write(f"Li atom IDs: {LI_IDS}\n")
    output.write(f"Window: {times[0]} to {times[-1]} ps\n")
    output.write(f"Frames: {len(times)}; samples: {len(values)}\n")
    output.write(f"Mean displacement: {values.mean():.8f} A\n")
    output.write(f"Bin width: {edges[1] - edges[0]:.8f} A\n")
    output.write(f"Frequency sum: {frequency.sum():.8f}\n")
plt.plot(centers, smoothed_frequency)
plt.xlabel("In-plane displacement (Å)")
plt.ylabel("Bin frequency")
plt.tight_layout()
plt.savefig(OUTPUT_FIGURE, dpi=300)
plt.close()
