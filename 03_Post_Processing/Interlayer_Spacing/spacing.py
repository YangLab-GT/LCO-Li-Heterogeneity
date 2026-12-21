"""Calculate local oxygen interlayer spacing around Li sites. Edit the parameters below before running."""

from pathlib import Path
from io import StringIO
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from ase.io import read
from pymatgen.core import Structure
from pymatgen.analysis.local_env import CrystalNN

DUMP_FILE = "dump.lammpstrj"
TIMESTEP_PS = 0.001
START_PS = 0.0
END_PS = 200.0
EVERY_N_FRAMES = 100
LAYER_Z = [0.0, 1/3, 2/3]
# Table S9 bulk references in angstroms, ordered by layer.
MODEL = "Neq2"
BULK_SPACING = {"Neq1": [2.6180, 2.6248, 2.6329],
                "Neq2": [2.6180, 2.6284, 2.6448],
                "Neq3": [2.6180, 2.6329, 2.6564]}[MODEL]
OUTPUT_CSV = "spacing.csv"
OUTPUT_FIGURE = "spacing.png"
# =======================================================

neighbors = CrystalNN(x_diff_weight=0, search_cutoff=3.5)
rows = []
first_step = None
previous_step = None
frame_index = -1
if EVERY_N_FRAMES < 1:
    raise ValueError("Stride must be positive")
if BULK_SPACING is not None and len(BULK_SPACING) != len(LAYER_Z):
    raise ValueError("Supply a bulk reference for each layer")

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

        frame_index += 1
        if frame_index % EVERY_N_FRAMES != 0:
            continue

        positions_from_origin = frame.positions - frame.get_celldisp().reshape(3)
        fractional_positions = positions_from_origin @ np.linalg.inv(frame.cell.array)
        structure = Structure(
            frame.cell.array,
            frame.get_chemical_symbols(),
            fractional_positions % 1.0,
        )

        a_vector, b_vector, c_vector = structure.lattice.matrix
        normal = np.cross(a_vector, b_vector)
        normal = normal / np.linalg.norm(normal)
        thickness_by_layer = [[] for layer_z in LAYER_Z]

        for index, site in enumerate(structure):
            if site.specie.symbol != "Li":
                continue
            neighbor_info = neighbors.get_nn_info(structure, index)
            oxygen = [item["site"] for item in neighbor_info if item["site"].specie.symbol == "O"]
            if len(oxygen) < 6:
                continue
            oxygen.sort(key=lambda atom: np.linalg.norm(atom.coords - site.coords))
            oxygen = oxygen[:6]

            heights = [np.dot(atom.coords - site.coords, normal) for atom in oxygen]
            heights = np.sort(heights)
            if not heights[2] < 0 < heights[3]:
                continue
            thickness = np.mean(heights[3:]) - np.mean(heights[:3])
            if not 2.0 < thickness < 4.5:
                continue

            dz = (site.frac_coords[2] - np.array(LAYER_Z) + 0.5) % 1.0 - 0.5
            layer_index = np.argmin(abs(dz))
            thickness_by_layer[layer_index].append(thickness)

        for layer_index, values in enumerate(thickness_by_layer):
            mean_spacing = np.nan
            if values:
                mean_spacing = np.mean(values)
            delta_d = np.nan
            if BULK_SPACING is not None:
                delta_d = mean_spacing - BULK_SPACING[layer_index]
            rows.append({
                "time_ps": time_ps,
                "layer": layer_index + 1,
                "d_OO_A": mean_spacing,
                "n_valid_sites": len(values),
                "delta_d_A": delta_d,
            })

if not rows:
    raise ValueError("No frames selected")
table = pd.DataFrame(rows)
table.to_csv(OUTPUT_CSV, index=False)
for layer_number, data in table.groupby("layer"):
    plt.plot(data["time_ps"], data["delta_d_A" if BULK_SPACING is not None else "d_OO_A"], label=f"Layer {layer_number}")
plt.xlabel("Time (ps)")
if BULK_SPACING is not None:
    plt.axhline(0, color="gray", linestyle="--")
    plt.ylabel("Δd relative to bulk (Å)")
else:
    plt.ylabel("Local O-O spacing around Li (Å)")
plt.legend()
plt.tight_layout()
plt.savefig(OUTPUT_FIGURE, dpi=300)
plt.close()
