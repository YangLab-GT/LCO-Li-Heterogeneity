"""Extract final energies and forces from each NEB image OUTCAR. Edit the parameters below before running."""

from pathlib import Path
import csv
import math

NEB_FOLDER = Path("../NEB_Inputs/NEB_images")
N_IMAGES = 7
OUTPUT_CSV = "neb_energies.csv"

INITIAL_OUTCAR = NEB_FOLDER / "00" / "OUTCAR"
FINAL_OUTCAR = NEB_FOLDER / f"{N_IMAGES + 1:02d}" / "OUTCAR"
# =======================================================

rows = []
for image_index in range(N_IMAGES + 2):
    outcar = NEB_FOLDER / f"{image_index:02d}" / "OUTCAR"
    if image_index == 0:
        outcar = INITIAL_OUTCAR
    if image_index == N_IMAGES + 1:
        outcar = FINAL_OUTCAR

    energy = None
    max_force = None
    normal_termination = False
    ionic_accuracy_reached = False

    with open(outcar, errors="replace") as calculation:
        for line in calculation:

            if "free" in line and "TOTEN" in line and "=" in line:
                energy = float(line.split("=")[1].split()[0])

            if "FORCES: max atom" in line and "RMS" in line:
                numbers = line.split("RMS")[1].replace("=", " ").split()
                if numbers:
                    max_force = float(numbers[0])

            if "General timing and accounting" in line:
                normal_termination = True
            if "reached required accuracy" in line:
                ionic_accuracy_reached = True

    if energy is None or not math.isfinite(energy):
        raise ValueError("Missing TOTEN")

    if image_index == 0:
        initial_energy = energy

    rows.append({
        "image": image_index,
        "energy_eV": energy,
        "relative_energy_eV": energy - initial_energy,
        "energy_kind": "toten",
        "reported_max_atom_force_eV_A": max_force,
        "normal_termination": normal_termination,
        "ionic_accuracy_reached": ionic_accuracy_reached,
        "outcar": f"{image_index:02d}/OUTCAR",
    })
    print(f"image {image_index:02d}: TOTEN = {energy:.8f} eV")

with open(OUTPUT_CSV, "w", newline="") as result:
    writer = csv.DictWriter(result, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
