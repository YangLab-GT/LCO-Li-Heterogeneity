"""Build NEB images by linear interpolation between matching endpoints. Edit the parameters below before running."""

from pathlib import Path
import numpy as np
from ase.geometry import find_mic
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar

INITIAL_FILE = "Reference_Paths/x0.67/00/POSCAR"
FINAL_FILE = "Reference_Paths/x0.67/08/POSCAR"
N_IMAGES = 7
OUTPUT_FOLDER = "NEB_images"

# =======================================================

initial_file = Poscar.from_file(INITIAL_FILE)
final_file = Poscar.from_file(FINAL_FILE)
initial = initial_file.structure
final = final_file.structure

if initial.species != final.species:
    raise ValueError("Endpoint species or counts differ")
if not np.allclose(initial.lattice.matrix, final.lattice.matrix, atol=1e-6, rtol=0):
    raise ValueError("Endpoint cells differ")
if not np.array_equal(initial_file.selective_dynamics, final_file.selective_dynamics):
    raise ValueError("Selective dynamics mismatch")
if N_IMAGES < 1:
    raise ValueError("At least one intermediate required")

output_folder = Path(OUTPUT_FOLDER)
if output_folder.exists():
    raise FileExistsError("Output already exists")

raw_displacement = final.cart_coords - initial.cart_coords
displacement, distance = find_mic(raw_displacement, initial.lattice.matrix, pbc=True)

output_folder.mkdir(parents=True)
for image_index in range(N_IMAGES + 2):
    fraction = image_index / (N_IMAGES + 1)
    positions = initial.cart_coords + fraction * displacement

    image_structure = Structure(
        initial.lattice,
        initial.species,
        positions,
        coords_are_cartesian=True,
    )

    image_folder = output_folder / f"{image_index:02d}"
    image_folder.mkdir()
    Poscar(
        image_structure,
        selective_dynamics=initial_file.selective_dynamics,
        sort_structure=False,
    ).write_file(image_folder / "POSCAR")
    print(image_folder / "POSCAR")
