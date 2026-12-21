"""Build the 432-atom parent by expanding the 48-atom structure. Edit the parameters below before running."""

from pathlib import Path
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar

INPUT_FILE = "../../01_DFT_CI_NEB/Structure_Generation/POSCAR"
SUPERCELL = [3, 3, 1]                 # 48 × 3 × 3 × 1 = 432 atoms
OUTPUT_FILE = "POSCAR_reconstructed"
# =======================================================

structure = Structure.from_file(INPUT_FILE)
if len(structure) != 48 or structure.composition.get_el_amt_dict() != {"Li": 12, "Co": 12, "O": 24}:
    raise ValueError("Expected Li12Co12O24")
if Path(OUTPUT_FILE).exists():
    raise FileExistsError("Output already exists")

structure.make_supercell(SUPERCELL)

Poscar(structure, sort_structure=False).write_file(OUTPUT_FILE)

print("Wrote", OUTPUT_FILE)
