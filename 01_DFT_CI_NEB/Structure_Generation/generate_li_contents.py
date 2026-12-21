"""Generate Li vacancy structures using pymatgen Ewald ordering. Edit the parameters below before running."""

from pathlib import Path
from pymatgen.core import Structure, Species
from pymatgen.io.vasp import Poscar
from pymatgen.transformations.standard_transformations import OrderDisorderedStructureTransformation

INPUT_FILE = "../Relaxation/CONTCAR"
TARGET_LI_COUNT = 10
OUTPUT_FOLDER = "outputs/Li10"

# =======================================================

structure = Structure.from_file(INPUT_FILE)
parent = structure.copy()
current_li_count = sum(site.specie.symbol == "Li" for site in structure)

if not 0 < TARGET_LI_COUNT <= current_li_count:
    raise ValueError("Invalid target Li count")

output_folder = Path(OUTPUT_FOLDER)
if output_folder.exists():
    raise FileExistsError("Output already exists")

structure.add_oxidation_state_by_element({"Li": 1, "Co": 3, "O": -2})
li_species = Species("Li", 1)
ordering = OrderDisorderedStructureTransformation()

while current_li_count > TARGET_LI_COUNT:
    next_li_count = current_li_count - 1
    occupancy = next_li_count / current_li_count

    li_indices = []
    for index, site in enumerate(structure):
        if site.specie.symbol == "Li":
            li_indices.append(index)

    for index in li_indices:
        structure[index] = {li_species: occupancy}

    candidates = ordering.apply_transformation(structure, return_ranked_list=1)
    structure = candidates[0]["structure"]
    current_li_count = sum(site.specie.symbol == "Li" for site in structure)

    if current_li_count != next_li_count:
        raise RuntimeError("Unexpected Li count")
    print(f"Retained {current_li_count} Li")

structure.remove_oxidation_states()
output_folder.mkdir(parents=True)
Poscar(structure, sort_structure=False).write_file(output_folder / "POSCAR")

remaining_li = [site for site in structure if site.specie.symbol == "Li"]
removed_sites = []
for index, site in enumerate(parent):
    if site.specie.symbol == "Li":
        still_present = any(site.distance(other) < 1e-5 for other in remaining_li)
        if not still_present:
            removed_sites.append(index + 1)

with (output_folder / "removed_li_sites.txt").open("w") as result:
    result.write(f"Parent: {INPUT_FILE}\n")
    result.write(f"Li count: {TARGET_LI_COUNT}\n")
    result.write(f"Removed sites (one-based): {removed_sites}\n")
