"""Generate Li vacancy arrangements with different layer populations. Edit the parameters below before running."""

from pathlib import Path
from pymatgen.core import Structure, Species
from pymatgen.io.vasp import Poscar
from pymatgen.transformations.standard_transformations import OrderDisorderedStructureTransformation

INPUT_FILE = "../Parent_Structure/CONTCAR_x1_recovered"
LAYER_Z = [0.0, 1/3, 2/3]
LI_LEFT = [36, 33, 30]
Z_TOLERANCE = 0.08
OUTPUT_FILE = "POSCAR_interlayer"

# =======================================================

structure = Structure.from_file(INPUT_FILE)
structure.add_oxidation_state_by_element({"Li": 1, "Co": 3, "O": -2})
li_species = Species("Li", 1)
ordering = OrderDisorderedStructureTransformation()
if Path(OUTPUT_FILE).exists():
    raise FileExistsError("Output already exists")
if len(LAYER_Z) != len(LI_LEFT):
    raise ValueError("Supply a target for each layer")

for layer_z, target_count in zip(LAYER_Z, LI_LEFT):
    li_indices = []
    for index, site in enumerate(structure):
        if site.specie.symbol == "Li":

            dz = (site.frac_coords[2] - layer_z + 0.5) % 1.0 - 0.5
            if abs(dz) < Z_TOLERANCE:
                li_indices.append(index)

    current_count = len(li_indices)
    if current_count == 0 or not 0 < target_count <= current_count:
        raise ValueError("Invalid layer occupancy")

    if target_count < current_count:
        occupancy = target_count / current_count
        for index in li_indices:
            structure[index] = {li_species: occupancy}

        candidates = ordering.apply_transformation(structure, return_ranked_list=1)
        structure = candidates[0]["structure"]

    final_count = 0
    for site in structure:
        if site.specie.symbol == "Li":
            dz = (site.frac_coords[2] - layer_z + 0.5) % 1.0 - 0.5
            if abs(dz) < Z_TOLERANCE:
                final_count += 1
    if final_count != target_count:
        raise RuntimeError("Layer count mismatch")
    print(f"z≈{layer_z:.3f}: {current_count} -> {final_count} Li")

structure.remove_oxidation_states()
Poscar(structure, sort_structure=False).write_file(OUTPUT_FILE)

print("Wrote", OUTPUT_FILE)
