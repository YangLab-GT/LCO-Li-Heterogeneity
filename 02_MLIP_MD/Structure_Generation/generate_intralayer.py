"""Generate Li vacancy arrangements in regions within each Li layer. Edit the parameters below before running."""

from pathlib import Path
from pymatgen.core import Structure, Species
from pymatgen.io.vasp import Poscar
from pymatgen.transformations.standard_transformations import OrderDisorderedStructureTransformation

INPUT_FILE = "../Parent_Structure/CONTCAR_x1_recovered"
LAYER_Z = [0.0, 1/3, 2/3]
Z_TOLERANCE = 0.08
LI_LEFT_PER_REGION = [12, 11, 10]

B_RANGES = [
    [(0.00, 0.20), (0.30, 0.51), (0.65, 0.84)],
    [(0.05, 0.30), (0.30, 0.60), (0.60, 0.90)],
    [(0.00, 0.30), (0.35, 0.65), (0.70, 1.00)],
]
OUTPUT_FILE = "POSCAR_intralayer"
OUTPUT_SITES = "remaining_parent_sites.txt"
# =======================================================

structure = Structure.from_file(INPUT_FILE)
parent = structure.copy()
structure.add_oxidation_state_by_element({"Li": 1, "Co": 3, "O": -2})
li_species = Species("Li", 1)
ordering = OrderDisorderedStructureTransformation()
if Path(OUTPUT_FILE).exists() or Path(OUTPUT_SITES).exists():
    raise FileExistsError("Output already exists")

for layer_index, layer_z in enumerate(LAYER_Z):
    for region_index, (b_min, b_max) in enumerate(B_RANGES[layer_index]):
        li_indices = []
        for index, site in enumerate(structure):
            if site.specie.symbol == "Li":
                dz = (site.frac_coords[2] - layer_z + 0.5) % 1.0 - 0.5
                b = site.frac_coords[1] % 1.0
                if abs(dz) < Z_TOLERANCE and b_min <= b <= b_max:
                    li_indices.append(index)

        target_count = LI_LEFT_PER_REGION[region_index]
        current_count = len(li_indices)
        if current_count == 0 or not 0 < target_count <= current_count:
            raise ValueError("Insufficient Li sites in region")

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
                b = site.frac_coords[1] % 1.0
                if abs(dz) < Z_TOLERANCE and b_min <= b <= b_max:
                    final_count += 1
        if final_count != target_count:
            raise RuntimeError("Region count mismatch")
        print(f"Layer {layer_index+1}, region {region_index+1}: {final_count} Li")

structure.remove_oxidation_states()
Poscar(structure, sort_structure=False).write_file(OUTPUT_FILE)

final_li = [site for site in structure if site.specie.symbol == "Li"]
remaining_sites = []
for index, site in enumerate(parent):
    if site.specie.symbol == "Li":
        if any(site.distance(other) < 1e-5 for other in final_li):
            remaining_sites.append(index + 1)
with open(OUTPUT_SITES, "w") as output:
    output.write("Remaining Li sites in original parent (1-based):\n")
    output.write(str(remaining_sites) + "\n")

print("Wrote", OUTPUT_FILE)
