# Large-cell structures and molecular dynamics

The [parent](Parent_Structure/README.md) has 108 Li, 108 Co and 216 O. Compare [bulk](Bulk/README.md), [interlayer](Interlayer/README.md) and [intralayer](Intralayer/README.md) initial states using [systems.csv](../systems.csv). Use Li count divided by 108 for exact average x.

The [generators](Structure_Generation/README.md) demonstrate vacancy placement. Use initial.data for the starting geometry. Ten cases include a pre-relaxation POSCAR and VASP input templates. The large-cell templates use PBE, a 520 eV cutoff, a 1 × 1 × 1 Monkhorst–Pack mesh and an electronic convergence threshold of 10⁻⁴ eV. Use the PAW species order in Parent_Structure/POTCAR.spec.

See the [LAMMPS template](LAMMPS_Template/README.md) for thermostat settings, sampling and replicate settings. No trained potential is distributed.
