# Pristine small-cell relaxation

Copy the parent POSCAR, INCAR.template as INCAR and KPOINTS to a clean VASP run directory. Assemble the PAW_PBE datasets listed in POTCAR.spec in element order with your licensed installation. Check magnetic initialization and electronic and ionic convergence.

The Methods values are PBE, 520 eV cutoff, 4 × 4 × 1 Monkhorst–Pack sampling and 1e-5 eV electronic convergence. Use a fixed common cell for endpoint preparation. Supply a verified relaxed CONTCAR for the vacancy search and CSM analysis.
