# CI-NEB path preparation

Reference_Paths provides two example paths at x = 6/12 and 8/12. Folders 00 and 08 contain the endpoints.

Run `python make_images.py` to create a separate minimum-image linear interpolation in NEB_images from the x0.67 endpoints. Review the moving Li, constraints, short contacts and path direction. A tetrahedral waypoint requires independent geometric identification. If using two legs, avoid double counting the waypoint and use one energy reference.

For a VTST-enabled VASP installation, place INCAR.template as INCAR, KPOINTS and your licensed POTCAR in the path root. Seven moving images plus two endpoints give nine structures. The manuscript specifies PBE without Hubbard U. Compute consistent endpoint energies separately and inspect convergence for all images.
