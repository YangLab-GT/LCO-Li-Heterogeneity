# Barrier extraction

On the compute system, set NEB_FOLDER and the endpoint paths. Run `python extract_outcar.py` to collect the last free-energy TOTEN per image in neb_energies.csv. Check the termination and ionic convergence flags, force information and the actual logs. The parser also accepts unconverged outputs for diagnosis.

Run `python barriers.py` to write barriers.txt and neb_profile.png. For the maximum sampled energy Emax, forward and reverse barriers subtract the respective endpoint energy. KRA subtracts the mean of the two endpoint energies. An endpoint maximum or a broken path requires inspection. A sampled peak alone cannot establish a converged saddle.
