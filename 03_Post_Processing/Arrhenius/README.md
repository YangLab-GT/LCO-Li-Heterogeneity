# Activation energies · Figure 4 and Table 1

Run `python fit.py runs/*/trajectory_D.csv` for one system and one Li population. Each input row contains T_K, replicate and D_cm2_s. Use ten independent replicates at each temperature. Investigate nonpositive estimates before fitting.

The arithmetic mean and sample standard deviation at each temperature are saved in diffusivity_by_T.csv. The fit uses ln(mean D) against 1000/T. The plot shows mean D on a logarithmic scale with standard deviation error bars. The script resamples trajectories within each temperature 100,000 times. fit.csv reports activation energy and its bootstrap standard deviation in meV, plus the prefactor in cm²/s.
