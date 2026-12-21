# Generate example cells

Run `python build_parent.py` for a 3 × 3 × 1 expansion of the small cell. This is a reconstruction. The two vacancy scripts instead read the recovered relaxed parent.

Run `python generate_interlayer.py` or `python generate_intralayer.py` for example C2 targets. The first orders vacancies within each layer. The second uses layer-specific fractional b ranges and saves one-based retained parent sites. Set populations and bounds at the top of each script. Check final site counts, especially at periodic boundaries, and relax new structures before MD. Ordering searches can be expensive.
