# Package-local reproduction

Dependencies: Python 3 and the top-level requirements.txt.

The package includes the three replay drivers and their four imported source modules. From this
folder run:

    python3 -B quantum_clock_continuum.py
    python3 -B quantum_clock_geometry.py
    python3 -B canonical_clock_predictions.py

The JSON receipts in this folder are the archived outputs of these drivers. The concise observed
values and assertion status are in out.txt. These scripts are finite-cutoff replays, not an
independent checker for the continuum theorem.
