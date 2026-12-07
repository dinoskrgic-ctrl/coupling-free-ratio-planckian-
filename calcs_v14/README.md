# v14d calculations (2026-12-02)

- `n3_band_optics.py` -> `n3_band.txt`: extended-Drude rate of the conformal bath (lambda = 0.40) on the LSCO tight-binding band of Michon et al. 2023 (t = 0.3 eV, t'/t = -0.17, n = 0.76) and on a flat band, cutoff Lambda = 0.4, 1, 4 eV, local self-energy bubble without vertex corrections. Slope fits at hbar w / kT = 20-80 and 20-40.
- `n3_mass.py` -> `n3_mass.txt`: lambda from the ln T slope of the low-frequency optical mass (0.39-0.41 for input 0.40).
- `route2.txt`: Route 2 from the resistivity slope, band systematics, quasi-elastic fraction, optical/dc geometry check.

Run from a writable folder (the project mount is noexec): `python3 n3_band_optics.py`.
