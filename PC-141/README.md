# A spin-two spectral criterion and a directional SU(2) lattice bound

The [continuum criterion](continuum-criterion.md#main-result) proves a gap of at least $c_*\Delta_2$, with $c_*>1/4$, given a positive spin-two threshold and the explicit Wightman, vacuum, stress and Ward-identity hypotheses. Establishing those hypotheses and the threshold in continuum Yang–Mills is open.

The [lattice note](directional-lattice-bound.md#main-result) proves a direction-dependent one-link chordal Wasserstein bound, attained in perpendicular directions. Its transverse extremum refines the known one-link quarter bound away from zero source. It leaves the single-link Dobrushin coupling ceiling unchanged. The coupling range $\beta<2/9$, the known transfer bound and the gauge-fixed ranges are credited to earlier work.

- Run `uv run --with mpmath==1.3.0 python check_continuum_constant.py` for the continuum constant and its interval comparison.
- Run `uv run --with python-flint==0.9.0 python iso_cert.py --k0 0 --kmax 2.0 --dk 0.0125 --nr 16 --nt 32 --out certificate-replay.json` for the lattice certificate. The script emits machine metadata. The included [certificate](certificate.json) omits that metadata.

[Clay problem statement](https://www.claymath.org/millennium/yang-mills-the-maths-gap/) · [Bhattacharjee–Bhattacharya](https://zenodo.org/records/23487516) · [Mihajlovic](https://arxiv.org/abs/2611.11534) · [Physics Commons statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141)
