# The Volume of a Small Causal Diamond in Vacuum: Corrected Weyl-Squared Coefficients

[Full paper](volume-correction-paper.md) · Jacob Hollenbeck · draft 2026-11-26

This short paper is written for relativists. It corrects the leading vacuum term in the volume of a small causal diamond (Alexandrov interval) $I^+(p)\cap I^-(q)$, the set of events in the chronological future of $p$ and the chronological past of $q$. That term was given in Eq. 79 of J. Wang, *Geometry of small causal diamonds*, Phys. Rev. D 100, 064020 (2019), arXiv:1904.01034.

## Result

In a four-dimensional vacuum spacetime, let $l$ be half the proper duration of the central geodesic. Let $E$ and $B$ be the electric and magnetic parts of the Weyl tensor at the midpoint, measured in the rest frame of that geodesic. Then

$$
V=\frac{2\pi}{3}l^4\Big[1+l^4\Big(\frac{17}{630}E^2+\frac1{210}B^2\Big)+O(l^6)\Big]
=\frac{2\pi}{3}l^4\Big[1+\frac{l^4}{63}W+\frac{l^4}{720}C_{abcd}C^{abcd}+O(l^6)\Big],
$$

where $W=E^2+B^2$ is the Bel–Robinson superenergy density and $C_{abcd}$ is the Weyl tensor. Wang's Eq. 79 gives $127/4725$ and $1/105$, and his $B^2$ coefficient is exactly twice the correct value. The difference comes from two steps in his derivation:

1. **Eq. 76 to 77.** The $r^2t^2$ term of the volume element does not follow from Eq. 76. Its angular trace should be $3H^2=6B^2$, with the $E$ terms cancelling; Eq. 77 gives $4E^2+3H^2$.
2. **Eq. 78 to 79.** The $H^2$ coefficient does not follow from Wang's own inputs. Those give $3(d+2)(d+6)$; Eq. 79 prints $6(d+2)(d+6)$; the correct value is $3(d+2)(d+6)$.

The corrected general-$d$ numerator, over $90(d-1)(d+1)(d+2)(d+3)(d+4)$, is

$$
(d+2)(7d^2+44d+58)E^2+3(d+2)(d+6)H^2-\tfrac32(d+2)D^2 .
$$

## What is checked, and how

Each claim in the paper is checked by a script in `checks/` using exact SymPy arithmetic, except for one numerical quadrature in `check_planewave_exact.py`. The outputs of the run reported in the paper are in `checks/out/`. "Argued" means the paper gives a proof sketch and no computation.

| Claim | Script | Status |
|---|---|---|
| Riemann-normal-coordinate metric coefficients $-\frac13,-\frac16,\frac2{45},-\frac1{20}$ (fitted, unique) | `check_rnc_coefficients.py` | computed (3D Lorentzian test metric) |
| $E^2$, $B^2$ algebra; $17E^2+3B^2=10W+\frac78C^2$ in two frames | `check_weyl_algebra.py` | computed |
| Cone shift $e_2=E_{nn}/6$; $\langle e_4+e_2^2\rangle(w)$; boundary term $E^2/36+B^2/225$; Wang Eq. 74 agrees | `check_boundary.py` | computed |
| $\sqrt{-g}$ equals Wang Eq. 76; Eq. 77's $r^2t^2$ trace is $4E^2+3H^2$ but should be $3H^2$; volume-element term $-E^2/1260+B^2/3150$ | `check_jacobian_wang77.py` | computed |
| Cubic coordinate term contributes zero | `check_parity_cubic.py` | computed |
| Total $17/630$, $1/210$, no $E\cdot B$ term; edge term zero | `check_volume_generic.py` | computed (6 random Weyl tensors, 3 held out) |
| Plane wave, exact Brinkmann route: $V/V_{\rm flat}=1+\kappa^2\tau^4/1008$ | `check_planewave_exact.py`, `check_planewave_rnc.py` | computed |
| Schwarzschild, static and boosted frames: $\alpha=17/630$, $\beta=1/210$; $\nabla\nabla R$ contributes 0; tangential-boost formula | `check_schwarzschild.py` | computed |
| Wang's Eqs. 74 and 77 integrate to his Eq. 79 except the $H^2$ term; identities (11b)–(11f) correct in $d=4,5$ | `check_wang_general_d.py` | computed |
| Corrected general-$d$ formula agrees with the full pipeline at $d=5$ | `check_general_d5.py` | computed (without the $\nabla\nabla C$ term) |
| $\nabla\nabla C$ contributes zero for $d\ge5$ | none | argued only |
| Order-$l^2$ volume and edge area match Gibbons–Solodukhin; fixed-speed rank 9, plus edge area gives 10 | `check_ricci_order.py` | computed |
| No published correction of Wang's coefficients found | INSPIRE citations (19), Crossref, arXiv versions, 2026-11-26 | literature search |

## Running the checks

From the directory containing this README:

```sh
sh checks/run_all.sh
```

This runs the 12 `check_*.py` scripts one at a time, writes each script's output to `checks/out/<name>.txt`, and prints one line per script. It takes about 4 minutes in total on an M3 Pro, and the slowest script is `check_general_d5.py` at 76 s. Requirements are Python 3.10+, SymPy 1.14 and mpmath; the exact versions used are in `checks/out/versions.txt`.

Expected output is 12 lines of the form `<script> PASS <time>`. Times from the reported run:

```
check_rnc_coefficients PASS 36s
check_weyl_algebra PASS 1s
check_boundary PASS 9s
check_jacobian_wang77 PASS 4s
check_parity_cubic PASS 9s
check_volume_generic PASS 40s
check_planewave_rnc PASS 1s
check_planewave_exact PASS 10s
check_schwarzschild PASS 28s
check_wang_general_d PASS 1s
check_general_d5 PASS 76s
check_ricci_order PASS 24s
```

A failing script prints `FAIL`, and a script that crashes prints `ERROR`. Running `run_all.sh` overwrites `checks/out/`. Each script also runs on its own with `python3 checks/<name>.py`; its output contains a line with `PASS` or `FAIL`. The two fastest checks, `check_weyl_algebra.py` and `check_wang_general_d.py`, take about 1 s each and are a quick smoke test.

### What each script checks

| Script | Time | What it checks |
|---|---|---|
| `check_rnc_coefficients.py` | 36 s | The four numerical coefficients of the Riemann-normal-coordinate metric expansion (paper Eq. 2.3), fitted from the exponential map of a generic metric. |
| `check_weyl_algebra.py` | 1 s | The algebraic identities of Eq. 2.2 for random $E,B$ in two frames; $17E^2+3B^2=10W+\frac78C^2$; the trace facts used in Sec. 7.1. |
| `check_boundary.py` | 9 s | The light-cone boundary shifts (Eqs. 3.4–3.6), including agreement of Wang's Eq. 74 with our angular averages. |
| `check_jacobian_wang77.py` | 4 s | The volume element (Eqs. 3.7–3.11) against Wang's Eqs. 76 and 77, including the trace $4E^2+3H^2$ versus $3H^2$. |
| `check_parity_cubic.py` | 9 s | That the cubic term of the metric expansion contributes zero to the volume at first order. |
| `check_volume_generic.py` | 40 s | The full volume pipeline on six random vacuum Weyl tensors: total $17/630$, $1/210$, with no $E\cdot B$ term. |
| `check_planewave_rnc.py` | 1 s | The coordinate pipeline on plane-wave curvature: total $1/63$ in units of $\kappa^2l^4$. |
| `check_planewave_exact.py` | 10 s | The exact plane-wave volume (Eqs. 4.2–4.4) with no coordinate expansion, plus a numerical quadrature. |
| `check_schwarzschild.py` | 28 s | Schwarzschild in a static and a boosted frame: both coefficients separately, the $\nabla\nabla R$ term, and Eq. 5.1. |
| `check_wang_general_d.py` | 1 s | Integration of Wang's Eq. 78 in general $d$ (Eq. 6.2), the one-term disagreement with his Eq. 79, and the corrected Eq. 6.3. |
| `check_general_d5.py` | 76 s | The full pipeline in five dimensions against Eq. 6.3 (without the $\nabla\nabla C$ term). |
| `check_ricci_order.py` | 24 s | The order-$l^2$ volume and edge area against Gibbons–Solodukhin, and the rank statements of Sec. 7.2. |

## Files

- `paper.md`: the manuscript.
- `checks/acd.py`: four-dimensional pipeline (coordinate metric, world-function cones, edge, volume element).
- `checks/acd_d.py`: the same pipeline in general dimension, used for the $d=5$ test.
- `checks/check_*.py`: one script per claim; see Appendix A of the paper.
- `checks/run_all.sh`: runs all checks sequentially.
- `checks/out/`: outputs from the run reported in the paper.

## Provenance

This paper was adapted from an earlier working directory and its checks were rerun here with fixes. Three things changed:

- The Schwarzschild boosted-frame check now uses exact rationals throughout. The earlier script passed exact values through `sympy.nsimplify`, which turned some large rationals into radicals.
- Identity (11f) of arXiv v2 is correct as printed, as $\tfrac32D^2+E^2$. An earlier note had misread it from a text extraction.
- We added the coordinate-coefficient fit, the parity check, the exact plane-wave script, and the $d=5$ and order-$l^2$ tests.
