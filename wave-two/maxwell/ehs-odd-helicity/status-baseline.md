# Archived baseline: EHS table correction (not an open-problem claim)

This note is a literature/status contribution to attach to the odd-helicity proposal. It must not
be advertised as an unsolved problem or as a solution to an unrelated Commons entry.

## Correction

The EHS journal paper prints the two-loop 1PR reducible columns using the un-halved contraction
$H\cdot H$. The exact-rational reproduction has two independent routes:

1. EHS Eqs. (tildec) and (decomp) reproduce all 10 printed reducible entries in each of their
   spinor and scalar tables, and their totals equal irreducible plus reducible.
2. Independent proper-time expansion through $F^{16}$ reproduces EHS one-loop coefficients and,
   after forming $H\cdot H$, reproduces every printed reducible entry.

The isotropic/Gies–Karbstein prescription is $\tfrac12H\cdot H$. Therefore the corrected
reducible column is exactly one half of the EHS printed column, with the irreducible column
unchanged. The source gives the complete corrected spinor/scalar tables through EHS's orders and
new reducible coefficients through $F^{16}$.

Representative eight-field spinor $\mathcal G^4$ ratios, in units of $\alpha/\pi$, are:

| contribution | ratio |
|---|---:|
| irreducible | $119237/15960$ |
| EHS-implied reducible | $-91/285$ |
| corrected reducible | $-91/570$ |
| corrected total | $116689/15960\approx1.6983\%$ |

The halved contraction reproduces Gies–Karbstein v4 Eq. (1PRwf), including weak-field coefficients
$32/45$ and $14/45$. It also reproduces all sixteen Gupta–Thalapillil scalar-QED coefficients;
the un-halved result is twice those values.

## Exact amplitude boundary

For every even-$K$ helicity split, the duality identities imply
$$
4\,q_\mu(H_S)^{\mu\alpha}(H_{S^c})^\nu{}_{\alpha}q_\nu/q^2
=H_S\cdot H_{S^c}.
$$
Thus the full even-helicity exchange equals the multilinear expansion of
$\tfrac12H\cdot H$, independently of a constant-field limiting prescription. This is why the
table correction is a definite baseline, not a vague prescription choice.

For odd $K$, each split pairs self-dual and anti-self-dual tensors. The local term vanishes, but
the mixed product is symmetric and traceless and can have a nonzero $1/q^2$ pole. The exact
six-photon certificate in proof.md establishes nonzero residues for $K=1,3,5$ in both physical
spinor and scalar weak-field vertices.

## Status and limits

The local source's INSPIRE search recorded no EHS erratum as of 2026-11-26, but that search was not
exhaustive and the published paper's correction status should be rechecked before any status-only
contact. No author contact has been made by this lane. The correction is theoretical and does not
measure QED vacuum magnetic birefringence; in particular it does not solve PC-376.
