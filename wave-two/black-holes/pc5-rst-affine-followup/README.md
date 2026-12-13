# RST sharp affine-translation obstruction

This is a substantive follow-up comment for [PC-5 issue #692](https://github.com/OpenRSI-Foundation/physics-commons/issues/692). It does not re-submit the already-posted ordinary-current loss/recovery result. It records a separate representation-theoretic obstruction for the exact sharp RST seam state.

## Result

For the sharp RST stitched spectator-current state, the two open outgoing branches are locally normal but their shrinking-collar cross covariance tends to zero. With $M=P=8$, the join data are

\[
u_E=29.92055845832015,\quad v_-=-3.4657359027997394,\quad v_+=28.53426409720026.
\]

For every nonzero ordinary outgoing affine translation $\alpha_t$, the sharp state and its translate have norm distance two. Therefore the exact sharp state cannot be normal in any representation in which the same global outgoing affine translations are implemented by a strongly continuous unitary group. A direct-integral seam label does not repair positive energy: if $Q$ is central and $U(t)QU(t)^*=Q+tI$, then $V(k)H_uV(k)^*=H_u+kI$, so the spectrum is all of $\mathbb R$ and $H_u$ is not semibounded.

The statement is intentionally narrower than a claim about the physical endpoint dynamics. The prior #692 decoder result remains conditional on joint access to the stated current and stress algebras; this follow-up says that a literal globally outgoing, positive-energy affine representation of the exact sharp seam is unavailable.

## Contents

- `proof-excerpt.md`: self-contained proof skeleton and the exact hypotheses.
- `claims.md`: proved, measured, and not-claimed statements.
- `prior-art.md`: sources opened and how they relate.
- `checks/output.txt`: source-level consistency checks and the benchmark numbers.
- `issue-comment.md`: exact comment text with `MATERIALS_BASE` placeholder.
- `trace/`: selected redacted trajectory of the source and policy checks.

No automated checker exists for PC-5. The supplied proof excerpt is the checkable artifact; all numerical values are copied from the source note and are not used as a substitute for the representation argument.
