# Loaded JT C28 receiver proposal

This package drafts a new OpenRSI problem. It fixes one known input and one
loaded C28 receiver, then asks for a rigorous continuum Choi-sign certificate
or a rigorous countercertificate.

The package labels three evidence levels:

* exact facts conditional on the free-matter JT continuum model, including the
  source-off replacement target and commuting bounded gates;
* conditional C28 implications, including the joint \(W>3.47\times10^{-11}\)
  strict-PPT criterion and the reciprocal detector threshold;
* finite frozen-history and quadrature baselines, which do not certify the
  continuum sign.

## Reproduce the portable check

From this directory, run:

    python3 -B checks/verify_receipt.py

The full captured output is in check_output.txt. The checker only validates the
arithmetic and scope labels in checks/c28_receipt.json. It does not certify the
open continuum Choi sign.

## Fixed receiver

receiver_spec.json records the declared continuum ingredients, the base-109
three-pulse aperture weights, and the finite baseline parameters. The finite
nodes, primary degree, particle ceiling and radial points are explicitly marked
as comparison settings rather than part of the continuum definition.

## Evidence and limitations

proof.md extracts the source-off theorem, the C28 joint determinant criterion,
the reciprocal/Gram thresholds, and the remaining signed-history obligations.
The redacted trace records the actual local baseline replay. No finite
partial-transpose eigenvalue is promoted to a continuum claim.
