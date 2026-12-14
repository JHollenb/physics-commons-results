# Sign of the partial transpose for the loaded C28 JT receiver

The [problem](proposal.md) fixes a single protocol with three weighted pulses for Alice and three for Bob. The laboratory gates act on the full Hilbert space. The opening acts inside the joint energy corner and is the identity outside it. The [specification](receiver_spec.json) records the parameters and conventions.

The [analytic baseline](proof.md) gives the exact source-off state, the parity reduction and an error criterion. The least partial-transpose eigenvalue for the source-on continuum channel may be negative, zero or positive. Its sign remains open.

## Reproduce the checks

Run the following with Python 3 from this directory.

~~~sh
python3 -B checks/verify_receipt.py
~~~

The [script](checks/verify_receipt.py) checks the source-off filter supports and the partial-transpose test on five exact qubit examples. The [receipt](checks/c28_receipt.json) contains the examples and their expected signs. The [recorded output](check_output.txt) describes the scope of the checks.

## Revision history

The earlier numerical calculation used two unit-weight pulses for Alice and three weighted pulses for Bob. This revision follows the three-pulse schedule on both sides specified in the original proposal. It supersedes the earlier one-sided sign target, the proposed polarized shortcut and all numerical thresholds for that older calculation. The earlier results are preserved in repository history.
