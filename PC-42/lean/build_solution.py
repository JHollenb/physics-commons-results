"""Build the one-file PC-42 submission from the exact interface and our modules."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import re


REFERENCE = (
    "https://raw.githubusercontent.com/youn34756-ship-it/PC-42/"
    "7facc36cad10b42a2173d33243d4f1f55fc1d1d7/submission/Solution.lean"
)
REFERENCE_HASH = "e7fc722179e22c7c8e09c6cf79661a90d0847c5ccf7738e9faa83089f6b90e17"
INTERFACE_END = b"end PC000042\nend\n"
MODULES = (
    "FullShift", "RegisteredBridge", "FiniteDependence", "FlatPullback", "AffineRigidity",
    "CutRigidity", "ParabolicChart", "ParabolicProfile", "ParabolicMarkers", "ParabolicDomain",
    "ParabolicBoundary", "ParabolicPeaks", "ParabolicRotation", "ParabolicAnchorAlgebra",
    "ParabolicClassification", "ParabolicMetric", "ParabolicShiftIsometry",
    "ParabolicInverseJac", "ParabolicCurvature", "ParabolicConjugation", "ParabolicOrigin", "OriginFinish",
    "CyclicBridge", "ParabolicAssembly", "Final",
)


def verified_interface(reference):
    if sha256(reference).hexdigest() != REFERENCE_HASH:
        raise ValueError("The public Lean interface source has an unexpected hash")
    prefix, end, _ = reference.partition(INTERFACE_END)
    if not end:
        raise ValueError("The public Lean interface end marker is missing")
    return re.sub(r"^/- PC-42 submission.*?-/\n", "", (prefix + end).decode(), flags=re.M | re.S)


def assemble(source_dir, interface):
    imports = re.findall(r"^import .*", interface, flags=re.M)
    interface = re.sub(r"^import .*\n", "", interface, flags=re.M)
    output = [
        "/- Independent Lean solution of PC-42, using the registered coordinate convention.",
        "   The separately pinned audited submission is used to cross-check the interface. -/",
        "\n".join(imports),
        "section RegisteredCoordinateDefinitions",
        interface.strip(),
        "end RegisteredCoordinateDefinitions",
        "noncomputable section",
    ]
    for module in MODULES:
        source = (source_dir / f"{module}.lean").read_text()
        source = re.sub(r"^import .*\n", "", source, flags=re.M)
        source = re.sub(r"^noncomputable section\n", "", source, flags=re.M)
        output.extend((f"\nsection Module{module}\n", source.strip(), f"\nend Module{module}\n"))
    output.append("end\n")
    return "\n".join(output).encode()


def build(source_dir, reference):
    return assemble(source_dir, verified_interface(reference))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    interface_group = parser.add_mutually_exclusive_group()
    interface_group.add_argument("--reference", type=Path, help="use a downloaded copy of the pinned public reference")
    interface_group.add_argument("--interface", type=Path, help="use the included independent rendering of the interface")
    args = parser.parse_args()
    if args.interface:
        result = assemble(args.source_dir, args.interface.read_text())
    else:
        if args.reference:
            reference = args.reference.read_bytes()
        else:
            with urlopen(REFERENCE, timeout=30) as response:
                reference = response.read()
        result = build(args.source_dir, reference)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(result)
    print(f"SHA-256 {sha256(result).hexdigest()}")


if __name__ == "__main__":
    main()
