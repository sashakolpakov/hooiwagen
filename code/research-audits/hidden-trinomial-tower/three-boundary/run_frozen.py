"""Replay the byte-preserved protocol using its archived native definitions."""

import hashlib
import importlib.util
import json
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    directory = Path(__file__).resolve().parent
    manifest = json.loads((directory / "ARCHIVE.json").read_text())
    for entry in manifest["frozen_files"]:
        path = directory / entry["archived"]
        if digest(path) != entry["sha256"]:
            raise RuntimeError(f"Frozen file changed: {path}")

    frozen = directory / "frozen"
    protocol = json.loads((frozen / "protocol.json").read_text())
    if digest(frozen / "replay.py") != protocol["source_sha256"]:
        raise RuntimeError("Replay source differs from its frozen protocol")
    if digest(frozen / "native.gp") != protocol["native_sha256"]:
        raise RuntimeError("Native definitions differ from the frozen protocol")

    spec = importlib.util.spec_from_file_location(
        "frozen_trinomial_three_replay", frozen / "replay.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    # Relocate only the two filesystem bindings; the frozen algorithm and
    # its declared 4-to-3 dominance-gate substitution are unchanged.
    module.D = frozen
    module.native = frozen / "native.gp"
    recognition = module.run(protocol["cases"])
    boundary = module.boundary()
    result = {
        "protocol_sha256": digest(frozen / "protocol.json"),
        "recognition": recognition,
        "boundary_shell": boundary,
    }
    print(json.dumps(result, indent=2))
    if not all(row["status"] == "pass" for row in recognition):
        raise RuntimeError("A frozen recognition case failed")
    if not boundary["complete_gp_shell_matches"]:
        raise RuntimeError("The independent boundary shell check failed")


if __name__ == "__main__":
    main()
