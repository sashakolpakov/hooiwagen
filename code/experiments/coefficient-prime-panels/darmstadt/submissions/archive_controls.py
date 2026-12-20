"""Archive the signed stage outputs from the optional campaign-root control receipts."""

import json
import re
from pathlib import Path

from verification import Basis, digest, wire_bytes


_NAME = re.compile(r"(\d+)-(\d+)-(\d+)-(cold|trial|svp)\.json")


def _cold(run):
    setup = ", ".join(f"{Path(s['cmd'][0]).name} {s['cpu']} CPU s" for s in run["setup"])
    clocks = (f"Setup {setup}. Sieve {run['stock_cpu']} CPU s, literal read "
              f"{run['literal_read_cpu']} CPU s, phase read {run['extra_phase_cpu']} CPU s. "
              f"Complete run {run['total_cpu']} CPU s, {run['wall']} wall s, "
              f"{run['labels']} terminal labels.")
    for field in ("stock", "phase"):
        hit = run[field]
        rotation = hit["rotation"]
        if field == "stock":
            if rotation != 0 or hit["source_word"] != hit["word"]:
                raise ValueError("literal stock output differs from its source word")
            method = "Full-rank stock sieve, literal terminal readout"
        else:
            method = "Full-rank stock sieve, terminal cyclotomic rotation comparison"
        yield hit, method, field == "phase", f"{field}.word, selected rotation {rotation}. {clocks}"


def _trial(run):
    for i, arm in enumerate(run["arms"]):
        clocks = (f"Arm reduction and verification {arm['reduce_and_verify_cpu']} CPU s, "
                  f"postprocessing {arm['postprocess_cpu']} CPU s, {arm['wall']} wall s. "
                  f"Complete sequential trial {run['total_cpu']} CPU s, {run['total_wall']} wall s.")
        for field in ("raw", "phase"):
            recipe = f" Row and phase recipe {json.dumps(arm['phase_recipe'])}." if field == "phase" else ""
            method = f"{arm['source']}, {field} minimum"
            yield arm[field], method, field == "phase", f"arms[{i}].{field}.word.{recipe} {clocks}"


def _svp(run):
    stages = run["stages"]
    clocks = " ".join(f"{s['name']}: exit {s['exit']}, {s['cpu']} CPU s "
                      f"(limit {s['cap']}), {s['wall']} wall s, "
                      f"{'signed result' if 'best' in s else 'no signed result'}."
                      for s in stages)
    for i, stage in enumerate(stages):
        if "best" in stage:
            if stage["exit"] != 0 and (stage["name"], stage["exit"]) != ("bkz", 8):
                raise ValueError(f"unexpected signed result for {stage['name']} exit {stage['exit']}")
            method = f"Stock comparator, {stage['name']} stage output"
            note = f"stages[{i}].best.word. {clocks}"
            yield stage["best"], method, False, note


def control_documents(folder):
    """Yield (document, directory, source label) tuples for registry.ingest."""
    folder = Path(folder).resolve()
    formats = {"cold": ("key", "original_sha256", _cold),
               "trial": ("instance", "wire_sha256", _trial),
               "svp": ("key", "hnf_sha256", _svp)}
    for path in sorted(folder.glob("*.json")):
        match = _NAME.fullmatch(path.name)
        if match is None:
            continue
        key = list(map(int, match.groups()[:3]))
        rank, index, seed = key
        key_field, hash_field, outputs = formats[match[4]]
        data = path.read_bytes()
        run = json.loads(data)
        if run[key_field] != key:
            raise ValueError(f"receipt fixture disagrees with filename: {path.name}")
        label = f"{rank}-{index}-{seed}"
        fixture = folder / "originals" / f"{label}.hnf.gz"
        if not fixture.is_file():
            fixture = folder / f"{label}.hnf"
        basis = Basis.read(wire_bytes(fixture))
        if basis.sha != run[hash_field] or (basis.rank, basis.index, basis.seed) != tuple(key):
            raise ValueError(f"organizer fixture or digest mismatch: {path.name}")
        origin = dict(index=index, seed=seed, hnf=str(fixture), hnf_sha=basis.sha,
                      source=str(path), source_sha=digest(data), disposition="research",
                      attribution="Organizer HNF. Hooiwagen acquired and checked these control outputs.")
        for hit, method, uses_phase, note in outputs(run):
            q, first = basis.verify(hit["word"], hit["q"])
            first_field = "t0" if match[4] == "cold" else "hnf_t0"
            if str(first) != str(hit[first_field]):
                raise ValueError(f"recorded first HNF coefficient mismatch: {path.name}")
            doc = dict(origin, word=hit["word"], q=q, method=method, note=note,
                       ideal_use="yes" if uses_phase else "no")
            yield doc, folder, str(path)
