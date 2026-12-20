"""Export the selected Approx-SVP entries for manual submission."""

from contextlib import ExitStack
from datetime import date
from decimal import Decimal, localcontext
import fcntl
from hashlib import sha256
import json
from math import isqrt
import os
from pathlib import Path
import re
import shutil
import tempfile
from zipfile import BadZipFile, ZIP_STORED, ZipFile, ZipInfo


FORMAT = "hooiwagen.darmstadt.submission-kit.v1"
VECTOR_NAME = re.compile(r"rank-[1-9]\d*_index-[1-9]\d*_seed-(?:0|[1-9]\d*)\.txt")
FORM = "https://www.latticechallenge.org/ideallattice-challenge/submission.php"
STANDINGS = "https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php"
REVIEW_FORMAT = "hooiwagen.darmstadt.dual-hall-review.v1"
REVIEW_MEMBER = re.compile(
    r"(?:SVP|Approx-SVP)/rank-[1-9]\d*/index-[1-9]\d*/seed-(?:0|[1-9]\d*)/(?:vector|form)\.txt"
    r"|CERTIFIED-CUTOFF-COMMENTS\.csv"
)
HALL_LINKS = {
    "SVP": "https://www.latticechallenge.org/ideallattice-challenge/svphalloffame.php",
    "Approx-SVP": STANDINGS,
}


def _json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n").encode()


def _validated_entry(row, rank, index, seed, filename):
    vector_text = row["vector_text"]
    vector = [int(x) for x in vector_text.strip()[1:-1].split()]
    canonical = "[" + " ".join(map(str, vector)) + "]\n"
    q, cutoff = int(row["q"]), int(row["cutoff"])
    if (len(vector) != rank or vector_text != canonical or not 0 < q <= cutoff
            or sum(x * x for x in vector) != q):
        raise ValueError(f"Vector, norm, or Approx cutoff mismatch for {filename}")
    if not re.fullmatch(r"[0-9a-f]{64}", row["hnf_sha"]):
        raise ValueError(f"Invalid HNF digest for {filename}")
    if row["ideal_use"] not in {"yes", "no", "mixed", "unknown"}:
        raise ValueError(f"Invalid ideal-use declaration for {filename}")
    vector_bytes = vector_text.encode("ascii")
    entry = {key: row[key] for key in ("id", "hnf_sha", "method", "ideal_use",
                                         "note", "link", "attribution")}
    for key in ("novelty", "source_sha", "organizer_status", "comparison", "dimension_origin",
                "submission_timing_sha", "repository_url", "certified_minimum_q",
                "minimum_certificate_id", "minimum_status"):
        if row.get(key):
            entry[key] = row[key]
    vector_hash = sha256(vector_bytes).digest()
    entry.update(rank=rank, index=index, seed=seed, q=str(q), cutoff=str(cutoff),
                 file=filename, vector_sha256=vector_hash.hex())
    # Match the registry's content identity independently of editable observations.
    entry["entry_sha256"] = sha256(bytes.fromhex(row["hnf_sha"]) + vector_hash).hexdigest()
    if re.fullmatch(r"[0-9a-f]{64}", row["id"]) and row["id"] != entry["entry_sha256"]:
        raise ValueError(f"Entry ID disagrees with its HNF and vector for {filename}")
    return entry, vector_bytes


def _make_kit(rows):
    contents = {}
    entries = []
    ranks = set()
    guide = [
        "Darmstadt Ideal Lattice Challenge — manual Approx-SVP submission kit",
        "",
        "Each signed vector comes from a reviewed end-to-end Hooiwagen",
        "acquisition. The list covers dimensions advertised for download or posted",
        "in either hall. Entries run from largest dimension to smallest.",
        "For each pending entry you choose to review:",
        "1. Review the dimension-wide Approx-SVP listings before uploading:",
        "   " + STANDINGS,
        "2. Open the organizer's submission form: " + FORM,
        "3. Enter the Index and Random Seed shown for that file. Paste its entire",
        "   bracketed line, including both brackets, in the Vector field.",
        "4. Supply your participant name and contact email. Review the ideal-structure",
        "   declaration for the full acquisition pipeline, and the method attribution",
        "   and contribution described in the organizer note. In the optional notes",
        "   field, paste that entry's Organizer note and any displayed Reference.",
        "   For mixed use, distinguish structural preparation from the later solver.",
        "   Confirm an unknown declaration with the participant before choosing a box.",
        "5. Submit the form yourself if you choose to enter that dimension.",
        "",
        "The squared cutoff is the largest qualifying integer for the named input.",
        "The organizer determines admission. All lengths below use the original",
        "coefficient order. Decimal lengths are rounded to three decimal places.",
    ]
    for row in sorted(rows, key=lambda item: int(item["rank"]), reverse=True):
        rank, index, seed = (int(row[key]) for key in ("rank", "index", "seed"))
        if rank < 1 or index < 1 or seed < 0 or rank in ranks:
            raise ValueError(f"Unexpected or duplicate index/seed at rank {rank}")
        ranks.add(rank)
        filename = f"rank-{rank}_index-{index}_seed-{seed}.txt"
        entry, contents[filename] = _validated_entry(row, rank, index, seed, filename)
        q, cutoff = int(entry["q"]), int(entry["cutoff"])
        entries.append(entry)
        with localcontext() as context:
            context.prec = max(32, len(str(cutoff)) + 8)
            length = format(Decimal(q).sqrt(), ".3f")
        status = str(entry.get("organizer_status", "")).strip() or "No matched posting recorded"
        archive_only = status.lower().startswith(("listed","accepted"))
        pending = status.lower().startswith("submitted")
        guide.extend([
            "", f"Rank {rank} — {filename}",
            f"Organizer status: {status}",
            ("Action: Archive copy. Skip upload for this listed vector." if archive_only
             else "Action: Pending submission. Keep the earlier receipt and await a response." if pending
             else "Action: Check the live table before using this file."),
            f"Index: {index}    Random Seed: {seed}",
            f"Squared norm: {q}    Squared Approx cutoff: {cutoff}    Length: {length}",
            f"Uses the structure of ideal lattices: {entry['ideal_use']}",
            f"Method: {entry['method']}", f"Attribution: {entry['attribution']}",
            f"Organizer note: {entry['note']}",
        ])
        if entry["link"].strip():
            guide.append(f"Reference: {entry['link'].strip()}")
        if entry.get("comparison") == "shorter_exact_display_tied":
            guide.append("The squared length improves the hall leader and the rounded score stays tied.")
        if "novelty" in entry:
            guide.append(f"Method novelty: {entry['novelty']}")
    if not entries:
        guide.append("No end-to-end Hooiwagen entry is pending for Approx-SVP in the current hall capture.")
    contents["START-HERE.txt"] = ("\n".join(guide) + "\n").encode()
    manifest = {"format": FORMAT, "entries": entries,
                "files": {name: sha256(body).hexdigest() for name, body in contents.items()}}
    contents["manifest.json"] = _json_bytes(manifest)
    return contents, manifest


def _write_zip(packed, contents):
    with ZipFile(packed, "w", compression=ZIP_STORED) as zip_file:
        for name, body in contents.items():
            info = ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            zip_file.writestr(info, body)


def _owned_files(body, expected_format=FORMAT, allowed_name=VECTOR_NAME):
    manifest = json.loads(body)
    if manifest.get("format") != expected_format or not isinstance(manifest.get("files"), dict):
        raise ValueError("The destination manifest belongs to another export")
    names = manifest["files"]
    if "START-HERE.txt" not in names or any(
        (name != "START-HERE.txt" and not allowed_name.fullmatch(name))
        or not re.fullmatch(r"[0-9a-f]{64}", digest) for name, digest in names.items()
    ):
        raise ValueError("Invalid generated-file inventory in destination manifest")
    return names


def _check_archive(path, expected_format=FORMAT, allowed_name=VECTOR_NAME):
    if path.is_symlink() or not path.is_file():
        raise FileExistsError(f"Archive destination is not a regular file: {path}")
    try:
        with ZipFile(path) as archive:
            names = _owned_files(archive.read("manifest.json"), expected_format, allowed_name)
            if sorted(archive.namelist()) != sorted([*names, "manifest.json"]):
                raise ValueError("modified member list")
            if any(sha256(archive.read(name)).hexdigest() != digest
                   for name, digest in names.items()):
                raise ValueError("modified archive contents")
    except (BadZipFile, KeyError, ValueError, TypeError, AttributeError) as exc:
        raise FileExistsError(f"Preserving unrelated or modified archive: {path}") from exc


def export_kit(rows, output_dir, archive_path):
    """Create a repeatable directory and flat ZIP, returning the manifest dictionary.

    The core selects and verifies the records. This adapter also validates their
    dimensions, serialization, grades and cutoff before replacing any generated file.
    The caller chooses one entry per eligible dimension.
    """
    contents, manifest = _make_kit(rows)
    out = Path(output_dir)
    archive = Path(archive_path)
    if out.is_symlink() or archive.is_symlink():
        raise ValueError("Use a real kit directory and archive destination")
    out = out.resolve()
    archive = archive.resolve()
    if archive == out or archive in [out / name for name in contents] or (
        archive.parent == out and VECTOR_NAME.fullmatch(archive.name)
    ):
        raise ValueError("Archive path conflicts with the kit")
    out.mkdir(parents=True, exist_ok=True)
    archive.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        # Exports sharing a directory or archive serialize without persistent lock files.
        for directory in sorted({out, archive.parent}):
            fd = os.open(directory, os.O_RDONLY)
            stack.callback(os.close, fd)
            fcntl.flock(fd, fcntl.LOCK_EX)
        previous = out / "manifest.json"
        if previous.is_symlink() or (previous.exists() and not previous.is_file()):
            raise FileExistsError(f"Preserving unrelated manifest: {previous}")
        old = _owned_files(previous.read_bytes()) if previous.exists() else {}
        if archive.exists():
            _check_archive(archive)
        for name in (set(old) | set(contents)) - {"manifest.json"}:
            target = out / name
            if target.is_symlink() or (target.exists() and (
                name not in old or not target.is_file()
                or sha256(target.read_bytes()).hexdigest() != old[name]
            )):
                raise FileExistsError(f"Preserving unrelated or modified file: {target}")

        stage = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=out)))
        zip_stage = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=archive.parent)))
        for name, body in contents.items():
            (stage / name).write_bytes(body)
        packed = zip_stage / "export.zip"
        _write_zip(packed, contents)

        # Each rename is atomic. Write the directory manifest last and undo all
        # completed changes on a filesystem error, including a separate archive.
        updates = [(out / name, stage / name) for name in contents if name != "manifest.json"]
        updates.extend((out / name, None) for name in sorted(set(old) - set(contents)))
        updates.extend([(archive, packed), (previous, stage / "manifest.json")])
        changed = []
        try:
            for pos, (target, new_file) in enumerate(updates):
                backup = None
                if target.exists():
                    backup = (zip_stage if target == archive else stage) / f"backup-{pos}"
                    shutil.copy2(target, backup)
                if new_file is None:
                    target.unlink(missing_ok=True)
                else:
                    os.replace(new_file, target)
                changed.append((target, backup))
        except OSError:
            for target, backup in reversed(changed):
                if backup is None:
                    target.unlink(missing_ok=True)
                else:
                    os.replace(backup, target)
            raise
    return manifest


def _review_form(entry):
    hall = entry["hall"]
    if entry["comparison"] == "vacant":
        comparison = f"The captured {hall} table had no entry in this dimension."
    else:
        comparison = (f"Lowest listed squared norm: {entry['best_q']}. "
                      f"Lowest displayed score: {entry['best_score']}.")
        if entry["comparison"] == "shorter_exact_display_tied":
            comparison += " The exact squared length improves the leader and the rounded score stays tied."
    if entry["link"] in HALL_LINKS.values():
        reference_label = "Organizer standings reference"
    elif entry["link"].startswith("https://www.latticechallenge.org/ideallattice-challenge/solution.php"):
        reference_label = "Published source vector"
    else:
        reference_label = "Method or evidence reference"
    lines = [
        f"Darmstadt Ideal Lattice Challenge — rank {entry['rank']}",
        f"Intended hall for review: {hall}",
        f"Organizer form: {FORM}",
        "The submission form routes entries. It has no hall-selection field.",
        "",
        f"Index: {entry['index']}", f"Random Seed: {entry['seed']}",
        "Vector: paste the complete bracketed line from the adjacent vector.txt.",
        ("Name of Participant and Contact Email: enter your participant and contact details. "
         "Use Hooiwagen for the project credit." if "Hooiwagen" in entry['attribution'] else
         "Name of Participant and Contact Email: enter your own details."),
        f"Uses the structure of ideal lattices: {entry['ideal_use']}",
        "Optional organizer note (copy this paragraph):", entry["note"],
        "",
        f"Method: {entry['method']}", f"Attribution: {entry['attribution']}",
    ]
    if entry["link"]:
        lines.append(f"{reference_label}: {entry['link']}")
    if entry.get("novelty"):
        lines.append(f"Method novelty: {entry['novelty']}")
    lines.extend(["", f"Squared norm: {entry['q']}    Rounded score: {entry['score']}"])
    if entry.get("minimum_certificate_id"):
        lines.extend([f"Certified minimum squared norm on this input: {entry['certified_minimum_q']}",
                      f"Certificate ID in certified-minima.sqlite3: {entry['minimum_certificate_id']}"])
    if "svp_q_max" in entry:
        lines.append(f"Largest eligible integer squared norm for SVP: {entry['svp_q_max']}")
    elif hall == "SVP":
        lines.append("The SVP cutoff was not recorded for this entry.")
    lines.extend([
        f"Largest eligible integer squared norm for Approx-SVP: {entry['cutoff']}",
        f"Snapshot UTC/date as recorded: {entry['observed']}",
        f"Captured standings SHA-256: {entry['snapshot_sha']}", comparison,
        f"Live {hall} standings: {entry['standings_url']}",
        f"Organizer status: {entry.get('organizer_status') or 'No matched posting recorded'}",
        "", "Additional evidence for the reviewer:", entry["evidence_note"],
    ])
    return ("\n".join(lines) + "\n").encode()


def export_review_kit(rows, archive_path, *, cutoff_comments=None):
    """Atomically replace a locally generated dual-hall ZIP and return its manifest."""
    guide = [
        "Darmstadt Ideal Lattice Challenge — manual review by hall and dimension",
        "",
        "Each entry uses a reviewed end-to-end Hooiwagen acquisition. The list covers",
        "dimensions advertised for download or posted in either hall. Open form.txt in",
        "the desired hall/rank/index/seed folder. Check the live",
        "standings for that hall and dimension, and check the recorded entry status.",
        "Skip entries already listed, accepted or awaiting an organizer response.",
        "The organizer's form has no hall selector. It requests the index, random seed,",
        "vector, participant details and ideal-structure declaration. For the Vector",
        "field, paste the full line from that folder's vector.txt. For optional comments,",
        "use the separately marked organizer note in form.txt. The reviewer decides",
        "whether to submit. Organizer admission is separate from this local comparison.",
        "",
        f"Form: {FORM}", f"SVP standings: {HALL_LINKS['SVP']}",
        f"Approx-SVP standings: {HALL_LINKS['Approx-SVP']}", "",
    ]
    entries = []
    contents = {}
    if cutoff_comments is not None:
        contents["CERTIFIED-CUTOFF-COMMENTS.csv"] = cutoff_comments
        guide.extend([
            "CERTIFIED-CUTOFF-COMMENTS.csv gives copy-ready comments for original inputs",
            "whose certified minimum exceeds a hall's squared cutoff.",
            "",
        ])
    slots = set()
    for row in rows:
        hall = "Approx-SVP" if row["hall"] == "Approx" else row["hall"]
        rank, index, seed = (int(row[key]) for key in ("rank", "index", "seed"))
        if hall not in HALL_LINKS or rank < 1 or index < 1 or seed < 0 or (hall, rank) in slots:
            raise ValueError(f"Invalid or duplicate review slot: {hall}, rank {rank}")
        slots.add((hall, rank))
        prefix = f"{hall}/rank-{rank}/index-{index}/seed-{seed}"
        entry, vector = _validated_entry(row, rank, index, seed, f"{prefix}/vector.txt")
        if entry["id"] != entry["entry_sha256"] or any(
            k in row and row[k] != entry["vector_sha256"] for k in ("vector_sha", "vector_sha256")
        ):
            raise ValueError(f"Review vector digest or entry ID mismatch: {prefix}")
        if not re.fullmatch(r"[0-9a-f]{64}", row["snapshot_sha"]):
            raise ValueError(f"Invalid standings hash: {prefix}")
        date.fromisoformat(row["observed"][:10])
        q = int(entry["q"])
        if row.get("svp_q_max") is not None:
            svp_max = int(row["svp_q_max"])
            routed_hall = "SVP" if q <= svp_max else "Approx-SVP"
            if svp_max < 0 or routed_hall != hall:
                raise ValueError(f"Hall disagrees with the squared SVP cutoff: {prefix}")
            entry["svp_q_max"] = str(svp_max)
        score = (isqrt(4*q) + 1) // 2
        comparison = row["comparison"]
        best_q, best_score = row["best_q"], row["best_score"]
        if comparison == "vacant":
            if best_q is not None or best_score is not None:
                raise ValueError(f"A vacant hall slot cannot have a listed score: {prefix}")
        elif comparison in ("strict", "shorter_exact_display_tied") and best_q is not None and best_score is not None:
            best_q, best_score = int(best_q), int(best_score)
            display_agrees = score < best_score if comparison == "strict" else score == best_score
            if q >= best_q or not display_agrees:
                raise ValueError(f"Candidate disagrees with the exact norm or displayed-score comparison: {prefix}")
        else:
            raise ValueError(f"Invalid or incomplete standings comparison: {prefix}")
        entry.update(hall=hall, score=score, observed=row["observed"], snapshot_sha=row["snapshot_sha"],
                     comparison=comparison, best_q=best_q, best_score=best_score, standings_url=HALL_LINKS[hall],
                     form_file=f"{prefix}/form.txt", evidence_note=row["evidence_note"])
        entries.append(entry)
        contents[entry["file"]] = vector
        contents[entry["form_file"]] = _review_form(entry)
    entries.sort(key=lambda item: (item["hall"] != "SVP", -item["rank"]))
    for entry in entries:
        label = {"strict": "lower exact length and score", "shorter_exact_display_tied": "lower exact length, tied score",
                 "vacant": "vacant slot"}[entry["comparison"]]
        guide.append(f"{entry['form_file']} — squared norm {entry['q']}, {label}")
    if not entries:
        guide.append("No end-to-end Hooiwagen entry is pending in the current hall captures.")
    contents["START-HERE.txt"] = ("\n".join(guide) + "\n").encode()
    manifest = {"format": REVIEW_FORMAT, "entries": entries,
                "files": {name: sha256(body).hexdigest() for name, body in sorted(contents.items())}}
    contents["manifest.json"] = _json_bytes(manifest)

    archive = Path(archive_path)
    archive.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        fd = os.open(archive.parent, os.O_RDONLY)
        stack.callback(os.close, fd)
        fcntl.flock(fd, fcntl.LOCK_EX)
        if archive.exists() or archive.is_symlink():
            _check_archive(archive, REVIEW_FORMAT, REVIEW_MEMBER)
        stage = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=archive.parent))) / "export.zip"
        _write_zip(stage, dict(sorted(contents.items())))
        os.replace(stage, archive)
    return manifest
