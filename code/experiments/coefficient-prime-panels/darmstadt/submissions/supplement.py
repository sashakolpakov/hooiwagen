"""Read independently checked paired-conductor and fresh-input campaign records."""

from collections import Counter
import json
from pathlib import Path
import re

from campaign import read
from verification import digest, wire_bytes


def _check(test, path):
    if not test:
        raise ValueError(f"Inconsistent campaign evidence: {path}")


def _label(key):
    rank, index, seed = key
    if not all(type(x) is int for x in key) or min(rank, index) < 1:
        raise ValueError(f"Invalid fixture: {key}")
    return f"{rank}-{index}-{seed}"


def _paired(folder):
    base = folder / "paired-conductors"
    path = base / "supplement.json"
    if not (base / "SHA256SUMS").exists():
        return
    hashes = {name: value for value, name in
              (line.split() for line in (base / "SHA256SUMS").read_text().splitlines() if line)}
    for name in ("supplement.json", "verified.json", "result.json", "protocol.md"):
        _check(digest((base / name).read_bytes()) == hashes.get(name), base / name)
    cases = read(path)
    verified = read(base / "verified.json")
    _check(verified["supplement"] == len(cases) and verified["source_sha"] == hashes["result.json"], path)
    listings = {(r["track"], r["position"]): r for r in read(folder / "priced.json")}
    snapshots = read(folder / "snapshots.json")
    results_path = base / "result.json"
    results = read(results_path)
    details = results["details"]
    _check(results["protocol_sha"] == hashes["protocol.md"] and
           results["public_snapshot_sha"] == digest((folder / "priced.json").read_bytes()) and
           results["previous_queue_sha"] == digest((folder / "manual-queue.json").read_bytes()) and
           len(details) == verified["directed"] and
           sum(len(d["best_distinct_from_listed_signs"]) for d in details) == verified["retained"],
           results_path)
    selected = {(r["index"], r["track"]): r for r in cases}
    _check(len(selected) == len(cases) == len(results["additional_dimension_leaders"]), path)
    for leader in results["additional_dimension_leaders"]:
        pos, hall = leader["index"], leader["track"]
        detail = details[pos]
        row = selected[pos, hall]
        _check(leader == dict(index=pos, track=hall, target=detail["target_key"],
                              **detail["best_distinct_from_listed_signs"][hall]) and
               all(row[k] == v for k, v in leader.items()) and
               row["source_fixture"] == detail["source_key"] and
               row["substitution"] == detail["source_root_image"] and
               all(row[k] == detail[k] for k in ("target_hnf_sha256", "source_hnf_sha256")), path)
    for row in cases:
        _, index, seed = row["target"]
        source = row["source"]["transport"]
        pub = listings[source["track"], source["position"]]
        source_key = [pub["rank"], pub["conductor"], pub["seed"]]
        _check(row["source_fixture"] == source_key and
               all(source[k] == pub[k] for k in ("contestant", "solution", "raw_q", "payload_sha256")), path)
        delta = row["q"] - pub["raw_q"]
        _check(delta == row["length_change_from_source"], path)
        original = folder / "originals" / (_label(source_key) + ".hnf.gz")
        _check(digest(wire_bytes(original)) == row["source_hnf_sha256"], original)
        fixture = folder / "originals" / (_label(row["target"]) + ".hnf.gz")
        sub = row["substitution"]
        doc = dict(index=index, seed=seed, word=row["word"], q=row["q"],
                   hnf=str(fixture), hnf_sha=row["target_hnf_sha256"], source=str(path),
                   source_sha=hashes["supplement.json"], disposition="research", ideal_use="yes",
                   method=f"Public-vector field substitution with sign {sub['sign']}, exponent "
                          f"{sub['exponent']} and rotation {row['source']['phase']}.",
                   attribution=f"Published donor: {pub['contestant']}. Transport and checking: Hooiwagen.",
                   link=pub["solution"], observed=snapshots[row["track"]]["saved_utc"],
                   note=f"Source rank-index-seed {_label(source_key)}, HNF {row['source_hnf_sha256']}, "
                        f"published {source['track']} position {source['position']}, signed payload "
                        f"{source['payload_sha256']}. Squared norm {pub['raw_q']} to {row['q']} "
                        f"(change {delta:+d}). {row['scope']}")
        yield doc, base, str(path)

    for pos, detail in enumerate(details):
        source_key, target_key = detail["source_key"], detail["target_key"]
        target = folder / "originals" / (_label(target_key) + ".hnf.gz")
        original = folder / "originals" / (_label(source_key) + ".hnf.gz")
        _check(digest(wire_bytes(target)) == detail["target_hnf_sha256"], target)
        _check(digest(wire_bytes(original)) == detail["source_hnf_sha256"], original)
        for hall, row in detail["best_distinct_from_listed_signs"].items():
            if (pos, hall) in selected:
                continue
            recipe = row["source"]
            donors = [("transport", source_key)]
            if "addend" in recipe:
                donors.append(("addend", target_key))
            names = []
            for role, key in donors:
                ref = recipe[role]
                pub = listings[ref["track"], ref["position"]]
                payload = folder / "public-vectors" / f"{ref['track']}-{ref['position']}.gz"
                _check([pub["rank"], pub["conductor"], pub["seed"]] == key and
                       all(pub[k] == ref[k] for k in ("contestant", "solution", "raw_q", "payload_sha256")) and
                       digest(wire_bytes(payload)) == ref["payload_sha256"], payload)
                names.append(ref["contestant"])
            sub = detail["source_root_image"]
            yield dict(index=target_key[1], seed=target_key[2], word=row["word"], q=row["q"],
                       hnf=str(target), hnf_sha=detail["target_hnf_sha256"], source=str(results_path),
                       source_sha=verified["source_sha"], disposition="research", ideal_use="yes",
                       method=f"Public-vector field substitution with sign {sub['sign']}, exponent "
                              f"{sub['exponent']}. Recorded recipe {json.dumps(recipe, sort_keys=True)}.",
                       attribution=f"Published donors: {'; '.join(dict.fromkeys(names))}. "
                                   "Transport and checking: Hooiwagen.",
                       link=recipe["transport"]["solution"], observed=snapshots[hall]["saved_utc"],
                       note=f"Retained {hall} result at details[{pos}]. "
                            f"Source {_label(source_key)}, HNF {detail['source_hnf_sha256']}. "
                            f"Target {_label(target_key)}, HNF {detail['target_hnf_sha256']}. "
                            f"Independent verification SHA-256 {hashes['verified.json']}."), base, str(results_path)


def _stage_doc(base, packet, path, holdings, stage_bank=False):
    """Bind the signed word to the reported paid stage or its saved full matrix."""
    key = packet["key"]
    rank, index, seed = key
    arm = packet["arm"]
    run_dir = {"plain": base, "stock-strategy": base / "strategy"}[arm]
    run_path = run_dir / (_label(key) + ".json")
    run = read(run_path)
    word = packet["word"]
    candidate = packet if stage_bank else packet["candidate"]
    route, q = candidate["route"], candidate["q"]
    expected_hash = candidate["word_sha256" if stage_bank else "sha256"]
    _check(digest((" ".join(map(str, word)) + "\n").encode()) == expected_hash and
           len(word) == rank and sum(x*x for x in word) == q, path)
    _check(run["key"] == key and run["HNF_sha256"] == packet["hnf_sha256"] and
           (run["all_cpu"], run["all_wall"]) == (packet["total_seed_cpu"], packet["total_seed_wall"]), path)
    stage = next(s for s in run["stages"] if s["stage"] == candidate["stage"])
    _check(stage["exit"] in (0, 8), run_path)
    if stage_bank:
        bank_file = base / "bank" / f"{seed}-{stage['stage']}.gz"
        raw = wire_bytes(bank_file)
        _check(digest(raw) == stage["output_sha256"], bank_file)
        matrix = re.findall(rb"\[([^\[\]]+)\]", raw)
        pos = packet["row_index_zero_based"]
        _check(len(matrix) == rank and 0 <= pos < rank and
               list(map(int, matrix[pos].split())) == word, bank_file)
        origin = f"matrix row {pos} (zero-based), output SHA-256 {stage['output_sha256']}"
    else:
        _check(stage["best"]["word"] == word and candidate["qualifies"] and
               packet["official_hall_utc"] == holdings[route]["utc"], path)
        origin = "signed stage winner"
    caps = candidate["thresholds"]
    _check(route == ("SVP" if q <= caps["SVP"] else "Approx" if q <= caps["Approx"] else None), path)
    guard = ", ".join(f"{s['stage']} rc={s['exit']} at {s['cpu']:.3f}/{s['limit_cpu']} CPU s"
                      for s in run["stages"])
    doc = dict(index=index, seed=seed, word=word, q=q,
               hnf=str(run_dir / (_label(key) + ".hnf.gz")), hnf_sha=packet["hnf_sha256"],
               source=str(path), disposition="research", ideal_use="no",
               method=f"{packet['source']}, {arm}, {stage['stage']}, {origin}.",
               attribution=f"Organizer HNF, upstream {run['version']} for reduction, "
                           "Hooiwagen for acquisition, row selection and verification.",
               link=holdings[route]["url"], observed=holdings[route]["utc"],
               note=f"Reached {route} squared cutoff {caps[route]}. Full seed/arm including "
                    f"generation: {run['all_cpu']:.6f} CPU s, {run['all_wall']:.6f} wall s. "
                    f"Stage exit codes, CPU used/guard: {guard}. Code 8 indicates a BKZ limit; "
                    f"negative codes indicate signals. Run receipt SHA-256 {digest(run_path.read_bytes())}.")
    return doc, base, str(path)


def _packet_set(base, summary):
    holdings = read(base / "standings.json")
    rows = {(r["seed"], r["arm"]): r for r in summary["rows"]}
    _check(len(summary["packets"]) == summary["packet_count"], base / "summary.json")
    # The replayed full stage matrices take precedence over their stage-minimum subset.
    bank = base / "bank" / "eligible.json.gz"
    if bank.exists() and (base / "bank" / "checked.json").exists():
        records = json.loads(wire_bytes(bank))
        audit = read(base / "bank" / "checked.json")
        _check(len(records) == audit["distinct_up_to_sign"] and
               Counter(r["route"] for r in records) == audit["counts"], bank)
        for hall in audit["best"]:
            best = read(base / f"best-{hall}.json")
            _check(best in records and best["q"] == min(r["q"] for r in records if r["route"] == hall)
                   and list(audit["best"][hall]) == [best["key"][2], best["q"], best["score"]], bank)
        for r in records:
            yield r["route"], _stage_doc(base, r, bank, holdings, stage_bank=True)
    for ref in summary["packets"]:
        name = ref["file"]
        _check(name == Path(name).name and name.startswith("packet-"), base / "summary.json")
        path = base / name
        packet = read(path)
        decision = packet["candidate"]
        row = rows[ref["seed"], packet["arm"]]
        _check(packet["key"][2] == ref["seed"] and (decision["route"], decision["q"]) ==
               (ref["route"], ref["q"]) and decision in row["stages"], path)
        yield ref["route"], _stage_doc(base, packet, path, holdings)


def _signed_archive(base, review):
    """Check the signed seed archive and leaders against the producer's immutable inputs."""
    path = base / "signed.json"
    if not path.is_file():
        return {}
    checksum_path = base / "SHA256SUMS"
    hashes = {name: value for value, name in
              (line.split() for line in checksum_path.read_text().splitlines() if line)}
    records = read(path)
    by_key = {tuple(r["key"]): r for r in records}
    names = ["signed.json", "review.json", "leaders.json", "protocol.json"]
    for row in review["rows"]:
        label = _label(row["key"])
        names.extend([label + ".json", label + ".hnf.gz"])
    for name in names:
        _check(digest((base / name).read_bytes()) == hashes.get(name), base / name)
    keys = [r["key"] for r in review["rows"]]
    _check(keys == read(base / "protocol.json")["cases"] and
           len(by_key) == len(records) == len(keys), path)
    for row in review["rows"]:
        stored = by_key[tuple(row["key"])]
        word_hash = digest(json.dumps(stored["word"], separators=(",", ":")).encode())
        _check(all(stored[k] == v for k, v in row.items()) and
               stored["result_sha256"] == hashes[row["source_file"]] and
               word_hash == stored["word_sha256"], path)
    leaders = read(base / "leaders.json")
    _check(set((tuple(r["key"]), r["track"]) for r in leaders) ==
           set((tuple(r["key"]), r["track"]) for r in review["candidates"])
           and all(r == by_key[tuple(r["key"])] for r in leaders), base / "leaders.json")
    return by_key


def _earlier_stages(run, doc, base, source):
    """Preserve signed prior stage minima already covered by the signed archive seal."""
    seen = {tuple(doc["word"])}
    for stage in run["stages"]:
        for label in ("best", "literal", "phase"):
            if label not in stage:
                continue
            entry = stage[label]
            word = entry["word"]
            if tuple(word) in seen:
                continue
            seen.add(tuple(word))
            q = sum(x*x for x in word)
            _check(q == entry["q"] and q >= doc["q"] and len(word) == run["key"][0], source)
            observed = entry.get("measured_cpu", stage.get("returned_cpu"))
            _check(observed is not None and 0 <= observed <= run["cpu"], source)
            prior = dict(doc, word=word, q=q, disposition="research",
                         ideal_use="yes" if label == "phase" and entry.get("phase") else "no",
                         method=f"Organizer HNF, retained {stage['name']} stage output {label}.",
                         note=f"Signed intermediate return by {observed:.6f} CPU s. "
                              f"Complete seed schedule {run['cpu']:.6f} CPU s, "
                              f"{run['wall']:.6f} wall s. Final selected squared length {doc['q']}. "
                              f"Sealed stage receipt SHA-256 {digest(source.read_bytes())}.")
            yield None, (prior, base, str(source))


def _low_set(base, review, snapshots):
    path = base / "review.json"
    rows = review["rows"]
    _check(review["tests"] == len(rows), path)
    leaders = {(tuple(r["key"]), r["track"]): r for r in review["candidates"]}
    archive = _signed_archive(base, review)
    seen = set()
    for row in rows:
        key = row["key"]
        _, index, seed = key
        _check(row["source_file"] == _label(key) + ".json", path)
        source = base / row["source_file"]
        run = read(source)
        q, pos, kind = run["selected"]
        stage = run["stages"][pos]
        signed = stage[kind]
        hall = row["track"]
        word = signed["word"]
        _check(run["key"] == key and run["hnf"] == row["hnf"] and
               run["cpu"] == row["charged_cpu"] and run["wall"] == row["wall"] and
               row["q"] == q == signed["q"] and row["hnf_t0"] == signed["hnf_t0"] and
               len(word) == key[0] and sum(x*x for x in word) == q, source)
        _check(row["winner_seen_cpu"] == signed.get("measured_cpu", stage["returned_cpu"]), source)
        winner = leaders.get((tuple(key), hall))
        if winner is not None:
            _check(winner == dict(row, word=word) and row["strict"] and q == min(
                other["q"] for other in rows if other["strict"] and other["key"][0] == key[0]
                and other["track"] == hall), path)
            seen.add((tuple(key), hall))
        snapshot = snapshots[hall] if hall else None
        experiment = review.get("source", "Organizer HNF, fixed ordinary stock schedule.")
        trajectory = ", ".join(f"{s['name']} {s['cpu']:.3f}" for s in run["stages"])
        doc = dict(index=index, seed=seed, word=word, q=q,
                   hnf=str(base / (_label(key) + ".hnf.gz")), hnf_sha=row["hnf"], source=str(source),
                   method=f"Organizer HNF, {row['method']}, {stage['name']} output {kind}.",
                   attribution="Organizer generator and upstream flatter, fplll and G6K. "
                               "Hooiwagen ran the fixed schedule and verified physical words.",
                   ideal_use="yes" if kind == "phase" and signed.get("phase") else "no",
                   disposition="research",
                   link=snapshot["url"] if snapshot else "", observed=snapshot["saved_utc"] if snapshot else "",
                   note=f"Whole seed {row['charged_cpu']:.6f} CPU s and {row['wall']:.6f} wall s. "
                        f"Winning return observed by {row['winner_seen_cpu']:.6f} CPU s. "
                        f"Stage CPU seconds: {trajectory}. {experiment} "
                        f"Squared SVP/Approx cutoffs {row['svp_cap']}/{row['approx_cap']}. "
                        f"Verification from {path.name} SHA-256 {digest(path.read_bytes())}.")
        if "other_q" in row:
            doc["note"] += (f" Separate comparison at the snapshot: q={row['other_q']}, "
                            f"{row['other_cpu']:.6f} CPU s, "
                            f"exact minimum proved by that comparison: {row['other_proved']}.")
        if archive:
            sealed = archive[tuple(key)]
            _check(sealed["word"] == word, base / "signed.json")
            first = sealed["earliest_measured_strict_retained_stage"]
            if first:
                doc["note"] += (f" Earliest measured strict retained return in this hall: "
                                f"{first['stage']} {first['read']}, q={first['q']}, "
                                f"{first['cpu']:.6f} CPU s.")
            yield from _earlier_stages(run, doc, base, source)
        yield hall if winner else None, (doc, base, str(source))
    _check(seen == set(leaders), path)


def supplement_documents(folder):
    """Yield research observations and the strongest checked fresh word per rank/hall."""
    folder = Path(folder).resolve()
    yield from _paired(folder)
    fresh = []
    snapshots = read(folder / "snapshots.json")
    for base in sorted(folder.glob("fresh*")):
        summary = base / "summary.json"
        if summary.is_file():
            data = read(summary)
            required = {"rows", "packet_count", "packets", "independent_verify_cpu"}
            if (isinstance(data, dict) and required <= data.keys()
                    and data.get("complete", True) is True and (
                        (base / "bank" / "checked.json").is_file() or data.get("complete") is True)):
                fresh.extend(_packet_set(base, data))
        review = base / "review.json"
        if review.is_file():
            data = read(review)
            if (isinstance(data, dict) and data.get("complete") is True
                    and {"tests", "rows", "candidates", "total_cpu"} <= data.keys()
                    and ("source" in data or base.name == "fresh54-stock")):
                fresh.extend(_low_set(base, data, snapshots))
    winners = {}
    for i, (hall, (doc, _, _)) in enumerate(fresh):
        if hall:
            key = len(doc["word"]), hall
            if key not in winners or doc["q"] < fresh[winners[key]][1][0]["q"]:
                winners[key] = i
    selected = set(winners.values())
    for i, (hall, item) in enumerate(fresh):
        if i in selected:
            item[0].update(disposition="candidate", review_hall=hall)
        yield item
