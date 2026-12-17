"""Inspect organizer score windows on authenticated original inputs."""
import argparse
from collections import Counter, defaultdict
import csv
from gzip import decompress, open as open_gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sqlite3
import sys
from zipfile import ZipFile

HALL = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(HALL))
from hall_assessment import HALLS, svp_limit
from verification import integer_root


def ceiling(leader_q, leader_score, eligible):
    if leader_q is None:
        return eligible
    score = int(leader_score)
    # The greatest integer q that rounds to a length below score is s(s-1).
    return min(eligible, int(leader_q) - 1, score * (score - 1))


def fixture_determinant(fixture, expected_sha):
    with fixture:
        first_row = fixture.readline()
        determinant = int(first_row.lstrip(b" [").split(None, 1)[0])
        checksum = sha256(first_row)
        while chunk := fixture.read(1 << 19):
            checksum.update(chunk)
    if determinant <= 1 or checksum.hexdigest() != expected_sha:
        raise ValueError(f"Invalid archive member for HNF {expected_sha}")
    return determinant


def windows(rank, index, seed, determinant, source, reference, standings):
    svp = svp_limit(rank, determinant)
    if svp is None:
        raise ValueError(f"Unresolved SVP cutoff for {rank}/{index}/{seed}")
    approximate = integer_root(rank ** (2 * rank) * determinant ** 2 - 1, rank)
    for hall in HALLS:
        public_q, public_score, pending_q, pending_score = standings[rank, hall]
        minimum = 1 if hall == "SVP" else svp + 1
        organizer = svp if hall == "SVP" else approximate
        public_ceiling = ceiling(public_q, public_score, organizer)
        yield dict(
            rank=rank, index=index, seed=seed, fixture_origin=source, hnf_sha=reference, hall=hall,
            organizer_ceiling=organizer, route_minimum=minimum, public_ceiling=public_ceiling,
            pending_ceiling=ceiling(pending_q, pending_score, public_ceiling),
            status="empty" if minimum > public_ceiling else "nonempty",
            public_q=public_q, public_score=public_score,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_dir", type=Path, help="directory containing the captured rank ZIPs")
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--database", type=Path, default=HALL / "entries.sqlite3")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(args.database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        standings = {
            (rank, hall): (leader, score, pending, pending_score)
            for rank, hall, leader, score, pending, pending_score in db.execute("""
                SELECT rank,hall,public_q,public_score,pending_q,pending_score FROM strict_slot_status
            """)
        }
        posted = db.execute("""
            SELECT DISTINCT i.rank,i.idx,i.seed,i.hnf_sha,i.fixture
            FROM organizer_postings p
            JOIN active_captures a ON p.snapshot_sha=a.snapshot_sha AND p.hall=a.hall
            JOIN entries e ON e.id=p.matched_entry_id
            JOIN inputs i USING(hnf_sha)
            ORDER BY i.rank,i.idx,i.seed
        """).fetchall()
        local = db.execute(
            "SELECT rank,idx,seed,hnf_sha,fixture FROM inputs ORDER BY rank,idx,seed"
        ).fetchall()

    table = HALL / "benchmark-runs/2026-12-17/literal-hnf-reader/catalog-compatibility.csv.gz"
    by_rank = defaultdict(list)
    with open_gzip(table, "rt", newline="") as catalog:
        for fixture in csv.DictReader(catalog):
            by_rank[int(fixture["rank"])].append(fixture)
    results = []
    known = {}
    for rank, items in sorted(by_rank.items()):
        with ZipFile(args.archive_dir / f"{rank}.zip") as archive:
            for item in items:
                index, seed = int(item["idx"]), int(item["seed"])
                reference = item["wire_sha"]
                key = (rank, index, seed)
                if key in known:
                    raise ValueError(f"Duplicate fixture {key}")
                known[key] = reference
                determinant = fixture_determinant(archive.open(item["member"]), reference)
                results.extend(windows(*key, determinant, "advertised_download", reference, standings))

    for source, fixtures in (("posted_original", posted), ("additional_registered_original", local)):
        for rank, index, seed, reference, location in fixtures:
            key = (rank, index, seed)
            if key in known:
                if known[key] != reference:
                    raise ValueError(f"Conflicting original files for {key}")
                continue
            if (rank, "Approx-SVP") not in standings:
                continue
            known[key] = reference
            raw = decompress((HALL / location).read_bytes())
            determinant = fixture_determinant(BytesIO(raw), reference)
            results.extend(windows(*key, determinant, source, reference, standings))

    output = args.output_dir / "windows.csv"
    with output.open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=tuple(results[0]))
        writer.writeheader()
        writer.writerows(results)
    empty = [row for row in results if row["status"] == "empty"]
    by_origin = Counter((row["fixture_origin"], row["hall"]) for row in empty)
    feasible = {(row["rank"], row["hall"]) for row in results if row["status"] == "nonempty"}
    available = {(row["rank"], row["hall"]) for row in results}
    summary = dict(
        official_downloads=sum(map(len, by_rank.values())), posted_originals=len(posted),
        distinct_inputs=len(known), tested_arithmetic_windows=len(results),
        source_report_sha=sha256(table.read_bytes()).hexdigest(),
        report_sha=sha256(output.read_bytes()).hexdigest(), empty_windows=len(empty),
        empty_by_origin=[
            dict(origin=origin, hall=hall, count=count)
            for (origin, hall), count in sorted(by_origin.items())
        ],
        no_feasible_tested_input=sorted(available - feasible),
    )
    report = json.dumps(summary, indent=2) + "\n"
    (args.output_dir / "summary.json").write_text(report)
    print(report, end="")


if __name__ == "__main__":
    main()
