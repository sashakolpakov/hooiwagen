"""Replay an observed physical return against the literal organizer HNF."""
import argparse
import gzip
import hashlib
import json
from math import factorial, isqrt
from pathlib import Path

from flint import fmpz_mat


ROOT = Path(__file__).resolve().parent
PI_LO = 314159265358979323846264338327950288419716939937510
PI_DEN = 10**50


def digest(data):
    return hashlib.sha256(data).hexdigest()


def horner(word, site, modulus):
    value = 0
    for coefficient in reversed(word):
        value = (value*site + coefficient) % modulus
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    case = parser.parse_args().case
    trace = gzip.decompress((case / "trace.log.gz").read_bytes())
    plan_wire = (case / "native-plan.json").read_bytes()
    plan = json.loads(plan_wire)
    provenance = json.loads((case / "provenance.json").read_bytes())
    dimension, _, _, _, block, *_ = plan["parameters"]
    default_name = f"{plan['index']}-{plan['seed']}-b{block}-observed-d{dimension}.json"
    receipt_name = provenance.get("receipt_file", default_name)
    assert receipt_name == Path(receipt_name).name
    leaf_path = ROOT / receipt_name
    leaf_wire = leaf_path.read_bytes()
    leaf = json.loads(leaf_wire)
    raw = gzip.decompress((ROOT.parents[2] / "inputs" / (leaf["hnf_sha"] + ".hnf.gz")).read_bytes())
    frame = gzip.decompress(leaf_path.with_suffix(".basis.gz").read_bytes())
    assert digest(leaf_wire) == provenance["receipt_sha256"]
    assert digest(plan_wire) == provenance["native_plan_sha256"]
    assert digest(raw) == leaf["hnf_sha"] == plan["hnf"] == provenance["catalog_HNF_sha256"]
    assert digest(frame) == leaf["basis_sha"] and digest(trace) == leaf["trace_sha"]
    assert leaf["native_code_sha"] == plan["source_sha"]
    assert leaf["native_binary_sha"] == plan["worker_sha"]
    stopped_on_snapshot = leaf.get("observer_stop") == "exact qualifying snapshot"
    if stopped_on_snapshot:
        assert leaf["selected_snapshot"] == "physical_incumbent" and leaf["native_status"] in (0, -15)
    else:
        assert leaf["native_status"] == 0

    lines = raw.strip().splitlines()
    n, index, seed = map(int, lines[-2].split())
    assert (leaf["rank"], leaf["index"], leaf["seed"]) == (n, index, seed)
    assert (plan["rank"], plan["index"], plan["seed"]) == (n, index, seed)
    assert lines[-3].strip() == b"]"
    hnf = [list(map(int, row.strip().strip(b"[]").split())) for row in lines[:-3]]
    assert len(hnf) == n and all(len(row) == n for row in hnf)
    for i, row in enumerate(hnf):
        assert row[1:] == [int(i == j) for j in range(1, n)]
    poly = list(map(int, lines[-1].strip().strip(b"[]").split()))
    assert len(poly) == n+1 and poly[-1] == 1
    p, site = hnf[0][0], (-hnf[1][0]) % hnf[0][0]
    assert 1 < site < p and pow(site, index, p) == 1 and horner(poly, site, p) == 0
    assert all(row[0] == -pow(site, i, p) % p for i, row in enumerate(hnf[1:], 1))

    d, delta_n, delta_d, metric, width, tours, nodes, small, target = plan["parameters"]
    assert leaf["basis_rank"] == d and leaf["delta"] == [delta_n, delta_d]
    assert (leaf["block"], leaf["tours"], leaf["nodes_per_block"]) == (width, tours, nodes)
    large = leaf["approx_q_max"]
    assert small == leaf["svp_q_max"] and small < target <= large
    assert large**n < n**(2*n)*p**2 <= (large+1)**n
    exponent = n // 2
    threshold = (441*PI_DEN)**exponent * factorial(exponent) * p
    assert (400*(PI_LO+1)*small)**exponent < threshold <= (400*PI_LO*(small+1))**exponent

    rows = [list(map(int, line.split())) for line in frame.splitlines()]
    assert len(rows) == d and all(len(row) == d for row in rows)
    assert abs(fmpz_mat(rows).det()) == p == leaf["basis_absdet"]
    assert all(horner(row, site, p) == 0 for row in rows)
    answer = leaf["best"]["Approx-SVP"]
    q, word, row_index = answer["q"], answer["word"], answer["row"]
    assert word == rows[row_index] + [0]*(n-d) and answer["recipe"] == ["rotate", 0]
    assert q == answer["donor_q"] == sum(x*x for x in word)
    assert small < q <= target and answer["qualifies"]
    if answer["leader_q"] is not None:
        leader = int(answer["leader_q"])
        display = (isqrt(4 * leader) + 1) // 2
        assert target <= min(leader - 1, display * (display - 1))
    assert horner(word, site, p) == 0
    t0, remainder = divmod(word[0] - sum(a*row[0] for a, row in zip(word[1:], hnf[1:])), p)
    assert remainder == 0 and t0 == answer["t0"]

    events, node_counts = [], []
    observations = None
    complete_trace = trace if trace.endswith(b"\n") else trace.rsplit(b"\n", 1)[0]
    assert complete_trace == trace or stopped_on_snapshot
    for line in complete_trace.decode().splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "physical":
            _, cycle, window, activity, band, score, cpu, elapsed, row, *vs = parts
            values = list(map(int, vs))
            score = int(score)
            assert len(values) == d and horner(values, site, p) == 0
            assert score == sum(x*x for x in values) > 0
            assert int(band) == (0 if score <= small else 1 if score <= target else 2)
            events.append((score, int(cycle), int(window), activity, int(band), int(row),
                           float(cpu), float(elapsed), values))
        elif parts[0] == "tour":
            assert len(parts)==6 and parts[2]=="inserted" and parts[4]=="nodes"
            node_counts.append((int(parts[1]), int(parts[3]), int(parts[5])))
        elif parts[0] == "physical_observations":
            observations = int(parts[1])
    completed_tours = [record[0] for record in node_counts]
    if stopped_on_snapshot:
        assert completed_tours == list(range(1, len(completed_tours)+1)) and len(completed_tours) <= tours
    else:
        assert completed_tours == list(range(1, tours+1))
        assert observations is not None and observations > 0
    eligible = [event for event in events if event[4] == 1]
    selected = (q, answer["tour"], answer["window"], answer["event"], 1, row_index,
                answer["at_cpu"], answer["at_elapsed"], word[:d])
    if stopped_on_snapshot:
        assert selected in eligible
        winner = selected
    else:
        winner = min(eligible, key=lambda event:event[0])
        assert winner == selected
    assert 0 < answer["at_cpu"] < leaf["native_cpu"] <= leaf["full_cpu"]
    assert 0 < answer["at_elapsed"] < leaf["native_wall"] <= leaf["full_wall"]

    ancestry = provenance["ancestry"]
    assert ancestry[-1]["receipt_sha"] == plan["parent"] == leaf["parent_sha"]
    assert ancestry[-1]["basis_sha"] == leaf["input_basis_sha"]
    for parent, child in zip(ancestry, ancestry[1:]):
        assert child["input_basis_sha"] == parent["basis_sha"] and child["parent_sha"] == parent["receipt_sha"]
    prior_cpu = sum(e["CPU"] for e in ancestry)
    prior_wall = sum(e["elapsed"] for e in ancestry)
    handoff_cpu, handoff_wall = 0, 0
    for entry in ancestry:
        if "terminal_handoff" in entry:
            frame_receipt = (ROOT / f"{entry['key']}.json").read_bytes()
            assert digest(frame_receipt) == entry["receipt_sha"]
            saved_handoff = json.loads(frame_receipt)
            cpu, wall = entry["terminal_handoff"]
            assert (cpu, wall) == (saved_handoff["terminal_handoff_cpu"], saved_handoff["terminal_handoff_wall"])
            handoff_cpu += cpu
            handoff_wall += wall
    prior_cpu += handoff_cpu
    prior_wall += handoff_wall
    first = eligible[0]
    verified = dict(rank=n,index=index,seed=seed,q=q,approx_q_max=large,svp_q_max=small,hnf_coefficient0=t0,
                    literal_hnf_sha=digest(raw),basis_sha=digest(frame),trace_sha=digest(trace),source_receipt_sha=digest(leaf_wire),
                    exact_determinant=p,original_hnf_rows=n,frame_rows=d,
                    first_qualifying_observation=dict(q=first[0],cpu=first[6],observer_elapsed=first[7]),
                    selected_observation=dict(tour=winner[1],window=winner[2],row=winner[5],cpu=winner[6],observer_elapsed=winner[7]),
                    complete_observed_worker=dict(cpu=leaf["native_cpu"], wall=leaf["native_wall"],physical_observations=observations,
                                                  signed_improvements_verified=len(events),tour_and_counts=node_counts),
                    final_checked_stage=dict(cpu=leaf["full_cpu"],wall=leaf["full_wall"]),
                    selected_dependency_chain=dict(cpu=prior_cpu+leaf["full_cpu"],summed_elapsed=prior_wall+leaf["full_wall"]),
                    ancestry_clock_scope="recorded predecessor clocks; their receipt and basis hashes are listed in provenance")
    if target < large:
        verified["strict_replacement_target"] = target
    if "later_snapshot_basis_sha256" in provenance:
        assert stopped_on_snapshot
        later = min(eligible, key=lambda event: event[0])
        assert later[0] < winner[0] and later[6] >= winner[6]
        later_frame = gzip.decompress((case / "later-snapshot.basis.gz").read_bytes())
        assert digest(later_frame) == provenance["later_snapshot_basis_sha256"]
        later_rows = [list(map(int, line.split())) for line in later_frame.splitlines()]
        assert len(later_rows) == d and all(len(row) == d for row in later_rows)
        assert abs(fmpz_mat(later_rows).det()) == p
        assert all(horner(row, site, p) == 0 for row in later_rows)
        assert later_rows[later[5]] == later[8]
        later_word = later[8] + [0] * (n-d)
        later_t0, remainder = divmod(
            later_word[0] - sum(value * row[0] for value, row in zip(later_word[1:], hnf[1:])), p,
        )
        assert remainder == 0
        verified["later_verified_snapshot"] = dict(
            q=later[0], word=later_word, row=later[5], hnf_coefficient0=later_t0,
            basis_sha=digest(later_frame), native_cpu=later[6], observer_elapsed=later[7],
            selected_chain_cpu_to_event=prior_cpu+later[6], selected_chain_summed_elapsed=prior_wall+later[7],
        )
    if stopped_on_snapshot:
        worker = verified.pop("complete_observed_worker")
        worker.update(status=leaf["native_status"], reason=leaf["observer_stop"])
        verified["observed_worker_before_stop"] = worker
        verified["selected_observation_with_ancestry"] = dict(
            cpu=prior_cpu+winner[6], summed_elapsed=prior_wall+winner[7],
        )
        if handoff_cpu or handoff_wall:
            verified["separate_terminal_handoff"] = dict(cpu=handoff_cpu, wall=handoff_wall)
    print(json.dumps(verified, indent=2))


if __name__ == "__main__":
    main()
