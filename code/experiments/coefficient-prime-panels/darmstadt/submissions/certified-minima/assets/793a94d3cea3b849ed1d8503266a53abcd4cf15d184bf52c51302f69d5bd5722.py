"""Price unproved original rank-52 candidates with a stock-free Approx return close to the SVP cutoff."""
from hashlib import sha256
import importlib.util
import json
from math import exp, lgamma, log, pi
from pathlib import Path
import sqlite3
from time import process_time, monotonic

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent
spec = importlib.util.spec_from_file_location(
    "certified_price", AUDIT / "certified-opportunity-analysis/price_minima_opportunities.py")
prices = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prices)
from flint import fmpz_mat
from public_forms import lower_form, verify_small_search_range
from verification import Basis, parse_vector, wire_bytes

SUB = prices.SUB


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def suffix_proxy(weights, cap):
    cumulative = 0.
    total = 1.
    for depth, weight in enumerate(reversed(weights), 1):
        cumulative += log(weight)
        total += (1 + exp(depth/2*log(pi*cap) - lgamma(depth/2+1) - cumulative/2))/2
    return total


def main():
    start, wall = process_time(), monotonic()
    db = sqlite3.connect(f"file:{SUB / 'entries.sqlite3'}?mode=ro", uri=True)
    db.execute(f"attach database 'file:{SUB / 'certified-minima.sqlite3'}?mode=ro' as cm")
    db.execute("begin")
    sql = """
      select i.rank,i.idx,i.seed,e.q,e.vector_file,r.source_sha,i.hnf_sha,i.fixture,h.svp_q_max
      from entries e
      join inputs i using(hnf_sha)
      join hall_cutoffs h using(hnf_sha)
      join acquisition_reviews r on r.entry_id=e.id and r.status='hooiwagen_only'
      join routed_entries g on g.entry_id=e.id and g.source_group='project' and g.hall='Approx-SVP'
      where i.rank=52 and i.idx=53
      and cast(e.q as integer) > cast(h.svp_q_max as integer)
      and not exists (select 1 from cm.minima m where m.hnf_sha=i.hnf_sha)
      and not exists (
          select 1 from benchmark_trials t
          where t.hnf_sha=i.hnf_sha and
          (t.batch like '%closed-ball%' or t.batch like '%cursor-exact%')
      )
      and not exists (
          select 1 from entries e2 where e2.hnf_sha=i.hnf_sha
          and cast(e2.q as integer)<=cast(h.svp_q_max as integer)
      )
      order by 1.*(cast(e.q as integer)-cast(h.svp_q_max as integer))/cast(h.svp_q_max as integer),
               i.idx,i.seed,r.source_sha,e.vector_file
    """
    cohort = {}
    for n, idx, seed, sq, vector_file, source, hnf_hash, fixture, cutoff in db.execute(sql):
        if (idx,seed) not in cohort and len(cohort)<8:
            cohort[idx,seed] = (n,int(sq),vector_file,source,hnf_hash,fixture,int(cutoff))
    conclusions = []
    for (idx,seed), (n,q,vector_file,source,hnf_hash,fixture,cutoff) in cohort.items():
        original = Basis.read(wire_bytes(SUB / fixture))
        assert original.sha == hnf_hash and (original.rank,original.index,original.seed) == (n,idx,seed)
        witness = parse_vector((SUB / vector_file).read_text())
        t0 = original.verify(witness,q)[1]
        source_paths = list(AUDIT.glob(f"fresh*/results/{n}-{idx}-{seed}/result.json"))
        paths = [p for p in source_paths if digest(p)==source]
        if not paths:
            print("missing archived producer",n,idx,seed,q,source,flush=True)
            continue
        source_path = paths[0]
        receipt = json.loads(source_path.read_bytes())
        assert receipt["basis_source"] == "cold HNF" and receipt["support"] == n
        assert receipt["input_sha256"] == hnf_hash
        matches = [item for hall in receipt["halls"].values()
                   for item in hall.values()
                   if isinstance(item, dict) and item.get("word") in (witness, [-x for x in witness])]
        assert matches and all(item["q"]==q for item in matches)
        assert receipt["organizer_svp_q_max"]==cutoff and cutoff < q <= original.cutoff
        variants = [(source_path.parent/"initial.basis", receipt["initial_basis_sha256"])]
        for hall in ("svp","approx"):
            for stage in receipt["halls"][hall]["stages"]:
                terminal = source_path.parent / hall / f"width-{stage['width']}" / "terminal.basis"
                if stage.get("status") == 0 and terminal.exists():
                    variants.append((terminal,stage["terminal_basis_sha256"]))
        accepted = []
        for frame, expected in variants:
            assert digest(frame) == expected
            rows = prices.text_rows(frame)
            assert len(rows)==n and all(len(row)==n for row in rows)
            assert abs(fmpz_mat(rows).det()) == original.column[0]
            for row in rows:
                original.verify(row)
            b = fmpz_mat(rows)
            scale,w,t = lower_form(b*b.transpose())
            verify_small_search_range(q,scale,w,t)
            estimate = suffix_proxy(w,q)
            entry = dict(frame=str(frame.relative_to(prices.ROOT)), frame_sha256=expected,
                         scale=scale, suffix_volume_proxy=round(estimate), weights=w)
            accepted.append(entry)
        accepted.sort(key=lambda row:row["suffix_volume_proxy"])
        record = dict(fixture=[n,idx,seed], q=q, organizer_svp_q_max=cutoff, hnf_sha256=hnf_hash, organizer_file=fixture,
                      witness_file=vector_file, witness_t0=t0, signed_acquisition_sha256=source,
                      acquisition=str(source_path.relative_to(prices.ROOT)), frames=accepted)
        conclusions.append(record)
        print(n,idx,seed,q,cutoff,accepted[0]["suffix_volume_proxy"],accepted[0]["frame"],flush=True)
    # First choose the smallest fractional gap among frames whose projected
    # visit estimate leaves room under the fixed two-billion-visit allowance.
    visit_budget_gate = 1_300_000_000
    conclusions.sort(key=lambda row: (row["frames"][0]["suffix_volume_proxy"]>visit_budget_gate,
                                      (row["q"]-row["organizer_svp_q_max"])/row["organizer_svp_q_max"],
                                      row["frames"][0]["suffix_volume_proxy"]))
    for item in conclusions[:3]:
        frame = item["frames"][0]
        upper, estimate = prices.price_weights(frame["weights"], item["q"])
        frame["rigorous_antipodal_visit_upper"] = upper
        assert round(estimate)==frame["suffix_volume_proxy"]
    out = dict(records=conclusions,pricing_cpu=process_time()-start,pricing_wall=monotonic()-wall,
               ledger_commit_source="reviewed Hooiwagen Approx source on original HNF; excludes exact trials, certified inputs and any archived witness through SVP cutoff")
    (HERE/"priced.json").write_text(json.dumps(out,indent=2)+"\n")
    print("measured",out["pricing_cpu"],out["pricing_wall"],flush=True)


if __name__ == "__main__":
    main()
