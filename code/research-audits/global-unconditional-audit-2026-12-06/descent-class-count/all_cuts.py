"""Post-protocol exact ratios, using the independently stated odd-order theorem."""
import hashlib
import json
from pathlib import Path
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def ratio_bound(numerator, denominator):
    quotient = denominator // numerator
    k = max(0, quotient.bit_length() - 1)
    if k:
        assert numerator * 2**k <= denominator < numerator * 2**(k+1)
    return {"numerator": numerator, "denominator": denominator,
            "power_of_two_saving": k,
            "bound": f"at most 2^(-{k})" if k else "trivial"}


def main():
    started = time.monotonic()
    source = json.loads((HERE/"results.json").read_text())
    values = {row["n"]: row for row in source["relative_class_numbers"]}
    records = []
    for n, row in values.items():
        if n//2 not in values:
            continue
        parent_h, child_h = row["h_minus"], values[n//2]["h_minus"]
        image_size, remainder = divmod(parent_h, child_h)
        assert remainder == 0
        correction_count = 4 * 2**(n//2)
        record = {"n": n, "image_size": image_size,
                  "correction_count_upper_bound": correction_count,
                  "any_proper_first_cut": ratio_bound(correction_count, image_size)}
        if "covered_class_upper_bound" in row:
            record["chain_to_degree_at_most_16"] = ratio_bound(
                row["covered_class_upper_bound"], parent_h)
        records.append(record)
    paths = [HERE/"ALL_CUTS_PROTOCOL.md", HERE/"all_cuts.py", HERE/"results.json",
             ROOT/"SLOPE_IDEAL_DESCENT.md",
             ROOT/"research-audits/dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md",
             HERE.parent/"RELATIVE_DESCENT_CHAIN_COVERAGE.md"]
    result = {"records": records, "all_checks_passed": True,
              "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in paths},
              "seconds": time.monotonic()-started}
    with (HERE/"all_cuts_results.json").open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps([{"n": r["n"], "first_cut": r["any_proper_first_cut"]["bound"],
                       "small_terminal_chain": r.get("chain_to_degree_at_most_16", {}).get("bound")}
                      for r in records], indent=2))


if __name__ == "__main__":
    main()
