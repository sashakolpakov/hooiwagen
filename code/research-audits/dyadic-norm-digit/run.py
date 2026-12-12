"""Compare exact Gram-derived Hermitian values with the previous frozen residue bit."""
import importlib.util
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parent / "dyadic-first-digit"
spec = importlib.util.spec_from_file_location("first_digit", FROZEN / "run.py")
fd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fd)


def multiply(a, b):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            k = i + j
            out[k % n] += (1 if k < n else -1) * x * y
    return out


def conjugate(a):
    return [a[0], *(-x for x in a[:0:-1])]


def value(word, gram, action):
    """Recover coefficients <word, J^k word> from the public Gram and action."""
    covector = word.transpose() * gram
    coeffs = []
    for _ in range(action.nrows()):
        coeffs.append(int((covector * word)[0, 0]))
        word = action * word
    assert coeffs == conjugate(coeffs)
    return coeffs


def valuation2(q):
    q = Fraction(q)
    if not q:
        return float("inf")
    return ((q.numerator & -q.numerator).bit_length()
            - (q.denominator & -q.denominator).bit_length())


def main():
    assert fd.digest(FROZEN / "predictions.json") == "f7b648bd98cdc5f7d9c454a4113119a2b5d53ab928a63fd9e224d1f3a7cb77dd"
    cases = fd.read(fd.PANEL / "inputs.json")
    prior = fd.read(FROZEN / "results.json")
    refs = {r["id"]: r for r in fd.read(fd.EXP / "ramified_pullback_truth.json")["cases"]}
    for p in sorted((fd.PANEL / "truth").glob("*.json")):
        refs[p.stem] = fd.read(p)
    report = []
    for case, prev in zip(cases, prior, strict=True):
        label = case["id"]
        assert label == prev["id"]
        if not prev["eligible"]:
            report.append({"id": label, "eligible": False, "reason": prev["reason"]})
            continue
        n = len(case["G"])
        m = n // 2
        gram, action = fmpz_mat(case["G"]), fmpz_mat(case["J"])
        chart, den, a_idx, (a_val, a_mask) = fd.field_chart(action)
        den = int(den)
        hnf = chart.transpose().hnf().transpose()
        a = fd.entries(fd.column(hnf, a_idx))
        alpha = value(fd.column(action**0, 0), gram, action)
        s0 = multiply(alpha, multiply(a, conjugate(a)))
        val0 = fd.local_unit(s0)[0]
        t = (val0 - 2*n*valuation2(den)) // 2
        assert 2*t == val0 - 2*n*valuation2(den)
        rho = [2, -1] + [0]*(n-3) + [1]
        rho2 = multiply(rho, rho)
        denominators = [s0]
        pairs = Counter()
        masks = Counter()
        for raw in refs[label]["minima"]:
            word = fmpz_mat([[z] for z in raw])
            b = value(word, gram, action)
            assert b[0] == prev["minimum"]
            numer = [z*den**2 for z in b]
            numerator_val = fd.local_unit(numer)[0]
            v, remainder = divmod(numerator_val-val0, 2)
            assert v >= 0 and remainder == 0
            while len(denominators) <= v:
                denominators.append(multiply(denominators[-1], rho))
            denominator = denominators[v]
            delta = [z-w for z,w in zip(numer, denominator)]
            depth = fd.local_unit(delta)[0]-numerator_val if any(delta) else float("inf")
            assert depth >= 4
            norm_bit = int(depth == 4)
            x = fd.entries(chart * word)
            direct_val, direct_mask = fd.local_unit(x)
            assert direct_val-a_val == v and fd.bit(direct_mask, a_mask) == norm_bit
            assert multiply(alpha, multiply(x, conjugate(x))) == numer
            k = 1 + (t+v+2) // m
            s = Fraction(denominator[0], den**2)
            increment = Fraction(multiply(denominator, rho2)[0], den**2)
            trace_mask = tuple(e for e in (0, 1)
                               if valuation2(b[0] - s - e*increment) >= k)
            assert norm_bit in trace_mask
            assert (len(trace_mask) == 1) == ((t+v+2) % m == 0)
            pairs[v,norm_bit] += 1
            masks[trace_mask] += 1
        assert [sum(c for (v,b),c in pairs.items() if b==e) for e in (0,1)] == [2*n*h for h in prev["orbit_counts"]]
        report.append({"id": label, "eligible": True, "minimum": prev["minimum"],
                       "real_ideal_valuation": t,
                       "valuation_bit_word_counts": [[v,b,c] for (v,b),c in sorted(pairs.items())],
                       "trace_compatible_bits": [[list(e),c] for e,c in sorted(masks.items())]})
    (HERE / "results.json").write_text(json.dumps(report, indent=2)+"\n")
    hist = Counter()
    shared = []
    for r in report:
        if r["eligible"]:
            for mask, count in r["trace_compatible_bits"]:
                hist[tuple(mask)] += count
            per_v = Counter(p[0] for p in r["valuation_bit_word_counts"])
            if any(n > 1 for n in per_v.values()):
                shared.append(r["id"])
    print("eligible cases", sum(r["eligible"] for r in report), "words", sum(hist.values()))
    print("trace candidate sets and counts", dict(hist))
    print("both actual bits with identical minimum and valuation", shared)


if __name__ == "__main__":
    main()
