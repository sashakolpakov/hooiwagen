"""Finite same-field search-to-value replay using bounded integer queries.

Run python3 experiments/bounded_profile_value_queries.py with python-flint
and PARI/GP. GP returns only the minimum value of each complete queried Gram.
The rank-one test ideal is (1-zeta)R in degree eight. An independent physical
ball and a finite prescribed-generator substitute verify the returned word.
"""

from itertools import combinations, product
from random import Random
from subprocess import run

from flint import fmpz_mat

from unimodular_graph_minimum import identity, matrix, scrambled, shift


def values(grams):
    program = []
    for gram in grams:
        rows = [",".join(map(str, row)) for row in gram.tolist()]
        program.append("G=[" + ";".join(rows) + "];B=qflllgram(G);"
                       "v=B*qfminim(B~*G*B,,1,2)[3][,1];print(v~*G*v);")
    proc = run(["gp", "-q", "-f"], input="\n".join(program + ["quit;"]),
               text=True, capture_output=True, check=True)
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    answers = list(map(int, proc.stdout.splitlines()))
    assert len(answers) == len(grams)
    return answers


def restriction(gram, basis):
    return basis.transpose() * gram * basis


def column(vector):
    return fmpz_mat([[a] for a in vector])


def multiplier(vector, powers):
    return sum((v * p for v, p in zip(vector, powers)), 0 * powers[0])


def coefficient_ball(n):
    # Nonzero integer vectors of squared length at most two in the even-sum
    # ideal are exactly two signed unit entries.
    for i, j in combinations(range(n), 2):
        for s, t in product((-1, 1), repeat=2):
            x = [0] * n
            x[i], x[j] = s, t
            yield tuple(x)


def nonnegative_readouts(features, pairs, basis, A, mu, shell):
    # The row-sum version only needs one readout per coordinate. Positive
    # weights then certify isolation from the recovered coordinate minima.
    n = basis.nrows()
    eye = identity(n)
    matrix_by_pair = dict(zip(pairs, features))
    diagonal = [matrix(n, lambda i, j: int(matrix_by_pair[k, k][i, j]) // 2)
                for k in range(n)]
    terms = [diagonal[i] if i == j else diagonal[i] + diagonal[j] + feature
             for (i, j), feature in zip(pairs, features)]
    U = 4 * A
    weight_bound = 2 * len(pairs) * (U + 1)
    D = 1 + len(pairs) * weight_bound * U
    rng = Random(79)
    weights = [rng.randint(1, weight_bound) for _ in pairs]
    q = D * eye + sum((w * t for w, t in zip(weights, terms)), 0 * eye)
    E = values([restriction(q, basis)])[0]
    assert E // D == mu
    listed = values([restriction((U + 1) * q + t, basis) for t in terms])
    recovered = [v - (U + 1) * E for v in listed]
    assert sum(w * val for w, val in zip(weights, recovered)) == E - D * mu
    true_profiles = set()
    for word in shell:
        x = column(word)
        if int((x.transpose() * q * x)[0, 0]) == E:
            true_profiles.add(tuple(int((x.transpose() * t * x)[0, 0]) for t in terms))
    assert true_profiles == {tuple(recovered)}
    print(f"positive row-sum variant: initial={E}, one-sided readouts={len(listed)}, "
          "weighted-sum isolation checked")


def main():
    n = 8
    eye, scalar = identity(n), shift(n)
    powers = [scalar ** k for k in range(n)]
    pi = eye - scalar
    basis = pi * scrambled(n, 2026)
    assert abs(basis.det()) == 2
    gram = basis.transpose() * basis
    # Full-rank integral functionals on the ideal, with squared dual norm
    # at most five. The first row deliberately mixes physical coordinates.
    dual = identity(n)
    dual[0, 0], dual[0, 1] = 2, 1
    assert abs((dual * basis).det()) == 4
    pairs = [(a, b) for a in range(n) for b in range(a, n)]
    features = []
    for a, b in pairs:
        sym = matrix(n, lambda i, j: dual[a, i] * dual[b, j] + dual[b, i] * dual[a, j])
        features.append(sum((restriction(sym, p) for p in powers), 0 * eye))
    # Each integral matrix measures 2P_ab, including off-diagonal entries.
    assert all(restriction(h, scalar) == h for h in features)
    incumbent = sum(int(x[0]) ** 2 for x in (pi * column([1] + [0] * (n-1))).tolist())
    A = n * 5 * incumbent
    M = 4 * len(pairs) * A
    U = 2 * len(pairs) * M * A
    K, D = 4 * U + 1, 4 * A + 1
    rng = Random(165)  # exercises nontrivial and rejected ramified allocations
    weights = [rng.randint(1, M) for _ in pairs]
    objective = K * eye + sum((weight * h for weight, h in zip(weights, features)), 0 * eye)
    val = values([restriction(objective, basis)])[0]
    mu = (val + K // 2) // K
    readouts = [restriction(D * objective + sign * h, basis)
                for h in features for sign in (1, -1)]
    answers = values(readouts)
    profile = fmpz_mat(n, n)
    for (a, b), plus, minus in zip(pairs, answers[::2], answers[1::2]):
        lo, hi = plus - D * val, D * val - minus
        assert lo == hi and lo % 2 == 0, "resample the isolation weights"
        profile[a, b] = profile[b, a] = lo // 2
    # Negative control: without a tie breaker, the signed probes really
    # distinguish different profiles on the first shell.
    z = features[pairs.index((4, 6))]
    neg_plus, neg_minus = values([D * K * gram + sign * restriction(z, basis)
                                  for sign in (1, -1)])
    zero_lo, zero_hi = neg_plus - D * K * mu, D * K * mu - neg_minus
    assert zero_lo < zero_hi and zero_lo % 2 == zero_hi % 2 == 0

    raw = dual.inv() * profile * dual.inv().transpose()
    assert all(v.q == 1 for row in raw.tolist() for v in row)
    # In physical coordinates raw=C_x C_x^t=C_(x*bar x).
    h = tuple(int(raw[i, 0]) for i in range(n))
    assert multiplier(h, powers) == raw
    cofactor_norm = abs(int(raw.det())) // int(pi.det()) ** 2
    assert cofactor_norm > 1 and cofactor_norm & (cofactor_norm - 1) == 0
    allocations = []
    terminal = pi
    for _ in range(cofactor_norm.bit_length() - 1):
        trial = terminal * pi
        trial_value = values([restriction(objective, trial)])[0]
        allocations.append((abs(int(trial.det())), trial_value, trial_value == val))
        if trial_value != val:
            break
        terminal = trial
    assert [yes for _, _, yes in allocations] == [True, False]

    # Independent verifier; the physical shell and generator enumeration
    # first enter here, after all numerical queries and allocations.
    shell = list(coefficient_ball(n))
    scores = []
    profiles = set()
    generated = []
    for word in shell:
        x = column(word)
        scores.append(int((x.transpose() * objective * x)[0, 0]))
        cx = multiplier(word, powers)
        hx = cx * cx.transpose()
        profiles.add(tuple(int(hx[j, 0]) for j in range(n)))
        if hx == raw and abs(cx.det()) == abs(terminal.det()):
            if all(v.q == 1 for row in (terminal.inv() * cx).tolist() for v in row):
                generated.append(word)
    assert mu == 2 and min(scores) == val and len(generated) == 2 * n
    assert len(shell) == 2 * n * (n-1) and len(profiles) == 7
    witness = column(generated[0])
    public = basis.inv() * witness
    assert all(v.q == 1 for row in public.tolist() for v in row)
    assert (public.transpose() * gram * public)[0, 0] == mu
    entries = [int(profile[a, b]) for a, b in pairs]
    print(f"degree={n} shortest={mu} shell_size={len(shell)} profiles={len(profiles)} "
          f"features={len(pairs)} frame_index={abs((dual * basis).det())}")
    print(f"seed=165 A={A} weight_range={M} initial_query={val} "
          f"signed_readouts={len(answers)} largest_readout={max(answers)}")
    print(f"isolated entry range=[{min(entries)}, {max(entries)}]; "
          f"zero-weight control P[4,6]=[{zero_lo//2}, {zero_hi//2}]")
    print(f"recovered x*bar(x)={h}; cofactor norm={cofactor_norm}; "
          f"allocation (ideal norm, value, accept)={allocations}")
    print(f"terminal generators={len(generated)} physical witness={generated[0]} "
          f"verified original energy={mu}")
    nonnegative_readouts(features, pairs, basis, A, mu, shell)


if __name__ == "__main__":
    main()
