"""Classical replay of a real-projective residue line in a dyadic cyclotomic ring.

For x,y in s*O_real + M*R, every coefficient of x*bar(y)-y*bar(x) is
divisible by M and has magnitude at most 2 sqrt(q(x)q(y)). A short LLL row
therefore fixes the exact real line of all matching words through a given cap.
The original native lattice on that line is priced by exact enumeration.

The test constructs directions from specified native LLL rows above the cap.
It multiplies them by a real unit modulo M and centers the coefficients, so
the residue representative can lie off the original real line. This choice
preserves the modular direction. No minimum is supplied to the decoder.
Each eligible row costs an integral window HNF, one full-rank LLL, and a
saturated half-rank SVP. The independent ball join runs after acquisition.
"""

from flint import fmpz_mat

from cm_reflection_targets import fixed_equation, multiply
from folded_anchor_windows import energy, evaluate, native_basis, reduce_rows
from half_degree_carrier_cut import check_input, price_basis
from multiplicative_tower_cut import impose_evaluation
from skew_product_path_basis import direct_ball


def units(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def real_basis(n):
    # The fixed integral vectors for conjugation have paired opposite signs.
    basis = units(n)
    return [basis[0]] + [
        tuple(a - b for a, b in zip(basis[j], basis[n - j])) for j in range(1, n // 2)
    ]


def reencode(anchor, modulus):
    # 1 + M/2 * (zeta + zeta^-1) is its own inverse modulo M for 4 | M.
    n = len(anchor)
    rho = real_basis(n)[int(n > 2)]
    u = tuple(int(i == 0) + (modulus // 2) * a for i, a in enumerate(rho))
    assert tuple(a % modulus for a in multiply(u, u)) == units(n)[0]
    return tuple((a + modulus // 2) % modulus - modulus // 2 for a in multiply(u, anchor))


def window_basis(s, modulus, p, root):
    n = len(s)
    generators = [multiply(s, b) for b in real_basis(n)]
    generators.extend(tuple(modulus * x for x in e) for e in units(n))
    h = fmpz_mat(generators).hnf()
    lattice = fmpz_mat([row for row in h.tolist() if any(row)])
    assert lattice.nrows() == n
    return impose_evaluation(lattice, root, p).hnf()


def contains(basis, word):
    """Integral membership in an upper-triangular full-rank row HNF."""
    rem = list(word)
    for i, row in enumerate(basis.tolist()):
        q, r = divmod(rem[i], int(row[i]))
        if r:
            return False
        rem = [a - q * int(b) for a, b in zip(rem, row)]
    return not any(rem)


def original_line(y, p, root):
    # Kernel of x -> x*bar(y)-y*bar(x), with the original native check.
    n = len(y)
    equations = fmpz_mat([fixed_equation(e, y, 0) for e in units(n)])
    h, u = equations.hnf(transform=True)
    assert u * equations == h and abs(u.det()) == 1
    basis = [row for row, image in zip(u.tolist(), h.tolist()) if not any(image)]
    assert len(basis) == n // 2
    return impose_evaluation(fmpz_mat(basis), root, p)


def price(s, modulus, p, root, budget):
    check_input(len(s), p, root)
    if modulus < 2 or modulus & (modulus - 1) or budget <= 0:
        raise ValueError("expected a power-of-two modulus and a positive energy cap")
    W = window_basis(s, modulus, p, root)
    reduced, transform = W.lll(gram="exact", transform=True)
    assert transform * W == reduced and abs(transform.det()) == 1
    y = min((tuple(map(int, row)) for row in reduced.tolist()), key=energy)
    q = energy(y)
    if 4 * q * budget >= modulus**2:
        return W, y, None
    assert contains(W, y) and evaluate(y, root, p) == 0
    line = original_line(y, p, root)
    result = price_basis(line, 100_000)
    assert result["status"] == "exact" and result["rank"] == len(y) // 2
    assert not any(fixed_equation(result["witness"], y, 0))
    return W, y, result


def replay(n, p, root, delta, margin):
    rows = reduce_rows(native_basis(n, p, root), delta)
    incumbent = min(map(energy, rows))
    budget = incumbent - margin
    modulus = 1 << (128 * n * budget).bit_length()
    trials = []
    for index, row in enumerate(rows):
        if energy(row) <= budget:
            continue
        s = reencode(row, modulus)
        window, y, result = price(s, modulus, p, root, budget)
        assert contains(window, row) and any(fixed_equation(row, s, 0))
        assert result is not None and 4 * energy(y) * budget < modulus**2
        # The centered representative s can lie off the identified line.
        # Since the entire row was used to generate s, direct pricing on
        # the real line of the row is also a baseline on these fixtures.
        assert not any(fixed_equation(row, y, 0))
        assert evaluate(result["witness"], root, p) == 0
        trials.append((index, window, y, result))

    # Independent physical ball join after all labels have been priced.
    reference = direct_ball(n, p, root, budget)
    minimum = min(map(energy, reference))
    winners = {x for x in reference if energy(x) == minimum}
    matching = set()
    hits = []
    near_y = []
    for index, window, y, result in trials:
        members = {x for x in reference if contains(window, x)}
        on_line = {x for x in reference if not any(fixed_equation(x, y, 0))}
        assert members <= on_line
        if on_line:
            assert result["price"] == min(map(energy, on_line))
        else:
            assert result["price"] > budget
        matching.update(members & winners)
        if result["price"] == minimum:
            hits.append(index)
        if energy(y) == minimum:
            near_y.append(index)
    assert matching and near_y and len(trials) == sum(energy(row) > budget for row in rows)
    first = next((i, y) for i, _, y, _ in trials if energy(y) == minimum)
    nodes = sum(result["nodes"] for _, _, _, result in trials)
    print(f"PASS n={n}, p={p}, root={root}, M={modulus}, LLL incumbent={incumbent}, B={budget}")
    print("strict rows priced", len(trials), "exact real-line ranks", n // 2,
          "total line-enumeration nodes", nodes)
    print("window LLL minimum rows", near_y, "original-line minimum rows", hits)
    print("matched minima in modular windows", len(matching), "of", len(winners),
          "global energy", minimum, "first recovered row and word", first)
    return minimum, near_y, hits, len(matching), len(winners)


if __name__ == "__main__":
    small = replay(8, 241, 111, .75, 0)
    assert small == (5, [2, 5], [2, 5], 4, 16)
    strict = replay(16, 99_713, 43_978, .99, 1)
    assert strict == (8, [6, 8, 9], [6, 8, 9, 10, 12, 13, 15], 6, 32)
