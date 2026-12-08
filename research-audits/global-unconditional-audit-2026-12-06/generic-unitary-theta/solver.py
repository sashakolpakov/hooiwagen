"""Factor-free exact theta transfer from a rational coefficient-basis matrix.

Input basis vectors are COLUMNS. The only arithmetic library is python-flint.
No prime, residue root, ideal factorization, or known minimum is an input.
Cost is polynomial in the numerical intersection index, not its bit length.
"""

from collections import Counter
from math import isqrt, lcm, prod
import time

from flint import fmpq_mat, fmpz_mat


def integer_matrix(matrix):
    rows = []
    for row in matrix.tolist():
        if any(x.denominator != 1 for x in row):
            raise ValueError("expected an integer matrix")
        rows.append([int(x) for x in row])
    return fmpz_mat(rows)


def column_hnf(matrix):
    """FLINT row HNF transposed; canonical lower-triangular column basis."""
    rows = matrix.transpose().hnf().tolist()
    rows = [row for row in rows if any(row)]
    n = matrix.nrows()
    if len(rows) != n:
        raise ValueError("column generators do not have full rank")
    answer = fmpz_mat(rows).transpose()
    assert all(answer[i, j] == 0 for i in range(n) for j in range(i+1, n))
    assert all(answer[i, i] > 0 for i in range(n))
    return answer


def coefficient_rotation(n):
    out = [[0]*n for _ in range(n)]
    out[0][-1] = -1
    for j in range(n-1):
        out[j+1][j] = 1
    return fmpz_mat(out)


class BoxQuotient:
    """Z^n / H Z^n using the column-HNF diagonal box, without SNF transforms."""

    def __init__(self, hnf):
        self.h = [[int(x) for x in row] for row in hnf.tolist()]
        self.n = len(self.h)
        self.diagonal = [self.h[j][j] for j in range(self.n)]
        self.order = prod(self.diagonal)
        self.strides = []
        stride = 1
        for d in self.diagonal:
            self.strides.append(stride)
            stride *= d
        self.columns = [[(i, self.h[i][j]) for i in range(j, self.n)
                         if self.h[i][j]] for j in range(self.n)]
        self.reduction_calls = 0
        self.representatives = [tuple((k//s) % d for d, s in
                                     zip(self.diagonal, self.strides))
                                for k in range(self.order)]

    def label(self, vector):
        self.reduction_calls += 1
        v = list(vector)
        for j, diagonal in enumerate(self.diagonal):
            quotient = v[j]//diagonal
            if quotient:
                for i, entry in self.columns[j]:
                    v[i] -= quotient*entry
        assert all(0 <= v[j] < self.diagonal[j] for j in range(self.n))
        return sum(v[j]*self.strides[j] for j in range(self.n))


def prepare(basis_numerator, basis_denominator):
    start = time.monotonic()
    n = len(basis_numerator)
    if n < 2 or n & (n-1) or any(len(row) != n for row in basis_numerator):
        raise ValueError("basis must be square of dyadic dimension at least two")
    if not isinstance(basis_denominator, int) or basis_denominator <= 0:
        raise ValueError("basis denominator must be a positive integer")
    numerator = fmpz_mat(basis_numerator)
    basis = fmpq_mat(numerator)/basis_denominator
    gram = integer_matrix(basis.transpose()*basis)
    if gram.det() != 1:
        raise ValueError("coefficient Gram must be integral and unimodular")
    inverse_basis = basis.inv()
    rotation = coefficient_rotation(n)
    input_rotation = integer_matrix(inverse_basis*fmpq_mat(rotation)*basis)

    # Canonicalizing the ideal basis prevents harmless input shears from
    # inflating quotient representatives. The original basis is retained.
    canonical_numerator = column_hnf(numerator)
    canonical = fmpq_mat(canonical_numerator)/basis_denominator
    inverse_canonical = canonical.inv()
    joined = fmpz_mat([
        [int(numerator[i, j]) for j in range(n)]
        + [basis_denominator*int(i == j) for j in range(n)]
        for i in range(n)
    ])
    lam = fmpq_mat(column_hnf(joined))/basis_denominator
    intersection = column_hnf(integer_matrix(lam.inv().transpose()))
    in_ideal = integer_matrix(inverse_canonical*fmpq_mat(intersection))
    x_group = BoxQuotient(intersection)
    y_group = BoxQuotient(column_hnf(in_ideal))
    index = x_group.order
    if index != y_group.order or index % 2 != 1:
        raise AssertionError("validated dyadic unitary ideal has inconsistent odd index")
    assert abs(intersection.det()) == index
    assert abs(lam.det()*index) == 1
    canon_rotation = integer_matrix(inverse_canonical*fmpq_mat(rotation)*canonical)
    jr = [[int(x) for x in row] for row in canon_rotation.tolist()]
    permutation = []
    for rep in y_group.representatives:
        shifted = [sum(jr[i][j]*rep[j] for j in range(n)) for i in range(n)]
        permutation.append(y_group.label(shifted))
    assert sorted(permutation) == list(range(index)) and permutation[0] == 0
    visited = [False]*index
    orbits = []
    for label in range(index):
        if visited[label]:
            continue
        current = label
        orbit = []
        while not visited[current]:
            visited[current] = True
            orbit.append(current)
            current = permutation[current]
        assert current == label
        expected = 1 if label == 0 else 2*n
        assert len(orbit) == expected
        orbits.append(orbit)
    assert len(orbits) == 1+(index-1)//(2*n)
    return {
        "n": n, "N": index, "basis": basis, "inverse_basis": inverse_basis,
        "gram": gram, "canonical": canonical, "X": x_group, "Y": y_group,
        "orbits": orbits, "input_rotation": input_rotation,
        "setup_seconds": time.monotonic()-start,
    }


def center_coset(data, label):
    n = data["n"]
    coordinates = data["Y"].representatives[label]
    y = data["canonical"]*fmpq_mat([[x] for x in coordinates])
    centered = []
    integer_shift = []
    denominator = 1
    for i in range(n):
        value = y[i, 0]
        num, den = int(value.numerator), int(value.denominator)
        shift = (2*num+den)//(2*den)
        x = value-shift
        assert -1 <= 2*x < 1
        centered.append(x)
        integer_shift.append(shift)
        denominator = lcm(denominator, int(x.denominator))
    assert denominator % 2 == 1
    a = [int(x*denominator) for x in centered]
    squared = sum(x*x for x in a)
    k0, remainder = divmod(squared, denominator)
    assert remainder == 0
    target = data["X"].label(integer_shift)
    # The odd-order character has exactly denominator D: a Bezout gcd is
    # equivalent here to minimality of this common denominator.
    from math import gcd
    assert gcd(denominator, *a) == 1
    return a, denominator, k0, target


def coordinate_permutations(group, width):
    """All +/- bounded powers of the n ordinary coordinate generators."""
    n, order = group.n, group.order
    output = []
    for j in range(n):
        plus = []
        for representative in group.representatives:
            value = list(representative)
            value[j] += 1
            plus.append(group.label(value))
        assert sorted(plus) == list(range(order))
        minus = [0]*order
        for k, value in enumerate(plus):
            minus[value] = k
        powers = {0: list(range(order)), 1: plus, -1: minus}
        for u in range(2, width+1):
            powers[u] = [plus[s] for s in powers[u-1]]
            powers[-u] = [minus[s] for s in powers[-u+1]]
        output.append(powers)
    return output


def decode_word(code, n, width):
    radix = 2*width+1
    digits = [0]*n
    for j in range(n-1, -1, -1):
        code, digit = divmod(code, radix)
        digits[j] = digit-width
    assert code == 0
    return digits


def verify_witness(data, numerator, denominator, energy):
    x = fmpq_mat([[a] for a in numerator])/denominator
    z = integer_matrix(data["inverse_basis"]*x)
    assert data["basis"]*fmpq_mat(z) == x
    assert (x.transpose()*x)[0, 0] == energy
    assert (z.transpose()*data["gram"]*z)[0, 0] == energy
    assert any(numerator) == (energy != 0)
    return {
        "numerator": numerator, "denominator": denominator,
        "original_basis_coordinates": [int(z[j, 0]) for j in range(data["n"])],
        "energy": energy, "verified_original_basis_membership": True,
        "verified_original_gram_energy": True,
    }


def theta_from_basis(basis_numerator, basis_denominator, cap, progress=None):
    if not isinstance(cap, int) or cap < 0:
        raise ValueError("cap must be a nonnegative integer")
    started = time.monotonic()
    data = prepare(basis_numerator, basis_denominator)
    n, index = data["n"], data["N"]
    width = isqrt(cap)+1
    before_permutations = time.monotonic()
    permutations = coordinate_permutations(data["X"], width)
    permutation_seconds = time.monotonic()-before_permutations
    theta = [0]*(cap+1)
    witnesses = {}
    totals = Counter()
    reports = []
    order_histogram = Counter()
    radix = 2*width+1
    if progress:
        progress({"stage": "prepared", "n": n, "N": index,
                  "orbits": len(data["orbits"]), "elapsed": time.monotonic()-started})
    for orbit_number, orbit in enumerate(data["orbits"]):
        rep = orbit[0]
        a, denominator, k0, target = center_coset(data, rep)
        order_histogram[denominator] += len(orbit)
        cost_cap = denominator*cap-k0
        local = Counter()
        counts = [0]*(cap+1)
        peak = 0
        if progress:
            progress({"stage": "orbit_started", "orbit": orbit_number,
                      "orbits_completed": len(reports), "representative_label": rep,
                      "denominator_order": denominator, "cost_cap": cost_cap,
                      "completed_work": dict(totals), "current_work": local,
                      "theta_so_far": list(theta)})
        if cost_cap >= 0:
            # A state value contains its exact count and one packed predecessor
            # word. It never contains the physical coefficient-candidate list.
            table = {0: [1, 0]}
            for j in range(n):
                options = []
                for u in range(-width, width+1):
                    cost = denominator*u*u+2*a[j]*u
                    assert cost >= 0
                    local["coordinate_options_considered"] += 1
                    if cost <= cost_cap:
                        options.append((u+width, cost, permutations[j][u]))
                    else:
                        local["coordinate_options_rejected"] += 1
                new = {}
                for key, (multiplicity, code) in table.items():
                    old_cost, syndrome = divmod(key, index)
                    local["states_processed"] += 1
                    for digit, cost, perm in options:
                        local["transition_attempts"] += 1
                        next_cost = old_cost+cost
                        if next_cost > cost_cap:
                            local["cap_rejected_transitions"] += 1
                            continue
                        local["accepted_updates"] += 1
                        next_key = next_cost*index+perm[syndrome]
                        old = new.get(next_key)
                        if old is None:
                            new[next_key] = [multiplicity, code*radix+digit]
                        else:
                            old[0] += multiplicity
                            local["merged_updates"] += 1
                table = new
                peak = max(peak, len(table))
                assert len(table) <= index*(cap+1)
                local["layers_completed"] += 1
                if progress:
                    progress({"stage": "layer_complete", "orbit": orbit_number,
                              "orbits_completed": len(reports), "coordinate": j,
                              "completed_work": dict(totals), "current_work": dict(local),
                              "current_states": len(table), "peak_states": peak,
                              "theta_so_far": list(theta)})
            for key, (multiplicity, code) in table.items():
                cost, syndrome = divmod(key, index)
                if syndrome != target:
                    local["final_wrong_syndrome_states"] += 1
                    continue
                energy, remainder = divmod(k0+cost, denominator)
                assert remainder == 0 and 0 <= energy <= cap
                counts[energy] += multiplicity
                local["final_target_states"] += 1
                if energy not in witnesses:
                    digits = decode_word(code, n, width)
                    numerator = [a[j]+denominator*digits[j] for j in range(n)]
                    witnesses[energy] = verify_witness(data, numerator, denominator, energy)
        else:
            local["baseline_skipped_orbits"] += 1
        for energy, number in enumerate(counts):
            theta[energy] += len(orbit)*number
        totals.update(local)
        report = {
            "representative_label": rep, "orbit_size": len(orbit),
            "denominator_order": denominator, "baseline_scaled": k0,
            "cost_cap": cost_cap, "target_syndrome": target,
            "theta_one_fiber": counts, "peak_states": peak,
            "state_bound": index*(cap+1), "work": dict(local),
        }
        reports.append(report)
        if progress:
            progress({"stage": "orbit_complete", "orbit": orbit_number,
                      "orbits_completed": len(reports), "theta_so_far": theta,
                      "work_so_far": dict(totals), "elapsed": time.monotonic()-started})
    assert theta[0] == 1
    minimum = next((i for i in range(1, cap+1) if theta[i]), None)
    for i, number in enumerate(theta):
        assert (number > 0) == (i in witnesses)
    return {
        "status": "complete", "input_model": "rational coefficient basis; vectors are columns",
        "n": n, "N": index, "cap": cap, "theta": theta, "minimum": minimum,
        "minimum_witness": witnesses.get(minimum),
        "witnesses_by_energy": {str(k): v for k, v in sorted(witnesses.items())},
        "X_hnf_diagonal": data["X"].diagonal,
        "Y_hnf_diagonal": data["Y"].diagonal,
        "denominator_order_histogram": dict(sorted(order_histogram.items())),
        "orbit_size_histogram": dict(Counter(map(len, data["orbits"]))),
        "orbits_processed": len(reports), "denominator_cosets": index,
        "peak_states": max((r["peak_states"] for r in reports), default=0),
        "state_bound": index*(cap+1), "work": dict(totals),
        "X_reduction_calls": data["X"].reduction_calls,
        "Y_reduction_calls": data["Y"].reduction_calls,
        "generator_permutations_acquired": n,
        "generator_permutation_entries": n*index,
        "bounded_digit_permutation_entries": n*index*(2*width+1),
        "scalar_quotient_permutation_entries": index,
        "quotient_box_integer_entries": 2*n*index,
        "full_rank_column_hnf_calls": 4,
        "validation": {"integral_gram": True, "gram_determinant_one": True,
                       "integral_scalar_rotation": True, "odd_intersection_index": True,
                       "all_nonzero_scalar_orbits_free": True},
        "setup_seconds": data["setup_seconds"], "permutation_seconds": permutation_seconds,
        "seconds": time.monotonic()-started, "orbits": reports,
    }
