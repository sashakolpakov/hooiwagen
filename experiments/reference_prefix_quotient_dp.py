"""Exact signed-cycle quotient DP versus exhaustive bounded words.

R=Z[X]/(X^4+1), C=101(1-X)^3 R, J=C(41,X-3).
Thus [R:C]=8*101^4, [C:J]=41, and C is precisely the lattice
whose coefficients divided by 101 all have the same parity.  Every
two-coordinate projection of J is the corresponding projection of C.
The energy is 3*sum(y_i^2)-2*sum(y_i*y_(i+1)), with signed wrap.
Local edge costs can be negative.  No ambient quotient is enumerated.
"""
from itertools import combinations, product
from fractions import Fraction
from math import gcd, isqrt
import json

N, SCALE, PRIME, ROOT = 4, 101, 41, 3


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def determinant(a):
    a = [[Fraction(x) for x in row] for row in a]
    answer = Fraction(1)
    for j in range(len(a)):
        pivot = next(i for i in range(j, len(a)) if a[i][j])
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            answer = -answer
        value = a[j][j]
        answer *= value
        for i in range(j+1, len(a)):
            ratio = a[i][j]/value
            for k in range(j+1, len(a)):
                a[i][k] -= ratio*a[j][k]
            a[i][j] = 0
    assert answer.denominator == 1
    return int(answer)


def in_c(word):
    if any(x % SCALE for x in word):
        return False
    return len({(x//SCALE) % 2 for x in word}) == 1


def quotient(word):
    assert in_c(word), "quotient is evaluated only on C"
    return sum((x//SCALE)*pow(ROOT, i, PRIME) for i, x in enumerate(word)) % PRIME


def local(left, right):
    return left % SCALE == right % SCALE == 0 and (left-right) % (2*SCALE) == 0


def edge_cost(left, right):
    return 3*left*left-2*left*right


def energy(word):
    return sum(edge_cost(word[i], word[i+1] if i+1 < N else -word[0])
               for i in range(N))


def padded(prefix):
    return prefix+(0,)*(N-len(prefix))


def add_record(table, key, cost, word, ties, total):
    old = table.get(key)
    if old is None:
        table[key] = (cost, word, ties, total)
    elif cost < old[0]:
        table[key] = (cost, word, ties, total+old[3])
    elif cost == old[0]:
        table[key] = (cost, min(word, old[1]), ties+old[2], total+old[3])
    else:
        table[key] = (old[0], old[1], old[2], total+old[3])


def solve(bound):
    alphabet = [SCALE*x for x in range(-bound, bound+1)]
    graph = {v: [w for w in alphabet if local(v, w)] for v in alphabet}
    finals, raw, edge_count, non_c_refs = {}, 0, 0, 0
    min_partial, nonzero_targets, max_states = 0, 0, 0
    for start in alphabet:
        coreach = [set() for _ in range(N+1)]
        coreach[N] = {-start}
        for i in range(N-1, -1, -1):
            coreach[i] = {v for v in alphabet if any(w in coreach[i+1] for w in graph[v])}
        refs = [{start: ()}]+[{} for _ in range(N)]
        for i in range(N):
            for v, prefix in refs[i].items():
                for w in graph[v]:
                    if w in coreach[i+1]:
                        candidate = prefix+(v,)
                        refs[i+1][w] = min(refs[i+1].get(w, candidate), candidate)
        non_c_refs += sum(not in_c(padded(prefix)) for layer in refs for prefix in layer.values())
        terminal_ref = refs[N][-start]
        target = -quotient(terminal_ref) % PRIME
        nonzero_targets += bool(target)
        states = {(start, 0, False): (0, (), 1, 1)}
        for i in range(N):
            following = {}
            for (v, residue, nonzero), (cost, prefix, ties, total) in states.items():
                difference = tuple(a-b for a, b in zip(padded(prefix), padded(refs[i][v])))
                assert quotient(difference) == residue
                for w in graph[v]:
                    if w not in refs[i+1]:
                        continue
                    shifted = refs[i][v]+(v,)
                    delta = tuple(a-b for a, b in zip(padded(shifted), padded(refs[i+1][w])))
                    voltage = quotient(delta)
                    edge_count += 1
                    next_cost = cost+edge_cost(v, w)
                    min_partial = min(min_partial, next_cost)
                    add_record(following, (w, (residue+voltage) % PRIME, nonzero or v != 0),
                               next_cost, prefix+(v,), ties, total)
            states = following
            max_states = max(max_states, len(states))
        raw += sum(record[3] for record in states.values())
        for (v, residue, nonzero), record in states.items():
            if residue == target:
                assert v == -start and quotient(record[1]) == 0
                add_record(finals, nonzero, *record)

    # Independent enumeration of every word in the one-coordinate image.
    brute = {}
    brute_raw, negative_valid_prefix = 0, False
    for word in product(alphabet, repeat=N):
        if not in_c(word):
            continue
        assert all(local(word[i], word[i+1] if i+1<N else -word[0]) for i in range(N))
        brute_raw += 1
        if quotient(word) == 0:
            cost = energy(word)
            assert cost == 3*sum(x*x for x in word)-2*(sum(word[i]*word[i+1] for i in range(N-1))-word[-1]*word[0])
            assert cost == sum(x*x for x in word)+sum((word[i]-(word[i+1] if i+1<N else -word[0]))**2 for i in range(N))
            add_record(brute, any(word), cost, word, 1, 1)
            partial = 0
            for i in range(N):
                partial += edge_cost(word[i], word[i+1] if i+1<N else -word[0])
                negative_valid_prefix |= partial < 0
    assert raw == brute_raw and finals == brute, (finals, brute)
    found = finals.get(True)
    return {"coordinate_bound_in_units_of_101": bound,
            "all_locally_valid_words": raw,
            "nonzero_J_words": 0 if found is None else found[3],
            "minimum": None if found is None else found[0],
            "minimum_div_101_squared": None if found is None else found[0]//SCALE**2,
            "minimizer_count": 0 if found is None else found[2],
            "lex_minimizer_div_101": None if found is None else [x//SCALE for x in found[1]],
            "smallest_DP_partial_cost_div_101_squared": min_partial//SCALE**2,
            "negative_partial_on_valid_J_word": negative_valid_prefix,
            "reference_prefixes_outside_C": non_c_refs,
            "starts_with_nonzero_terminal_target": nonzero_targets,
            "maximum_layer_states_for_one_start": max_states,
            "DP_transition_records": edge_count}


def main():
    assert pow(ROOT, N, PRIME) == PRIME-1
    shift = [[0]*N for _ in range(N)]
    for j in range(N-1):
        shift[j+1][j] = 1
    shift[0][-1] = -1
    pi = [[int(i==j)-shift[i][j] for j in range(N)] for i in range(N)]
    c_basis = [[SCALE*x for x in row] for row in matmul(matmul(pi, pi), pi)]
    p_basis = [[0]*N for _ in range(N)]
    p_basis[0][0] = PRIME
    for j in range(1, N):
        p_basis[0][j] = -pow(ROOT, j, PRIME)
        p_basis[j][j] = 1
    j_basis = matmul(c_basis, p_basis)
    index_c, index_j = abs(determinant(c_basis)), abs(determinant(j_basis))
    assert index_c == 8*SCALE**N and index_j == PRIME*index_c
    assert all(in_c(tuple(column)) for column in zip(*c_basis))
    assert all(quotient(tuple(column)) == 0 for column in zip(*j_basis))
    for i in range(N):
        # Index of the true two-coordinate projection is gcd of its maximal minors.
        rows = [j_basis[i], j_basis[(i+1) % N]]
        projection_index = 0
        for a, b in combinations(range(N), 2):
            projection_index = gcd(projection_index, rows[0][a]*rows[1][b]-rows[0][b]*rows[1][a])
        assert abs(projection_index) == 2*SCALE*SCALE
    reports = [solve(2), solve(3)]
    # The second bounded run supplies an incumbent.  The displayed SOS gives
    # q(y) >= sum y_i^2, so the next alphabet contains every global improvement.
    complete_bound = isqrt(reports[-1]["minimum_div_101_squared"])
    complete = solve(complete_bound)
    assert complete["negative_partial_on_valid_J_word"]
    negative_minimum = tuple(SCALE*z for z in (-3, -5, -1, 1))
    assert quotient(negative_minimum) == 0 and energy(negative_minimum) == complete["minimum"]
    assert edge_cost(*negative_minimum[:2]) == -3*SCALE*SCALE
    print(json.dumps({"ambient_index_R_over_C": index_c,
                      "residual_index_C_over_J": index_j//index_c,
                      "true_projection_index": 2*SCALE*SCALE,
                      "bounded_reports": reports,
                      "complete_SVP_report": complete,
                      "minimum_with_negative_first_edge_div_101": [-3, -5, -1, 1],
                      "negative_first_edge_cost": -3*SCALE*SCALE,
                      "complete_alphabet_derived_from_incumbent": True,
                      "status": "PASS"}, indent=2))


if __name__ == "__main__":
    main()
