"""Certify a degree-32 ramified minimum missed by every signed-root graph."""

from collections import defaultdict
from itertools import combinations, product

from flint import fmpz_mat
from sympy import Matrix, diag, eye, zeros

from conductor_quotient_proposals import gram_minors, shortest_coefficients
from conductor_symmetry_examples import orbit_action
from exact_svp import energy, matrix_vector
from nonfree_minima import enumerate_ball


Q_ROW = [368, 112, -20, 80, 112, -112, -80, 80, 0, -80, 80, 112, -112, -80, 20, -112]
C_ROW = [-60, -110, -47, 64, -22, -41, 44, 67, -67, -44, 41, 22, -64, 47, 110, 60]


def integer_rows(matrix):
    return [list(map(int, row)) for row in matrix.tolist()]


def least_through(gram, cap):
    original = fmpz_mat(integer_rows(gram))
    reduced, change = original.lll(transform=True, rep="gram", gram="exact")
    assert abs(change.det()) == 1 and reduced == change * original * change.transpose()
    minima, nodes = shortest_coefficients(integer_rows(reduced), cap)
    if not minima:
        return None, 0, nodes
    witness = fmpz_mat([list(minima[0])]) * change
    energy = int((witness * original * witness.transpose())[0, 0])
    return energy, len(minima), nodes


def half_degree_join(q, cross, fixed_min):
    # Every improvement has Q(a)+Q(b)<2*fixed_min. A scalar rotation
    # puts the cheaper component first, and a common rotation fixes its orbit.
    least, _, _ = least_through(q, int(q[0, 0]))
    q_rows = integer_rows(q)
    words, _ = enumerate_ball(q_rows, 2*fixed_min - least - 1)
    odd = {word: energy(q_rows, word) for word in words if sum(word) % 2}
    cheaper = {word for word, cost in odd.items() if cost < fixed_min}
    first_words = []
    while cheaper:
        word = min(cheaper)
        first_words.append(word)
        for _ in range(2*q.rows):
            cheaper.remove(word)
            word = (-word[-1], *word[:-1])

    cross_transpose = integer_rows(cross.T)
    best, witnesses = fixed_min, []
    for a in first_words:
        linear = matrix_vector(cross_transpose, a)
        for b, cost in odd.items():
            if odd[a] > cost or odd[a] + cost >= 2*fixed_min:
                continue
            total = odd[a] + cost + 2*sum(x*y for x, y in zip(linear, b))
            if total < best:
                best, witnesses = total, []
            if total == best:
                witnesses.append((a, b))
    # Restore the original scalar orbits, including both component orders.
    minima = set()
    for a, b in witnesses:
        for _ in range(4*q.rows):
            minima.add((a, b))
            a, b = (-b[-1], *b[:-1]), a
    return best, len(minima), len(first_words), len(odd)


def near_involutions(n):
    # If b*sigma has squared distortion <=3, the reciprocal singular pairs
    # give normalized Frobenius norm squared <=5/3. Since sigma itself has
    # distortion strictly below 3, this forces coefficient norm squared <5.
    # b*sigma(b)=1 modulo (1-X) forces odd coefficient sum, hence a signed
    # monomial or a signed trinomial. Check this entire superset of candidates.
    survivors = []
    tested = 0
    for weight in (1, 3):
        for sites in combinations(range(n), weight):
            for signs in product((-1, 1), repeat=weight):
                tested += 1
                terms = tuple(zip(sites, signs))
                relative_norm = defaultdict(int)
                for i, s in terms:
                    for j, t in terms:
                        wrap, k = divmod(i + j, n)
                        relative_norm[k] += s * t * (-1) ** ((j + wrap) % 2)
                if relative_norm[0] == 1 and all(
                    value == 0 for k, value in relative_norm.items() if k
                ):
                    survivors.append(terms)
    assert survivors == [((0, -1),), ((0, 1),)]
    return tested, survivors


def main():
    m = len(Q_ROW)
    y, identity = orbit_action(m), eye(m)

    def matrix_with_shifts(row):
        return Matrix.vstack(*[(y**j * Matrix(row)).T for j in range(m)])

    q, cross = map(matrix_with_shifts, (Q_ROW, C_ROW))
    gram = Matrix.vstack(Matrix.hstack(q, cross), Matrix.hstack(cross.T, q))
    scalar = Matrix.vstack(Matrix.hstack(zeros(m), y), Matrix.hstack(identity, zeros(m)))
    reflection = diag(identity, -identity)
    assert gram == gram.T and scalar.T * gram * scalar == gram
    assert reflection**2 == eye(2 * m) and reflection * scalar == -scalar * reflection
    # Positive pivots in both identities certify q>0 and q(Tx)<3q(x) for x!=0.
    gram_minors(integer_rows(gram))
    distortion = 3 * gram - reflection.T * gram * reflection
    _, leading_minors = gram_minors(integer_rows(distortion))
    assert min(leading_minors) > 0
    tested, survivors = near_involutions(2 * m)
    for ((_, sign),) in survivors:
        candidate = sign * reflection
        assert candidate**2 == eye(2 * m) and candidate * scalar == -scalar * candidate
        assert 3 * gram - candidate.T * gram * candidate == distortion

    # The parent is (1-X)R, or equivalently the even coefficient-sum lattice.
    parent = eye(2 * m) - scalar
    assert abs(parent.det()) == 2 and all(sum(parent[:, j]) % 2 == 0 for j in range(2 * m))
    parent_inverse = parent.inv()
    on_parent = parent_inverse * reflection * parent
    ramified_scalar = parent_inverse * (eye(2*m) + scalar)
    assert all(x.is_Integer for x in on_parent) and all(x.is_Integer for x in ramified_scalar)
    assert all(x % 2 == 0 for x in on_parent - ramified_scalar)
    assert any(x % 2 for x in on_parent - eye(2*m))
    a = identity[:, 0]
    b = -identity[:, 3] + identity[:, 4] - identity[:, 15]
    witness = a.col_join(b)
    assert all(x.is_Integer for x in parent_inverse * witness)
    witness_energy = int((witness.T * gram * witness)[0])
    full, count, parent_nodes = least_through(parent.T * gram * parent, witness_energy)
    assert full == witness_energy == 508 and count == 128

    fixed = identity - y
    fixed_min, _, fixed_nodes = least_through(fixed.T * q * fixed, 512)
    assert fixed_min == 512
    joined, joined_count, first_orbits, partner_words = half_degree_join(q, cross, fixed_min)
    assert (joined, joined_count, first_orbits) == (full, count, 6)
    graph_hits = []
    graph_nodes = 0
    for k in range(2 * m):
        graph = Matrix.vstack(identity, y**k)
        assert all(x.is_Integer for x in parent_inverse * graph)
        graph_min, _, nodes = least_through(graph.T * gram * graph, 516)
        if graph_min is not None:
            graph_hits.append((k, graph_min))
        graph_nodes += nodes
    assert graph_hits == [(1, 516), (30, 516)]
    print(
        f"degree={2 * m} distortion_strictly_below=3 positive_pivots={2 * m} "
        f"multipliers_tested={tested} near_involutions={len(survivors)} "
        f"parent_min={full} parent_minimizers={count} fixed_min={fixed_min} "
        f"half_degree_first_orbits={first_orbits} partner_words={partner_words} "
        f"graphs_tested={2 * m} graph_min=516 attaining_exponents={[k for k, _ in graph_hits]} "
        f"nodes(parent,fixed,graphs)={(parent_nodes, fixed_nodes, graph_nodes)}"
    )


if __name__ == "__main__":
    main()
