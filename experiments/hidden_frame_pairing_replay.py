"""One-call primitive and historical adaptive pairing tests on scrambled inputs.

The safe fixtures supply all weak vectors. They test the algebraic algorithm but
do not claim a weak-vector solver or that those fixtures satisfy a global gap.
The last fixture checks what fails for an unrestricted weak vector in the frame.
"""

from dataclasses import dataclass
from math import gcd
from random import Random

from sympy import Matrix, diag, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form


def integral(matrix):
    return all(x.is_Integer for x in matrix)


def column_hnf(matrix):
    assert integral(matrix)
    return hermite_normal_form(Matrix(matrix.tolist()))


def multiple(matrix, modulus):
    return integral(matrix / modulus)


def belongs(basis, words):
    return integral(basis.inv() * words)


def next_kernel(rows):
    """A full integer column basis for all t with rows*t=0 modulo four."""
    d = rows.cols
    basis = eye(d)
    for row in rows.tolist():
        r = [int(x) % 4 for x in Matrix([row]) * basis]
        if not any(r):
            continue
        modulus = 4 if any(c % 2 for c in r) else 2
        if modulus == 2:
            r = [c // 2 for c in r]
        pivot = next(i for i, c in enumerate(r) if c % 2)
        lift = eye(d)
        inv = pow(r[pivot], -1, modulus)
        for i in range(d):
            if i != pivot:
                lift[pivot, i] = (-inv * r[i]) % modulus
        lift[pivot, pivot] = modulus
        basis = column_hnf(basis * lift)
    assert multiple(rows * basis, 4)
    # An independent image calculation uses a different HNF, in the codomain.
    image = column_hnf(rows.row_join(4 * eye(rows.rows)))
    assert abs(basis.det()) * abs(image.det()) == 4 ** rows.rows
    return basis


def one_call(gram, action, weak):
    """Recover the neighbor from one supplied vector and the original input."""
    w = weak()
    d = gram.rows
    n = d // 2
    assert w.shape == (d, 1) and integral(w) and any(w)
    content = gcd(*(int(x) for x in w))
    primitive = w / content
    assert not multiple(gram * primitive, 2)
    orbit = [primitive]
    for _ in range(1, n):
        orbit.append(action * orbit[-1])
    rows = Matrix.hstack(*orbit).T * gram
    kernel = next_kernel(rows)
    index = int(abs(kernel.det()))
    assert 2 ** (n + 1) <= index <= 4 ** n
    assert multiple(kernel.T * gram * kernel, 2)
    neighbor = column_hnf(kernel.row_join(2 * eye(d)))
    assert abs(neighbor.det()) == 2 ** n
    divided_gram = neighbor.T * gram * neighbor / 2
    assert integral(divided_gram) and divided_gram.det() == 1
    assert all(x % 2 == 0 for x in divided_gram.diagonal())
    return content, primitive, kernel, neighbor


@dataclass
class Stage:
    before: Matrix
    after: Matrix
    halvings: int
    original: Matrix
    reduced: Matrix


def descend(gram, action, weak, start=None):
    """Use only the written Gram, action and supplied weak-vector function."""
    d = gram.rows
    n = d // 2
    assert gram.is_symmetric() and integral(gram) and gram.det() == 1
    assert action.T * gram * action == gram and action**n == -eye(d)
    basis = eye(d) if start is None else start
    stages = []
    while not multiple(basis.T * gram * basis, 2):
        assert belongs(basis, action * basis)
        # As a separate arithmetic cross-check N=4P# is written in coordinates of L.
        N = 4 * gram.inv() * basis.inv().T
        assert multiple(N, 2)
        source = weak(basis)
        w = source
        halves = 0
        assert any(w) and belongs(basis, w)
        while multiple(basis.T * gram * w, 4):
            assert belongs(N, w)
            w = w / 2
            assert integral(w) and belongs(basis, w)
            halves += 1
        assert not belongs(N, w)
        orbit = []
        for _ in range(n):
            orbit.append(w)
            w = action * w
        w = orbit[0]
        rows = Matrix.hstack(*orbit).T * gram * basis
        child = column_hnf(basis * next_kernel(rows))
        assert belongs(basis, child) and abs(child.det()) > abs(basis.det())
        assert belongs(child, action * child)
        stages.append(Stage(basis, child, halves, source, w))
        basis = child
    return stages, basis


def shift(n):
    P = zeros(n)
    for i in range(n - 1):
        P[i + 1, i] = 1
    P[0, n - 1] = -1
    return P


def scramble(d, seed):
    rng = Random(seed)
    T = eye(d)
    for _ in range(4 * d):
        i, j = rng.sample(range(d), 2)
        T[:, i] += rng.choice((-1, 1)) * T[:, j]
    return T


class Fixture:
    def __init__(self, n, seed, coefficients=None):
        self.n = n
        P = shift(n)
        if coefficients is None:
            coefficients = [0] * n
            for j, c in enumerate((1, 1, -1, 2)):
                coefficients[j * (n // 4)] = c
        f = sum((c * P**j for j, c in enumerate(coefficients) if c), zeros(n))
        assert multiple(f.T * f + eye(n), 4)
        assert sum(c * c for c in coefficients) % 8 == 7
        chart = eye(n).row_join(zeros(n)).col_join(f.row_join(4 * eye(n))) / 2
        T = scramble(2 * n, seed)
        self.B = chart * T
        self.gram = self.B.T * self.B
        self.action = T.inv() * diag(P, P) * T
        self.F = column_hnf(2 * self.B.inv())
        self.pi = eye(2 * n) - self.action
        self.projector = eye(n) - P
        self.f = f
        assert self.gram.det() == 1 and integral(self.gram)
        assert all(c % 2 == 0 for c in self.gram.diagonal())

    def ideal_stage(self, s):
        return column_hnf(self.F.row_join(self.pi**s))

    def check_threshold(self):
        for s in range(2 * self.n + 1):
            basis = self.ideal_stage(s)
            assert abs(basis.det()) == 2**s
            assert multiple(basis.T * self.gram * basis, 2) == (s >= self.n)
            if s < self.n:
                assert multiple(4 * self.gram.inv() * basis.inv().T, 2)
        assert self.ideal_stage(2 * self.n) == self.F

    def planted(self, target_s, halvings):
        """This is the only frame-dependent part of the weak oracle."""
        e = eye(self.n)[:, 0]
        # a=2*pi^(n-s) modulo 4 has valuation exactly 2n-s.
        raw = 2 * (self.projector ** (self.n - target_s)) * e
        a = Matrix([int(c) % 4 for c in raw])
        physical = (2 * a).col_join(zeros(self.n, 1))
        w = 2**halvings * self.B.inv() * physical
        assert belongs(self.F, w)
        return w

    def audit(self, stages, end, plan, start_s):
        s = start_s
        assert len(stages) == len(plan)
        for stage, (next_s, halves) in zip(stages, plan):
            assert stage.before == self.ideal_stage(s)
            assert stage.after == self.ideal_stage(next_s)
            assert belongs(self.F, stage.original) and belongs(self.F, stage.reduced)
            assert stage.original == 2**halves * stage.reduced
            assert stage.halvings == halves
            assert belongs(stage.after, self.F)
            s = next_s
        assert end == self.ideal_stage(self.n)
        assert multiple(end.T * self.gram * end, 2)
        # At s=n it is exactly the saturated point 2L+F in the displayed chain.
        assert end == column_hnf(self.F.row_join(2 * eye(2 * self.n)))


def safe_replay(fixture, start_s, plan):
    candidates = iter(fixture.planted(s, h) for s, h in plan)
    start = fixture.ideal_stage(start_s)
    stages, end = descend(fixture.gram, fixture.action, lambda _: next(candidates), start)
    fixture.audit(stages, end, plan, start_s)
    print(f"n={fixture.n}, start s={start_s}: "
          f"indices {[abs(stages[0].before.det())] + [abs(x.after.det()) for x in stages]}, "
          f"halvings {[x.halvings for x in stages]}; terminal Gram/2 integral.")


def primitive_replay(label, fixture):
    """Exercise every possible primitive pairing index on this planted graph."""
    n = fixture.n
    d = 2 * n
    e = eye(n)[:, 0]
    base = fixture.B.inv()
    true_neighbor = column_hnf(fixture.F.row_join(2 * eye(d)))
    contents = []
    exponents = []
    for k in range(n):
        # The binary coefficients of (1-X)^k give a primitive integral a
        # of valuation k for k<n, including the highest permitted valuation.
        a = (fixture.projector**k * e).applyfunc(lambda x: int(x) % 2)
        target = base * zeros(n, 1).col_join(2 * a)
        multiplier = (1, 6, 35, 8)[k % 4]
        source = multiplier * target
        # Exhaustion guards against accidentally querying the oracle twice.
        calls = iter((source,))
        content, primitive, kernel, neighbor = one_call(
            fixture.gram, fixture.action, lambda: next(calls))
        assert next(calls, None) is None
        assert primitive == target and content == multiplier
        assert belongs(fixture.F, primitive) and belongs(kernel, fixture.F)
        assert kernel == fixture.ideal_stage(2 * n - k)
        assert neighbor == true_neighbor
        contents.append(content)
        exponents.append(int(abs(kernel.det())).bit_length() - 1)
    print(f"One call, {label}, n={n}: integer contents {contents}, "
          f"kernel index exponents {exponents}; all recover F+2L.")


def gap_counterexample(fixture):
    n = fixture.n
    e = eye(n)[:, 0]
    # In physical coordinates w=4*(1,f)/2 and w/2=(1,f) lies outside F.
    w = fixture.B.inv() * (2 * e).col_join(2 * fixture.f * e)
    assert belongs(fixture.F, w) and multiple(fixture.gram * w, 4)
    half = w / 2
    assert integral(half) and not belongs(fixture.F, half)
    F_word = fixture.B.inv() * (2 * e).col_join(zeros(n, 1))
    assert belongs(fixture.F, F_word)
    pairing = (half.T * fixture.gram * F_word)[0]
    assert pairing == 2
    content = gcd(*(int(c) for c in w))
    primitive = w / content
    assert content == 4 and not belongs(fixture.F, primitive)
    assert (primitive.T * fixture.gram * F_word)[0] == 1
    print(f"Gap counterexample: w in F and 4L, w/2 in L outside F; "
          f"its pairing with the excluded frame vector is {pairing}. "
          f"The primitive part w/{content} pairs to 1 with the same vector.")


if __name__ == "__main__":
    fixture = Fixture(8, 12037)
    connected = Fixture(8, 8191, [3, 3, 1, 1, 3, 1, 0, 1])
    primitive_replay("subfield slope", fixture)
    primitive_replay("connected slope", connected)
    print("Historical adaptive descent on the same scrambled inputs:")
    safe_replay(fixture, 0, [(1, 2), (3, 1), (6, 0), (8, 3)])
    safe_replay(connected, 2, [(4, 1), (7, 2), (8, 0)])
    for case in (fixture, connected):
        case.check_threshold()
    print("Both degree-eight slopes: terminal precisely for s=8,...,16; "
          "4P# contained in 2L for every s=0,...,7.")
    gap_counterexample(connected)
