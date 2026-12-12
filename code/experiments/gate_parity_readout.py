"""2-adic counts for Boolean AND gates on an affine space, using binary Gauss sums.

An affine form is stored as (linear_mask << 1) | constant. Roots with zero
count residue are inconclusive. Every returned witness satisfies the original
checks. Requires only the neighbouring pure-Python binary linear-algebra code.
"""

from itertools import combinations
from random import Random

from quadratic_carry_readout import affine_space, gauss_sum, lift, support


def evaluate(form, x):
    return ((x & (form >> 1)).bit_count() ^ form) & 1


def restrict(form, base, frame):
    mask = form >> 1
    return evaluate(form, base) + sum(
        ((mask & d).bit_count() % 2) << (j + 1) for j, d in enumerate(frame)
    )


def subdomain(m, gates, equations):
    solution = affine_space(m, [(f >> 1, f & 1) for f in equations])
    if solution is None:
        return None
    base, frame = solution
    reduced = [tuple(restrict(f, base, frame) for f in gate) for gate in gates]
    return base, frame, reduced


def simplify(m, gates, equations):
    """Restrict pins and eliminate gates whose two linear parts are dependent."""
    offset, frame = 0, [1 << i for i in range(m)]
    while True:
        piece = subdomain(m, gates, equations)
        if piece is None:
            return None
        local, dirs, reduced = piece
        offset = lift(offset, frame, local)
        frame = [lift(0, frame, d) for d in dirs]
        m, gates, equations = len(dirs), [], []
        for L, M, E in reduced:
            if L < 2:
                rhs = M if L else 0
            elif M < 2:
                rhs = L if M else 0
            elif (L >> 1) == (M >> 1):
                rhs = L if L == M else 0
            else:
                gates.append((L, M, E))
                continue
            equations.append(E ^ rhs)
        if not equations:
            return offset, frame, gates


def quadratic_sum(fn, offset, frame):
    zero = fn(offset)
    first = [fn(offset ^ v) for v in frame]
    terms = {0} if zero else set()
    for i, v in enumerate(first):
        if v ^ zero:
            terms.add(1 << i)
    for i, j in combinations(range(len(frame)), 2):
        if fn(offset ^ frame[i] ^ frame[j]) ^ zero ^ first[i] ^ first[j]:
            terms.add((1 << i) | (1 << j))
    return gauss_sum(terms, len(frame))


def active_sum(m, active):
    lanes = len(active)
    linear = []
    for j in range(m):
        equation = rhs = 0
        for i, (L, M, E) in enumerate(active):
            equation |= ((L >> (j + 1)) & 1) << (2 * i)
            equation |= ((M >> (j + 1)) & 1) << (2 * i + 1)
            rhs ^= (E >> (j + 1)) & 1
        linear.append((equation, rhs))
    params = affine_space(2 * lanes, linear)
    if params is None:
        return 0

    def phase(bits):
        value = 0
        for i, (L, M, E) in enumerate(active):
            a, b = (bits >> (2 * i)) & 1, (bits >> (2 * i + 1)) & 1
            value ^= (a & b) ^ (a & L) ^ (b & M) ^ E
        return value & 1

    return quadratic_sum(phase, *params)


def residue(m, gates, precision):
    """Absolute #solutions mod 2^precision and number of inactive-set tests."""
    if m < 0 or precision <= 0 or any(f < 0 or (f >> (m + 1)) for gate in gates for f in gate):
        raise ValueError("Invalid dimension, precision or affine coefficient")
    t = len(gates)
    excess = 2 * t - m
    bits = precision + excess
    if bits <= 0:
        return 0, 0
    mask = (1 << bits) - 1
    numerator = tests = 0
    for j in range(min(t, bits - 1) + 1):
        for inactive in combinations(range(t), j):
            excluded = set(inactive)
            subtotal = active_sum(m, [g for i, g in enumerate(gates) if i not in excluded])
            numerator = (numerator + (subtotal << j)) & mask
            tests += 1
    if excess >= 0:
        assert numerator % (1 << excess) == 0
        return numerator >> excess, tests
    return numerator << (-excess), tests


def normalized_residue(m, gates, precision):
    """Return (#Z / 2^v mod 2^precision, v, subset tests), v=max(0,m−2t)."""
    if precision <= 0:
        raise ValueError("Normalized precision must be positive")
    v = max(0, m - 2 * len(gates))
    absolute, tests = residue(m, gates, precision + v)
    return absolute >> v, v, tests


def witness(m, gates, precision):
    value, work = residue(m, gates, precision)
    if not value:
        return None, work
    original = list(gates)
    offset, frame = 0, [1 << i for i in range(m)]
    while gates:
        L, M, E = gates[0]
        for bit in (0, 1):
            restricted = simplify(m, gates[1:], [L ^ bit, E ^ (M if bit else 0)])
            if restricted is None:
                continue
            local, dirs, rest = restricted
            found, tests = residue(len(dirs), rest, precision)
            work += tests
            if found:
                assert 2 * len(rest) - len(dirs) <= 2 * len(gates) - m
                offset = lift(offset, frame, local)
                frame = [lift(0, frame, v) for v in dirs]
                m, gates = len(dirs), rest
                break
        else:
            raise ArithmeticError("A nonzero parent residue has no nonzero child")
    assert all(
        evaluate(L, offset) * evaluate(M, offset) == evaluate(E, offset) for L, M, E in original
    )
    return offset, work


class BinarySums:
    """Unique carry auxiliary bits for named integer additive scores."""

    def __init__(self, physical):
        self.physical = physical
        self.variables = physical
        self.gates = []
        self.equations = []

    def pin(self, site, bit):
        self.equations.append((2 << site) ^ bit)

    def add(self, coefficients, target):
        if len(coefficients) != self.physical:
            raise ValueError("The entered row must be on the physical variables")
        columns = {}
        for i, c in enumerate(coefficients):
            bit = (2 << i) ^ int(c < 0)
            if c < 0:
                target -= c
            for j in support(abs(c)):
                columns.setdefault(j, []).append(bit)
        if target < 0:
            self.equations.append(1)
            return
        j = 0
        while columns or target:
            level = columns.pop(j, [])
            carry = []
            while len(level) >= 3:
                a, b, c = level.pop(), level.pop(), level.pop()
                auxiliary = 2 << self.variables
                self.variables += 1
                self.gates.append((a ^ b, a ^ c, auxiliary ^ a))
                level.append(a ^ b ^ c)
                carry.append(auxiliary)
            expected = target & 1
            if len(level) == 2:
                a, b = level
                self.equations.append(a ^ b ^ expected)
                if not expected:
                    carry.append(a)
            else:
                self.equations.append((level[0] if level else 0) ^ expected)
            if carry:
                columns.setdefault(j + 1, []).extend(carry)
            target >>= 1
            j += 1

    def system(self):
        return simplify(self.variables, self.gates, self.equations)


def test_small():
    rng = Random(829)
    for m in range(8):
        for t in range(5):
            for _ in range(2):
                gates = [tuple(rng.randrange(2 << m) for j in range(3)) for i in range(t)]
                actual = sum(
                    all(evaluate(a, x) * evaluate(b, x) == evaluate(c, x) for a, b, c in gates)
                    for x in range(1 << m)
                )
                for precision in range(1, 5):
                    v, _ = residue(m, gates, precision)
                    assert v == actual % (1 << precision)
                    x, _ = witness(m, gates, precision)
                    assert (x is not None) == bool(v)
    gates = [(2, 4, 0), (8, 16, 0)]
    assert residue(7, gates, 3) == (0, 0)
    assert residue(7, gates, 4) == (8, 1)
    assert witness(7, gates, 4)[0] is not None
    assert normalized_residue(7, gates, 1) == (1, 3, 1)
    # The 40 genuinely independent gate polars have odd solution count 3^40.
    gates = [(2 << (2 * i), 2 << (2 * i + 1), 0) for i in range(40)]
    assert residue(80, gates, 1) == (1, 1)
    x, work = witness(80, gates, 1)
    assert x == sum(1 << (2 * i) for i in range(40)) and work == 41
    print("Independent AND gates, free bits, parity tests, total witness tests", 40, 80, 1, work)


def native_replay():
    # Finite example chosen by screening native order-16 roots and pinned sites.
    n, p, omega, target, anchor = 8, 17, 6, 17, 2
    assert pow(omega, n, p) == p - 1
    weights = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
    for grade in (None, 3):
        program = BinarySums(n)
        program.add(weights, target)
        program.pin(anchor, 1)
        if grade is not None:
            program.add([1] * n, grade)
        base, frame, gates = program.system()
        m, t = len(frame), len(gates)
        # Start at parity and lift precision until the algorithm sees a witness;
        # zero at one precision never proves emptiness.
        work = 0
        chosen = None
        for bits in range(1, n + 2):
            value, tests = residue(m, gates, bits)
            work += tests
            if value:
                chosen, search = witness(m, gates, bits)
                break
        assert chosen is not None
        word = lift(base, frame, chosen) & ((1 << n) - 1)
        assert word & (1 << anchor) and sum(weights[i] for i in support(word)) == target
        # Audit the exact score compiler independently at every physical word.
        # Auxiliary carries are the ordinary full-adder carries, so each
        # accepted physical assignment has a unique transcript.
        direct = {
            x
            for x in range(1 << n)
            if x & (1 << anchor)
            and sum(weights[i] for i in support(x)) == target
            and (grade is None or x.bit_count() == grade)
        }
        assert word in direct and residue(m, gates, n + 1)[0] == len(direct)
        assert word.bit_count() == 3
        # A squared-length 1 or 2 word would identify two distinct signed
        # powers among 1,omega,...,omega^(n-1); these 2n signs are distinct.
        assert len({s * pow(omega, i, p) % p for i in range(n) for s in (1, -1)}) == 2 * n
        print(
            "Native pinned grade, free bits, remaining gates, precision, exact count, support",
            grade,
            m,
            t,
            bits,
            len(direct),
            tuple(support(word)),
        )
        print(
            "Root subset tests, total discovery tests, additional self-reduction tests",
            tests,
            work,
            search - tests,
        )
        if grade is None:
            assert (m, t, bits, tests, len(direct), word) == (7, 5, 1, 26, 5, 100)


if __name__ == "__main__":
    test_small()
    native_replay()
