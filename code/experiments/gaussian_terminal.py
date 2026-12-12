"""Exact Gaussian terminal projection and pricing for a supplied label.

Gaussian integers are pairs (real, imaginary). A word interleaves the
coefficients of a and b in f(X) = a(X²) + X b(X²). The price is the
minimum of ||a||² + ||b||² over the entire specified fiber.
"""

from fractions import Fraction
from operator import index

if __package__:
    from .native_cycle_correction import (
        ceil_fraction, correct_projection, delta, delta_transpose, linear_solve,
    )
else:
    from native_cycle_correction import (
        ceil_fraction, correct_projection, delta, delta_transpose, linear_solve,
    )


def _check_degree(m):
    if m < 2 or m & (m - 1):
        raise ValueError("the lower-field degree must be a power of two >= 2")


def _levels(m, k):
    diagonal, off_diagonal = 1 + 2 * k * k, k * k
    while m > 2:
        yield diagonal, off_diagonal
        diagonal = diagonal * diagonal - 2 * off_diagonal * off_diagonal
        off_diagonal *= off_diagonal
        m //= 2


def _one_plus_shift(values):
    """Multiply by 1+Y with Y^len(values) = -1."""
    return (values[0] - values[-1],) + tuple(
        values[i] + values[i - 1] for i in range(1, len(values))
    )


def project(z, k):
    """Project an integer lower-field word z to its Gaussian label."""
    values = tuple(map(index, z))
    k = index(k)
    _check_degree(len(values))
    for diagonal, off_diagonal in _levels(len(values), k):
        shifted = _one_plus_shift(values[1::2])
        values = tuple(diagonal * a + off_diagonal * b
                       for a, b in zip(values[::2], shifted))
    return values


def gaussian_target(p, omega, word):
    """Return the centered native gauge k and the label of an input word.

    The modulus p is a split prime and omega has order twice the word
    length. This map also accepts words outside the native prime ideal.
    """
    word = tuple(map(index, word))
    p, omega = index(p), index(omega)
    n = len(word)
    if n < 4 or n & (n - 1):
        raise ValueError("the word length must be a power of two >= 4")
    if p <= 2 or pow(omega, n, p) != p - 1:
        raise ValueError("expected a primitive root of order twice the word length")
    k = -omega * pow(1 - omega * omega, -1, p) % p
    if 2 * k > p:
        k -= p
    z = tuple(a - k * d for a, d in zip(word[::2], delta(word[1::2])))
    return k, project(z, k)


def _section(m, k, label):
    """Lift through A*even + B*(1+Y)*odd by solving modulo the odd A."""
    values = label
    for diagonal, off_diagonal in reversed(tuple(_levels(m, k))):
        inverse = pow(off_diagonal, -1, diagonal)
        rhs = tuple(value * inverse % diagonal for value in values)
        # With tentative odd[0]=0, propagate the interior equations.
        # The even number of positions gives odd[0]-odd[-1]=rhs[0].
        last = 0
        for value in rhs[1:]:
            last = (value - last) % diagonal
        first = (rhs[0] + last) * pow(2, -1, diagonal) % diagonal
        odd = [first]
        for value in rhs[1:]:
            odd.append((value - odd[-1]) % diagonal)
        odd = tuple((v + diagonal // 2) % diagonal - diagonal // 2 for v in odd)
        even = tuple((v - off_diagonal * s) // diagonal
                     for v, s in zip(values, _one_plus_shift(odd)))
        values = tuple(x for pair in zip(even, odd) for x in pair)
    return values


def _pinned_minimizer(z, k):
    """Minimize ||u||²+k²||delta(u)||²+2<z,u> with u[0]=u[m/2]=0."""
    m = len(z)
    free = [i for i in range(m) if i not in (0, m // 2)]
    square = k * k
    matrix = [[(1 + 2 * square) * (i == j) - square * (abs(i - j) == 1)
               for j in free] for i in free]
    centers = dict(zip(free, linear_solve(matrix, [-z[i] for i in free])))
    radius = Fraction(m, 2)
    # The absolute-error gap bound for the signed cycle also holds with
    # pinned errors zero. Every optimum uses the following finite labels.
    costs = {0: 0}
    parents = []
    for i in range(1, m):
        labels = (0,)
        if i in centers:
            center = centers[i]
            labels = range(ceil_fraction(center - radius),
                           (center + radius).__floor__() + 1)
        next_costs, predecessors = {}, {}
        for value in labels:
            cost, previous = min(
                (old + square * (value - last) ** 2, last)
                for last, old in costs.items()
            )
            next_costs[value] = cost + value * value + 2 * z[i] * value
            predecessors[value] = previous
        costs = next_costs
        parents.append(predecessors)
    last = min(costs, key=lambda value: costs[value] + square * value * value)
    path = [last]
    for predecessors in reversed(parents):
        path.append(predecessors[path[-1]])
    return tuple(reversed(path))


def price(m, k, label, *, nonzero=False):
    """Return (energy, a, b) for a minimum in the supplied Gaussian fiber.

    The original degree is 2*m. By default the zero label returns the
    zero word. Set nonzero=True to require a nonzero original word.
    """
    m, k = index(m), index(k)
    _check_degree(m)
    label = tuple(map(index, label))
    if len(label) != 2:
        raise ValueError("a Gaussian label needs two integer coordinates")
    if label == (0, 0):
        zero = (0,) * m
        if not nonzero:
            return 0, zero, zero
        # The orthogonal zero fiber has minimum 1+2*k². The free cycle
        # takes r=1 and the pinned part takes u=0.
        b = (1,) + (0,) * (m - 1)
        return 1 + 2 * k * k, tuple(k * v for v in delta(b)), b

    z = _section(m, k, label)
    # The whole fiber is (z+k*delta(r)+u, r-k*delta_transpose(u)).
    # Its r and u costs separate, with only the two Gaussian sites pinned.
    first = correct_projection(z, k)
    u = _pinned_minimizer(z, k)
    a = tuple(int(v) + shift for v, shift in zip(first.a, u))
    b = tuple(r - k * d for r, d in zip(first.b, delta_transpose(u)))
    return sum(v * v for v in a + b), a, b
