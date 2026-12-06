"""Find a shortest nonzero native word through B using bounded radix carries.

Run with python-flint: python3 experiments/carry_code_windows.py
An optional single input is --input n p omega B g radix. Each carry-equation
column is a tree leaf. A partial sum can extend to a codeword only if it lies
in the column span outside its subtree. No table is indexed by p.
With --input, --price-rows 0 1 adds exact complementary costs in those
zero-based digit rows. The Python API also accepts a full-row-rank matrix
via projection=. Both directions of the projected tree DP keep at most
ell**rank entries per node and examine at most ell**(2*rank) pairs per merge.

For C = min(B, floor(sqrt(nB))), every feasible x has L1 norm at most C.
The integer quotient k in sum(r_i*x_i) = p*k therefore has |k| <= C.
The standard digit recurrence gives |carry| <= 2C by induction. Conversely
every modular digit row of a feasible assignment has integer magnitude at most
2C*(radix-1) + 2C*(radix+1) = 4*radix*C. The larger auxiliary field prime
makes every zero check exact over the integers.
"""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import gcd, isqrt

from flint import fmpz
from folded_anchor_windows import energy, evaluate
from native_torus_arithmetic import direct_ball


@dataclass(frozen=True)
class Variable:
    name: str
    column: tuple
    radius: int
    physical: bool = False


def radix_digits(number, base, length):
    out = []
    for _ in range(length):
        number, digit = divmod(number, base)
        out.append(digit)
    assert number == 0
    return tuple(out)


def carry_columns(n, p, omega, bound, scale, base):
    if not (n >= 2 and n & (n-1) == 0 and fmpz(p).is_prime()
            and pow(omega, n, p) == p-1 and gcd(scale, p) == 1):
        raise ValueError("expected a dyadic native prime input and unit scale")
    if bound < 0 or base < 2:
        raise ValueError("the energy bound must be nonnegative and radix at least two")
    max_l1 = min(bound, isqrt(n*bound))
    ell = max(2, 4*base*max_l1 + 1)
    while not fmpz(ell).is_prime():
        ell += 1
    length = 1
    while base**length <= p:
        length += 1

    physical = []
    for i in range(n):
        residue = scale * pow(omega, i, p) % p
        col = radix_digits(residue, base, length)
        physical.append(Variable(f"x{i}", col, isqrt(bound), True))
    quotient = Variable("k", tuple(-z for z in radix_digits(p, base, length)), max_l1)
    carries = []
    # At digit j: sum_i r_ij x_i - p_j k + c_j - base*c_(j+1) = 0.
    # Both endpoint carries are fixed to zero and need no columns.
    for j in range(1, length):
        col = [0]*length
        col[j-1], col[j] = -base, 1
        carries.append(Variable(f"c{j}", tuple(col), 2*max_l1))
    return physical + [quotient] + carries, ell, ell - max(2, 4*base*max_l1+1) + 1


class Span:
    """Row echelon basis of column vectors with a canonical quotient remainder."""

    def __init__(self, vectors, prime):
        self.prime = prime
        pivots = {}
        for vector in vectors:
            row = [v % prime for v in vector]
            for i in sorted(pivots):
                coefficient = row[i]
                if coefficient:
                    for j, v in pivots[i]:
                        row[j] = (row[j] - coefficient*v) % prime
            pivot = next((i for i, v in enumerate(row) if v), None)
            if pivot is not None:
                inv = pow(row[pivot], -1, prime)
                pivots[pivot] = [(j, v*inv % prime) for j, v in enumerate(row) if v]
        self.pivots = sorted(pivots.items())

    def vectors(self, dimension):
        for _, sparse in self.pivots:
            row = [0]*dimension
            for j, v in sparse:
                row[j] = v
            yield row

    def reduce(self, vector):
        rem = list(vector)
        for i, row in self.pivots:
            coefficient = rem[i]
            if coefficient:
                for j, v in row:
                    rem[j] = (rem[j] - coefficient*v) % self.prime
        return tuple(rem)


def make_tree(order, balanced):
    """Leaves use variable indices. All children precede their parent."""
    children = [None]*len(order)
    def join(a, b):
        children.append((a, b))
        return len(children)-1
    parts = list(order)
    if balanced:
        while len(parts) > 1:
            next_parts = [join(a,b) for a,b in zip(parts[::2], parts[1::2])]
            if len(parts) % 2:
                next_parts.append(parts[-1])
            parts = next_parts
    else:
        root = parts[0]
        for right in parts[1:]:
            root = join(root, right)
    return children


def plan_tree(variables, ell, children):
    dimension = len(variables[0].column)
    def combine(a, b):
        return Span([*a.vectors(dimension), *b.vectors(dimension)], ell)

    inside = [Span([v.column], ell) for v in variables]
    for pair in children[len(variables):]:
        a, b = pair
        inside.append(combine(inside[a], inside[b]))
    total_rank = len(inside[-1].pivots)
    outside = [None]*len(children)
    outside[-1] = Span([], ell)
    for i in reversed(range(len(variables), len(children))):
        a, b = children[i]
        outside[a] = combine(outside[i], inside[b])
        outside[b] = combine(outside[i], inside[a])
    widths = [len(a.pivots) + len(b.pivots) - total_rank for a, b in zip(inside,outside)]
    return outside, (max(widths), sum(widths))


def choose_tree(variables, ell):
    def first_digit(i):
        col = variables[i].column
        return next(j for j, v in enumerate(col) if v)
    natural = list(range(len(variables)))
    local = sorted(natural, key=lambda i: (first_digit(i), i))
    quotient = next(i for i, v in enumerate(variables) if v.name == "k")
    front = [quotient] + [i for i in local if i != quotient]
    plans = []
    for label, order in (("quotient-first",front), ("digit-local",local), ("natural",natural)):
        for shape, balanced in (("path",False), ("balanced",True)):
            children = make_tree(order, balanced)
            outside, score = plan_tree(variables, ell, children)
            plans.append((score, label+" "+shape, children, outside))
    return min(plans, key=lambda plan: plan[0])


@dataclass(slots=True)
class Word:
    cost: int
    choice: object  # leaf (variable index, integer) or pair of child Words


def make_projection(dimension, ell, price_rows, matrix):
    if matrix is None:
        if any(i < 0 or i >= dimension for i in price_rows):
            raise ValueError("a projected digit row lies outside the carry matrix")
        matrix = [tuple(int(i == j) for j in range(dimension)) for i in price_rows]
    elif price_rows:
        raise ValueError("specify digit indices or a projection matrix")
    if any(len(row) != dimension for row in matrix):
        raise ValueError("projection rows must have the carry matrix dimension")
    if len(Span(matrix, ell).pivots) != len(matrix):
        raise ValueError("projection must have full row rank over the auxiliary field")
    return [tuple((j, v % ell) for j, v in enumerate(row) if v % ell) for row in matrix]


def project(syndrome, rows, ell):
    return tuple(sum(v*syndrome[j] for j, v in row) % ell for row in rows)


def complementary_prices(variables, children, rows, ell, bound, stats):
    """Compute exact projected outside minima through the cap, without a nonzero flag."""
    def merge(left, right):
        result = {}
        stats['price preparation pairs'] += len(left)*len(right)
        for x, left_cost in left.items():
            for y, right_cost in right.items():
                cost = left_cost + right_cost
                if cost <= bound:
                    key = tuple((a+b) % ell for a, b in zip(x, y))
                    if cost < result.get(key, bound+1):
                        result[key] = cost
        return result

    inside = []
    for var in variables:
        col = project(var.column, rows, ell)
        costs = {}
        # Auxiliary leaves range over precisely the same bounded domains as
        # the original problem. They contribute zero physical energy.
        stats['price preparation leaf values'] += 2*var.radius+1
        for value in range(-var.radius, var.radius+1):
            key = tuple(value*v % ell for v in col)
            cost = value*value if var.physical else 0
            costs[key] = min(cost, costs.get(key, bound+1))
        inside.append(costs)
    for a, b in children[len(variables):]:
        inside.append(merge(inside[a], inside[b]))

    outside = [None]*len(children)
    outside[-1] = {(0,)*len(rows): 0}
    for node in reversed(range(len(variables), len(children))):
        a, b = children[node]
        outside[a] = merge(outside[node], inside[b])
        outside[b] = merge(outside[node], inside[a])
    stats['price preparation peak table'] = max(map(len, inside + outside))
    stats['complement price entries'] = sum(map(len, outside))
    return outside


def optimize(n, p, omega, bound, scale=1, base=2, *, price_rows=(), projection=None):
    variables, ell, prime_trials = carry_columns(n, p, omega, bound, scale, base)
    (width, _), plan_name, children, outside = choose_tree(variables, ell)
    tables = {}
    stats = Counter()
    rows = make_projection(len(variables[0].column), ell, price_rows, projection)
    prices = []
    if rows:
        stats['projection rank'] = len(rows)
        prices = complementary_prices(variables, children, rows, ell, bound, stats)

    def affordable(node, syndrome, cost):
        key = tuple(-x % ell for x in project(syndrome, rows, ell))
        outside_cost = prices[node].get(key, bound+1)
        if cost + outside_cost > bound:
            stats['offers pruned by price'] += 1
            return False
        return True

    for node, pair in enumerate(children):
        table = {}
        if pair is None:
            var = variables[node]
            in_outside = not any(outside[node].reduce(tuple(v % ell for v in var.column)))
            # The radii are smaller than ell. An outside-independent nonzero
            # column thus permits only the scalar zero.
            values = range(-var.radius, var.radius + 1) if in_outside else (0,)
            for val in values:
                stats['leaf values'] += 1
                syndrome = tuple(val*v % ell for v in var.column)
                flag = var.physical and val != 0
                cost = val*val if var.physical else 0
                if rows and not affordable(node, syndrome, cost):
                    continue
                table[syndrome, flag] = Word(cost, (node, val))
        else:
            left, right = (tables.pop(i) for i in pair)
            # A pair survives the parent span test exactly when its two
            # canonical remainders modulo that outside span sum to zero.
            groups = defaultdict(list)
            stats['quotient reductions'] += len(left) + len(right)
            for (syndrome, flag), witness in right.items():
                rem = outside[node].reduce(syndrome)
                groups[rem].append((syndrome, flag, witness))
            for (syndrome, flag), witness in left.items():
                wanted = tuple(-x % ell for x in outside[node].reduce(syndrome))
                for other, other_flag, partner in groups.get(wanted, ()):
                    stats['matched pairs'] += 1
                    cost = witness.cost + partner.cost
                    if cost > bound:
                        continue
                    total = tuple((x+y) % ell for x, y in zip(syndrome, other))
                    if rows and not affordable(node, total, cost):
                        continue
                    key = total, flag or other_flag
                    old = table.get(key)
                    if old is None or cost < old.cost:
                        table[key] = Word(cost, (witness, partner))
        stats['peak table'] = max(stats['peak table'], len(table))
        stats['table entries summed'] += len(table)
        tables[node] = table

    zero = (0,)*len(variables[0].column)
    result = table.get((zero, True))
    stats.update({'field':ell, 'prime candidates':prime_trials, 'digit rows':len(zero),
                  'tree plans tried':6, 'width':width})
    metrics = {'tree':plan_name, **stats}
    if result is None:
        return None, metrics
    values = [0]*len(variables)
    pending = [result]
    while pending:
        a, b = pending.pop().choice
        if isinstance(a, Word):
            pending.extend((a,b))
        else:
            values[a] = b
    # Verify every original integer equation, in addition to the native check.
    for row in range(len(zero)):
        assert sum(x*v.column[row] for x,v in zip(values,variables)) == 0
    word = tuple(values[:n])
    assert 0 < energy(word) == result.cost <= bound and not evaluate(word,omega,p)
    return word, metrics


def replay():
    for n,p,omega,bound,g,base in ((8,337,30,5,7,8), (8,337,30,6,7,8),
                                   (8,65537,4,17,1,4), (32,30**32+1,30,901,1,30)):
        word, metrics = optimize(n,p,omega,bound,g,base)
        got = energy(word) if word is not None else None
        if p == 337:
            reference = direct_ball(n,p,omega,bound)
            assert got == min(map(energy, reference), default=None)
            assert word is None or word in reference
        else:
            # When p = base**n + 1 and omega = base, (base-X)R is the
            # entire native kernel by its index. For z of squared norm >= 2,
            # ||(base-X)z||² >= 2(base-1)² > base²+1 for base >= 4.
            assert p == base**n+1 and omega == base and base >= 4
            exact_min = base*base + 1
            assert got == (exact_min if exact_min <= bound else None)
        print('input', (n,p,omega,bound,g,base), 'minimum through cap',got,
              'word',word, 'work',metrics,flush=True)

    # The reported main-table savings exclude the separately counted price
    # preparation. The small examples include both a feasible and an empty ball.
    for args, row_indices in [((8,337,30,6,7,8), (0,)), ((4,17,2,3,1,8), (0,1))]:
        n, p, omega, bound, _, _ = args
        reference = direct_ball(n, p, omega, bound)
        expected = min(map(energy, reference), default=None)
        plain_word, plain = optimize(*args)
        priced_word, priced = optimize(*args, price_rows=row_indices)
        for word in (plain_word, priced_word):
            assert (energy(word) if word is not None else None) == expected
            assert word is None or word in reference
        assert priced['peak table'] < plain['peak table']
        print('projected rows', row_indices, 'input', args, 'optimum', expected,
              'main peak', (plain['peak table'], priced['peak table']),
              'main matched pairs', (plain['matched pairs'], priced['matched pairs']),
              'price preparation pairs', priced['price preparation pairs'],
              'price preparation peak', priced['price preparation peak table'])
        if len(row_indices) == plain['digit rows']:
            # An invertible change of projection coordinates gives the same
            # pruning decision for every message.
            changed_word, changed = optimize(*args, projection=((1,1), (1,-1)))
            assert changed_word == priced_word
            assert changed['offers pruned by price'] == priced['offers pruned by price']


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=int,nargs=6,metavar=('N','P','OMEGA','B','G','RADIX'))
    parser.add_argument('--price-rows', type=int, nargs='+', default=[], metavar='J')
    args = parser.parse_args()
    if args.input is None:
        if args.price_rows:
            parser.error('--price-rows requires --input')
        replay()
    else:
        print(optimize(*args.input, price_rows=args.price_rows))
