"""Read exceptions to a lower-field line by exact positive prefix moments."""

from fractions import Fraction
from functools import cache
from math import comb, isqrt

from flint import fmpq_mat, fmpz_mat
from relative_target_forms import line_words, multiply, pivot_indices, rooted_directions


def block(M, rows, cols):
    return fmpq_mat([[M[i, j] for j in cols] for i in rows])


def translation(values):
    M = fmpz_mat([[int(i == j) for j in range(len(values) + 1)] for i in range(len(values) + 1)])
    for i, v in enumerate(values, 1):
        M[i, 0] = v
    return M


def shift(moments, offset, matrix):
    moved = [matrix * a * matrix.transpose() for a in moments]
    out = []
    for t in range(len(moved)):
        value = moved[t]
        for j in range(t):
            value = value + moved[j] * (comb(t, j) * offset ** (t - j))
        out.append(value)
    return out


class GradeMoments:
    def __init__(self, n, p, omega, period, order):
        self.n, self.p, self.period, self.order = n, p, period, order
        self.suffix = cache(self._suffix)
        self.h = [(pow(omega, i, p) + p // 2) % p - p // 2 for i in range(n)]
        assert pow(omega, n, p) == p - 1 and n % 2 == 0
        # Map physical digits to the coefficient multipliers at each output
        # site of the field-valued linear form c_a*a + c_b*b.
        m = n // 2
        self.actions = []
        for output in range(m):
            A = fmpz_mat(n, n + 1)
            for side in range(2):
                for j in range(m):
                    A[side * m + j, 1 + 2 * ((output - j) % m) + side] = 1 if output >= j else -1
            self.actions.append(A)

    def _suffix(self, i, e, f, r, right):
        n = self.n
        if min(e, f) < 0:
            return None
        if i == n:
            if e or f or r or right:
                return None
            unit = fmpz_mat(n + 1, n + 1)
            unit[0, 0] = 1
            return [unit] + [fmpz_mat(n + 1, n + 1) for _ in range(2 * self.order)]
        sums = None
        left = i % 2 == 0
        limit = isqrt(e if left else f)
        for v in range(-limit, limit + 1):
            score = v * self.h[i]
            tail = self.suffix(
                i + 1,
                e - v * v if left else e,
                f if left else f - v * v,
                (r - score if left else r) % self.period,
                (right if left else right - score) % self.period,
            )
            if tail is None:
                continue
            digits = [0] * n
            digits[i] = v
            term = shift(tail, score, translation(digits))
            sums = term if sums is None else [a + b for a, b in zip(sums, term)]
        return sums

    def remaining(self, prefix, e, f, r):
        e -= sum(v * v for v in prefix[::2])
        f -= sum(v * v for v in prefix[1::2])
        r -= sum(x * h for x, h in zip(prefix[::2], self.h[::2]))
        return e, f, r % self.period

    def moments(self, prefix, e, f, r, target):
        right = target - r - sum(x * h for x, h in zip(prefix[1::2], self.h[1::2]))
        tail = self.suffix(len(prefix), *self.remaining(prefix, e, f, r), right % self.period)
        if tail is None:
            return None
        score = sum(v * h for v, h in zip(prefix, self.h))
        return shift(tail, score - target, translation(list(prefix) + [0] * (self.n - len(prefix))))

    def gram(self, moments):
        out = []
        for S in moments:
            w = fmpz_mat(self.n, self.n)
            for A in self.actions:
                w += A * S * A.transpose()
            out.append(w)
        return out

    def native_dual(self):
        # The coefficient dual is Z^n + Zh/p. CM conjugation in each half
        # turns its normalized-trace pairing into an integral field pairing.
        n, m, p = self.n, self.n // 2, self.p
        raw = [self.h] + [[p * int(i == j) for j in range(n)] for i in range(1, n)]
        basis = []
        for row in raw:
            transformed = []
            for part in (row[::2], row[1::2]):
                transformed += [part[0]] + [-part[m - j] for j in range(1, m)]
            basis.append(transformed)
        return fmpq_mat(basis) / p


class Residual:
    def __init__(self, tree, e, f, r, target, independent_of=None):
        self.tree = tree
        assert target % tree.p == 0
        self.query = e, f, r, target
        n, k = tree.n, tree.order
        data = tree.moments((), *self.query)
        self.trials = int(data[0][0, 0])
        grams = tree.gram(data)
        matrix = fmpq_mat(
            [
                [grams[i // n + j // n][i % n, j % n] for j in range(n * (k + 1))]
                for i in range(n * (k + 1))
            ]
        )
        primary = list(range(n))
        nuisance = list(range(n, n * (k + 1)))
        if nuisance:
            tail = block(matrix, nuisance, nuisance)
            idx = pivot_indices(tail.numer_denom()[0].tolist())
            nuisance = [nuisance[i] for i in idx]
        cross = block(matrix, primary, nuisance) if nuisance else None
        fit = cross * block(matrix, nuisance, nuisance).inv() if nuisance else None
        reduced = block(matrix, primary, primary)
        if fit is not None:
            reduced -= fit * cross.transpose()
        self.reduced, self.fit, self.nuisance = reduced, fit, nuisance
        dual = tree.native_dual()
        integral_gram, _ = (dual * reduced * dual.transpose()).numer_denom()
        null, nullity = integral_gram.nullspace()
        if nullity:
            candidates = null.transpose().tolist()[:nullity]
        else:
            _, U = integral_gram.lll(transform=True, rep="gram", gram="exact")
            candidates = U.tolist()
        for candidate in candidates:
            coeff = fmpq_mat([candidate]) * dual
            coeff_num, _ = coeff.numer_denom()
            nums = list(map(int, coeff_num.tolist()[0]))
            # Root factoring takes the coefficients in ascending powers of a.
            self.form = (tuple(nums[n // 2 :]), tuple(nums[: n // 2]))
            if independent_of is None or (
                multiply(self.form[0], independent_of[1])
                != multiply(self.form[1], independent_of[0])
            ):
                break
        else:
            raise ValueError("No independent direction in the tested row list")
        row = [0] * (n * (k + 1))
        row[:n] = coeff.tolist()[0]
        if fit is not None:
            for i, v in zip(nuisance, (coeff * fit).tolist()[0]):
                row[i] = -v
        # Polynomial coefficient matrices are fixed for every queried prefix.
        vector, den = fmpq_mat([row]).numer_denom()
        self.denominator = int(den) ** 2
        values = vector.tolist()[0]
        self.weights = [fmpz_mat(n + 1, n + 1) for _ in range(2 * k + 1)]
        self.output_rows = []
        for A in tree.actions:
            rows = [fmpz_mat([values[n * i : n * (i + 1)]]) * A for i in range(k + 1)]
            self.output_rows.append(rows)
            for i in range(k + 1):
                for j in range(k + 1):
                    self.weights[i + j] += rows[i].transpose() * rows[j]
        self.cost = self.mass(data)
        assert self.cost == Fraction(str((coeff * reduced * coeff.transpose())[0, 0]))

    def mass(self, moments):
        if moments is None:
            return Fraction(0)
        total = sum(
            int(a * b)
            for w, S in zip(self.weights, moments)
            for a, b in zip(w.entries(), S.entries())
        )
        assert total >= 0
        return Fraction(total, self.denominator)

    def field_mass(self, moments):
        """Unscaled sum of R*conjugate(R) over the supplied prefix."""
        m, k = self.tree.n // 2, self.tree.order
        if moments is None:
            return (0,) * m
        outputs = [
            fmpz_mat([self.output_rows[u][j].tolist()[0] for u in range(m)]) for j in range(k + 1)
        ]
        corr = fmpz_mat(m, m)
        for i in range(k + 1):
            for j in range(k + 1):
                corr += outputs[i] * moments[i + j] * outputs[j].transpose()
        return tuple(
            sum(int(corr[u, (u - t) % m]) * (1 if u >= t else -1) for u in range(m))
            for t in range(m)
        )

    def normalized_weights(self):
        """Exact rational prefix weights from the inverse field mass."""
        h = self.field_mass(self.tree.moments((), *self.query))
        if not any(h):
            raise ValueError("Zero residual gives an exact field line")
        m = len(h)
        matrix = fmpz_mat(
            [[h[(i - j) % m] * (1 if i >= j else -1) for j in range(m)] for i in range(m)]
        )
        inverse_row = fmpq_mat(matrix).inv().tolist()[0]
        scale = Fraction(int(matrix.det()), self.denominator**m)
        assert scale > 0

        @cache
        def weight(prefix):
            part = self.field_mass(self.tree.moments(prefix, *self.query))
            mass = sum(Fraction(str(r)) * x for r, x in zip(inverse_row, part))
            assert 0 <= mass <= 1
            return mass

        assert weight(()) == 1
        return weight, scale

    def leverage_price(self):
        """One prefix price for all directions; its root mass is at most two."""
        tree = self.tree
        n, k = tree.n, tree.order
        pivots = pivot_indices(self.reduced.numer_denom()[0].tolist())
        if not pivots:
            return lambda prefix: Fraction(0)
        Z = fmpq_mat(len(pivots), n * (k + 1))
        for i, j in enumerate(pivots):
            Z[i, j] = 1
            for t, col in enumerate(self.nuisance):
                Z[i, col] = -self.fit[j, t]
        gram = block(self.reduced, pivots, pivots)
        matrix = Z.transpose() * gram.inv() * Z / (n // 2)
        numer, denom = matrix.numer_denom()
        weights = [fmpz_mat(n + 1, n + 1) for _ in range(2 * k + 1)]
        for i in range(k + 1):
            for j in range(k + 1):
                entry = fmpz_mat(
                    [[numer[n * i + a, n * j + b] for b in range(n)] for a in range(n)]
                )
                for A in tree.actions:
                    weights[i + j] += A.transpose() * entry * A

        @cache
        def price(prefix):
            moments = tree.moments(prefix, *self.query)
            if moments is None:
                return Fraction(0)
            total = sum(
                int(a * b)
                for W, S in zip(weights, moments)
                for a, b in zip(W.entries(), S.entries())
            )
            assert total >= 0
            return Fraction(total, int(denom))

        assert price(()) == Fraction(len(pivots), n // 2)
        return price

    def exceptions(self):
        tree = self.tree
        e, f, r, target = self.query
        count, found = 0, set()
        stack = [()]
        while stack:
            prefix = stack.pop()
            count += 1
            if self.mass(tree.moments(prefix, *self.query)) < 1:
                continue
            if len(prefix) == tree.n:
                if sum(v * h for v, h in zip(prefix, tree.h)) == target:
                    found.add(prefix)
                continue
            rem = tree.remaining(prefix, e, f, r)
            limit = isqrt(rem[len(prefix) % 2])
            stack.extend(prefix + (v,) for v in range(-limit, limit + 1))
        return found, count

    def lines(self):
        e, f, r, t = self.query
        return line_words(rooted_directions(self.form), (e, f), t, self.tree.h, self.tree.period, r)


def replay(n, p, omega, period, cap, order, budget):
    from joint_raw_target import brute_words

    tree = GradeMoments(n, p, omega, period, order)
    found = set()
    unresolved = [0] * (cap + 1)
    upper_cost = Fraction(0)
    prefix_queries = 0
    for grade in range(1, cap + 1):
        bound = grade * max(map(abs, tree.h))
        for e in range(grade + 1):
            f = grade - e
            for residue in range(period):
                for target in range(bound * (-1) + bound % p, bound + 1, p):
                    raw = tree.moments((), e, f, residue, target)
                    if raw is None:
                        continue
                    if not f or not e:
                        axis = None if not f else (Fraction(0),) * (n // 2)
                        found.update(line_words((axis,), (e, f), target, tree.h, period, residue))
                        continue
                    model = Residual(tree, e, f, residue, target)
                    if model.cost > budget:
                        unresolved[grade] += 1
                        continue
                    off, queries = model.exceptions()
                    on = model.lines()
                    assert not (on & off)
                    assert len(off) <= model.cost
                    found.update(on | off)
                    upper_cost = max(upper_cost, model.cost)
                    prefix_queries += queries
                    if (n, e, f, residue, target) == (16, 1, 2, 2, -97):
                        assert model.trials == 51 and len(on) == 2 and len(off) == 1
                        assert 7 < model.cost < 8
                        second = Residual(tree, e, f, residue, target, independent_of=model.form)
                        true_words = on | off
                        source_mass = Fraction(0)
                        for direction in (model, second):
                            weights, scale = direction.normalized_weights()
                            source_mass += sum(weights(x) for x in true_words) / 2
                            for x in direction.exceptions()[0]:
                                assert weights(x) ** (n // 2) * scale >= 1
                            for pre in ((), min(true_words)[:3]):
                                rem = tree.remaining(pre, e, f, residue)
                                lim = isqrt(rem[len(pre) % 2])
                                assert weights(pre) == sum(
                                    weights(pre + (v,)) for v in range(-lim, lim + 1)
                                )
                        print(
                            "Two-direction source probability and uniform physical probability",
                            float(source_mass),
                            len(true_words) / model.trials,
                        )
                        leverage = model.leverage_price()
                        stack, exposed = [()], set()
                        calls = 0
                        while stack:
                            prefix = stack.pop()
                            calls += 1
                            if 8 * leverage(prefix) < 1:
                                continue
                            if len(prefix) == n:
                                exposed.add(prefix)
                                continue
                            rem = tree.remaining(prefix, e, f, residue)
                            limit = isqrt(rem[len(prefix) % 2])
                            stack.extend(prefix + (v,) for v in range(-limit, limit + 1))
                        hits = {
                            x for x in exposed if sum(v * h for v, h in zip(x, tree.h)) == target
                        }
                        assert len(exposed) == 5 and hits == true_words
                        print(
                            "Leverage at threshold 1/8: prefixes, exposed records, native hits",
                            calls,
                            len(exposed),
                            len(hits),
                        )
                        print(
                            "Three-word branch: records, cost interval, on-line, off-line, prefix queries",
                            model.trials,
                            (7, 8),
                            len(on),
                            len(off),
                            queries,
                        )
    true = {
        x for x in brute_words(n, cap) if any(x) and sum(v * h for v, h in zip(x, tree.h)) % p == 0
    }
    assert found <= true
    counts = [sum(sum(v * v for v in x) == g for x in found) for g in range(1, cap + 1)]
    for g in range(1, cap + 1):
        if not unresolved[g]:
            assert counts[g - 1] == sum(sum(v * v for v in x) == g for x in true)
    print(
        "Native prime, graded counts, unresolved branches, largest admitted cost, prefix queries",
        p,
        counts,
        unresolved[1:],
        float(upper_cost),
        prefix_queries,
    )
    return counts, unresolved[1:]


if __name__ == "__main__":
    assert replay(16, 97, 19, 7, 3, 3, 64) == ([0, 0, 64], [0, 0, 0])
