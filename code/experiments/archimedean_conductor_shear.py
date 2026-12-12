"""Construct a one-place shear and decode a supplied native fiber through B.

Run without arguments for independent physical-ball checks in degrees 8 and 16.
Custom inputs construct the shear and optionally decode one supplied target.
No target search is performed. Requires python-flint.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isqrt

from flint import arb, ctx, fmpz, fmpz_mat


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def evaluate(word, root, p):
    value = 0
    for c in reversed(word):
        value = (root*value + c) % p
    return value


def rotate(word):
    return [-word[-1], *word[:-1]]


def multiply(left, right):
    out = [0] * len(left)
    shift = list(left)
    for c in right:
        out = [x+c*y for x, y in zip(out, shift)]
        shift = rotate(shift)
    return out


def rounded_projector(m, place, h):
    """Round 2^h times the complementary orthogonal projection."""
    with ctx.workprec(h + 2*m.bit_length() + 48):
        scale = 1 << h
        diagonals = []
        for j in range(m):
            cosine = (arb(place*j)/m).cos_pi()
            value = scale*(int(j == 0) - 2*cosine/m)
            rounded = int((value.mid() + arb(1)/2).floor().unique_fmpz())
            assert abs(value-rounded) < 2
            diagonals.append(rounded)
    return fmpz_mat([[diagonals[abs(i-j)] for j in range(m)] for i in range(m)])


def small_at_other_places(w, place, k):
    m = len(w)
    bits = k + max(abs(c).bit_length() for c in w) + 2*m.bit_length() + 64
    with ctx.workprec(bits):
        cutoff = arb(1) / (1 << (2*k))
        for j in range(1, m, 2):
            if j == place:
                continue
            real, imag = arb(0), arb(0)
            for i, c in enumerate(w):
                sine, cosine = (arb(i*j)/m).sin_cos_pi()
                real += c*cosine
                imag += c*sine
            if not real*real + imag*imag < cutoff:
                return False
    return True


def round_in_ideal(ideal, projector, omega):
    m = ideal.nrows()
    penalty = ideal*projector
    graph = fmpz_mat([x+y for x, y in zip(ideal.tolist(), penalty.tolist())])
    reduced, change = graph.lll(gram="exact", transform=True)
    assert change*graph == reduced and abs(change.det()) == 1
    basis = change*ideal
    target = fmpz_mat([[omega] + [0]*(m-1)])
    coefficients = (target*basis.inv()).tolist()[0]
    rounded = fmpz_mat([[round(Fraction(int(x.p), int(x.q))) for x in coefficients]])
    return list(map(int, (target-rounded*basis).tolist()[0]))


class NearestPlane:
    """Exact LLL and Gram--Schmidt on a nonempty independent integral row basis."""

    def __init__(self, rows):
        original = fmpz_mat(rows)
        if not original.nrows() or original.rank() != original.nrows():
            raise ValueError("expected a nonempty independent row basis")
        reduced, change = original.lll(gram="exact", transform=True)
        assert change*original == reduced and abs(change.det()) == 1
        self.rows = [list(map(int, row)) for row in reduced.tolist()]
        self.orthogonal, self.lengths = [], []
        for row in self.rows:
            orth = list(row)
            for v, length in zip(self.orthogonal, self.lengths):
                alpha = Fraction(dot(row, v), length)
                orth = [x-alpha*y for x, y in zip(orth, v)]
            self.orthogonal.append(orth)
            self.lengths.append(dot(orth, orth))

    def residual(self, target):
        """Return target minus its Babai lattice point; targets may be rational."""
        if len(target) != len(self.rows[0]):
            raise ValueError("target length must agree with the row width")
        residual = list(target)
        for i in reversed(range(len(self.rows))):
            k = round(Fraction(dot(residual, self.orthogonal[i]), self.lengths[i]))
            residual = [x-k*y for x, y in zip(residual, self.rows[i])]
        return residual


class ShearDecoder:
    def __init__(self, p, omega, bound, w):
        self.p, self.omega, self.bound, self.w = p, omega, bound, tuple(w)
        m = len(w)
        u, wu = [1]+[0]*(m-1), list(w)
        rows = []
        for _ in range(m):
            rows.append(u+wu)
            u, wu = rotate(u), rotate(wu)
        self.plane = NearestPlane(rows)
        self.lengths = self.plane.lengths
        if min(self.lengths) <= 4*bound:
            raise ArithmeticError("graph basis fails the through-cap separation test")

    def decode(self, z):
        """Only distances through the stated cap are certified."""
        m = len(self.w)
        if len(z) != m:
            raise ValueError("expected n/2 target coefficients")
        if evaluate(z, self.omega**2, self.p):
            return dict(status="outside projected ideal")
        residual = self.plane.residual([0]*m + list(z))
        a, b = residual[m:], [-x for x in residual[:m]]
        assert [x+y for x, y in zip(a, multiply(self.w, b))] == list(z)
        energy = dot(residual, residual)
        if energy > self.bound:
            return dict(status="empty through cap", babai_energy=energy)
        word = [x for pair in zip(a, b) for x in pair]
        assert evaluate(word, self.omega, self.p) == 0
        return dict(status="unique bounded word" if energy else "zero only", energy=energy, word=word)


def construct(n, p, omega, bound, place=1):
    if n < 2 or n & (n-1) or p <= 2 or not fmpz(p).is_prime() or pow(omega, n, p) != p-1:
        raise ValueError("expected a dyadic degree and prime with a primitive root of order 2n")
    if bound < 1 or place % 2 == 0:
        raise ValueError("expected a positive integer cap and odd place")
    m = n // 2
    place = min(place % (2*m), (-place) % (2*m))
    omega %= p
    theta = omega**2 % p
    k = 4*m + 2*bound.bit_length() + 8
    h_cap = m*(2*m + 6*(m+1).bit_length() + k + 8) + p.bit_length()
    if m <= 2:
        # There is no complementary Archimedean place.
        cutoff = isqrt(4*bound) + 1
        constant = omega + p*max(0, (cutoff-omega+p-1)//p)
        w, h = [constant]+[0]*(m-1), 0
    else:
        rows = [[p] + [0]*(m-1)]
        for j in range(1, m):
            rows.append([(-pow(theta,j,p)) % p] + [int(i == j) for i in range(1,m)])
        ideal = fmpz_mat(rows).hnf()
        h = 0
        while True:
            w = round_in_ideal(ideal, rounded_projector(m, place, h), omega)
            if small_at_other_places(w, place, k):
                break
            if h == h_cap:
                raise ArithmeticError("no certified shear found through the height cap")
            h = min(h_cap, max(1, 2*h))
    assert any(w) and evaluate(w, theta, p) == omega
    decoder = ShearDecoder(p, omega, bound, w)
    report = dict(native=[n,p,omega], bound=bound, place=place, k=k, search_exponent=h,
                  exponent_cap=h_cap, w=w, smallest_graph_gs_squared=str(min(decoder.lengths)))
    return decoder, report


def native_ball(n, p, omega, bound):
    """Exercise the decoder using independent enumeration in physical coordinates."""
    powers = [pow(omega, i, p) for i in range(n)]

    def visit(i, remaining, residue, word):
        if i == n:
            if residue == 0 and any(word):
                yield word
            return
        radius = isqrt(remaining)
        for x in range(-radius, radius+1):
            yield from visit(i+1, remaining-x*x, (residue+x*powers[i]) % p, word+(x,))

    yield from visit(0, bound, 0, ())


def fixture(n, p, omega, bound, place):
    decoder, report = construct(n, p, omega, bound, place)
    targets, shells = set(), Counter()
    for word in native_ball(n, p, omega, bound):
        z = tuple(x+y for x, y in zip(word[::2], multiply(decoder.w, word[1::2])))
        assert z not in targets
        targets.add(z)
        result = decoder.decode(z)
        assert result["status"] == "unique bounded word" and tuple(result["word"]) == word
        shells[result["energy"]] += 1
    assert targets
    m = n//2
    negative_target = [p]+[0]*(m-1)
    negative = decoder.decode(negative_target)
    zero = decoder.decode([0]*m)
    assert negative["status"] == "empty through cap" and zero["status"] == "zero only"
    assert decoder.decode([1]+[0]*(m-1))["status"] == "outside projected ideal"
    report.update(independently_checked_nonzero_targets=len(targets), energy_counts=shells,
                  negative_target=negative_target, negative_result=negative, zero_result=zero)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", nargs=3, type=int, metavar=("N","P","OMEGA"))
    parser.add_argument("--bound", type=int, default=4)
    parser.add_argument("--place", type=int, default=1)
    parser.add_argument("--target", nargs="+", type=int)
    args = parser.parse_args()
    if args.native:
        try:
            decoder, report = construct(*args.native, args.bound, args.place)
            if args.target is not None:
                report["decode"] = decoder.decode(args.target)
        except ValueError as exc:
            parser.error(str(exc))
    else:
        if args.target is not None or args.bound != 4 or args.place != 1:
            parser.error("supply --native for a custom target, cap or place")
        report = [fixture(8, 97, 8, 4, 1), fixture(16, 97, 19, 4, 3)]
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
