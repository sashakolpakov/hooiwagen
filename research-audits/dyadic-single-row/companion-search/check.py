"""Exact public-row experiment. Run with python-flint 0.9 and Python 3."""
import json
from hashlib import sha256
from itertools import product

from flint import fmpz_poly, nmod_poly


X = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


def fold(a, n):
    # Callers provide a polynomial of degree below 2n.
    return a.truncate(n) - a.right_shift(n)


def reduce_poly(a, q, center=False):
    half = q//2 if center else 0
    return fmpz_poly([(int(c)+half) % q-half for c in a])


def inv_unit(a, n, q):
    if q < 2:
        raise ValueError("the inverse needs a nontrivial power of two")
    if sum(int(c) & 1 for c in a) % 2 == 0:
        return None
    binary = reduce_poly(a, 2)
    if binary == ONE:
        b = ONE
    else:
        p = nmod_poly(binary.coeffs(), 2)
        defining = nmod_poly([1]+[0]*(n-1)+[1], 2)
        gcd, b, _ = p.xgcd(defining)
        assert gcd == 1
        b = fmpz_poly([int(z) for z in b.coeffs()])
    accuracy = 2
    while accuracy < q:
        accuracy = min(accuracy**2, q)
        defect = reduce_poly(2-fold(a*b, n), accuracy)
        b = reduce_poly(fold(b*defect, n), accuracy)
    assert reduce_poly(fold(a*b, n), q) == ONE
    return b


def data(w):
    k, n, q = 256*w, 4096*w, 16*(256*w)**2
    b = fmpz_poly([1]*w)
    pattern = [int(j % w == 0) - int(j % w == 1) for j in range(n)]
    twice_inverse = fmpz_poly(pattern)
    assert fold(b*twice_inverse, n) == 2
    gprime = 1+(k//2)*twice_inverse
    fprime = fold((1+2*X)*gprime, n)-4*X
    # gprime=1+(K/2)D. The finite geometric inverse avoids any call
    # to the selector's inversion routine when generating public input.
    r = 1-gprime
    power, acc = ONE, fmpz_poly([1])
    for _ in range(q.bit_length()):
        power = reduce_poly(fold(power*r, n), q)
        if not power:
            break
        acc += power
    assert reduce_poly(fold(acc*gprime, n), q) == ONE
    h = reduce_poly(fold((fprime+(q//2)*twice_inverse)*acc, n), q)
    g = k+b
    f = fold((1+2*X)*g-4*X*b, n)
    return n, q, h, (g, f)


def colon_exponent(res, n, q):
    coefficients = [int(res[j]) for j in range(n)]
    if not any(coefficients):
        return 0
    common = min((abs(c) & -abs(c)).bit_length()-1 for c in coefficients if c)
    bits = [(c >> common) & 1 for c in coefficients]
    valuation = n*common
    while len(bits) > 1:
        half = len(bits)//2
        low = [x ^ y for x, y in zip(bits[:half], bits[half:])]
        if any(low):
            bits = low
        else:
            valuation += half
            bits = bits[half:]
    return n*(q.bit_length()-1)-valuation


def q0(a):
    return int(sum(k*k for k in a))


def l1(a):
    return int(sum(abs(k) for k in a))


def recover(n, q, h):
    """Uses only the written graph. A decline makes no minimum claim."""
    num = 1+2*X-h
    assert not reduce_poly(num, 4)
    # X^-1=-X^(n-1); dividing by X rotates coefficients down by one.
    divided = num.right_shift(1)-fmpz_poly([int(num[0])]).left_shift(n-1)
    row = reduce_poly(fmpz_poly([int(c)//4 for c in divided]), q//8)
    inv = inv_unit(row, n, q//8)
    if inv is None:
        return {"status": "nonunit"}, None
    gp = reduce_poly(inv, q//8, center=True)
    fp = fold((1+2*X)*gp, n)-4*X
    res = reduce_poly(fold(h*gp, n)-fp, q)
    v = colon_exponent(res, n, q)
    assert 0 <= v <= n
    b = fmpz_poly([2 if v == n else 1])
    if v < n:
        for j in range(v.bit_length()):
            if v & (1 << j):
                b += b.left_shift(1 << j)
    c, d = fold(b*gp, n), fold(b*fp, n)
    assert not reduce_poly(fold(h*c, n)-d, q)
    e = q0(c)+q0(d)
    k = int(c[0])
    error = l1(c-k)**2+l1(d-k*(1+2*X))**2
    passes = e < q and k != 0 and 128*error <= k*k
    return dict(status="certified" if passes else "declined", colon=v,
                candidate_energy=e, determinant_pass=e < q,
                unary_pass=k != 0 and 128*error <= k*k), (c, d)


def digest(h, n, q):
    size = (q.bit_length()+7)//8
    raw = b"".join(int(h[j]).to_bytes(size, "little") for j in range(n))
    return sha256(raw).hexdigest()


def rejection_control():
    n, q = 4, 16
    h = fmpz_poly([13, 2, 4, 4])
    report, pair = recover(n, q, h)
    best = q*q
    words = []
    for x in product(range(-8, 8), repeat=n):
        a = fmpz_poly(list(x))
        b = reduce_poly(fold(h*a, n), q, center=True)
        cost = sum(t*t for t in x)+q0(b)
        if not 0 < cost <= best:
            continue
        if cost < best:
            best, words = cost, []
        words.append((a, b))
    assert best == 18 and len(words) == 16 and report["status"] == "declined"
    assert all(max(abs(int(c)) for lane in word for c in lane) < 8 for word in words)
    on_line = sum(fold(a*pair[1]-b*pair[0], n) == 0 for a, b in words)
    assert on_line == 0
    return dict(n=n, q=q, public_row_sha256=digest(h, n, q), **report,
                exact_minimum=best, signed_first_shell=len(words),
                first_shell_on_selected_line=on_line, tested_residues=q**n)


def positive(w):
    n, q, h, expected = data(w)
    report, pair = recover(n, q, h)
    assert report["status"] == "certified" and pair == expected
    assert report["colon"] == w-1
    k = 256*w
    assert report["candidate_energy"] == 6*k*k+2*w+4
    # T/X = 1-2F is -1 modulo K. This proves the family-specific
    # substitution criterion for all the tested n by dyadic powering.
    assert not reduce_poly(h-1+2*X, 2*k)
    assert q == k*n
    return dict(w=w, n=n, q=q, public_row_sha256=digest(h, n, q), **report,
                signed_first_shell=2*n, common_coordinate_boundary=0)


if __name__ == "__main__":
    print(json.dumps(dict(positive=[positive(w) for w in (2, 4, 8, 16)],
                          control=rejection_control()), indent=2))
