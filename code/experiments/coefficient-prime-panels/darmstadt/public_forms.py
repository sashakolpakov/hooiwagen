"""Integer triangular lower form and the fitted rotation weights used at rank 64."""
from fractions import Fraction
from math import isqrt, lgamma, log, pi

from flint import fmpz_mat


def pivots(matrix):
    rows = [list(map(int, row)) for row in matrix.tolist()]
    n = len(rows)
    previous = 1
    result = []
    for i in range(n):
        pivot = rows[i][i]
        if pivot <= 0:
            raise ValueError("Nonpositive leading principal minor")
        result.append((previous, rows[i][i:]))
        for j in range(i+1, n):
            for k in range(j, n):
                product = rows[j][k] * pivot - rows[i][j] * rows[i][k]
                rows[j][k], remainder = divmod(product, previous)
                assert remainder == 0
        previous = pivot
    return result


def lower_form(gram):
    scale = 32768
    ldl = pivots(gram)
    triangular = [[0]*i + [round(Fraction(scale * x, row[0])) for x in row]
                  for i, (_, row) in enumerate(ldl)]
    a = fmpz_mat(triangular)
    for denominator in (100000, 10000, 1000, 100, 10):
        weights = [row[0] * (denominator-1) // (previous*denominator) for previous, row in ldl]
        assert min(weights) > 0
        weighted = fmpz_mat([[x*w for x in row] for row, w in zip(triangular, weights)])
        try:
            pivots(scale**2 * gram - a.transpose()*weighted)
        except ValueError:
            continue
        return scale, weights, triangular
    raise ValueError("No verified lower form")


def verify_small_search_range(cap, scale, weights, triangular):
    # Every accepted coordinate satisfies |scale*x_i + offset_i| <= radius_i.
    budget = cap * scale**2
    assert 0 < budget < 2**63
    bounds = [0]*len(weights)
    for i in reversed(range(len(weights))):
        offset = sum(abs(a)*b for a, b in zip(triangular[i][i+1:], bounds[i+1:]))
        radius = isqrt(budget // weights[i])
        bounds[i] = (offset + radius) // scale
        assert offset < 2**60 and bounds[i] + 2 < 2**62
        assert offset + radius + 2*scale < 2**62
        assert (radius + 2*scale)**2 * weights[i] < 2**127


def orbit_weights(basis, cap, lower):
    import numpy as np
    from scipy.optimize import minimize, minimize_scalar
    from scipy.special import logsumexp

    n = basis.nrows()
    q, r = np.linalg.qr(np.array(basis.tolist(), dtype=float).T)
    spectrum = abs(np.fft.fft(q, n=2*n, axis=0)[1:n:2])**2 / n
    suffix = np.array([np.arange(n) >= n-1-j for j in range(n)])
    base = np.array([(j+1)/2*log(pi*cap) - lgamma((j+1)/2+1)
                     - np.log(np.abs(r.diagonal())[-(j+1):]).sum() for j in range(n)])

    def score(w, mixing):
        factors = 1 + mixing[:, None] * (w[None, :] - 1.)
        profiles = base - .5 * (np.log(factors)*suffix).sum(axis=1)
        total = logsumexp(profiles)
        gradient = (-.5*suffix*mixing[:, None]/factors*np.exp(profiles-total)[:, None]).sum(axis=0)
        return total, gradient

    def mixing(w):
        def solve(j):
            tail = w[-j-1:]
            return minimize_scalar(lambda c: -np.log(1+c*(tail-1)).sum(),
                                   bounds=(0., .999999), method="bounded").x
        return np.array([solve(j) for j in range(n)])

    profiles = []
    for width in (32, 36, 40):
        weights = np.full(n, .001)
        s = spectrum[:, -width:]
        initial = minimize(lambda x: -np.log(x).sum(), np.ones(width), jac=lambda x: -1/x,
                           constraints=[dict(type="ineq", fun=lambda x: 1-s@x, jac=lambda x: -s)],
                           bounds=[(.001, 10)]*width, tol=1.e-9)
        weights[-width:] = initial.x
        for _ in range(5):
            mix = mixing(weights)
            opt = minimize(lambda x: score(x, mix), weights, jac=True,
                           constraints=[dict(type="ineq", fun=lambda x: 1-spectrum@x, jac=lambda x: -spectrum)],
                           bounds=[(.0001, 20.)]*n, tol=1.e-8, options=dict(maxiter=80))
            weights = opt.x
        profiles.append((score(weights, mixing(weights))[0], width, weights))
    _, width, best = min(profiles, key=lambda entry: entry[0])
    return [int(1024*.995*v)*w//1024 for v, w in zip(best, lower)], width
