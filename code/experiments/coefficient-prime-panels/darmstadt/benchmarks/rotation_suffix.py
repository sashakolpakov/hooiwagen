"""Certify a necessary projection test on some rotation of every short word."""
from math import lgamma, log, log1p, pi

from flint import acb, arb, ctx, fmpz_mat


TRIG_SCALE = 1 << 32
MASS_SCALE = 1 << 30


def ceil_div(a, b):
    return -(-a // b)


def trig_tables(n):
    ctx.prec = 128
    approx = []
    for j in range(2*n):
        value = acb(arb(j)/n).exp_pi_i()
        column = []
        for coordinate in (value.real, value.imag):
            scaled = coordinate * TRIG_SCALE
            k = int((scaled.mid() + arb(1)/2).floor().unique_fmpz())
            assert abs(scaled-k) < 1
            column.append(k)
        approx.append(column)
    return [fmpz_mat([[approx[j*k % (2*n)][axis] for k in range(1,n,2)]
                      for j in range(n)]) for axis in (0, 1)]


def fft_masses(readings):
    """Certify odd negacyclic frequencies with outward-rounded, unnormalized DFTs."""
    n = len(readings)
    assert n >= 2 and n % 2 == 0 and all(len(row) == n for row in readings)
    table = []
    with ctx.workprec(128):
        for row in readings:
            norm_lower = sum(max(0, abs(v) - 1)**2 for v in row)
            assert norm_lower > 0
            # FLINT uses exp(-pi*i*j*k/n) on the zero-padded real vector.
            # The positive-sign convention conjugates the result. Each coordinate
            # of the actual affine reading differs by less than one, so each
            # real and imaginary component differs by at most n.
            spectrum = acb.dft(row + [0]*n)
            mass_row = []
            for z in spectrum[1:n:2]:
                real = int(abs(z.real).upper().ceil().unique_fmpz()) + n
                imag = int(abs(z.imag).upper().ceil().unique_fmpz()) + n
                mass_row.append(ceil_div((real*real + imag*imag)*MASS_SCALE, n*norm_lower))
            table.append(mass_row)
    return table


def fourier_masses(readings, backend="auto"):
    if backend == "fft" or (backend == "auto" and len(readings) > 256):
        return fft_masses(readings)
    if backend not in ("grid", "auto"):
        raise ValueError("expected a grid or FFT mass certificate")
    # A physical GS unit row is the normalization of a vector within one
    # unit, entry by entry, of its row in the affine descriptor.
    n = len(readings)
    matrix = fmpz_mat(readings)
    cosine, sine = trig_tables(n)
    real = (matrix*cosine).tolist()
    imag = (matrix*sine).tolist()
    table = []
    for i in range(n):
        row = readings[i]
        error = n*TRIG_SCALE + sum(abs(v) for v in row)
        norm_lower = sum(max(0, abs(v)-1)**2 for v in row)
        assert norm_lower > 0
        denom = n * TRIG_SCALE**2 * norm_lower
        mass_row = []
        for k in range(n//2):
            square = (abs(int(real[i][k]))+error)**2 + (abs(int(imag[i][k]))+error)**2
            mass_row.append(ceil_div(square * MASS_SCALE, denom))
        table.append(mass_row)
    return table


def suffix_caps(readings, cap, backend="auto"):
    table = fourier_masses(readings, backend)
    n = len(table)
    totals = [0] * (n//2)
    options = []
    for i in reversed(range(1, n)):
        totals = [a+b for a,b in zip(totals, table[i])]
        mass = min(max(totals), MASS_SCALE)
        options.append((n-i, mass, ceil_div(cap * mass, MASS_SCALE)))
    return options


def select_suffix(options, weights, cap):
    # Ellipsoid volumes choose a width. Only the certified Fourier bound
    # for this width is used to prune.
    n = len(weights)
    profiles = []
    log_product = 0.
    for d, w in enumerate(reversed(weights), 1):
        log_product += log(w)
        profiles.append((d*log(pi*cap)-log_product)/2-lgamma(d/2+1))

    def score(option):
        s, _, subcap = option
        beta = subcap / cap
        costs = []
        for d, baseline in enumerate(profiles, 1):
            if d <= s:
                delta = d*log(beta)/2
            elif beta < s/d:
                # Minimum-volume positive combination of the full ball
                # and the suffix ball in d dimensions.
                delta = (s*log(beta*d/s)+(d-s)*(log1p(-beta)+log(d/(d-s))))/2
            else:
                delta = 0.
            costs.append(baseline + delta)
        return max(costs)
    return min(options, key=score)
