"""Price a nonsplit quadratic phase family over both primes above 11."""

from itertools import product

from flint import (
    fmpq_poly,
    fmpz_mat,
    fmpz_mod_poly_ctx,
    fmpz_poly,
    fq_default_ctx,
    fq_default_poly_ctx,
)
from rational_control_line_cuts import (
    audit,
    basis,
    energy,
    exact_prefix_price,
    shift,
    standard,
    wedge,
)


def retain_local(records, prime):
    """Select actual numerator vectors spanning the Z_(prime) module."""
    width = 1 + max(int(f.degree()) for _, f in records)
    matrix = fmpz_mat([[poly[j] for j in range(width)] for _, poly in records])
    hnf = [row for row in basis(matrix.hnf()) if any(row)]
    pivots = [next(j for j, value in enumerate(row) if value) for row in hnf]
    pivot_matrix = fmpz_mat([[row[j] for j in pivots] for row in hnf])
    restricted = fmpz_mat(
        [[int(matrix[i, j]) for j in pivots] for i in range(matrix.nrows())]
    )
    coeff = restricted * pivot_matrix.inv()
    echelon, keep = {}, []
    for i in range(matrix.nrows()):
        row = []
        for j in range(len(hnf)):
            assert coeff[i, j].q == 1
            row.append(int(coeff[i, j].p) % prime)
        for pivot in sorted(echelon):
            k = row[pivot]
            row = [(x - k * y) % prime for x, y in zip(row, echelon[pivot])]
        pivot = next((j for j, x in enumerate(row) if x), None)
        if pivot is not None:
            echelon[pivot] = [x * pow(row[pivot], -1, prime) % prime for x in row]
            keep.append(records[i])
    assert len(keep) == len(hnf)
    return keep


def blind_scalar_profiles(prime, depth, translation):
    # Unknown t. Both written coefficients vanish in the exceptional residue t=translation.
    a = fmpz_poly([prime**depth])
    b = fmpz_poly([-translation, 1])
    keys, counts = set(), []
    for lam in (0, 1):
        den = a + lam * b
        common = den ** (prime - 1)
        prefixes = [((), fmpz_poly([1]))]
        for numerator in (a, b):
            options = [
                common - (numerator - r * den) ** (prime - 1) for r in range(prime)
            ]
            prefixes = retain_local(
                [
                    (prefix + (r,), mark * value)
                    for prefix, mark in prefixes
                    for r, value in enumerate(options)
                ],
                prime,
            )
        counts.append(len(prefixes))
        for (x, y), _ in prefixes:
            if (x + lam * y) % prime != 1:
                continue
            keys.add(None if x == 0 else y * pow(x, -1, prime) % prime)
    assert keys == set(range(prime)) | {None}
    return [*range(prime), None], counts


def field_value(field, coeffs):
    out = field.zero()
    for c in reversed(coeffs):
        out = out * field.gen() + int(c)
    return out


def local_roots(field, e, g, z):
    # Coordinates (x1,x2) on the physical word. P=v^2-z u^2 in the (e,g) frame.
    a, b = field_value(field, e[::2]), field_value(field, e[1::2])
    c, d = field_value(field, g[::2]), field_value(field, g[1::2])
    assert a * d - b * c != 0
    ring = fq_default_poly_ctx(field)
    t = ring.gen()
    u = d - c * t
    v = a * t - b
    poly = u * u if z is None else v * v - int(z) * u * u
    assert not poly.is_zero()
    finite = [("slope", r) for r, _ in poly.roots()]
    if poly.degree() < 2:
        finite.append(("infinity", field.zero()))
    return finite or [("zero", field.zero())]


def linear_read(field, chosen, x):
    tag, root = chosen
    a, b = field_value(field, x[::2]), field_value(field, x[1::2])
    values = (
        (a, b) if tag == "zero" else ((a,) if tag == "infinity" else (b - root * a,))
    )
    return tuple(int(c) for v in values for c in v.to_list())


def joint_basis(fields, choices, n, p, omega, ell):
    rows = []
    for j, e in enumerate(standard(n)):
        readings = [pow(omega, j, p)]
        for field, chosen in zip(fields, choices):
            readings.extend(linear_read(field, chosen, e))
        rows.append(tuple(readings))
    mods = [p] + [ell] * (len(rows[0]) - 1)
    rows.extend(
        tuple(-mod if i == j else 0 for j in range(len(mods)))
        for i, mod in enumerate(mods)
    )
    h, trans = fmpz_mat(rows).hnf(transform=True)
    kernel = fmpz_mat(
        [row[:n] for row, hn in zip(basis(trans), basis(h)) if not any(hn)]
    )
    assert abs(kernel.det()) == p * ell ** (len(mods) - 1)
    return basis(kernel.lll(delta=0.75, eta=0.51, gram="exact"))


def run(p, omega, power, keys, fields, ell):
    n = 8
    native = [list(x) for x in standard(n)]
    inv = pow(pow(omega, n - 1, p), -1, p)
    for j in range(n - 1):
        native[j][-1] = -pow(omega, j, p) * inv % p
    native[-1][-1] = p
    rows = basis(fmpz_mat(native).lll(delta=0.75, eta=0.51, gram="exact"))
    cap = min(map(energy, rows))
    e = next(r for r in rows if energy(r) > cap)
    g = shift(e, power)
    kept = set()
    joint_count = 0
    for z in keys:
        locals_ = [local_roots(field, e, g, z) for field in fields]
        for pair in product(*locals_):
            joint_count += 1
            _, words = exact_prefix_price(
                joint_basis(fields, pair, n, p, omega, ell), cap
            )
            kept.update(words)
    T = fmpq_poly([0, 1])
    mod = T**4 + 1
    exact = set()
    rational = set()
    phases = set()
    for w in kept:
        u = fmpq_poly(list(wedge(w, g)))
        v = fmpq_poly(list(wedge(e, w)))
        if not u:
            rational.add(w)  # The projective point at infinity.
            continue
        slope = v * u.xgcd(mod)[1] % mod
        if slope.degree() <= 0:
            rational.add(w)
        z = slope * slope % mod
        if z.degree() <= 0 and (slope == T**2 or slope == -(T**2)):
            assert z == -1
            # Conjugation in F sends Y^2 to -Y^2, so diag(1,-1) bar fixes this line.
            # T_z(1,s)=(s,z)=s(1,s), so the second semilinear map fixes it as well.
            phases.add(str(slope))
            exact.add(w)
    actual = audit(n, p, omega, cap)
    assert (
        kept <= actual
        and not rational
        and len(exact) == 8
        and min(map(energy, exact)) == cap
    )
    assert min(map(energy, actual)) == cap
    print(
        f"p={p}, arm energy {energy(e)}, shift {power}, cap {cap}, joint labels {joint_count}"
    )
    print(
        f"local words {len(kept)}, phase-verified minima {len(exact)}, rational slopes {len(rational)}, all minima {len(actual)}, occurring branches {sorted(phases)}"
    )
    return joint_count, len(kept), len(actual)


if __name__ == "__main__":
    ell = 11
    keys, widths = blind_scalar_profiles(ell, 80, 2**200 + 123)
    R = fmpz_mod_poly_ctx(ell)
    factors = (R.gen() ** 4 + 1).factor()[1]
    assert len(factors) == 2 and all(f.degree() == 2 and e == 1 for f, e in factors)
    fields = [fq_default_ctx(modulus=f, var="a") for f, _ in factors]
    print(
        f"retained scalar-prefix widths {widths}, projective profiles {len(keys)}, finite residue-field size {ell**2}"
    )
    assert run(97, 8, 3, keys, fields, ell) == (42, 8, 16)
    assert run(337, 191, 1, keys, fields, ell) == (42, 8, 16)
