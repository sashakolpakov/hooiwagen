"""Price a wide conductor cut and independently enumerate its complete ambient ball.

Run with python-flint using python experiments/wide_tap_replay.py. The data
are a constructed metric. No witness or energy bound is supplied to either
search. All coordinates use Z[X]/(X^n+1).
"""
import json
from math import gcd

from flint import fmpz_mat
from half_degree_carrier_cut import price_basis, saturated_kernel
from exact_svp import enumerate_minimum


def signed_shift(word, exponent, sign=1):
    out = [0] * len(word)
    for i, value in enumerate(word):
        turns, j = divmod(i + exponent, len(word))
        out[j] = sign * (-1 if turns % 2 else 1) * value
    return out


def difference(word, exponent, sign=1):
    return [a-b for a, b in zip(word, signed_shift(word, exponent, sign))]


def unit_vector(n, i):
    return [int(i == j) for j in range(n)]


def geometric_carrier(n, d, lag, sign):
    """1+u+...+u^(h-1), h the order of the lag mod d."""
    word = [0] * n
    for i in range(d // gcd(d, lag)):
        term = signed_shift(unit_vector(n, 0), i*lag, sign**i)
        word = [a+b for a, b in zip(word, term)]
    return word


def metric_coordinates(word, d, differences):
    # The lower metric is Q(v)=||(1-Y)v||² with Y=X^d.
    base = difference(word, d)
    result = list(base)
    for root_sign, lag, scale in differences:
        result.extend(scale*t for t in difference(base, lag, root_sign))
    return result


def price(rows, d, differences, node_limit):
    encoded_rows = [metric_coordinates(row, d, differences) for row in rows]
    outcome = price_basis(fmpz_mat(encoded_rows), node_limit)
    if outcome["status"] != "exact":
        raise RuntimeError(f"search limit reached at rank {len(rows)}: {outcome}")
    n = len(rows[0])
    # The first n encoded coordinates are (1-Y)x. Multiplication by
    # 1+Y+...+Y^(m-1) gives 2x since Y^m=-1.
    base = outcome.pop("witness")[:n]
    twice = [0] * n
    for k in range(0, n, d):
        twice = [a+b for a,b in zip(twice,signed_shift(base,k))]
    assert all(t % 2 == 0 for t in twice)
    word = [t//2 for t in twice]
    assert sum(t*t for t in metric_coordinates(word,d,differences)) == outcome["price"]
    outcome["witness"] = word
    outcome["occupied_slots"] = [i for i in range(d) if any(word[i::d])]
    return outcome


def scalar_extension():
    n, d, node_limit = 16, 4, 500_000
    # Three distinct signed lag operators, first with the large weight.
    differences = [(1,1,8), (-1,3,1), (1,5,1)]
    axis = unit_vector(n,0)
    carriers = [("axis",axis)] + [
        (f"1-({sign})X^{lag}",geometric_carrier(n,d,lag,sign))
        for sign,lag,_ in differences]
    cuts = []
    for name,carrier in carriers:
        # The occupied coefficients of W have root-unit weights and W has
        # a unit coefficient in slot zero. Thus these rows span the full
        # integral intersection W*O_F on this scalar-extension input.
        basis = [signed_shift(carrier,i) for i in range(0,n,d)]
        cuts.append(dict(channel=name, **price(basis,d,differences,node_limit)))
    axis_energy=cuts[0]["price"]
    best=min(cuts,key=lambda result:result["price"])
    # Independently price every word in Z^n using the unreduced coordinate
    # basis and the same original integer quadratic form.
    ambient=price([unit_vector(n,i) for i in range(n)],d,differences,node_limit)
    assert best["price"] == ambient["price"] < axis_energy
    assert len(best["occupied_slots"]) > 1
    axis_image = metric_coordinates(axis, d, differences)
    other_images = (metric_coordinates(unit_vector(n, j), d, differences)
                    for j in range(1, n))
    assert any(sum(a*b for a, b in zip(axis_image, image)) for image in other_images)
    return dict(n=n,d=d,lower_degree=n//d,
                metric_lags=[dict(sign=s,exponent=j,weight=k*k) for s,j,k in differences],
                cuts=cuts,ambient=ambient,exact_minimum=best["price"])


def difference_matrix(n, lag):
    return fmpz_mat([difference(unit_vector(n, i), lag) for i in range(n)])


def glued_input(n, lag, weight):
    """Present the constructed integer ideal and Gram in its HNF basis."""
    d = n // 2
    identity = fmpz_mat([unit_vector(n, i) for i in range(n)])
    ideal = (difference_matrix(n, 1) ** (d-1)).hnf()
    difference_operator = difference_matrix(n, lag)
    physical = identity + weight * difference_operator * difference_operator.transpose()
    return ideal, ideal * physical * ideal.transpose()


def recover_lag(physical):
    """Acquire the positive odd lag up to the sign of the exponent.

    Both j and -j give the same Gram. Representatives are 1,3,...,n-1.
    """
    n = physical.nrows()
    identity = fmpz_mat([unit_vector(n, i) for i in range(n)])
    weight = (int(physical[0, 0])-1)//2
    candidates = []
    for lag in range(1, n, 2):
        operator = difference_matrix(n, lag)
        if identity + weight * operator * operator.transpose() == physical:
            candidates.append(lag)
    if len(candidates) != 1 or weight <= n//2:
        raise ValueError("metric does not have a unique qualifying lag up to inversion")
    return candidates[0], weight


def slot_preimage(ideal, operator, d):
    """Return the true (possibly glued) lattice in the slot-zero preimage."""
    image = ideal * operator
    coordinates = [j for j in range(ideal.ncols()) if j % d]
    equations = fmpz_mat([[image[i,j] for i in range(ideal.nrows())] for j in coordinates])
    return saturated_kernel(equations) * ideal


def exact_physical_minima(rows, physical):
    """Exhaust a lattice using only its rows and the original rational Gram."""
    reduced, change = rows.lll(transform=True)
    assert abs(change.det()) == 1 and change * rows == reduced
    gram = reduced * physical * reduced.transpose()
    integral_gram = gram.tolist()
    if any(x != int(x) for row in integral_gram for x in row):
        raise ValueError("the replay requires integral energies on the supplied lattice")
    coeff_gram = [[int(x) for x in row] for row in integral_gram]
    upper = min(coeff_gram[i][i] for i in range(len(coeff_gram)))
    value, coeffs, nodes = enumerate_minimum(coeff_gram, upper, 500_000)
    minima = (fmpz_mat(coeffs) * reduced).tolist()
    return value, {tuple(map(int,row)) for row in minima}, nodes, upper


def glued_search(ideal, presented_gram):
    n = ideal.ncols()
    d = n//2
    inverse = ideal.inv()
    physical = inverse * presented_gram * inverse.transpose()
    assert abs(ideal.det()) == 2**(d-1)
    lag, weight = recover_lag(physical)
    identity = fmpz_mat([unit_vector(n, i) for i in range(n)])
    outcomes = []
    for name, operator in (("axis", identity), ("inverse", difference_matrix(n,lag))):
        rows = slot_preimage(ideal, operator, d)
        assert rows.nrows() == 2
        value, minima, nodes, upper = exact_physical_minima(rows, physical)
        outcomes.append(dict(channel=name, price=value, minimizers=len(minima),
                             nodes=nodes, basis_upper=upper, witness=min(minima)))
    # This full-rank enumeration has no channel restriction or supplied witness.
    value, minima, nodes, upper = exact_physical_minima(ideal, physical)
    carrier = geometric_carrier(n,d,lag,1)
    orbit = {tuple(signed_shift(carrier, j)) for j in range(2*n)}
    assert len(orbit) == 2*n and minima == orbit
    assert value == outcomes[1]["price"] == d + 2*weight
    assert outcomes[0]["price"] == 2 + 4*weight > value
    return dict(n=n,d=d,ideal_index=int(abs(ideal.det())),recognized_lag=lag,
                recognized_weight=weight,recognized_from_presented_gram=True,cuts=outcomes,
                ambient=dict(price=value,minimizers=len(minima),nodes=nodes,basis_upper=upper),
                verified_full_carrier_orbit=True)


def run():
    independent = scalar_extension()
    # The selector below receives only the lattice basis and its Gram matrix.
    glued = glued_search(*glued_input(8,3,11))
    return dict(scalar_extension=independent, glued=glued)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
