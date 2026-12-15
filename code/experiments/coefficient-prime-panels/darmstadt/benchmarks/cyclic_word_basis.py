"""Recover a full ideal basis from two measured words and one scalar residue."""
import argparse
import gzip
import hashlib
import json
import math
import sys
import time
from pathlib import Path

from flint import fmpz_mat, fmpz_poly

from dyadic_tower import pack, read_input
from mixed_packets import adjugate, field_norm, modulus
from mixed_address import center


def polynomial_coordinates(p, n):
    return [int(p[i]) for i in range(n)]


def rotation(word, step):
    if not step:
        return word[:]
    return [-v for v in word[-step:]] + word[:-step]


def physical_word(x, residues, D, phi, n):
    numerator = (x * fmpz_poly(residues)) % phi
    coords = polynomial_coordinates(numerator, n)
    assert all(v % D == 0 for v in coords)
    return [v // D for v in coords]


def select_pair(path, n, P, sha, check):
    raw = path.read_bytes()
    bank = json.loads(gzip.decompress(raw))
    candidates = sorted(
        (sum(a*a for a in row), row)
        for row in (a+b for a,b in zip(bank['real'], bank['imag'], strict=True))
    )
    earlier = []
    for position, (grade, row) in enumerate(candidates[:16], 1):
        assert check(row) == grade > 0
        index, remainder = divmod(field_norm(fmpz_poly(row), n), P)
        assert index > 0 and remainder == 0
        for other_grade, other, other_index in earlier:
            if math.gcd(index, other_index) == 1:
                return dict(rank=n, input_sha256=sha,
                            checkpoint_sha256=hashlib.sha256(raw).hexdigest(), prefix=position,
                            grades=[other_grade, grade], generators=[other, row], cofactor_gcd=1,
                            principal_index_bits=[other_index.bit_length(), index.bit_length()])
        earlier.append((grade, row, index))
    raise ValueError("No pair of coprime cofactors in the 16-row prefix")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('instance', type=Path)
    parser.add_argument('example', type=Path, help='JSON containing the two signed generators')
    parser.add_argument('--select', action='store_true', help='use a Gaussian checkpoint in place of a two-word example')
    parser.add_argument('--save-pair', type=Path, help='write the selected signed generators')
    parser.add_argument('--basis', type=Path, help='write a full fplll row basis')
    parser.add_argument('--word', type=Path, help='encode and check a stored original signed vector')
    args = parser.parse_args()
    if not __debug__:
        parser.error('enable assertions')
    sys.set_int_max_str_digits(0)
    start = time.monotonic()
    n, P, root, sha = read_input(args.instance)
    powers = [1]
    for _ in range(1, n):
        powers.append((powers[-1]*root) % P)
    def check(z):
        assert len(z) == n and sum(a*b for a, b in zip(z, powers)) % P == 0
        return sum(a*a for a in z)
    example = select_pair(args.example, n, P, sha, check) if args.select else json.loads(args.example.read_text())
    assert example['input_sha256'] == sha and example['rank'] == n
    first, second = example['generators']
    if args.save_pair:
        args.save_pair.write_text(json.dumps(example, indent=2)+'\n')
    grades = [check(z) for z in (first, second)]
    assert min(grades) > 0
    x, y = map(fmpz_poly, (first, second))
    phi = modulus(n)
    adj, D = adjugate(x, n)
    Ny = field_norm(y, n)
    assert D % P == Ny % P == 0 and math.gcd(D // P, Ny // P) == 1
    h = polynomial_coordinates((y * adj) % phi, n)
    pivot = next(i for i, v in enumerate(h) if math.gcd(D, v) == P)
    order = D // P
    inverse = pow(h[pivot] // P, -1, order)
    normalized = [center(v * inverse, D) for v in h]
    assert normalized[pivot] == P
    glue = physical_word(x, normalized, D, phi, n)
    glue_grade = check(glue)
    # Relative to the principal rotation basis, the replacement row has
    # coefficient P/D at the omitted pivot. The new covolume is D*(P/D).
    cap = {512: 274772303847, 1024: 1098602858018}[n]
    assert cap**(n//2) < n**n*P < (cap+1)**(n//2)
    dual = sum(int(a)**2 for a in adj.coeffs())
    radius = (D*D-1) // (4*dual)
    assert radius >= cap
    result = dict(rank=n, input_sha256=sha, grades=grades, cofactor_gcd=1,
                  quotient_order_bits=order.bit_length(), scalar_generators=1, pivot=pivot,
                  omitted_rotation_replacement_grade=glue_grade,
                  full_basis_max_grade=max(glue_grade, grades[0]),
                  squared_decoding_radius=radius, approx_squared_cap=cap)
    if args.basis:
        rows = [glue if j == pivot else rotation(first, j) for j in range(n)]
        assert all(check(row)>0 for row in rows)
        raw = pack(fmpz_mat(rows))
        args.basis.write_bytes(raw)
        result['basis_sha256'] = hashlib.sha256(raw).hexdigest()
    if args.word:
        raw = json.loads(args.word.read_text())
        z = raw if isinstance(raw, list) else raw['best_word']
        q = check(z)
        u = polynomial_coordinates((adj*fmpz_poly(z)) % phi, n)
        assert u[pivot] % P == 0
        address = (u[pivot]//P * inverse) % order
        assert all((v-address*t) % D == 0 for v, t in zip(u,h))
        rep = physical_word(x, [center(address*t,D) for t in h], D, phi, n)
        result.update(source_grade=q, address_bits=address.bit_length(),
                      representative_grade=check(rep), recovers_input=(rep==z))
        if q <= radius:
            assert rep == z
    result['wall_seconds'] = time.monotonic() - start
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
