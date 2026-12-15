"""Certify projected-state counts from the exact prefix Gram determinant of a full basis."""
import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from flint import fmpz, fmpz_mat
from bounded_tree import INPUTS, numbers
from dyadic_tower import read_input

HERE = Path(__file__).resolve().parent
BASES = {
    128: [HERE / "rank128.svp-lll.gz"],
    256: [HERE.parent / "hnf-bkz40.fplll.gz", HERE.parent / "jia-bkz24.fplll.gz"],
}
CAPS = {128: 8757825, 256: 31360003}


def power_floor(cap, dimension, projection_det_squared, weight_product):
    # Machin's identity with alternating-series lower/upper truncations.
    pi_lower = 16 * sum(Fraction((-1)**i, (2*i+1)*5**(2*i+1)) for i in range(4)) - Fraction(4, 239)
    d = dimension
    lower_squared = (2*pi_lower*cap/(d+2))**d / ((d+2)**2*projection_det_squared*weight_product)
    # The actual bound is strictly greater even if this rational number is a power of two.
    whole = lower_squared.numerator // lower_squared.denominator
    return (whole.bit_length()-1)//2 if whole else None


def calibrated_prefixes(basis_file, n, index, powers, fitted):
    raw = gzip.decompress(basis_file.read_bytes())
    rows = [numbers(line) for line in raw.splitlines() if numbers(line)]
    basis = fmpz_mat(rows)
    assert basis.nrows() == basis.ncols() == n and abs(basis.det()) == index
    assert all(a % index == 0 for a in basis * powers)
    digest = hashlib.sha256(raw).hexdigest()
    results = []
    for d in range(n//4, 3*n//4+1, n//16):
        prefix = fmpz_mat(rows[:-d])
        determinant_squared = int((prefix*prefix.transpose()).det())
        quotient_squared = Fraction(index**2, determinant_squared)
        scores = {}
        for tests in (0, 1, 2, 4, 8):
            weight_product = max([Fraction(1)] + [Fraction(tests*n,s)**s for s in range(1,d+1)])
            scores[str(tests)] = power_floor(CAPS[n], d, quotient_squared, weight_product)
        record = {"suffix_rank": d, "prefix_gram_determinant": str(determinant_squared),
                  "strict_log2_floors_by_number_of_scores": scores}
        if digest == fitted["basis_sha256"]:
            scale = fitted["weight_scale"]
            product = Fraction(1)
            for weight in fitted["weights"][-d:]:
                product *= max(1, Fraction(weight,scale))
            record["archived_fitted_score_strict_log2_floor"] = power_floor(CAPS[n],d,quotient_squared,product)
        results.append(record)
    return dict(basis=basis_file.name, basis_sha256=digest, prefixes=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", type=Path, required=True)
    parser.add_argument("--population", action="store_true", help="bound the actual number of full rotation orbits at the supplied squared caps")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    if args.population:
        n,index,root,digest = read_input(args.instance)
        cap = {256: 31360003, 512: 59693656, 1024: 115629375}[n]
        # The board is strict. The modulus is validated by read_input.
        board_power = n**n * index
        board = int(fmpz(board_power-1).root(n//2))
        cases = []
        for B in [2*cap, board]:
            sign_exponent = power_floor(B,n,Fraction(index**2),Fraction(1))
            orbit_exponent = sign_exponent-(n.bit_length()-1)
            assert orbit_exponent >= 0
            # >2^e sign classes including zero gives >=2^e nonzero pairs;
            # each free signed rotation orbit consists of exactly n pairs.
            cases.append({"squared_cap":B,"nonzero_orbits_at_least_power_of_two":orbit_exponent})
        print(json.dumps(dict(rank=n,official_sha256=digest,cases=cases),indent=2))
        return
    raw = args.instance.read_bytes()
    lines = raw.splitlines()
    n, conductor, seed = numbers(lines[-2])
    assert n in BASES and conductor == 2*n and seed == 0 and hashlib.sha256(raw).hexdigest() == INPUTS[n]
    index = numbers(lines[0])[0]
    root = -numbers(lines[1])[0] % index
    powers = fmpz_mat(n,1,[pow(root,j,index) for j in range(n)])
    assert pow(root,n,index) == index-1
    fitted = json.loads((HERE/"rotation-cost.json").read_text())
    records = [calibrated_prefixes(path,n,index,powers,fitted) for path in BASES[n]]
    print(json.dumps(dict(rank=n, official_sha256=INPUTS[n], cap=CAPS[n], bases=records),indent=2))


if __name__ == "__main__":
    main()
