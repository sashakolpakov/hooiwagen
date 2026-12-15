"""Use one original word to bound every word in its planes with individual coefficient packets."""
import argparse
import json
import math
from pathlib import Path

from flint import fmpz, fmpz_poly
from dyadic_tower import read_input
from mixed_packets import field_norm, modulus


def square_profile(values, phi):
    star = fmpz_poly([values[0]] + [-a for a in values[:0:-1]])
    return (fmpz_poly(values)*star) % phi


def ceil_root_ratio(num, den, degree):
    lower = int(fmpz(num//den).root(degree))
    ans = lower + int(den*lower**degree < num)
    assert den*(ans-1)**degree < num <= den*ans**degree
    return ans


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('instance', type=Path)
    parser.add_argument('receipt', type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error('enable assertions')
    n, P, root, digest = read_input(args.instance)
    record = json.loads(args.receipt.read_text())
    z = record['best_word']
    assert record['input_sha256'] == digest and len(z)==n and sum(x*x for x in z)==record['best_squared']
    value = 0
    for coeff in reversed(z):
        value = (root*value + coeff) % P
    assert value == 0 and math.gcd(root, P)==1
    d = 128
    stride = n//d
    phi = modulus(d)
    packets = [z[j::stride] for j in range(stride)]
    packet_norms = [abs(field_norm(fmpz_poly(p),d)) for p in packets]
    profiles = [square_profile(p,phi) for p in packets]
    total = sum(profiles,fmpz_poly([]))
    assert int(total[0]) == record['best_squared']
    weight = field_norm(total,d)
    content = math.gcd(*packet_norms)
    along = ceil_root_ratio(weight,content**2,d)
    cap = record['approx_board_cap']
    assert cap**(n//2) < n**n * P < (cap+1)**(n//2)
    cases = []
    for j,profile in enumerate(profiles):
        others = packet_norms[:j]+packet_norms[j+1:]
        content_upper = math.gcd(*others)
        assert content_upper > 0
        tail_weight = field_norm(total-profile,d)
        across = ceil_root_ratio(P**2*tail_weight, content_upper**2*weight,d)
        cases.append(dict(head=j, transverse_grade_lower=across, plane_grade_lower=min(along,across),
                          through_board_excluded=(min(along,across)>cap)))
    out = dict(rank=n, input_sha256=digest, coefficient_packet_degree=d, source_grade=record['best_squared'],
               approx_squared_cap=cap, content_norm_upper=content, line_grade_lower=along, cases=cases)
    print(json.dumps(out,indent=2))


if __name__ == '__main__':
    main()
