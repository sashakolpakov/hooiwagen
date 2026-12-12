"""Replay the rank-two reciprocal-ratio certificate in Z[zeta_8].

Run with python3 -B, python-flint and PARI/GP. The public problem is (p,a,c).
The fixed quartic field permits PARI principal generation followed by an exact
unit adjustment. The general theorem uses prescribed shape recovery instead.
"""

import ast
from fractions import Fraction
import subprocess

from check_smaller_prime_metric_recovery import (
    axes, dot, exact_first_shell, lll_rows, residue_kernel,
)


def planted_row():
    offset = 2**24 + 2
    upper = 8 * offset**2 + 84
    prime = upper**4 + 1
    denominator_site = -upper % prime
    root = pow(denominator_site, -1, prime)
    residue = (offset + root) * pow(offset + denominator_site, -1, prime) % prime
    return prime, root, residue


def centered(value, prime):
    return (value + prime // 2) % prime - prime // 2


def dual_and_reciprocal_bases(prime, root, residue):
    digits = [pow(root, j, prime) for j in range(4)]
    generator = [centered(c * x, prime) for c in (residue, 1) for x in digits]
    native = lll_rows(axes(8, prime) + [generator])

    # A fractional lane is z/p with z(root)=0 mod p. Lift the root before
    # dividing by p to get the value of this lane at the opposite site.
    modulus = prime**2
    lifted = (root - (root**4 + 1) * pow(4 * root**3, -1, modulus)) % modulus
    assert (lifted**4 + 1) % modulus == 0

    def opposite(lane):
        evaluated = sum(z * pow(lifted, j, modulus) for j, z in enumerate(lane)) % modulus
        quotient, remainder = divmod(evaluated, prime)
        assert remainder == 0
        return quotient

    reciprocal = pow(residue, -1, prime)
    readings = [(opposite(row[:4]) - reciprocal * opposite(row[4:])) % prime for row in native]
    pivot = next(i for i, value in enumerate(readings) if value)
    inverse = pow(readings[pivot], -1, prime)
    restrictions = residue_kernel([v * inverse % prime for v in readings], pivot, prime)
    pairs = [[sum(u[i] * native[i][j] for i in range(8)) for j in range(8)] for u in restrictions]
    return native, lll_rows(pairs)


def recover_and_certify(prime, root, residue):
    native, constrained = dual_and_reciprocal_bases(prime, root, residue)
    pair = constrained[0]
    assert any(pair[:4]) and any(pair[4:])
    # The two lanes share their integer scaling, which cancels in the quotient f.
    program = f"""
conjugate(z) = subst(lift(z),x,root^-1);
constant(z) = polcoef(lift(z),0);
grade(z) = constant(z*conjugate(z));
modelgen(ideal) = {{
    my(gen=nfbasistoalg(field,bnfisprincipal(field,ideal,3)[2]));
    while (grade(gen*unit)<grade(gen), gen*=unit);
    while (grade(gen/unit)<grade(gen), gen/=unit);
    my(profile=lift(gen*conjugate(gen)), mean=polcoef(profile,0), lag=polcoef(profile,1));
    if (18*lag^2 >= mean^2, error("flat model failed"));
    if (idealhnf(field,gen)!=ideal, error("generator failed"));
    gen
}};
{{
  p={prime}; a={root}; c={residue};
  if (!isprime(p), error("composite input"));
  root=Mod(x,x^4+1); unit=1+root+root^-1;
  field=bnfinit(x^4+1,1);
  first=Mod(Polrev({pair[:4]}),x^4+1);
  last=Mod(Polrev({pair[4:]}),x^4+1);
  f=first/last;
  D=idealhnf(field,p,root-lift(Mod(a,p)^-1));
  if (f*conjugate(f)!=1 || subst(lift(f),x,Mod(a,p)^-1)!=c, error("wrong slope"));
  denom=idealintersect(field,1,1/f);
  if (!isprime(idealnorm(field,denom)), error("fixture expects a prime denominator"));
  invdenom=idealinv(field,denom);
  line=idealmul(field,idealinv(field,D),denom);
  t=modelgen(line); shortden=modelgen(invdenom);
  if (4*grade(t)>=grade(shortden), error("certificate failed"));
  print(idealnorm(field,denom));
  print(grade(t));
  print(grade(shortden));
  for (j=0,7,
    word=concat(vector(4,k,polcoef(lift(p*f*t*root^j),k-1)),
                vector(4,k,polcoef(lift(p*t*root^j),k-1)));
    print(word));
}}
"""
    result = subprocess.run(
        ["gp", "-fq", "-s", "128M"], input=program, text=True, capture_output=True, check=True
    )
    if result.stderr.strip():
        raise RuntimeError(result.stderr.strip())
    lines = result.stdout.splitlines()
    denominator_norm = int(lines[0])
    line_minimum, denominator_minimum = map(Fraction, lines[1:3])
    certified_words = {tuple(ast.literal_eval(line)) for line in lines[3:]}
    assert 4 * line_minimum < denominator_minimum
    assert len(certified_words) == 8

    # Independent physical check. This enumeration gets only the public dual basis.
    scaled_grade, actual_words = exact_first_shell(native)
    assert certified_words == actual_words
    assert Fraction(scaled_grade, prime**2) == 2 * line_minimum < Fraction(1, 4)
    labels = set()
    for word in certified_words:
        label = word[4] % prime
        rebuilt = tuple(centered(label * c * pow(root, j, prime), prime)
                        for c in (residue, 1) for j in range(4))
        assert label and rebuilt == word
        labels.add(label)
    assert len(labels) == 8
    assert dot(pair, pair) < prime**2
    return denominator_norm, line_minimum, denominator_minimum, labels


def main():
    prime, root, residue = planted_row()
    denominator_norm, line_minimum, denominator_minimum, labels = recover_and_certify(
        prime, root, residue
    )
    offset = 2**24 + 2
    upper = 8 * offset**2 + 84
    assert denominator_norm == offset**4 + 1
    assert (offset * upper**3 + 1) % prime in labels
    doubled, _ = dual_and_reciprocal_bases(prime, root, 2 * residue % prime)
    doubled_grade, doubled_shell = exact_first_shell(doubled)
    assert Fraction(doubled_grade, prime**2) == 5 * line_minimum
    for word in doubled_shell:
        first_lane_grade = dot(word[:4], word[:4])
        last_lane_grade = dot(word[4:], word[4:])
        assert first_lane_grade == 4 * last_lane_grade
        assert (first_lane_grade - last_lane_grade) % prime**2 != 0
    print(f"Recovered denominator of norm {denominator_norm} from a {prime.bit_length()}-bit prime")
    print(f"Certified 4 mu(A) < mu(J^-1) with mu(J^-1)/mu(A) > {denominator_minimum // line_minimum}")
    print(f"All {len(labels)} nonzero labels reconstruct the independently verified first shell")
    print("Doubling the row gives lane-grade ratio 4 on every shortest word")


if __name__ == "__main__":
    main()
