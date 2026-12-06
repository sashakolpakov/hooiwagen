"""Recover a native prescribed norm by an interval in a cyclic ideal class.

Uses python-flint for integral checks and PARI/GP for exact arithmetic and
one field square root. The optional discovery run asks PARI for edge
proposals and accepts only a generator passing the finite ideal certificate.
"""

import argparse
import ast
import subprocess
from itertools import combinations, product

from flint import fmpz, fmpz_mat, fmpz_poly, nmod_poly

# Native interval input and principal-power certificate from the original
# degree-128 ideal-class-window experiment. All checks below are independent.
DEGREE = 128
N = 32
P = 5233184513
ROOT = 3567123032
GENERATOR = (
    65157, 113188, -80397, -42162, -38779, 40258, 102843, -64808,
    -45769, -55879, 6498, 78918, -45164, -60514, -5846, 37591,
    40784, -23626, -64791, 2565, 49601, 75440, -77033, -51980,
    40446, 43310, 93565, -104650, 14437, -12274, 76485, 113433,
)
Y = fmpz_poly([0, 1])
PHI = Y**N + 1
ROOT0 = pow(ROOT, DEGREE // N, P)

# Principal edge Q_0^2 bar(Q_2) from ordinary ideal reduction. The exact
# resultant and two evaluation constraints certify it independently.
EDGE = (
    -37,
    5,
    35,
    4,
    -34,
    -8,
    33,
    15,
    -27,
    -21,
    26,
    24,
    -24,
    -33,
    19,
    35,
    -13,
    -35,
    4,
    39,
    3,
    -36,
    -14,
    35,
    22,
    -30,
    -29,
    23,
    34,
    -18,
    -35,
    9,
)


def gp(program):
    run = subprocess.run(
        ["gp", "-fq"],
        input=program,
        text=True,
        capture_output=True,
        check=True,
    )
    if any("***" in line and "Warning" not in line for line in run.stderr.splitlines()):
        raise RuntimeError(run.stderr)
    return run.stdout.splitlines()


def root_at(label):
    return pow(ROOT0, pow(5, label, 2 * N), P)


def hensel(root, exponent):
    value = root
    modulus = P
    derivative_inverse = pow(N * pow(root, N - 1, P), -1, P)
    for _ in range(1, exponent):
        error = pow(value, N, modulus * P) + 1
        assert error % modulus == 0
        value += (-error // modulus * derivative_inverse % P) * modulus
        modulus *= P
    assert (pow(value, N, modulus) + 1) % modulus == 0
    return value


def check_edge(coefficients, label):
    candidate = fmpz_poly(list(coefficients))
    return (
        PHI.resultant(candidate) == P**3
        and candidate(hensel(ROOT0, 2)) % (P**2) == 0
        and candidate(pow(root_at(label), -1, P)) % P == 0
    )


def discover_principal_relations():
    program = f"""
default(parisizemax,600000000);
p={P};base=bnfinit(x^{N}+1,1);w=Mod({ROOT0},p);
qq(r)=idealhnf(base,p,x-lift(r));
classvec=bnfisprincipal(base,qq(w),0);ord=lcm(vector(#base.cyc,i,base.cyc[i]/gcd(base.cyc[i],classvec[i])));
power=bnfisprincipal(base,idealpow(base,qq(w),ord),1);
if(power[1]!=0*power[1],error("failed to obtain principal-power proposal"));
print([ord,Vecrev(lift(nfbasistoalg(base,power[2])),{N})]);
for(j=0,15,pair=idealmul(base,idealpow(base,qq(w),2),qq(1/(w^(5^j))));answer=bnfisprincipal(base,pair,1);if(answer[1]==0*answer[1] && answer[2]!=0*answer[2],print([j,Vecrev(lift(nfbasistoalg(base,answer[2])),{N})])));
quit;
"""
    order_line, *edges = gp(program)
    order, power_generator = ast.literal_eval(order_line)
    assert order == 17
    for visited, line in enumerate(edges, start=1):
        label, coefficients = ast.literal_eval(line)
        if check_edge(coefficients, label):
            return label, coefficients, visited, power_generator
    raise AssertionError("No verified edge among the PARI proposals")


def conjugate(word):
    return fmpz_poly([word[0], *[-word[N - i] for i in range(1, N)]])


def energy(word):
    return sum(int(x) ** 2 for x in word)


def acquire_foreign_prime(profile, single_child):
    assert energy(profile) == 31 and energy(single_child) == 23
    assert PHI.resultant(profile) == PHI.resultant(single_child) == P**2
    sums = [
        (j, sign, (profile + sign * Y**j * single_child) % PHI)
        for j in range(N)
        for sign in (-1, 1)
    ]
    shift, sign, combined = min(sums, key=lambda item: energy(item[2]))
    assert energy(combined) == 20 and combined(ROOT0) % P == 0

    # For j=2 mod 4, (Y^j)^16=-1. The geometric sum divided by two
    # is the exact inverse of 1-Y^j.
    divisions = []
    for j in range(2, 2 * N, 4):
        numerator = (combined * sum(Y ** (j * t) for t in range(N // 2))) % PHI
        if all(c % 2 == 0 for c in numerator):
            quotient = numerator // 2
            assert (quotient * (1 - Y**j)) % PHI == combined
            divisions.append((j, quotient))
    divisor, recovered = min(divisions, key=lambda item: energy(item[1]))
    assert divisor == 2 and energy(recovered) == 13 and recovered(ROOT0) % P == 0
    assert recovered == 2*Y**30 - Y**29 + Y**28 + Y**26 - Y**22 - Y**14 + Y**8 + Y**6 - Y**4 - Y
    norm = PHI.resultant(recovered)
    cofactor, remainder = divmod(norm, P)
    assert remainder == 0 and cofactor % P
    factors = cofactor.factor()
    assert len(factors) == 1
    ell, exponent = factors[0]
    assert ell.is_prime() and exponent == 2
    assert PHI.resultant(combined) == 4 * norm
    ell = int(ell)
    mod_word = nmod_poly([int(c) for c in recovered], ell)
    mod_phi = nmod_poly([int(c) for c in PHI], ell)
    local = mod_word.gcd(mod_phi)
    assert ell == 223 and local == nmod_poly([-1, 29, 1], ell)
    discriminant = (int(local[1]) ** 2 - 4 * int(local[0])) % ell
    assert pow(discriminant, (ell - 1) // 2, ell) == ell - 1
    check_foreign_branch(ell, local)
    print(f"{len(sums)} signed rotations, best shift {shift} sign {sign:+d}, energy 20.")
    print(f"{N // 2} dyadic divisors, best exponent {divisor}, energy 13; norm p*{ell}^2, gcd {local}.")


def totally_positive(profile):
    columns = [(profile * Y**j) % PHI for j in range(N)]
    matrix = fmpz_mat([[v[i] for v in columns] for i in range(N)])
    assert matrix == matrix.transpose()
    for size in range(1, N + 1):
        if fmpz_mat([[matrix[i, j] for j in range(size)] for i in range(size)]).det() <= 0:
            return False
    return True


def discover_profiles():
    cosines = {j: Y**j - Y**(N - j) for j in range(1, N // 2)}
    values = {j: int(word(ROOT0) % P) for j, word in cosines.items()}
    profiles = []
    trials = 0
    for size in (1, 2, 3):
        for sites in combinations(cosines, size):
            for signs in product((-1, 1), repeat=size):
                trials += 1
                if (5 + sum(a * values[j] for j, a in zip(sites, signs))) % P:
                    continue
                profile = 5 + sum(a * cosines[j] for j, a in zip(sites, signs))
                if PHI.resultant(profile) == P**2 and totally_positive(profile):
                    profiles.append(profile)
    print(f"{trials} signed profiles searched, {len(profiles)} passed the root, norm and positivity tests.")
    return profiles


def exclude_pure_through_seven():
    # Rotate a unit digit to +1, or the unique double digit to +2.
    # The other digits are units. A disjoint split needs at most two triples.
    powers = [pow(ROOT0, j, P) for j in range(N)]
    tables = []
    for size in range(4):
        table = {}
        for sites in combinations(range(1, N), size):
            mask = sum(1 << i for i in sites)
            for signs in product((-1, 1), repeat=size):
                key = sum(a * powers[i] for i, a in zip(sites, signs)) % P
                table.setdefault(key, []).append(mask)
        tables.append(table)
    for grade in range(1, 8):
        left = (grade - 1) // 2
        right = grade - 1 - left
        for key, masks in tables[left].items():
            other = tables[right].get((-1 - key) % P, ())
            assert all(a & b for a in masks for b in other)
        if grade >= 4:
            assert (-2) % P not in tables[grade - 4]


def check_foreign_branch(ell, local):
    # Irreducibility after substitution makes the four coefficient lanes
    # independent over the residue field of the lower prime.
    x = nmod_poly([0, 1], ell)
    upstairs = sum((int(c) * x ** (4 * i) for i, c in enumerate(local)), nmod_poly([], ell))
    assert upstairs.factor() == (1, [(upstairs, 1)])
    powers = [x**j % local for j in range(N)]
    one = powers[0]
    for size in range(3):
        for sites in combinations(range(1, N), size):
            for signs in product((-1, 1), repeat=size):
                assert one + sum((a * powers[j] for j, a in zip(sites, signs)), 0)
    assert (one - powers[1] + powers[7] + powers[8]) == 0
    print(f"All primes above {ell} have lower minimum 4 and relative residue degree 4.")
    print("A mixed word in such a prime costs at least 8; all pure native lanes are empty through 7.")


def realize(allocation, exponents, edge, profile, power_generator):
    program = f"""
default(parisizemax,600000000);
pol=y^{N}+1;zz=Mod(y,pol);h0=Mod(Polrev({list(map(int, profile))},y),pol);
edge=Mod(Polrev({list(edge)},y),pol);base=Mod(Polrev({list(power_generator)},y),pol);
image(a,j)=subst(lift(a),y,zz^lift(Mod(13,64)^j));
hv=vector(16,j,image(h0,j-1));
ex={exponents};ka={allocation};cv=2*ka-ex;
gg=prod(j=1,16,hv[j]^(ex[j]-ka[j]));
forstep(j=16,3,-1,gg*=(image(edge,j-3)/hv[j])^(-cv[j]);cv[j-2]+=2*cv[j];cv[j]=0);
print(cv);
gg*=base^(cv[1]/17)*image(base,1)^(cv[2]/17);
rev(a)=subst(lift(a),y,1/zz);
epsunit=prod(j=1,16,hv[j]^ex[j])/(gg*rev(gg));
sqrts=nfroots(nfinit(pol),x^2-epsunit);
if(#sqrts!=2,error("norm correction has no square roots"));
ans=gg*sqrts[1];if(denominator(lift(ans))!=1,error("nonintegral answer"));
print(Vecrev(lift(ans),{N}));
quit;
"""
    output = gp(program)
    assert len(output) == 2
    reduced, word = map(ast.literal_eval, output)
    assert reduced[0] % 17 == reduced[1] % 17 == 0
    assert reduced[2:] == [0] * 14
    return fmpz_poly(word), reduced[:2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--discover", action="store_true")
    args = parser.parse_args()
    assert N == 32 and DEGREE == 128 and P == 5233184513
    assert fmpz(P).is_prime() and pow(ROOT, DEGREE, P) == P - 1
    short = 1 + Y**27 + Y**40 - Y**48 + Y**118 + Y**120 + Y**126
    assert short(ROOT) % P == 0 and sum(int(x) ** 2 for x in short) == 7
    edge = EDGE
    power_generator = GENERATOR
    if args.discover:
        label, edge, offered, power_generator = discover_principal_relations()
        assert label == 2
        print(
            f"All 16 candidate pair ideals queried, {offered} returned generator(s) checked through the first verified edge."
        )
    assert check_edge(edge, 2)
    generator = fmpz_poly(list(power_generator))
    assert PHI.resultant(generator) == P**17
    assert generator(hensel(ROOT0, 17)) % (P**17) == 0
    real_profile, = discover_profiles()
    assert real_profile == 5 - (Y - Y**31) + (Y**3 - Y**29) + (Y**10 - Y**22)
    assert real_profile == conjugate(real_profile)
    assert PHI.resultant(real_profile) == P**2 and real_profile(ROOT0) % P == 0
    exclude_pure_through_seven()

    exponents = [2] + [1] * 15
    even_total = sum(exponents[2 * i] * 2**i for i in range(8))
    odd_total = sum(exponents[2 * i + 1] * 2**i for i in range(8))
    assert odd_total % 17 == 0
    run_index = even_total * pow(4, -1, 17) % 17
    assert run_index < 2**7
    allocation = [0] * 16
    for i in range(7):
        allocation[2 * i + 2] = (run_index >> i) & 1
    word, reduced = realize(allocation, exponents, edge, real_profile, power_generator)
    assert reduced == [-204, -255]
    for j, (a, e) in enumerate(zip(allocation, exponents)):
        assert bool(word(root_at(j)) % P == 0) == (a > 0)
        assert bool(word(pow(root_at(j), -1, P)) % P == 0) == (e - a > 0)
    if word(ROOT0) % P:
        word = conjugate(word)
    assert (word * conjugate(word)) % PHI == P * real_profile
    assert word(ROOT0) % P == 0
    assert sum(int(x) ** 2 for x in word) == 5 * P
    assert all(pow(root_at(j), N, P) == P - 1 for j in range(16))
    print(f"Raw allocations {3 * 2**15}, run index {run_index}, one allocation priced.")
    print(f"Verified native word at the supplied degree-128 embedding, energy {5 * P}.")

    # Seek a second split pair whose class is the inverse of Q_0, using
    # only the proven doubling relations and the known order-17 generator.
    sites = [2 * j for j in range(1, 8) if (1 + 2**j) % 17 == 0]
    assert sites == [8]
    pair = [int(j in (0, sites[0])) for j in range(16)]
    small, reduced = realize(pair, pair, edge, real_profile, power_generator)
    assert reduced == [17, 0]
    partner = fmpz_poly([(-1) ** j * int(real_profile[j]) for j in range(N)])
    assert pow(13, sites[0], 2 * N) == N + 1
    assert (small * conjugate(small)) % PHI == (real_profile * partner) % PHI
    assert small(ROOT0) % P == 0
    assert small(root_at(sites[0])) % P == 0
    assert sum(int(x) ** 2 for x in small) == 23
    parities = {i % 2 for i in range(N) if small[i]}
    assert len(parities) == 1
    print(f"Inverse-class partner at site {sites[0]} gives energy 23, all support at parity {parities.pop()}.")
    acquire_foreign_prime(real_profile, small)


if __name__ == "__main__":
    main()
