"""Exact finite checks for BOUNDED_CAP_CLASS_BOXES.md. Requires Python 3 and PARI/GP."""

from ast import literal_eval
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from random import Random
from subprocess import run


ROOT = Path(__file__).resolve().parents[2]


def bit_columns(charges, bounds, moduli):
    return [(i, 1 << j, tuple((1 << j) * a % d for a, d in zip(col, moduli)))
            for i, (col, e) in enumerate(zip(charges, bounds)) for j in range(e.bit_length())]


def syndrome(charges, ds, moduli):
    return tuple(sum(b * g[i] for b, g in zip(ds, charges)) % d for i, d in enumerate(moduli))


def pivot_search(charges, caps, moduli, target, prime):
    bits = bit_columns(charges, caps, moduli)
    s, m = len(moduli), len(bits)
    a = [[cell[2][i] % prime for cell in bits] + [target[i] % prime] for i in range(s)]
    pivots = []
    for j in range(m):
        i = len(pivots)
        k = next((k for k in range(i, s) if a[k][j]), None)
        if k is None:
            continue
        a[k], a[i] = a[i], a[k]
        inv = pow(a[i][j], -1, prime)
        a[i] = [(v * inv) % prime for v in a[i]]
        for k in range(s):
            if k != i:
                coeff = a[k][j]
                a[k] = [(v - coeff * w) % prime for v, w in zip(a[k], a[i])]
        pivots.append(j)
        if len(pivots) == s:
            break
    assert len(pivots) == s
    free = [j for j in range(m) if j not in pivots]
    solutions = set()
    for choice in product(range(2), repeat=len(free)):
        u = [0] * m
        for j, b in zip(free, choice):
            u[j] = b
        for i, j in enumerate(pivots):
            u[j] = (a[i][-1] - sum(a[i][k] * u[k] for k in free)) % prime
        if any(b > 1 for b in u):
            continue
        ds = [0] * len(caps)
        for b, (i, weight, _) in zip(u, bits):
            ds[i] += b * weight
        if all(v <= e for v, e in zip(ds, caps)) and syndrome(charges, ds, moduli) == target:
            solutions.add(tuple(ds))
    return solutions, m, s, 2 ** len(free)


def packed_check(charges, caps, modulus, target):
    bits = bit_columns(charges, caps, (modulus,))
    v = len(bits).bit_length()
    limit = (1 << v) - 1
    weights = [w[2][0] for w in bits] + [(1 << j) * modulus for j in range(v)]
    counts, answers = Counter(), set()
    for u in product(range(2), repeat=len(weights)):
        total = sum(b * w for b, w in zip(u, weights))
        counts[total] += 1
        if total == target + limit * modulus:
            ds = [0] * len(caps)
            for b, (i, weight, _) in zip(u, bits):
                ds[i] += b * weight
            answers.add(tuple(ds))
    return answers, v, max(counts.values())


def high_rank_presentation():
    # This example checks the class-box algorithm on a group presentation.
    rng = Random(173)
    mods = (3, 3, 3, 15, 15, 15, 105, 105, 105)
    s = len(mods)
    # These columns are upper triangular with diagonal one in the free
    # integral lift, so they generate the entire stated product group.
    columns = [tuple(3 * rng.randrange(d) % d if i < j else int(i == j)
                     for i, d in enumerate(mods))
               for j in range(s)]
    columns += [tuple(rng.randrange(d) for d in mods) for _ in range(3)]
    caps = [1] * s + [1, 2, 3]
    perm = rng.sample(range(len(caps)), len(caps))
    columns, caps = [columns[i] for i in perm], [caps[i] for i in perm]
    target = syndrome(columns, [rng.randrange(e+1) for e in caps], mods)
    found, m, rank, trials = pivot_search(columns, caps, mods, target, 3)
    intervals = [range(1 << e.bit_length()) for e in caps]
    brute = {b for b in product(*intervals) if all(v <= e for v, e in zip(b, caps))
             and syndrome(columns, b, mods) == target}
    assert found and found == brute
    print(f"synthetic rank test m={m} s={rank} assignments={trials} "
          f"full_bit_strings={2**m} solutions={len(found)}")


def fibonacci_rejection():
    lucas = 3
    for _ in range(5):
        lucas = lucas * lucas - 2
    p, q = 127, 186812208641
    assert lucas == p * q and (p % 256, q % 256) == (127, 1)
    prime = run(["gp", "-q", "-f"], input=f"print([isprime({p}),isprime({q})])\nquit\n",
                text=True, capture_output=True, check=True)
    assert prime.stdout.strip() == "[1, 1]"
    assert p**4 < 2**32
    remaining = [b for b in product(range(2), repeat=3) if 2*b[0] == b[1]+b[2]]
    assert remaining == [(0, 0, 0), (1, 1, 1)]
    print(f"Fibonacci n=128 Lucas64={lucas} fixed={p} exchanged={q} "
          f"denominator_upper={p**4} threshold={2**32} anti_fixed_allocations={remaining}")


def nonternary_profile():
    # GP computes class data from prime ideals. Its final direct Gram-ball
    # result is used separately to check the binary solver's answers.
    gp = r'''
read("experiments/exact_gram_ball.gp");
bar(z)=subst(lift(z),'x,root^-1);
coeff(z)=Vecrev(lift(z),32)~;
barideal(I)=idealhnf(F,conjmat*idealhnf(F,I));
cls(I)=lift(bnfisprincipal(F,I,0)[1]);
main()={
  F=bnfinit('x^32+1,1); root=Mod('x,'x^32+1);
  my(base=matrix(32,32,i,j,coeff(F.zk[j])[i]));
  conjmat=matrix(32,32,i,j,nfalgtobasis(F,bar(F.zk[j]))[i]);
  my(P=idealhnf(F,193,root-94),I=idealdiv(F,P,barideal(P)));
  my(h=3-root^8+root^12-root^20+root^24, fac=idealfactor(F,h),U=I);
  my(primes=vector(matsize(fac)[1],i,fac[i,1]),hnfs=vector(#primes,i,idealhnf(F,primes[i])));
  my(idx=List(),charges=List(),caps=List());
  for(i=1,#primes,
    my(B=barideal(hnfs[i]),mates=select(k->hnfs[k]==B,[1..#primes]),e=fac[i,2]);
    if(#mates!=1,error("conjugate factor missing"));
    if(i==mates[1],
      if(e%2,error("odd fixed valuation"));
      U=idealmul(F,U,idealpow(F,B,e/2)),
      if(i<mates[1],
        listput(idx,i);listput(charges,cls(idealdiv(F,hnfs[i],B)));
        listput(caps,e);U=idealmul(F,U,idealpow(F,B,e)))));
  print("DATA ",[F.cyc[1],Vec(charges),Vec(caps),(-cls(U))%F.cyc[1]]);
  my(B=base*I,words=ball(B~*B,3),hits=0,alloc=List());
  for(k=1,#words,
    my(v=nfbasistoalg(F,I*words[k]));
    if(v*bar(v)==h,hits++;
       my(bideal=idealdiv(F,v,I));
       listput(alloc,vector(#idx,j,idealval(F,bideal,primes[idx[j]])))));
  print("TRUTH ",[hits,Set(Vec(alloc))]);
};
iferr(main(),E,print(E);quit(1));quit;
'''
    proc = run(["gp", "-q", "-f", "-s", "256000000"], input=gp, text=True, cwd=ROOT,
               capture_output=True, timeout=60, check=True)
    results = {line.split(" ", 1)[0]: literal_eval(line.split(" ", 1)[1])
               for line in proc.stdout.splitlines() if line.startswith(("DATA ", "TRUTH "))}
    assert "TRUTH" in results, proc.stderr + proc.stdout
    modulus, columns, caps, target = results["DATA"]
    hits, allocations = results["TRUTH"]
    charges = [(g,) for g in columns]
    found, m, s, trials = pivot_search(charges, caps, (modulus,), (target,), modulus)
    enlarged, slack, concentration = packed_check(charges, caps, modulus, target)
    assert found == {tuple(b) for b in allocations}
    assert found == {b for b in enlarged if all(v <= e for v, e in zip(b, caps))}
    assert modulus == 17 and hits == 64 and len(found) == 1
    h = [0] * 32
    for i, c in [(0,3), (8,-1), (12,1), (20,-1), (24,1)]:
        h[i] = c
    for i, j in combinations(range(1, 32), 2):
        for a, b in product((-1, 1), repeat=2):
            terms = [(0, 1), (i, a), (j, b)]
            norm = [0] * 32
            for u, v in terms:
                for w, z in terms:
                    norm[(u-w) % 32] += (1 if u >= w else -1) * v*z
            assert norm != h
    print(f"physical fractional profile n=32 group=Z/{modulus} charges={columns} "
          f"exponents={caps} target={target} m={m} s={s} assignments={trials} "
          f"solutions={sorted(found)} physical_words={hits} no_integral_ternary=True")
    print(f"packed integer check slack_bits={slack} max_concentration={concentration} "
          f"enlarged_solutions={sorted(enlarged)}")


if __name__ == "__main__":
    nonternary_profile()
    high_rank_presentation()
    fibonacci_rejection()
