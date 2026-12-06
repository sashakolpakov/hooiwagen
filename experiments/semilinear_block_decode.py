"""Exact repeated-root decoding with odd ideal checks. Python 3.8+ and PARI/GP."""

from fractions import Fraction
from itertools import product
from math import isqrt
from subprocess import run


def options(size, r):
    half = size // 2
    if r <= half:
        return ((0, 3), (1, 2)), r  # The new bit is a+b.
    return ((0,), (3,)), r-half     # The equal halves give one common bit.


def choose(records):
    best = min(v[0] for v in records)
    ties = sum(v[1] for v in records if v[0] == best)
    witness = next(v[2] for v in records if v[0] == best)
    return best, ties, witness


def decode_pairs(tables, r):
    """Each entry at 2*a+b contains an arbitrary pair cost and a multiplicity."""
    groups, new_r = options(2*len(tables), r)
    reduced, back = [], []
    for table in tables:
        chosen = [choose([(*table[k], k) for k in group]) for group in groups]
        reduced.append([v[:2] for v in chosen])
        back.append([v[2] for v in chosen])
    best, ties, bits = decode(reduced, new_r)
    pairs = [row[bit] for row, bit in zip(back, bits)]
    return best, ties, [k//2 for k in pairs]+[k%2 for k in pairs]


def decode(rows, r):
    e = len(rows)
    assert e and e & (e-1) == 0 and 0 <= r <= e
    if e == 1:
        best, ties, bit = choose([(*rows[0][k], k) for k in range(2-r)])
        return best, ties, [bit]
    tables = []
    for left, right in zip(rows[:e//2], rows[e//2:]):
        tables.append([(a+b, na*nb) for a, na in left for b, nb in right])
    return decode_pairs(tables, r)


def remainder(word, divisor):
    while word and word.bit_length() >= divisor.bit_length():
        word ^= divisor << (word.bit_length()-divisor.bit_length())
    return word


def binomial_power(r):
    p = 1
    for _ in range(r):
        p ^= p << 1
    return p


def bitword(bits):
    return sum(b << i for i, b in enumerate(bits))


def exhaust_binary():
    comparisons = 0
    for e in (2, 4, 8, 16):
        h = e//2
        tables = [[(((7*i+3*k+i*k)%9)-4, 1+(i+k)%3) for k in range(4)]
                  for i in range(h)]
        tables[0] = [(0, 1), (-2, 2), (3, 3), (0, 2)]
        costs = []
        for word in range(1 << e):
            total, ways = 0, 1
            for i, table in enumerate(tables):
                k = 2*((word >> i) & 1) + ((word >> (h+i)) & 1)
                score, count = table[k]
                total += score
                ways *= count
            costs.append((total, ways))
        for r in range(e+1):
            divisor = binomial_power(r)
            viable = [w for w in range(1 << e) if not remainder(w, divisor)]
            direct = choose([(*costs[w], w) for w in viable])
            cost, ways, bits = decode_pairs(tables, r)
            w = bitword(bits)
            assert len(viable) == 1 << (e-r) and (cost, ways) == direct[:2]
            assert remainder(w, divisor) == 0 and costs[w][0] == cost
            comparisons += 1
    print(f"Binary pair costs: {comparisons} exact value/count/witness comparisons, all r through e=16.")


def large_case():
    e, r = 4096, 2731
    planted = [int((i & r) == i) for i in range(e)]  # (1+X)^r via Lucas.
    target = planted.copy()
    target[937] ^= 1
    rows = [[(0 if bit == t else 1+(i != 937)*(1+i%7), 1) for bit in (0, 1)]
            for i, t in enumerate(target)]
    cost, ways, found = decode(rows, r)
    assert remainder(bitword(planted), binomial_power(r)) == 0
    # A nonzero word repeats an even-parity half, so its Hamming weight is >=4.
    assert r > e//2 and found == planted and (cost, ways) == (1, 1)
    print(f"Large binary case: e={e} r={r}, one flipped bit, unique optimum cost={cost}.")


# F_9 = F_3[Y]/(Y^2+Y+2). Digit a+3*b denotes a+b*Y.
ADD9 = [[(x%3+y%3)%3 + 3*((x//3+y//3)%3) for y in range(9)] for x in range(9)]
YPOW = [(1, 0), (0, 1), (1, 2), (2, 2)]
TARGET = (13, -21, 32, -9, 26, 17, -22, 38)
TDEN = 6


def leaves(k):
    # y=2^k x are physical coefficients, x integral. Leaf cost is
    # |y_i-target_i|^2 times (TDEN*denominator(2^k))^2.
    scale = Fraction(2)**k
    output = []
    for i, numerator in enumerate(TARGET):
        by_bit = [{}, {}]
        a, b = YPOW[i//2]
        coef = TDEN*scale.numerator
        target = scale.denominator*numerator
        for z in range(102):  # parity and both odd coefficient residues
            s = z + 102*((target-coef*z)//(102*coef))
            best, count, witness = choose([((coef*x-target)**2, 1, (x,))
                                           for x in (s, s+102)])
            key = (z*pow(3, i, 17) % 17, (a*z)%3+3*((b*z)%3))
            assert key not in by_bit[z%2]
            by_bit[z%2][key] = (best, count, witness)
        output.append(by_bit)
    return output


def join(left, right, group, close, modulus=17):
    # Each table prices a boundary-syndrome difference. Composition is
    # min-plus convolution because the odd state updates are translations.
    result = {}
    for pair in group:
        for (u, a), (lc, ln, lw) in left[pair//2].items():
            for (v, b), (rc, rn, rw) in right[pair%2].items():
                c = ADD9[a][b]
                if close and c:
                    continue
                key = ((u+v)%modulus, c)
                cost = lc+rc
                old = result.get(key)
                if old is None or cost < old[0]:
                    result[key] = (cost, ln*rn, lw+rw)
                elif cost == old[0]:
                    result[key] = (cost, old[1]+ln*rn, old[2])
    return result


def mixed_cvp(k, r):
    nodes = leaves(k)
    grade = r
    while len(nodes) > 1:
        h = len(nodes)//2
        groups, grade = options(2*h, grade)
        # The bit-reversed leaf order is 0,4,2,6 | 1,5,3,7. The F9
        # check closes independently in each four-coordinate block.
        close = 8//h == 4
        nodes = [[join(nodes[i], nodes[i+h], group, close) for group in groups]
                 for i in range(h)]
    raw = choose([nodes[0][bit][(0, 0)] for bit in range(2-grade)
                  if (0, 0) in nodes[0][bit]])
    order = (0, 4, 2, 6, 1, 5, 3, 7)
    x = [raw[2][order.index(i)] for i in range(8)]
    assert remainder(bitword([v%2 for v in x]), binomial_power(r)) == 0
    assert sum(v*pow(3,i,17) for i,v in enumerate(x))%17 == 0
    for side in (x[::2], x[1::2]):
        assert all(sum(v*w[j] for v,w in zip(side, YPOW))%3 == 0 for j in (0, 1))
    scale = Fraction(2)**k
    dist = Fraction(raw[0], (TDEN*scale.denominator)**2)
    physical = [scale*v for v in x]
    assert sum((y-Fraction(t, TDEN))**2 for y,t in zip(physical, TARGET)) == dist
    return dist, raw[1], physical


# Independent direct affine LDL enumeration on the original GP ideal HNF.
# Its target is read in the ordinary power basis and it uses no binary or
# odd boundary labels. The decoded distance supplies only a finite radius.
GP = r"""
check(ok,msg)=if(!ok,error(msg));
visit(k,slack)={
  if(!k,
    my(v=basis*reduced*word-target,cost=v~*metric*v);
    if(cost<best,best=cost;count=0);if(cost==best,count++);return());
  my(off=-center[k]+sum(j=k+1,#target,tri[k,j]*(word[j]-center[j])));
  my(den=denominator(off),num=numerator(off),rad=sqrtint(floor(slack*den^2/tri[k,k])));
  for(i=ceil((-rad-num)/den),floor((rad-num)/den),
    word[k]=i;visit(k-1,slack-tri[k,k]*(i+off)^2));
};
compare_basis(B,w,cap,ways)={
  basis=B;
  check(denominator(basis^-1*w)==1,"decoded point outside original ideal");
  my(diff=w-target);check(diff~*metric*diff==cap,"original target energy");
  my(gram=basis~*metric*basis);
  reduced=qflllgram(gram);tri=qfgaussred(reduced~*gram*reduced);
  check(abs(matdet(reduced))==1,"nonunimodular coordinate change");
  center=(basis*reduced)^-1*target;word=vector(#target)~;count=0;best=cap;
  visit(#target,cap);check(best==cap && count==ways,"direct optimum or tie count");
};
setup()={
  my(f='z^8+1);K=nfinit(f);zz=Mod('z,f);
  coeffs=matrix(8,8,i,j,polcoef(lift(K.zk[j]),i-1));
  my(A=idealhnf(K,17,zz-3),B=idealhnf(K,3,zz^4+zz^2+2));
  check(idealnorm(K,A)==17 && idealnorm(K,B)==3^4,"odd prime ideal norms");
  odd=idealmul(K,A,B);metric=matid(8);
};
physical(a,w,cap,ways)=compare_basis(coeffs*idealmul(K,odd,idealpow(K,1-zz,a)),w,cap,ways);
quartic(r,w,cap,ways)={
  my(z=Mod('z,'z^16+1),xi=z^4,g=(1-z)^r*(2-xi),alpha=3+xi+1/xi);
  metric=matrix(16,16,i,j,polcoef(lift(alpha*z^(j-1)),i-1));
  my(B=matrix(16,16,i,j,polcoef(lift(g*z^(j-1)),i-1)));
  check(abs(matdet(B))==2^r*17^4,"quartic extended lattice index");
  compare_basis(B,w,cap,ways);
};
twisted_setup(t,omega)={
  my(f='z^16+1);KT=nfinit(f);ZT=Mod('z,f);YT=ZT^4;WT=2+ZT;unshifted=t;
  CT=matrix(16,16,i,j,polcoef(lift(KT.zk[j]),i-1));
  PT=idealhnf(KT,97,ZT-omega);
  check(idealnorm(KT,PT)==97 && Mod(omega,97)^16==-1,"split-prime setup");
  my(twist=(3+YT+1/YT)/(WT*(2+1/ZT)));
  metric=matrix(16,16,i,j,polcoef(lift(twist*ZT^(j-1)),i-1));
};
twisted(r,affine,w,cap,ways)={
  my(g=WT*(1-ZT)^r*(2-YT),A=idealmul(KT,g,PT),B=CT*A);
  my(offset=if(affine,Vecrev(lift(g),16)~,vector(16)~));
  check(abs(matdet(B))==65537*17^4*2^r*97,"twisted lattice index");
  target=unshifted-offset;compare_basis(B,w-offset,cap,ways);
};
"""


def check_in_gp(lines):
    source = GP + "\niferr(" + ";".join(lines) + ",err,print(err);quit(1));\nquit;\n"
    proc = run(["gp", "-q", "-f"], input=source, text=True, capture_output=True)
    if proc.returncode or proc.stderr.strip():
        raise RuntimeError(proc.stdout+proc.stderr)


def mixed_cases():
    gp_lines = ["setup()", f"target={list(TARGET)}~/{TDEN}"]
    results = []
    for k in (-1, 1):
        values = []
        for r in range(9):  # Includes the endpoint pi^8 R = 2R.
            dist, ways, witness = mixed_cvp(k, r)
            vector = "[" + ",".join(map(str, witness)) + "]~"
            gp_lines.append(f"physical({8*k+r},{vector},{dist},{ways})")
            values.append(f"{dist}({ways})")
        results.append(f"k={k:+d}, a=8k+r, r=0..8: " + " ".join(values))
    check_in_gp(gp_lines)
    print("Mixed degree-8 ideals at 17 and 3: squared CVP distance (number of closest vectors).")
    print("\n".join(results))


def multiply(a, b):
    n = len(a)
    assert len(b) == n
    out = [0]*n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[(i+j)%n] += x*y*(1 if i+j < n else -1)
    return out


def quartic_slot(t):
    # All elements of J=(2-xi) are x=(2-xi)v. Modulo (1-xi)J
    # the class of x is sum(v) mod 2. The physical target is t/5.
    center = multiply((8, 4, 2, 1), t)  # 85 times the target for v.

    def value(v):
        x = multiply((2, -1, 0, 0), v)
        err = [5*a-b for a,b in zip(x,t)]
        alpha_err = multiply((3, 1, 0, -1), err)
        return sum(a*b for a,b in zip(err, alpha_err)), x

    v = [(a+42)//85 for a in center]
    first = value(v)[0]
    v[0] += 1
    cap = max(first, value(v)[0])  # One point of each parity.
    # At each embedding, alpha=3+xi+bar(xi) >= 1 and |2-xi| >= 1.
    radius = isqrt(17**2*cap)
    ranges = [range(-((radius-a)//85), (radius+a)//85+1) for a in center]
    buckets = [[], []]
    for v in product(*ranges):
        cost, x = value(v)
        if cost <= cap:
            buckets[sum(v)%2].append((cost, 1, x))
    return [choose(b) for b in buckets]


def quartic_cases():
    target = [((11*i*i+17*i+9)%31)-15 for i in range(16)]
    slots = [quartic_slot(target[i::4]) for i in range(4)]
    gp_lines = [f"target={target}~/5"]
    values = []
    for r in range(5):
        cost, ways, bits = decode([[v[:2] for v in row] for row in slots], r)
        word = [slots[i%4][bits[i%4]][2][i//4] for i in range(16)]
        dist = Fraction(cost,25)
        gp_lines.append(f"quartic({r},{word}~,{dist},{ways})")
        values.append(f"{dist}({ways})")
    check_in_gp(gp_lines)
    print("Quartic metric, n=16, e=4, r=0..4: " + " ".join(values))


def quartic_syndromes(t, den, slot, omega):
    """For all parity/syndrome pairs, price J-points for a quartic target t/den."""
    center = multiply((8, 4, 2, 1), t)  # 17*den times the target in v-coordinates.
    xi = pow(omega, 4, 97)
    weights = [pow(omega, slot, 97)*pow(xi, j, 97) for j in range(4)]
    cap = 32
    while True:
        # alpha*|2-xi|^2=(3+s)(5-2s)=11-s > 9 for s=xi+bar(xi), s^2=2.
        # Enumerate a complete box covering the ball of squared radius cap.
        rad = isqrt((17*den)**2*cap//9)
        ranges = [range(-((rad-c)//(17*den)), (rad+c)//(17*den)+1) for c in center]
        by_bit = [{}, {}]
        for v in product(*ranges):
            x = tuple(multiply((2, -1, 0, 0), v))
            err = [den*a-b for a,b in zip(x,t)]
            alpha_err = multiply((3, 1, 0, -1), err)
            cost = sum(a*b for a,b in zip(err,alpha_err))
            if cost > cap*den**2:
                continue
            table = by_bit[sum(v)%2]
            key = (sum(a*b for a,b in zip(weights,x))%97, 0)
            old = table.get(key)
            if old is None or cost < old[0]:
                table[key] = (cost, 1, (x,))
            elif cost == old[0]:
                table[key] = (cost, old[1]+1, old[2])
        # Each bin now has a witness; the search covered every possible cheaper tie.
        if all(len(table) == 97 for table in by_bit):
            return by_bit
        cap *= 2


def twisted_cases():
    # Original chart y=(2+z)x with metric (3+xi+bar(xi))/|2+z|^2.
    # The caller supplies this chart explicitly. No isometry-recognition oracle is run.
    n, e = 16, 4
    omega = next(a for a in range(2,97) if pow(a,n,97) == 96)
    w = [2,1] + [0]*14
    inverse = [(-1)**i * 2**(15-i) for i in range(n)]
    assert multiply(w, inverse) == [65537]+[0]*15
    original = [((17*i*i + 23*i + 11) % 67) - 33 for i in range(n)]
    den = 5*65537
    chart_target = multiply(inverse, original)
    leaves = [quartic_syndromes(chart_target[j::e], den, j, omega) for j in range(e)]
    gp_lines = [f"twisted_setup({original}~/5,{omega})"]
    rows, active = [], False
    for r in (1,3):
        grade, nodes = r, leaves
        while len(nodes) > 1:
            h = len(nodes)//2
            groups, grade = options(2*h, grade)
            nodes = [[join(nodes[i], nodes[i+h], group, False, 97) for group in groups]
                     for i in range(h)]
        candidates = nodes[0][:2-grade]
        relaxed = min(rec[0] for table in candidates for rec in table.values())
        for affine in (0,1):
            # A nonzero terminal syndrome translates the original lattice by w*pi^r*(2-xi).
            terminal = affine*pow(1-omega,r,97)*(2-pow(omega,e,97))%97
            assert bool(terminal) == bool(affine)
            cost, ways, blocks = choose([table[(terminal,0)] for table in candidates])
            bitrev = (0,2,1,3)
            x = [blocks[bitrev.index(i%e)][i//e] for i in range(n)]
            assert sum(a*pow(omega,i,97) for i,a in enumerate(x))%97 == terminal
            actual = multiply(w,x)
            dist = Fraction(cost,den**2)
            gp_lines.append(f"twisted({r},{affine},{actual}~,{dist},{ways})")
            rows.append(f"r={r}, syndrome={terminal}, distance={dist} ({ways})")
            active |= cost > relaxed
    assert active
    check_in_gp(gp_lines)
    print(f"Twisted quartic metric with H at 97 (omega={omega}): " + " | ".join(rows))


if __name__ == "__main__":
    exhaust_binary()
    mixed_cases()
    quartic_cases()
    twisted_cases()
    large_case()
