"""Recover projective lines from rounded parent windows over F_81.

Run python3 experiments/frobenius_projective_window.py. The selector never
enumerates F_81. The independent final audit enumerates the projective line
and the physical grade shells. The two rounded windows were chosen in an
exploratory search. They are fixed for all grades and splits in this replay.
The --signed-pencil and --partial-rotation-spans options run the independent
two-window sources on the degree-16 input at p=1153.
"""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction
from itertools import product
from math import isqrt
import sys

N, P, ROOT = 16, 257, 136
ETA = 3  # t in F_3[t]/(t^4+t^2+2), with base-three coefficient encoding.
INFINITY = -1
ZERO = -2
BASIS = (1, 3, 9, 27)
WINDOWS = ((23, 14), (15, 9))


@cache
def digits(x):
    return tuple(x // t % 3 for t in BASIS)


def encode(coords):
    return sum((x % 3) * t for x, t in zip(coords, BASIS, strict=True))


@cache
def add(x, y):
    return encode(a + b for a, b in zip(digits(x), digits(y), strict=True))


@cache
def neg(x):
    return encode(-c for c in digits(x))


@cache
def mul(x, y):
    result = [0] * 7
    for i, a in enumerate(digits(x)):
        for j, b in enumerate(digits(y)):
            result[i + j] += a * b
    for i in range(6, 3, -1):
        result[i - 4] += result[i]
        result[i - 2] -= result[i]
    return encode(result[:4])


@cache
def power(x, e):
    if e == 0:
        return 1
    square_root_power = power(x, e // 2)
    square = mul(square_root_power, square_root_power)
    return mul(square, x) if e % 2 else square


def field_sum(terms):
    result = 0
    for t in terms:
        result = add(result, t)
    return result


def flat(xs):
    return tuple(c for x in xs for c in digits(x))


def projective(a, b):
    if b:
        return mul(a, power(b, 79))
    return INFINITY if a else ZERO


def rank_kernel(rows, width):
    pivots = {}
    for raw in rows:
        row = list(raw)
        for j in range(width):
            if not row[j]:
                continue
            if j not in pivots:
                pivots[j] = [v * row[j] % 3 for v in row]
                break
            c = row[j]
            row = [(a - c * b) % 3 for a, b in zip(row, pivots[j], strict=True)]
    kernel = []
    for free in range(width):
        if free in pivots:
            continue
        v = [0] * width
        v[free] = 1
        for j in sorted(pivots, reverse=True):
            v[j] = -sum(a*b for a, b in zip(pivots[j], v, strict=True)) % 3
        kernel.append(v)
    return len(pivots), kernel


@cache
def trace(x):
    t = field_sum(power(x, 3**j) for j in range(4))
    assert t < 3
    return t


@cache
def trace_coefficient(functional):
    # Solve trace(c t^i) = functional[i]. The augmented last coordinate is 1.
    rows = [[trace(mul(u, v)) for v in BASIS] + [(-b) % 3]
            for u, b in zip(BASIS, functional, strict=True)]
    rank, kernel = rank_kernel(rows, 5)
    assert rank == 4 and len(kernel) == 1 and kernel[0][-1] == 1
    return encode(kernel[0][:4])


@cache
def shell(length, energy):
    if length == 0:
        return [()] if energy == 0 else []
    return [(d,) + tail for d in range(-isqrt(energy), isqrt(energy) + 1)
            for tail in shell(length - 1, energy - d*d)]


def interleave(a, b):
    return tuple(v for ab in zip(a, b, strict=True) for v in ab)


def rotate(word):
    return (-word[-2], -word[-1]) + word[:-2]


def field_value(word):
    return field_sum(mul(c % 3, power(ETA, i)) for i, c in enumerate(word))


def prime_value(word):
    return sum(c * pow(ROOT, i, P) for i, c in enumerate(word)) % P


@cache
def half_keys(word, parity, windows):
    keys = []
    for modulus, scale in windows:
        w = [(2 * modulus * (scale * pow(ROOT, 2*i+parity, P) % P) + P) // (2*P)
             for i in range(len(word))]
        keys.append(sum(c*d for c, d in zip(word, w, strict=True)) % modulus)
    return tuple(keys)


def window_records(left, right, budget, work, windows=WINDOWS):
    lookup = defaultdict(list)
    for a in left:
        lookup[half_keys(a, 0, windows)].append(a)
    radius = budget // 2
    assert all(2*radius < modulus for modulus, _ in windows)
    window = []
    for b in right:
        two_keys = half_keys(b, 1, windows)
        for errors in product(range(-radius, radius+1), repeat=len(windows)):
            key = tuple((err-r) % m for err, r, (m, _) in
                        zip(errors, two_keys, windows, strict=True))
            work['rounded key probes'] += 1
            window.extend((a,b) for a in lookup.get(key, ()))
    work['catalogue records across splits'] += len(left) + len(right)
    work['rounded records'] += len(window)
    return window


def ordinary_features(a, b, degree):
    return flat(mul(power(a, degree-i), power(b, i)) for i in range(degree+1))


def gate_value(a, b, gate):
    return b if gate == INFINITY else add(a, mul(gate, b))


def skew_features(a, b, gate):
    value = gate_value(a, b, gate)
    return flat(mul(value, mul(power(x, 27), y)) for x in (a,b) for y in (a,b))


def trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def polynomial_divmod(a,b):
    a, b = trim(list(a)), trim(list(b))
    assert b
    quotient = [0]*max(0,len(a)-len(b)+1)
    while len(a) >= len(b):
        offset = len(a) - len(b)
        scale = mul(a[-1], power(b[-1], 79))
        quotient[offset] = scale
        for i, c in enumerate(b):
            a[offset+i] = add(a[offset+i], neg(mul(scale, c)))
        trim(a)
    return trim(quotient), a


def polynomial_gcd(a, b):
    """Monic gcd of little-endian coefficient lists in F_81[Z]."""
    a, b = trim(list(a)), trim(list(b))
    while b:
        a, b = b, polynomial_divmod(a,b)[1]
    return [mul(c, power(a[-1], 79)) for c in a]


def six_column_kernel(pairs):
    def feature(a, b):
        quadratic = (mul(a,a), mul(a,b), mul(b,b))
        return flat(mul(power(x,27), y) for x in (a,b) for y in quadratic)

    return rank_kernel((feature(a,b) for a,b in pairs), 24)


def unique_gate(pairs, work):
    """Recover a gate from a codimension-one six-column trace span."""
    rank, kernel = six_column_kernel(pairs)
    work['ungated six-column rank tests'] += 1
    if len(kernel) != 1:
        return rank, None
    row = kernel[0]
    coeff = [trace_coefficient(tuple(row[i:i+4])) for i in range(0,24,4)]
    first, second = coeff[:3], coeff[3:]
    work['ungated quadratic gcds'] += 1
    g = polynomial_gcd(first[::-1], second[::-1])
    if len(g) == 2:
        # g(Z)=Z+t, corresponding to gate a+t b.
        return rank, g[0]
    if first[0] == second[0] == 0:
        return rank, INFINITY
    return rank, None


def matrix_times(matrix, v):
    return tuple(field_sum(mul(c,x) for c,x in zip(row,v,strict=True)) for row in matrix)


def semilinear_roots(coeff, work):
    c0, c1, c2, c3 = coeff
    matrix = ((neg(c2), neg(c3)), (c0, c1))
    assert any(coeff)
    if mul(c0, c3) == mul(c1, c2):
        work['singular relations'] += 1
        row = next(row for row in matrix if any(row))
        col = next(col for col in zip(*matrix) if any(col))
        # ker M or sigma^{-1}(image M); sigma is the cubing map iterated 3 times.
        return {projective(neg(row[1]), row[0]), projective(*(power(x,3) for x in col))}
    roots = set()
    for gauge in (1, ETA):
        # Norm(gauge) represents both F_3^* classes. Solve sigma(v)=gauge*M v.
        work['eight by eight gauge solves'] += 1
        assert power(gauge, 40) in (1,2)
        columns = []
        for axis, b in product((0,1), BASIS):
            x = (b,0) if axis == 0 else (0,b)
            mx = matrix_times(matrix, x)
            columns.append(flat(add(power(t,27), neg(mul(gauge, u)))
                                for t,u in zip(x,mx,strict=True)))
        rank, basis = rank_kernel(zip(*columns), 8)
        assert rank >= 6
        for scalar in product(range(3), repeat=len(basis)):
            if not any(scalar):
                continue
            word = [sum(c*u[i] for c,u in zip(scalar,basis,strict=True)) % 3
                    for i in range(8)]
            roots.add(projective(encode(word[:4]), encode(word[4:])))
            work['nonzero gauge kernel vectors'] += 1
    assert len(roots) <= 4
    return roots


GATES = tuple(dict.fromkeys((INFINITY, 0, *(power(ETA,i) for i in range(16)))))


def acquire(pairs, work):
    # Planes missing at every individual gate have no effect. Every successful
    # gate gives a necessary set of lines, so their intersection remains safe.
    ranks = tuple(rank_kernel((ordinary_features(a,b,d) for a,b in pairs), 4*(d+1))[0]
                  for d in (1,3,5))
    work['ordinary control ranks'] += 3
    retained = None
    successful = []
    ungated_rank, acquired_gate = unique_gate(pairs, work)
    # Keep the small fixed gate menu as a separate control. On a successful
    # gcd query its gate is tested first, even if absent from the menu.
    trial_gates = GATES if acquired_gate is None else tuple(dict.fromkeys((acquired_gate, *GATES)))
    for gate in trial_gates:
        rank, relations = rank_kernel((skew_features(a,b,gate) for a,b in pairs), 16)
        work['four-column Frobenius rank tests'] += 1
        if not relations:
            continue
        lines = None
        for rel in relations:
            c = tuple(trace_coefficient(tuple(rel[i:i+4])) for i in range(0,16,4))
            lines_for_one = semilinear_roots(c,work)
            lines_for_one.add(INFINITY if gate == INFINITY else neg(gate))
            lines = lines_for_one if lines is None else lines & lines_for_one
        successful.append((gate, rank, tuple(sorted(lines))))
        retained = lines if retained is None else retained & lines
    return ranks, successful, retained, ungated_rank, acquired_gate


def read_physical(left, right, retained, work):
    # A separate native fiber lookup. It receives only the acquired lines and
    # the independent physical halves, never the matching rounded records.
    table = defaultdict(list)
    for a in left:
        value = sum(c*pow(ROOT,2*i,P) for i,c in enumerate(a)) % P
        field = field_value(a)
        table[('any',value)].append(a)
        table[(field,value)].append(a)
    hits = set()
    for b in right:
        rhs = -sum(c*pow(ROOT,2*i+1,P) for i,c in enumerate(b)) % P
        field = field_value(b)
        # Pair (0,0) belongs to every homogeneous zero set, even if it has
        # no nonzero projective roots. It must be kept on the empty line menu.
        if retained is None or (not field and INFINITY in retained):
            keys = {'any'}
        elif not field:
            keys = {0}
        else:
            keys = {mul(t,field) for t in retained if t != INFINITY}
        for k in keys:
            work['physical field and prime probes'] += 1
            for a in table.get((k,rhs), ()):
                x = interleave(a,b)
                assert prime_value(x) == 0
                hits.add(x)
                work['matching physical verifications'] += 1
    return hits


def all_line_audit(pairs, acquired_gate):
    # Deliberate finite reference scan. The actual gauge solver above only
    # solves two prime-field systems per invertible relation.
    result = None
    trial_gates = GATES if acquired_gate is None else tuple(dict.fromkeys((acquired_gate, *GATES)))
    for gate in trial_gates:
        _, relations = rank_kernel((skew_features(a,b,gate) for a,b in pairs), 16)
        if not relations:
            continue
        coeffs = [tuple(trace_coefficient(tuple(row[i:i+4])) for i in range(0,16,4))
                  for row in relations]
        valid = set()
        for slope in (INFINITY,*range(81)):
            a,b = (1,0) if slope == INFINITY else (slope,1)
            if not gate_value(a,b,gate):
                valid.add(slope)
                continue
            t = [mul(power(x,27),y) for x in (a,b) for y in (a,b)]
            if all(field_sum(mul(c,x) for c,x in zip(cf,t,strict=True)) == 0 for cf in coeffs):
                valid.add(slope)
        result = valid if result is None else result & valid
    return result


def poly_add(a,b):
    size = max(len(a),len(b))
    return trim([add(x,y) for x,y in zip(a+[0]*(size-len(a)),b+[0]*(size-len(b)),strict=True)])


def poly_mul(a,b):
    out = [0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] = add(out[i+j],mul(x,y))
    return trim(out)


def poly_mod_power(a,e,mod):
    base = polynomial_divmod(a,mod)[1]
    value = [1]
    while e:
        if e % 2:
            value = polynomial_divmod(poly_mul(value,base),mod)[1]
        base = polynomial_divmod(poly_mul(base,base),mod)[1]
        e //= 2
    return value


def field_roots(poly,work):
    """Separate degree-one factors by four trace-coordinate functionals."""
    assert poly
    if len(poly) == 1:
        return set()
    qroots = polynomial_gcd(poly,poly_add(poly_mod_power([0,1],81,poly),[0,2]))
    work['rational-part gcds'] += 1
    factors = [qroots] if len(qroots) > 1 else []
    for t in BASIS:
        splits = []
        for f in factors:
            if len(f) == 2:
                splits.append(f)
                continue
            tr = []
            term = [0,t]
            for _ in range(4):
                tr = poly_add(tr,term)
                term = poly_mod_power(term,3,f)
            for digit in range(3):
                work['trace-coordinate gcds'] += 1
                h = polynomial_gcd(f,poly_add(tr,[neg(digit)]))
                if len(h) > 1:
                    splits.append(h)
        factors = splits
    assert all(len(h) == 2 and h[1] == 1 for h in factors)
    return {neg(h[0]) for h in factors}


def substitute_twist(coeff,numerator,denominator,d):
    value = []
    for i,c in enumerate(coeff):
        term = [power(c,27)]
        for _ in range(i):
            term = poly_mul(term,numerator)
        for _ in range(d-i):
            term = poly_mul(term,denominator)
        value = poly_add(value,term)
    return value


def correspondence_value(row,slope):
    a,b = (1,0) if slope == INFINITY else (slope,1)
    quadratic = (mul(a,a),mul(a,b),mul(b,b))
    values = [mul(power(x,27),y) for x in (a,b) for y in quadratic]
    return field_sum(mul(c,z) for c,z in zip(row,values,strict=True))


def correspondence_lines(row,work):
    # sigma^2(t)=t^9 in F_81, more generally for sigma=Frob^(f/2+1).
    # At common roots both quadratics vanish. Away from them sigma(t)=N(t)/D(t).
    den, num = list(reversed(row[:3])), [neg(c) for c in reversed(row[3:])]
    gcd = polynomial_gcd(den,num)
    common = field_roots(gcd,work)
    den = polynomial_divmod(den,gcd)[0]
    num = polynomial_divmod(num,gcd)[0]
    candidates = common|{INFINITY}
    degree = None
    if den:
        d = max(len(den),len(num))-1
        den2 = substitute_twist(den,num,den,d)
        num2 = substitute_twist(num,num,den,d)
        eq = poly_add([0]*9+den2,[neg(c) for c in num2])
        assert eq and len(eq) <= 14
        degree = len(eq)-1
        candidates.update(field_roots(eq,work))
    return {s for s in candidates if not correspondence_value(row,s)},len(gcd)-1,degree


def rotation_controls(entries,energy,work):
    """Two input-only controls on the written physical records."""
    def swapped(s):
        if s == INFINITY:
            return 0
        if s == 0:
            return INFINITY
        return mul(ETA,power(s,79))

    lines = {el:available for el,_,available in entries}
    raw = {el:{interleave(a,b) for a,b in records} for el,records,_ in entries}
    transported = []
    entire_orbits = []
    for el,records in raw.items():
        opposite = lines[energy-el]
        moved = None if opposite is None else {swapped(s) for s in opposite}
        for x in records:
            s = projective(field_value(x[::2]),field_value(x[1::2]))
            work['transferred slope probes'] += 1
            if s == ZERO or ((lines[el] is None or s in lines[el]) and (moved is None or s in moved)):
                transported.append(x)
            y = x
            for k in range(1,2*N):
                y = (-y[-1],)+y[:-1]
                work['full physical rotation membership probes'] += 1
                if y not in raw[energy-el if k%2 else el]:
                    break
            else:
                entire_orbits.append(x)
    return set(transported),set(entire_orbits)


def ungated_replay():
    windows = ((15,3),(31,9))
    print('ungated correspondence windows',windows)
    work = Counter()
    history = []
    for energy in range(1,N+1):
        data = []
        for el in range(energy+1):
            er = energy-el
            left,right = shell(8,el),shell(8,er)
            window = window_records(left,right,energy,work,windows)
            if not window:
                data.append((el,er,window,[],set(),[]))
                continue
            pts = {(field_value(a),field_value(b)) for a,b in window}
            rank, relations = six_column_kernel(pts)
            work['ungated ranks'] += 1
            rows = []
            lines = None
            details = []
            for rel in relations:
                row = [trace_coefficient(tuple(rel[i:i+4])) for i in range(0,24,4)]
                roots,gcd_degree,elim_degree = correspondence_lines(row,work)
                details.append((gcd_degree,elim_degree))
                rows.append(row)
                lines = roots if lines is None else lines & roots
                work['priced correspondence rows'] += 1
            physical = [interleave(a,b) for a,b in window
                        if lines is None or projective(field_value(a),field_value(b)) in lines|{ZERO}]
            data.append((el,er,window,rows,lines,physical))
            print(f'  ({el},{er}) records={len(window)} rank={rank}/24 lines='
                  f'{None if lines is None else sorted(lines)} source={len(physical)}')
            if len(details)==1:
                ranks = [rank_kernel((ordinary_features(a,b,d) for a,b in pts),4*(d+1))[0]
                         for d in (1,3,5)]
                work['ordinary control ranks'] += 3
                print(f'    sole row={rows[0]} gcd/finite eliminant degrees={details[0]} '
                      f'ordinary ranks={ranks}')
        # All source tables have been selected before computing a prime match.
        source = sorted(x for *_, words in data for x in words)
        assert len(set(source))==len(source)
        moved,orbit = rotation_controls([(el,window,lines) for el,_,window,_,lines,_ in data],
                                         energy,work)
        work['physical ranks materialized'] += len(source)
        hits = set()
        for el,er,window,rows,lines,physical in data:
            found = read_physical(shell(8,el),shell(8,er),lines,work) if window else set()
            assert found <= set(physical)
            hits |= found
            history.append((el,er,window,rows,lines,found))
        if hits:
            raw = sum(len(record[2]) for record in data)
            assert hits <= moved and orbit == hits
            print(f'ungated first occupied energy={energy}, native={len(hits)}, '
                  f'source mass={Fraction(len(hits),len(source))} vs {Fraction(len(hits),raw)}')
            print(f'ungated input-only control sizes: transported slopes {len(moved)}, '
                  f'all physical rotations {len(orbit)}')
            break
    physical_checks = 0
    for el,er,window,rows,lines,hits in history:
        if rows:
            all_lines = {s for s in (INFINITY,*range(81))
                         if all(correspondence_value(row,s)==0 for row in rows)}
            assert lines==all_lines
        words = {interleave(a,b) for a,b in window}
        reference = set()
        for a,b in product(shell(8,el),shell(8,er)):
            physical_checks += 1
            x = interleave(a,b)
            if prime_value(x)==0:
                reference.add(x)
                y = x
                for _ in range(16):
                    assert y in words
                    y = rotate(y)
        assert reference==hits
    print('ungated selector charges',dict(sorted(work.items())))
    print(f'ungated independent audit {physical_checks} physical pairs plus all line sets')


def main():
    assert pow(ROOT,16,P) == P-1 and power(ETA,8) == 2 and power(ETA,40) == 2
    # 27 + 2 is odd, so ETA^29 has the same primitive order as ETA.
    assert rank_kernel((digits(power(ETA,29*i)) for i in range(4)),4)[0] == 4
    counts = Counter()
    history = []
    for energy in range(1,N+1):
        grade_data = []
        for el in range(energy+1):
            er = energy-el
            left,right = shell(8,el),shell(8,er)
            window = window_records(left,right,energy,counts)
            pts = {(field_value(a),field_value(b)) for a,b in window}
            if not pts:
                grade_data.append((el,er,window,pts,None,None,[]))
                print(f'grade ({el},{er}) records=0')
                continue
            ranks,gates,lines,ungated_rank,acquired_gate = acquire(pts,counts)
            source = [interleave(a,b) for a,b in window
                      if lines is None or projective(field_value(a),field_value(b)) in lines|{ZERO}]
            grade_data.append((el,er,window,pts,lines,acquired_gate,source))
            print(f'grade ({el},{er}) records={len(window)} field_pairs={len(pts)} '
                  f'ordinary_ranks={ranks} gate_hits={len(gates)} '
                  f'lines={None if lines is None else sorted(lines)} source={len(source)}')
            if ranks == (8,16,24) and gates:
                for gate,rank,roots in gates:
                    print(f'  ungated rank={ungated_rank}/24 gcd gate={acquired_gate}; '
                          f'separated gate={gate} rank={rank}/16 roots={roots}')
        # No native prime match is tested until the entire grade source has
        # been selected. A sorted table with inverse rank prepares one uniform
        # state across all disjoint splits, including the two pure-lane cases.
        source = sorted(x for *_, words in grade_data for x in words)
        inverse_rank = {x:i for i,x in enumerate(source)}
        assert all(inverse_rank[x] == i for i,x in enumerate(source))
        moved,orbit = rotation_controls([(el,window,lines) for el,_,window,_,lines,_,_ in grade_data],
                                         energy,counts)
        counts['physical ranks materialized across grades'] += len(source)
        successes = set()
        for el,er,window,pts,lines,acquired_gate,words in grade_data:
            hits = read_physical(shell(8,el),shell(8,er),lines,counts) if pts else set()
            assert hits <= set(words)
            successes.update(hits)
            history.append((el,er,window,pts,lines,hits,acquired_gate))
            if acquired_gate is not None:
                remaining = {projective(field_value(x[::2]),field_value(x[1::2]))
                             for x in hits if gate_value(field_value(x[::2]),field_value(x[1::2]),acquired_gate)}
                print(f'  grade ({el},{er}) occupied nongate slopes={sorted(remaining)}')
        if successes:
            assert successes <= moved and orbit == successes
            raw = sum(len(rec[2]) for rec in grade_data)
            print(f'prepared physical ranks={len(source)}, unfiltered rounded ranks={raw}; '
                  f'native mass={Fraction(len(successes),len(source))} vs {Fraction(len(successes),raw)}')
            print(f'first occupied energy={energy}, physical words={len(successes)}')
            print(f'gated input-only control sizes: transported slopes {len(moved)}, '
                  f'all physical rotations {len(orbit)}')
            break
    print('selector charges',dict(sorted(counts.items())))
    physical = 0
    for el,er,window,pts,lines,hits,acquired_gate in history:
        if pts:
            assert all_line_audit(pts,acquired_gate) == lines
        window_set = {interleave(a,b) for a,b in window}
        expected = set()
        for a,b in product(shell(8,el),shell(8,er)):
            physical += 1
            x = interleave(a,b)
            if prime_value(x) == 0:
                expected.add(x)
                y = x
                for _ in range(16):
                    assert y in window_set
                    y = rotate(y)
                assert y == x
        assert expected == hits
    print(f'independent audit {physical} full physical pairs, all native orbits of length 16 retained; '
          'all projective line sets agree with exhaustive 82-slope checks')
    ungated_replay()


def field_reduce(rows, columns):
    """Row echelon form over F_81 with determinant of the pivot minor."""
    pivots = {}
    det = 1
    for raw in rows:
        row = list(raw)
        for j in range(columns):
            c = row[j]
            if not c:
                continue
            if j in pivots:
                row = [add(x,neg(mul(c,v))) for x,v in zip(row,pivots[j],strict=True)]
                continue
            det = mul(det,c)
            if sum(i>j for i in pivots)%2:
                det = neg(det)
            inv = power(c,79)
            pivots[j] = [mul(inv,x) for x in row]
            break
        else:
            if any(row[columns:]):
                return pivots,0,False
    return pivots,det,True


def field_eval(coeff,z):
    value = 0
    for c in reversed(coeff):
        value = add(mul(value,z), c)
    return value


def interpolate(values):
    coeff = []
    basis = [1]
    for z,value in enumerate(values):
        c = mul(add(value,neg(field_eval(coeff,z))),power(field_eval(basis,z),79))
        coeff = poly_add(coeff,[mul(c,t) for t in basis])
        basis = poly_mul(basis,[neg(z),1])
    return coeff


def recover_atoms(moments,t,work):
    # Any true <=t-atom measure has its unique monic minimal annihilator
    # among these recurrences. A longer measure can alias the same moments.
    for d in range(t+1):
        rows = [moments[i:i+d]+[neg(moments[i+d])] for i in range(len(moments)-d)]
        pivots,_,valid = field_reduce(rows,d)
        work['recurrence solves'] += 1
        if not valid or len(pivots)!=d:
            continue
        poly = [0]*d
        for j in reversed(sorted(pivots)):
            row = pivots[j]
            poly[j] = add(row[-1],neg(field_sum(mul(row[i],poly[i]) for i in range(j+1,d))))
        roots = field_roots(poly+[1],work)
        if len(roots)!=d:
            return None
        return roots
    return None


def local_pencil(m1,m2,t,work):
    def blended(z):
        return [add(u,neg(mul(z,v))) for u,v in zip(m1,m2,strict=True)]
    def determinant(m):
        pivots,det,_ = field_reduce((m[i:i+t+1] for i in range(t+1)),t+1)
        return det if len(pivots)==t+1 else 0
    values = [determinant(blended(z)) for z in range(t+2)]
    detpol = interpolate(values)
    work['Hankel determinants'] += t+2
    assert all(field_eval(detpol,z)==v for z,v in enumerate(values))
    if detpol:
        gauges = sorted(field_roots(detpol,work))
    else:
        # Only these fixed mixtures are attempted for a wholly singular
        # pencil. This case carries no completeness claim for other gauges.
        work['identically singular pencils'] += 1
        gauges = [0,1,2]
    gauges += [INFINITY]
    recovered = {}
    for z in gauges:
        roots = recover_atoms(m2 if z==INFINITY else blended(z),t,work)
        if roots is not None:
            recovered[z] = roots
    return detpol,recovered


def signed_pencil():
    # Fixed input catalogue and t used for all trials, before any native match.
    # These fixtures and the budget were identified in an exploratory search.
    p,omega = 1153,194
    window_specs = ((3*N*N-1,N),(4*N*N-1,N))
    t = N//2
    order = 2*t
    work = Counter()
    ad = []
    print(f'signed slope pencil input n={N} p={p} omega={omega} windows={window_specs} t={t}')

    @cache
    def half(word,side,modulus,scale):
        exps = [pow(omega,2*i+side,p) for i in range(8)]
        rounded = sum(x*((2*modulus*(scale*r%p)+p)//(2*p)) for x,r in zip(word,exps,strict=True))
        return rounded%modulus,field_value(word)

    @cache
    def bins(e,side,modulus,scale):
        # Since eta has order 16, D=b^16 and C=a*b^15 are orbit-invariant.
        # C^j D^(order-j) separates as a^j b^(16*order-j).
        table = {}
        for word in shell(8,e):
            key,v = half(word,side,modulus,scale)
            values = table.setdefault(key,[0]*(order+1))
            for j in range(order+1):
                values[j] = add(values[j],power(v,16*order-j if side else j))
            work['child scalar marks'] += order+1
        return table

    def window_moments(el,er,spec):
        modulus,scale = spec
        lt,rt = bins(el,0,*spec),bins(er,1,*spec)
        radius = (el+er)//2
        result = [0]*(order+1)
        for r,row in rt.items():
            for err in range(-radius,radius+1):
                work['separate counter probes'] += 1
                other = lt.get((err-r)%modulus)
                if other is None:
                    continue
                result = [add(base,mul(a,b)) for base,a,b in zip(result,other,row,strict=True)]
                work['matched scalar products'] += order+1
        return result

    def moved(s):
        if s==INFINITY:
            return 0
        if not s:
            return INFINITY
        return mul(ETA,power(s,79))

    def primary_words(el,er,slopes):
        spec = window_specs[0]
        modulus,_ = spec
        left = defaultdict(list)
        for a in shell(8,el):
            r,x = half(a,0,*spec)
            left[r].append((a,x))
        words = []
        radius = (el+er)//2
        for b in shell(8,er):
            r,y = half(b,1,*spec)
            for err in range(-radius,radius+1):
                work['primary physical source probes'] += 1
                for a,x in left.get((err-r)%modulus,()):
                    work['primary physical slope comparisons'] += 1
                    if projective(x,y) in slopes:
                        words.append(interleave(a,b))
        return words

    for e in range(1,N+1):
        menus = {}
        for el in range(e+1):
            er = e-el
            m1,m2 = [window_moments(el,er,sp) for sp in window_specs]
            detpol,rec = local_pencil(m1,m2,t,work)
            slopes = {s for lines in rec.values() for s in lines}
            # Primitive infinity and the zero pair are outside the ordinary
            # affine moment chart. Pure splits are separately affordable.
            menus[el] = slopes|{INFINITY,ZERO}
            if el==0:
                menus[el].add(0)
            ad.append((el,er,m1,m2,detpol,rec))
        # A single recovered target line supplies its signed X rotation on
        # the opposite split. Take a union: this is a discovery source.
        sources = []
        for el in range(e+1):
            er = e-el
            keep = menus[el]|{moved(s) for s in menus[er] if s!=ZERO}
            sources.extend(primary_words(el,er,keep))
        sources.sort()
        assert len(set(sources))==len(sources)
        work['materialized physical ranks'] += len(sources)
        # Only now evaluate and flag the original prime at this grade.
        target = {x for x in sources if sum(c*pow(omega,i,p) for i,c in enumerate(x))%p==0}
        print(f'grade {e}: physical source={len(sources)} native={len(target)}')
        if target:
            print(f'preverification native mass {Fraction(len(target),len(sources))}')
            break

    # Reference traversal uses no moment oracle and is excluded from source
    # charges. It supplies actual individual supports, simultaneous membership
    # of native records, and every lower physical shell.
    audit_count = 0
    exact = set()
    raw_total = 0
    for el,er,m1,m2,detpol,rec in ad:
        hist = [defaultdict(int),defaultdict(int)]
        raw = [0,0]
        true = set()
        for a,b in product(shell(8,el),shell(8,er)):
            audit_count += 1
            x=interleave(a,b)
            native = sum(c*pow(omega,i,p) for i,c in enumerate(x))%p==0
            if native:
                exact.add(x)
                true.add(projective(field_value(a),field_value(b)))
            for i,sp in enumerate(window_specs):
                m,_ = sp
                ra,aa = half(a,0,*sp)
                rb,bb = half(b,1,*sp)
                r=(ra+rb)%m
                yes=2*min(r,m-r)<=el+er
                assert yes or not native
                if yes:
                    raw[i]+=1
                    if bb:
                        s=projective(aa,bb)
                        hist[i][s]=add(hist[i][s],power(bb,16*order))
        for observed,expected in zip(hist,(m1,m2),strict=True):
            vals=[field_sum(mul(v,power(z,j)) for z,v in observed.items()) for j in range(order+1)]
            assert vals==expected
        if el+er==e:
            raw_total+=raw[0]
        if el and er and true:
            for z,roots in rec.items():
                if z==INFINITY:
                    continue
                actual={s for s in hist[0].keys()|hist[1].keys()
                        if add(hist[0][s],neg(mul(z,hist[1][s])))}
                if len(actual)<=t:
                    assert actual==roots
                print(f'  ({el},{er}) raw={raw} individual active atoms='
                      f'{[sum(bool(v) for v in h.values()) for h in hist]} '
                      f'determinant degree={len(detpol)-1} gauge={z} '
                      f'combined active atoms={len(actual)} roots={sorted(roots)} '
                      f'native slopes hit={sorted(true & roots)}')
            assert 0 not in rec and INFINITY not in rec
    assert target==exact
    print(f'primary unfiltered first-grade ranks={raw_total}, original native mass='
          f'{Fraction(len(exact),raw_total)}; independent physical pairs={audit_count}')
    print('signed selector charges',dict(sorted(work.items())))


def affine_solutions(rows):
    """Solve rows applied to (s_0,s_1,s_2,s_3,1)."""
    _,kernel = rank_kernel(rows,5)
    point = next((v for v in kernel if v[-1]),None)
    if point is None:
        return None,[]
    point = [x*point[-1]%3 for x in point]
    directions = [[(x-v[-1]*point[i])%3 for i,x in enumerate(v[:-1])] for v in kernel]
    return encode(point[:-1]),[encode(v) for v in directions if any(v)]


def partial_rotation_spans():
    p,omega = 1153,194
    rules = ((255,4,(0,1)),(383,1,(1,2)))
    work = Counter()
    inspections = []
    history = {}

    def cyclic(b):
        out = []
        for _ in range(16):
            out.append(b)
            b = (-b[-1],)+b[:-1]
        return out

    @cache
    def counter_key(word,side,m,sc):
        return sum(c*((2*m*(sc*pow(omega,2*j+side,p)%p)+p)//(2*p))
                   for j,c in enumerate(word))%m

    @cache
    def left_table(el,m,sc):
        table = defaultdict(list)
        for a in shell(8,el):
            table[counter_key(a,0,m,sc)].append(a)
            work['left bin insertions'] += 1
        return table

    def passing_left(el,er,b,m,sc):
        radius = (el+er)//2
        right = counter_key(b,1,m,sc)
        lt = left_table(el,m,sc)
        for delta in range(-radius,radius+1):
            work['rounded scalar probes'] += 1
            yield from lt.get((delta-right)%m,())

    for e in range(1,N+1):
        source = set()
        for el in range(e+1):
            er = e-el
            denominators = shell(8,er)
            work['denominator records across splits'] += len(denominators)
            reps = sorted({min(cyclic(b)) for b in denominators if any(b)})
            for b0 in reps:
                if not field_value(b0):
                    work['nonunit denominator orbits skipped'] += 1
                    continue
                orbit = cyclic(b0)
                systems, separate, ranks, audits = [], [], [], []
                for m,sc,positions in rules:
                    rows = []
                    phases = [field_value(orbit[i]) for i in positions]
                    assert rank_kernel((digits(v) for v in phases),4)[0] == 2
                    for i,phase in zip(positions,phases,strict=True):
                        for a in passing_left(el,er,orbit[i],m,sc):
                            rows.append(flat((field_value(a),phase)))
                    work['separately attained local rows'] += len(rows)
                    rank,normals = rank_kernel(rows,8)
                    ranks.append(rank)
                    audits.append(normals)
                    equations = []
                    for psi in normals:
                        def pairing(a,b):
                            return sum(x*y for x,y in zip(psi,flat((a,b)),strict=True))%3
                        for beta in phases:
                            eq = [pairing(mul(beta,u),0) for u in BASIS] + [pairing(0,beta)]
                            equations.append(eq)
                    separate.append(affine_solutions(equations))
                    systems.extend(equations)
                    work['local slope equations'] += len(equations)
                work['denominator orbit paired tests'] += 1
                if ranks != [4,4] or not all(pt is not None and len(ds)==1 for pt,ds in separate):
                    continue
                work['separate three-finite-slope pairs'] += 1
                slope,dirs = affine_solutions(systems)
                if slope is None or dirs:
                    continue
                work['joint singleton finite slopes'] += 1
                first,second = [tuple(sorted(add(pt,mul(c,ds[0])) for c in range(3)))
                                for pt,ds in separate]
                assert set(first)&set(second)=={slope}
                inspections.append((el,er,b0,first,second,slope,audits))
                for b in orbit:
                    m,sc,_ = rules[0]
                    need = mul(slope,field_value(b))
                    for a in passing_left(el,er,b,m,sc):
                        work['physical slope checks'] += 1
                        if field_value(a)==need:
                            x = interleave(a,b)
                            source.add(x)
                            source.add((-x[-1],)+x[:-1])
        words = sorted(source)
        hits = {x for x in words if sum(c*pow(omega,i,p) for i,c in enumerate(x))%p==0}
        work['physical ranks tested'] += len(words)
        print(f'partial rotations grade={e} source={len(words)} native={len(hits)}')
        history[e] = hits
        if hits:
            print('partial rotation preverification mass',Fraction(len(hits),len(words)))
            break
    for el,er,b0,s1,s2,s,pair_normals in inspections:
        unrestricted = []
        for normals,expected in zip(pair_normals,(s1,s2),strict=True):
            high = set()
            for t in (INFINITY,*range(81)):
                line = [flat((u,0) if t==INFINITY else (mul(t,u),u)) for u in BASIS]
                restrict = [[sum(a*b for a,b in zip(v,psi,strict=True))%3 for v in line]
                            for psi in normals]
                if rank_kernel(restrict,4)[0]<=2:
                    high.add(t)
            assert high==set(expected)|{INFINITY}
            unrestricted.append(high)
        print(f'  grade ({el},{er}) denominator={b0} separate finite={s1},{s2} joint finite={s} '
              f'unrestricted intersection={sorted(unrestricted[0]&unrestricted[1])}')
    audit = 0
    total_found = 0
    for g,findings in history.items():
        ref = set()
        for el in range(g+1):
            for a,b in product(shell(8,el),shell(8,g-el)):
                audit += 1
                x = interleave(a,b)
                if sum(c*pow(omega,i,p) for i,c in enumerate(x))%p==0:
                    ref.add(x)
        assert findings <= ref
        total_found += len(findings)
        if ref:
            print(f'partial rotation audit grade={g} {len(findings)} of {len(ref)} native')
            assert findings==ref
    assert total_found
    print('partial rotation charges',dict(sorted(work.items())))
    print(f'partial rotation independent checks={audit}')


if __name__ == '__main__':
    if sys.argv[1:] == ['--signed-pencil']:
        signed_pencil()
    elif sys.argv[1:] == ['--partial-rotation-spans']:
        partial_rotation_spans()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit('expected --signed-pencil, --partial-rotation-spans, or no option')
