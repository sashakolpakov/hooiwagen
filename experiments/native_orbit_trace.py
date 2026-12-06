"""Check exact native shell histograms against the subgroup-trace/cyclotomic test."""
from collections import Counter
from math import comb, gcd, isqrt, lcm, prod
from itertools import combinations
from flint import fmpz_mat, fmpz_poly, nmod_poly, acb, arb, ctx


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def primitive(p):
    return next(t for t in range(2,p)
                if all(pow(t,d,p)!=1 for d in divisors(p-1)[:-1]))


def histograms(p, omega, length, energy):
    table=[[0]*p for _ in range(energy+1)]
    table[0][0]=1
    for j in range(length):
        w=pow(omega,j,p)
        new=[row[:] for row in table]
        for e in range(energy+1):
            for a in range(1,isqrt(energy-e)+1):
                row=new[e+a*a]
                for s,amount in enumerate(table[e]):
                    if amount:
                        row[(s+a*w)%p]+=amount
                        row[(s-a*w)%p]+=amount
        table=new
    return table


def half_counts(weights,p,e):
    out=Counter()
    def visit(i,b,s):
        if i==len(weights):
            out[e-b,s]+=1
            return
        for a in range(-isqrt(b),isqrt(b)+1):
            visit(i+1,b-a*a,(s+a*weights[i])%p)
    visit(0,e,0)
    return out


def zero_reference(weights,p,e):
    j=len(weights)//2
    left=half_counts(weights[:j],p,e)
    right=half_counts(weights[j:],p,e)
    return sum(v*right[e-cost,(-s)%p] for (cost,s),v in left.items())


def filter_polynomial(K):
    out=fmpz_poly([1])
    for d in K:
        out*=fmpz_poly.cyclotomic(d)
    return out


def terms(p,h,K):
    poly=filter_polynomial(K)
    shifts=Counter()
    for j in range(h):
        for i,a in enumerate(poly.coeffs()):
            shifts[(j*((p-1)//h)+i)%(p-1)]+=int(a)
    return {u:a for u,a in shifts.items() if a}


def trace_test(hist,p,sigma,h,K):
    ops=terms(p,h,K)
    output=[0]*p
    for u,c in ops.items():
        scalar=pow(sigma,u,p)
        for i,v in enumerate(hist):
            output[(scalar*i)%p]+=c*v
    fixed=len(set(output[1:]))==1
    scale=sum(ops.values())
    assert scale and sum(output)==scale*sum(hist)
    if not fixed:
        return False,None,ops,output
    rational_value=output[0]-output[1]
    numerator=scale*sum(hist)+(p-1)*rational_value
    assert numerator%(scale*p)==0
    count=numerator//(scale*p)
    assert count==hist[0]
    return True,count,ops,output


def spectrum(hist,p,sigma,h):
    order=p-1
    cyc=fmpz_poly([hist[pow(sigma,j,p)] for j in range(order)])
    return [d for d in divisors(order//h) if d>1 and
            cyc%fmpz_poly.cyclotomic(d)]


def find():
    for n in (4,8,16):
        for p in range(2*n+1,450,2*n):
            if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
            sigma=primitive(p); w=pow(sigma,(p-1)//(2*n),p)
            for ell in (n,n//2,n-1):
                for e,hist in enumerate(histograms(p,w,ell,8)):
                    if not e:continue
                    period=next(d for d in divisors(p-1) if
                                all(hist[(pow(sigma,d,p)*i)%p]==hist[i] for i in range(1,p)))
                    for h in (1,2,3,4):
                        if (p-1)%h:continue
                        K=spectrum(hist,p,sigma,h)
                        op=terms(p,h,K)
                        if period>len(op) and period>=3 and 1<=len(K)<=3 and hist[0]:
                            print('strict',n,p,sigma,w,ell,e,h,K,'period',period,'calls',len(op),'count',hist[0])
                            break
                    else:continue
                    break


def character_value(p,omega,length,energy,unit):
    """Price one primitive character directly from site factors, without p bins."""
    poly=[acb(1)]+[acb(0) for _ in range(energy)]
    scalar=unit
    for _ in range(length):
        out=poly.copy()
        for a in range(1,isqrt(energy)+1):
            root=(acb(2*((scalar*a)%p))/p).exp_pi_i()
            pair=root+root.conjugate()
            for j in range(a*a,energy+1):
                out[j]+=poly[j-a*a]*pair
        poly=out
        scalar=scalar*omega%p
    return poly[energy]


def interval_test(native_n,p,omega,length,energy,sigma,h,K,augmentation):
    ops=terms(p,h,K)
    bound=augmentation*sum(abs(c) for c in ops.values())
    # The subgroup trace puts this primitive value in a field of degree ≤D.
    period=(p-1)//lcm(h,2*native_n if length==native_n else 2)
    D=lcm(*(d for d in divisors(period) if d not in K))
    bits=max(64,32+(D-1)*(2*bound+1).bit_length())
    for _ in range(3):
        ctx.prec=bits
        ball=sum((c*character_value(p,omega,length,energy,pow(sigma,i,p))
                  for i,c in ops.items()),acb(0))
        integer=ball.unique_fmpz()
        if integer is None:
            if ball.real.rad()<arb(1)/8 and ball.imag.rad()<arb(1)/8:
                return False,None,bits
        else:
            a=int(integer)
            # A nonzero difference has integer norm and conjugates ≤bound+|a|.
            if (abs(ball-a)*max(1,bound+abs(a))**(D-1)).upper()<1:
                return True,a,bits
        bits*=2
    raise AssertionError("undecided ball")


def check(n,p,length,e,h,K,expected,expected_min):
    sigma=primitive(p); omega=pow(sigma,(p-1)//(2*n),p)
    H=histograms(p,omega,length,e)
    weights=[pow(omega,j,p) for j in range(length)]
    for b,hist in enumerate(H):
        assert hist[0]==zero_reference(weights,p,b)
    assert next((j for j in range(1,e+1) if H[j][0]),None)==expected_min
    hist=H[e]; period=next(d for d in divisors(p-1) if
                            all(hist[pow(sigma,d,p)*i%p]==hist[i] for i in range(p)))
    passed,c0,ops,out=trace_test(hist,p,sigma,h,K)
    assert passed and c0==expected and len(ops)<p
    aug=sum(hist)
    # Independent augmentation using the same site DP at the trivial character.
    assert int(character_value(p,omega,length,e,0).unique_fmpz())==aug
    good,val,bits=interval_test(n,p,omega,length,e,sigma,h,K,aug)
    assert good and val==out[0]-out[1]
    badK=K[:-1]
    exact_bad=trace_test(hist,p,sigma,h,badK)[0]
    acb_bad=interval_test(n,p,omega,length,e,sigma,h,badK,aug)[0]
    assert not exact_bad and not acb_bad
    print(f"n={n} p={p} omega={omega} generator={sigma} length={length} "
          f"e={e} first={expected_min} subgroup={h} K={K} raw_period={period} "
          f"conjugates={len(ops)} aug={aug} fixed={val} zero_count={c0} "
          f"bits={bits} rejected={badK}")


def blind_prefix_search():
    # Root/subgroup/filter selection from the native weights and cap, no histogram.
    # Symmetry under negating digits gives a priori period 8.
    n,p,sigma,omega,length,e=8,17,3,3,4,5
    period=(p-1)//2
    ctx.prec=160
    aug=int(character_value(p,omega,length,e,0).unique_fmpz())
    candidates=[]
    orders=[d for d in divisors(period) if d>1]
    for k in range(len(orders)+1):
        for chosen in combinations(orders,k):
            ops=terms(p,1,chosen)
            candidates.append((len(ops),chosen,ops))
    values={}
    for _,K,ops in sorted(candidates,key=lambda item:item[:2]):
        for j in ops:
            if j not in values:
                values[j]=character_value(p,omega,length,e,pow(sigma,j,p))
        ball=sum((c*values[j] for j,c in ops.items()),acb(0))
        a=ball.unique_fmpz()
        if a is None:
            assert ball.real.rad()<arb(1)/8 and ball.imag.rad()<arb(1)/8
            continue
        a=int(a)
        degree=lcm(*(d for d in divisors(period) if d not in K))
        bound=aug*sum(abs(c) for c in ops.values())
        assert (abs(ball-a)*max(1,bound+abs(a))**(degree-1)).upper()<1
        scale=sum(ops.values())
        assert (scale*aug+(p-1)*a)//(scale*p)==4
        assert K==(4,8) and len(values)<period
        print(f"blind prefix selected K={K} cached_conjugates={len(values)} "
              f"raw_period={period} bits={ctx.prec} recovered=4")
        return
    raise AssertionError("no certified filter")


def recover_trace_relation(conjugates, augmentations, known_counts, p, norm_guard=None):
    """Propose LLL relations at one embedding and certify their integral norms."""
    degree = len(augmentations)
    assert len(known_counts) == degree - 1
    assert len(conjugates) == (p - 1 if norm_guard is None else 1)
    # The atoms are real by signed-digit symmetry. The first columns retain
    # the coefficients, and the last charges the rounded numerical relation.
    rows = []
    for i, value in enumerate(conjugates[0]):
        scaled = (value.real * 2**64 + arb(1) / 2).floor().unique_fmpz()
        assert scaled is not None
        rows.append([int(i == j) for j in range(degree)] + [int(scaled)])

    for row in fmpz_mat(rows).lll().tolist():
        coefficients = [int(k) for k in row[:degree]]
        if not coefficients[-1]:
            continue
        divisor = gcd(*coefficients) * (1 if coefficients[-1] > 0 else -1)
        coefficients = [k // divisor for k in coefficients]
        values = [sum((k * a for k, a in zip(coefficients, atoms)), acb(0))
                  for atoms in conjugates]
        if norm_guard is None:
            norm_bound = abs(prod(values, start=acb(1))).upper()
        else:
            field_degree, bounds = norm_guard
            height = max(1, sum(abs(k) * b for k, b in zip(coefficients, bounds)))
            norm_bound = (abs(values[0]) * height**(field_degree - 1)).upper()
        if norm_bound >= 1:
            continue
        # The norm is an integer, so this primitive-character relation is zero.
        # Its residue polynomial is a multiple of 1 + X + ... + X^(p-1).
        augmentation = sum(k * a for k, a in zip(coefficients, augmentations))
        common_count, remainder = divmod(augmentation, p)
        assert remainder == 0
        known_part = sum(k * a for k, a in zip(coefficients, known_counts))
        count, remainder = divmod(common_count - known_part, coefficients[-1])
        assert remainder == 0 and count >= 0
        return coefficients, count
    return None


def difference_relation_fixture():
    """Recover the prefix price using three differences of its conjugates."""
    p, sigma, omega, length, energy = 17, 3, 3, 4, 5
    ctx.prec = 640
    cache = {}

    def value(e, multiplier):
        key = (e, multiplier % p)
        if key not in cache:
            cache[key] = character_value(p, omega, length, e, key[1])
        return cache[key]

    def augmentation(e):
        a = character_value(p, omega, length, e, 0).unique_fmpz()
        assert a is not None
        return int(a)

    weights = [pow(omega, j, p) for j in range(length)]
    conjugates = []
    for shift in range(p - 1):
        multiplier = pow(sigma, shift, p)
        target = value(energy, multiplier)
        middle = [target - value(energy, multiplier * pow(sigma, j, p))
                  for j in (2, 4, 6)]
        conjugates.append([acb(1), *middle, target])

    # Galois shifts preserve the zero coefficient and the augmentation.
    result = recover_trace_relation(
        conjugates, [1, 0, 0, 0, augmentation(energy)], [1, 0, 0, 0], p)
    assert result is not None
    relation, count = result

    # Independent negative norm control and dense verification after recovery.
    target_norm = prod((a[-1] for a in conjugates), start=acb(1)).unique_fmpz()
    assert target_norm is not None and target_norm != 0
    table = histograms(p, omega, length, energy)
    assert count == table[energy][0] == zero_reference(weights, p, energy)
    assert target_norm == 1585081 and count == 4
    print(f"LLL p={p} energy={energy} relation={relation} zero_count={count} "
          f"certified_conjugates={len(conjugates)} nonzero_control_bits={int(target_norm).bit_length()}")


def binomial_moments(p, omega, length, energy, degree):
    """Sum syndrome powers modulo p by digit, energy, and moment degree."""
    rows = [[0] * (degree + 1) for _ in range(energy + 1)]
    rows[0][0] = 1
    for site in range(length):
        updated = [[0] * (degree + 1) for _ in range(energy + 1)]
        for spent, row in enumerate(rows):
            limit = isqrt(energy - spent)
            for digit in range(-limit, limit + 1):
                offset = digit * pow(omega, site, p) % p
                powers = [pow(offset, j, p) for j in range(degree + 1)]
                out = updated[spent + digit * digit]
                for j in range(degree + 1):
                    addition = sum(comb(j, k) * powers[j - k] * row[k]
                                   for k in range(j + 1))
                    out[j] = (out[j] + addition) % p
        rows = updated
    return rows


def blind_reference_scale():
    p, sigma, omega, n, energy = 73, 5, 10, 4, 9
    h = 2 * n
    period = (p - 1) // h
    ctx.prec = 640
    characters = {}

    def value(e, unit):
        if e == 0:
            return acb(1)
        # The full shell is invariant under the h signed coordinate rotations.
        key = (e, pow(unit, h, p))
        if key not in characters:
            characters[key] = character_value(p, omega, n, e, unit)
        return characters[key]

    # Pay the full orbit trace at each lower positive energy. The target's
    # histogram and its trace are both unavailable during reference selection.
    aug = [int(value(e, 0).unique_fmpz()) for e in range(energy + 1)]
    counts = [1]
    for e in range(1, energy):
        trace = sum((value(e, pow(sigma, j, p)) for j in range(period)), acb(0))
        rational = trace.unique_fmpz()
        assert rational is not None  # the full trace is a rational integer
        count, remainder = divmod(aug[e] + h * int(rational), p)
        assert remainder == 0 and count >= 0
        counts.append(count)

    # Singles F_i first, then all F_j-F_i in lexicographic (i,j) order.
    library = [(j, None) for j in range(energy)]
    library += [(j, i) for i, j in combinations(range(energy), 2)]
    degrees = [h, 2 * h, 3 * h]
    assert all(j % (p - 1) for j in degrees)
    moments = binomial_moments(p, omega, n, energy, degrees[-1])
    target = [moments[energy][j] for j in degrees]
    stats = Counter()

    for j, i in library:
        stats["references"] += 1
        reference = [(moments[j][k] - (moments[i][k] if i is not None else 0)) % p
                     for k in degrees]
        if not all(reference[:2]) or not all(target[:2]):
            continue
        ratios = [f * pow(b, -1, p) % p for f, b in zip(target[:2], reference[:2])]
        key = ratios[1] * pow(ratios[0], -1, p) % p
        weight = ratios[0] * pow(key, -1, p) % p
        stats["ratio proposals"] += 1
        if weight * pow(key, 3, p) * reference[2] % p != target[2]:
            continue
        roots = (nmod_poly([0, 1], p) ** h - key).roots()
        if len(roots) != h:
            continue
        # Every lift differs by a signed coordinate rotation.
        scale = min(int(a) for a, _ in roots)
        assert pow(scale, h, p) == key
        stats["LLL trials"] += 1

        def atoms(unit):
            b = value(j, unit * scale % p)
            if i is not None:
                b -= value(i, unit * scale % p)
            return [acb(1), b, value(energy, unit)]

        b_aug = aug[j] - (aug[i] if i is not None else 0)
        b_count = counts[j] - (counts[i] if i is not None else 0)
        b_height = aug[j] + (aug[i] if i is not None else 0)
        proposal = recover_trace_relation(
            [atoms(1)], [1, b_aug, aug[energy]], [1, b_count], p,
            norm_guard=(period, [1, b_height, aug[energy]]))
        if proposal is None:
            continue
        coefficients, count = proposal
        assert (coefficients[1] + weight * coefficients[2]) % p == 0
        used = sum(e == energy and unit_key != 0 for e, unit_key in characters)

        # Verification only after selection and recovery: check the exact
        # full conjugate norm, every lower-shell count, and the target count.
        values = [sum((k * a for k, a in zip(coefficients, atoms(unit))), acb(0))
                  for unit in range(1, p)]
        assert abs(prod(values, start=acb(1))).upper() < 1
        table = histograms(p, omega, n, energy)
        assert counts == [row[0] for row in table[:energy]]
        weights = [pow(omega, site, p) for site in range(n)]
        assert count == table[energy][0] == zero_reference(weights, p, energy)
        assert not any(counts[1:]) and count > 0
        assert spectrum(table[energy], p, sigma, 1) == [3, 9]
        label = f"F{j}" if i is None else f"F{j}-F{i}"
        print(f"blind library p={p} e={energy} size={len(library)} tested={stats['references']} "
              f"ratio_proposals={stats['ratio proposals']} LLL_trials={stats['LLL trials']} "
              f"selected={label} key={key} weight={weight} scalar={scale} "
              f"relation={coefficients} zero_count={count} lower_traces={energy-1}x{period} "
              f"target_primitive_evaluations_before_replay={used}")
        return
    raise AssertionError("no member of the declared library priced the target")


if __name__=='__main__':
    import sys
    if '--search' in sys.argv:
        find()
    else:
        check(8,17,4,5,1,[4,8],4,3)
        check(8,17,4,5,4,[4],4,3)
        check(4,17,4,5,1,[2],8,5)
        check(8,97,8,4,1,[2,3,6],16,4)
        check(16,97,16,3,1,[3],64,3)
        blind_prefix_search()
        difference_relation_fixture()
        blind_reference_scale()
        print('PASS')
