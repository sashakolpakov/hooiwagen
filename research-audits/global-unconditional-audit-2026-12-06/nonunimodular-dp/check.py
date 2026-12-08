"""Independent exact controls; imports no repository solver."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, lcm
from pathlib import Path
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
CAP = 5
FIXTURES = [
    dict(name='odd_index_nonunimodular', numerator=[[6,-4],[8,3]],
         denominator=5, a=5, b=10, syndrome_row=[3,4],
         denominator_representatives=[[t,0] for t in range(5)],
         integer_quotient_representatives=[[7*t,0] for t in range(10)]),
    dict(name='even_index_half_centers',
         numerator=[[1,1,1,2],[1,-1,1,-2],[1,1,-1,-2],[1,-1,-1,2]],
         denominator=2, a=2, b=4, syndrome_row=[1,-1,-1,1],
         denominator_representatives=[[0,0,0,0],[1,0,0,0]],
         integer_quotient_representatives=[[t,0,0,0] for t in range(4)])]

def mv(B,z):
    return tuple(sum(x*y for x,y in zip(row,z)) for row in B)

def inverse(B):
    n = len(B)
    A = [list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(B)]
    for j in range(n):
        k = next(k for k in range(j,n) if A[k][j])
        A[j],A[k] = A[k],A[j]
        scale = A[j][j]
        A[j] = [x/scale for x in A[j]]
        for i in range(n):
            if i != j:
                scale = A[i][j]
                A[i] = [x-scale*y for x,y in zip(A[i],A[j])]
    return [row[n:] for row in A]

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def run(fixture):
    B = [[F(x,fixture['denominator']) for x in row] for row in fixture['numerator']]
    n = len(B)
    Binv = inverse(B)
    G = [[sum(B[k][i]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    assert all(x.denominator == 1 for row in G for x in row)
    assert all(G[i][j] == 0 for i in range(n) for j in range(n) if i != j)
    b, row = fixture['b'],fixture['syndrome_row']
    syndrome = lambda z: dot(row,z) % b
    belongs = lambda z: all(x.denominator == 1 for x in mv(Binv,z))
    modulus = lcm(*(x.denominator for line in Binv for x in line))
    residue_count,seen_syndromes = 0,set()
    for u in product(range(modulus),repeat=n):
        assert belongs(u) == (syndrome(u) == 0)
        seen_syndromes.add(syndrome(u))
        residue_count += 1
    assert seen_syndromes == set(range(b))
    classes = {tuple(x%1 for x in mv(B,z))
               for z in product(range(fixture['denominator']),repeat=n)}
    reps = [mv(B,z) for z in fixture['denominator_representatives']]
    assert {tuple(x%1 for x in y) for y in reps} == classes
    assert len(classes) == fixture['a']
    xreps = fixture['integer_quotient_representatives']
    assert [syndrome(z) for z in xreps] == list(range(b))
    direct,direct_theta = set(),[0]*(CAP+1)
    ranges = [range(-isqrt(int(CAP/G[j][j])),isqrt(int(CAP/G[j][j]))+1) for j in range(n)]
    for z in product(*ranges):
        energy = sum(G[j][j]*z[j]*z[j] for j in range(n))
        if energy <= CAP:
            direct.add(mv(B,z))
            direct_theta[int(energy)] += 1
    recovered,theta,cosets,prefix_checks = set(),[0]*(CAP+1),[],0
    coordinate_range = range(-isqrt(CAP)-2,isqrt(CAP)+3)
    for y in reps:
        shift = tuple((x+F(1,2)).numerator//(x+F(1,2)).denominator for x in y)
        center = tuple(x-z for x,z in zip(y,shift))
        D = lcm(*(x.denominator for x in center))
        c = tuple(int(D*x) for x in center)
        k0 = D*dot(center,center)
        assert k0.denominator == 1
        k0,gamma = int(k0),syndrome(shift)
        character = [(2*dot(center,s))%1 for s in xreps]
        order = len(set(character))
        assert order == D//gcd(D,2)
        fibers = {v:character.count(v) for v in set(character)}
        assert set(fibers.values()) == {gcd(D,2)*b//D}
        maximum,states,max_layer,zero_choices = D*CAP-k0,{(0,0):1},1,[]
        for j in range(n):
            zero_choices.append([u for u in coordinate_range if D*u*u+2*c[j]*u == 0])
            nxt = {}
            for (h,s),count in states.items():
                for u in coordinate_range:
                    inc = D*u*u+2*c[j]*u
                    assert inc >= 0
                    if h+inc <= maximum:
                        key = (h+inc,(s+row[j]*u)%b)
                        nxt[key] = nxt.get(key,0)+count
            by_cost = {}
            for h,s in nxt:
                assert character[s] == F(h,D)%1
                by_cost.setdefault(h,set()).add(s)
                prefix_checks += 1
            assert all(len(s) <= gcd(D,2)*b//D for s in by_cost.values())
            assert len(nxt) <= (maximum+1)*gcd(D,2)*b//D
            max_layer = max(max_layer,len(nxt))
            states = nxt
        coset_theta = [0]*(CAP+1)
        for (h,s),count in states.items():
            if s == gamma:
                energy = F(k0+h,D)
                assert energy.denominator == 1
                coset_theta[int(energy)] += count
        for u in product(coordinate_range,repeat=n):
            if syndrome(u) == gamma:
                x = tuple(v+w for v,w in zip(center,u))
                if dot(x,x) <= CAP:
                    assert belongs(x)
                    recovered.add(x)
        theta = [x+y for x,y in zip(theta,coset_theta)]
        cosets.append(dict(D=D,k0=k0,character_order=order,
                           fiber_size=gcd(D,2)*b//D,
                           smaller_b_over_D_insufficient=gcd(D,2)*b//D > b//D,
                           zero_cost_coordinate_choices=zero_choices,
                           maximum_layer_states=max_layer,theta=coset_theta))
    assert theta == direct_theta and recovered == direct
    assert len(recovered) == sum(theta)
    if fixture['name'] == 'even_index_half_centers':
        assert cosets[1]['fiber_size'] == 4
        assert all(x == [0,1] for x in cosets[1]['zero_cost_coordinate_choices'])
        assert cosets[1]['theta'][1] == 6
    return dict(name=fixture['name'],status='PASS',a=fixture['a'],b=b,
                intersection_residue_checks=residue_count,
                denominator_class_count=len(classes),prefix_character_checks=prefix_checks,
                theta=theta,complete_ball_vector_count=len(direct),cosets=cosets)

if __name__ == '__main__':
    output = HERE/'results.json'
    assert not output.exists()
    records = [run(fixture) for fixture in FIXTURES]
    result = dict(status='PASS',cap=CAP,fixtures=FIXTURES,cases=records,
                  sha256={name:sha256((HERE/name).read_bytes()).hexdigest()
                          for name in ['PROTOCOL.md','check.py']})
    output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':'PASS','theta':[r['theta'] for r in records],
                      'vectors':sum(r['complete_ball_vector_count'] for r in records)}))
