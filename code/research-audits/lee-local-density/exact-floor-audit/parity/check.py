"""Finite exact even-parity coset shell and rank-two tag pricing."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path
from time import monotonic
import json
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent
ROOT = HERE.parents[3]
N, P, W, C = 128, 257, 3, (40, 137)


def files():
    items = [HERE/'check.py', HERE/'PROTOCOL.md', PREVIOUS/'results.json', PREVIOUS/'manifest.json',
             PREVIOUS/'check.py', ROOT/'experiments/dense_odd_syndrome_cosets.py']
    return {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in items}


def syndrome(word):
    return tuple(sum(s*pow(w,i,P) for i,s in word) % P for w in (W,W**3))


def squared(word):
    return sum(s*s for i,s in word)


def add_merged(first, second):
    v = Counter(dict(first))
    v.update(dict(second))
    return tuple((i,s) for i,s in sorted(v.items()) if s)


def affine_rank(words):
    p = 65537
    original = dict(words[0])
    basis = {}
    witness = []
    for index, word in enumerate(words[1:],1):
        u = dict(word)
        v = [(u.get(i,0) - original.get(i,0)) % p for i in range(N)]
        for i in range(N):
            if not v[i]:
                continue
            if i in basis:
                factor = v[i]
                b = basis[i]
                for j in range(i,N):
                    v[j] = (v[j] - factor*b[j]) % p
            else:
                inverse = pow(v[i],-1,p)
                basis[i] = [z*inverse%p for z in v]
                witness.append(index)
                break
        if len(basis) == N:
            return len(basis), witness, index
    return len(basis), witness, len(words)-1


def audit():
    start = monotonic()
    assert all(P % k for k in range(2,isqrt(P)+1))
    assert pow(W,N,P) == P-1 and pow(W,2*N,P) == 1 and all(C)
    old = json.loads((PREVIOUS/'results.json').read_text())
    assert old['first_shell_complete'] and old['counts_by_squared_norm_0_to_3'] == [0,0,0,41]
    for dense in old['full_words_through_3'][3]:
        word = [(i,x) for i,x in enumerate(dense) if x]
        assert syndrome(word)==C and squared(word)==3 and sum(dense)%2==1
    units = [((i,s),) for i,s in product(range(N),(-1,1))]
    doubles = [((i,2*s),) for i,s in product(range(N),(-1,1))]
    pair_words = [((i,s),(j,t)) for i,j in combinations(range(N),2)
                  for s,t in product((-1,1),repeat=2)]
    pair_syn = [syndrome(v) for v in pair_words]
    pair_index = {a:i for i,a in enumerate(pair_syn)}
    assert len(pair_index) == 4*comb(N,2) == len(pair_words)
    lee_two = {(0,0), *(syndrome(u) for u in units), *(syndrome(u) for u in doubles), *pair_syn}
    assert len(lee_two) == 1+len(units)+len(doubles)+len(pair_words)
    shell = {v for v in doubles if syndrome(v)==C}
    counts = Counter(dict.fromkeys(('pair_lookups','empty_pair_lookups','raw_four_joins','overlaps',
                                    'wrong_energy','repeated_four_joins','new_four_joins'),0))
    counts['double_unit_checks'] = len(doubles)
    counts['double_unit_hits'] = len(shell)
    for i,a in enumerate(pair_syn):
        counts['pair_lookups'] += 1
        j = pair_index.get(((C[0]-a[0])%P,(C[1]-a[1])%P))
        if j is None:
            counts['empty_pair_lookups'] += 1
            continue
        p, q = pair_words[i], pair_words[j]
        counts['raw_four_joins'] += 1
        counts['overlaps'] += bool({z for z,s in p} & {z for z,s in q})
        word = add_merged(p,q)
        assert syndrome(word)==C and sum(s for z,s in word)%2==0
        if squared(word)!=4:
            counts['wrong_energy'] += 1
            continue
        if word in shell:
            counts['repeated_four_joins'] += 1
        else:
            counts['new_four_joins'] += 1
            shell.add(word)
    ordered = sorted(shell)
    binary = [dict(v) for v in ordered if all(s==1 for i,s in v)]
    patterns = Counter((v.get(0,0),v.get(1,0)) for v in binary)
    assert len(binary)==169 and len(patterns)==4
    rank,pivots,inspected = affine_rank(ordered)

    tag_matches = []
    zero_residual_hits = 0
    for y,b in enumerate(pair_syn):
        cx = (C[0]*b[0] % P,C[1]*b[1] % P)
        if cx == (0,0):
            zero_residual_hits += 1
        x = pair_index.get(cx)
        if x is not None:
            assert squared(pair_words[x]) == squared(pair_words[y]) == 2
            assert sum(s for i,s in pair_words[x]) % 2 == 0
            assert syndrome(pair_words[x]) == tuple(a*b%P for a,b in zip(C,syndrome(pair_words[y])))
            tag_matches.append([x,y])
    assert zero_residual_hits == 0
    return dict(source=dict(n=N,p=P,omega=W,c=C),metric='q(x)+3q(y)/2',tag_bound='11/2',
                old_words_through_three_checked=sum(old['counts_by_squared_norm_0_to_3']),
                even_words_through_three=0, squared_coset_minimum=4,full_coset_shell_count=len(ordered),
                binary_coset_shell_count=len(binary),binary_01_patterns={str(k):v for k,v in sorted(patterns.items())},
                coset_replay_work=counts, shell_sparse_signed_words=ordered,
                affine_rank_lower_bound=rank,affine_rank_prime=65537,
                rank_baseline_index=0,rank_pivot_witness_indices=pivots,rank_rows_inspected=inspected,
                lee_two_distinct_syndromes=len(lee_two),homogeneous_squared_floor=6,
                tag_q2_checked=len(pair_words),tag_q2_zero_residual_rejections=len(pair_words)-zero_residual_hits,
                tag_q2_pair_residual_rejections=len(pair_words)-len(tag_matches),tag_q2_pair_hits=len(tag_matches),
                tag_q3_count_excluded_algebraically=8*comb(N,3),tag_q3_explicit_lookups=0,
                single_tag_count=len(units),monomial_tag_shell_count=len(units)*len(ordered),
                tag_q2_xy_indices=tag_matches,
                pair_index_order='0-based lex (i,j), i<j, then signs (-1,-1),(-1,1),(1,-1),(1,1)',
                example_winning_pair=None if not tag_matches else dict(x=pair_words[tag_matches[0][0]],y=pair_words[tag_matches[0][1]]),
                graph_squared_minimum='5' if tag_matches else '11/2',
                full_graph_first_shell_count=len(tag_matches) if tag_matches else len(units)*len(ordered),
                seconds=monotonic()-start)


if __name__ == '__main__':
    if sys.argv[1:]==['freeze']:
        with (HERE/'manifest.json').open('x') as f:
            json.dump(files(),f,indent=2)
    elif sys.argv[1:]==['run']:
        assert files()==json.loads((HERE/'manifest.json').read_text())
        d=audit()
        with (HERE/'results.json').open('x') as f:
            json.dump(d,f,separators=(',',':'))
        print(json.dumps({k:v for k,v in d.items() if k not in
                          ('shell_sparse_signed_words','tag_q2_xy_indices','rank_pivot_witness_indices')},indent=2))
    else:
        sys.exit('Use freeze or run')
