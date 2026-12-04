"""Lexicographic search with capped lists of distinct additive labels.

Standard-library Python 3.10+. A label is a tuple of residues in the given
cyclic factors. Equal partial energy and score must permit the same suffix.
"""
from collections import defaultdict
from dataclasses import dataclass
from math import comb, isqrt, prod
from typing import Callable, Collection


Label = tuple[int, ...]
Word = tuple[int, ...]
Target = Callable[[Label], bool] | Collection[Label]


@dataclass(frozen=True)
class Record:
    label: Label
    word: Word


@dataclass
class KeyTable:
    records: list[Record]
    peak_layer: int
    transitions: int


@dataclass
class SearchResult:
    witness: Record | None
    caps: tuple[int, ...]
    peak_layer: int
    transitions: int


def first_distinct(columns, moduli, energy, cap, *, score_weights=None,
                   score=0, pins=None, exact=True):
    """Return the first cap distinct terminal labels and their earliest words.

    Each row of columns holds the additive label of one physical coordinate.
    The original word has exact squared energy, or positive energy up to the
    bound when exact=False. pins maps coordinate indices to integer values.
    score_weights=None gives a zero score. All dimensions are kept explicit.
    """
    n = len(columns)
    moduli = tuple(moduli)
    pins = dict(pins or {})
    if not moduli or any(m < 1 for m in moduli):
        raise ValueError("Expected positive cyclic moduli")
    if any(len(c) != len(moduli) for c in columns):
        raise ValueError("Inconsistent label dimensions")
    if energy < 1 or cap < 1 or any(i < 0 or i >= n for i in pins):
        raise ValueError("Invalid energy, cap, or pinned coordinate")
    weights = (0,)*n if score_weights is None else tuple(score_weights)
    if len(weights) != n:
        raise ValueError("Expected one score weight per coordinate")

    zero = (0,)*len(moduli)
    layer = [(0, 0, zero, ())]
    peak = 1
    transitions = 0
    for i, (column, weight) in enumerate(zip(columns, weights)):
        # Parent records are in lexicographic prefix order. Extending each in
        # increasing digit order preserves that order globally in the new layer.
        next_layer = []
        labels = defaultdict(set)
        contributions = {}
        for used, old_score, old_label, prefix in layer:
            limit = isqrt(energy-used)
            if i in pins:
                x = pins[i]
                digits = (x,) if abs(x) <= limit else ()
            else:
                digits = range(-limit, limit+1)
            for x in digits:
                transitions += 1
                e = used+x*x
                new_score = old_score+weight*x
                state_labels = labels[e, new_score]
                if len(state_labels) == cap:
                    continue
                if x not in contributions:
                    contributions[x] = tuple(x*a % m for a, m in zip(column, moduli))
                key = tuple((a+b) % m for a, b, m
                            in zip(old_label, contributions[x], moduli))
                if key in state_labels:
                    continue
                state_labels.add(key)
                next_layer.append((e, new_score, key, prefix+(x,)))
        layer = next_layer
        peak = max(peak,len(layer))
    seen = set()
    answer = []
    for used, final_score, key, word in layer:
        if final_score != score or not used or (exact and used != energy):
            continue
        if key not in seen:
            seen.add(key)
            answer.append(Record(key,word))
            if len(answer) == cap:
                break
    return KeyTable(answer,peak,transitions)


def first_matching(columns, moduli, energy, target: Target, **slice_options):
    """Find the lexicographically first target witness, or certify there is none."""
    is_target = target if callable(target) else target.__contains__
    group_size = prod(moduli)
    cap, peak, transitions = 1, 0, 0
    caps = []
    while True:
        table = first_distinct(columns,moduli,energy,cap,**slice_options)
        peak = max(peak,table.peak_layer)
        transitions += table.transitions
        caps.append(cap)
        match = next((rec for rec in table.records if is_target(rec.label)),None)
        if match or len(table.records) < cap or cap == group_size:
            return SearchResult(match,tuple(caps),peak,transitions)
        cap = min(group_size,2*cap)


def magnitude_order_control(n,energy):
    """All words in ordinary lex order through the physical ball."""
    def visit(prefix,remaining):
        if len(prefix) == n:
            yield prefix
        else:
            limit = isqrt(remaining)
            for x in range(-limit,limit+1):
                yield from visit(prefix+(x,),remaining-x*x)
    yield from visit((),energy)


def replay_small():
    n,p,w,B = 8,337,191,6
    powers = [pow(w,i,p) for i in range(n)]
    weights = tuple(range(n))
    words = [x for x in magnitude_order_control(n,B)
             if x[0] == 1 and sum(v*v for v in x) == B]
    for factors,columns in (
        ((p,),[(v,) for v in powers]),
        ((p,8),[(v,2*i+1) for i,v in enumerate(powers)])
    ):
        for score in (3,4,17):
            opts = dict(pins={0:1},score_weights=weights,score=score)
            refs = {}
            for x in words:
                if sum(a*b for a,b in zip(x,weights)) != score:
                    continue
                key = tuple(sum(x[j]*columns[j][i] for j in range(n)) % m
                            for i,m in enumerate(factors))
                refs.setdefault(key,x)
            ordered = [Record(k,v) for k,v in refs.items()]
            for cap in (1,3,8,32):
                t = first_distinct(columns,factors,B,cap,**opts)
                assert t.records == ordered[:cap]
            targets = {(0,)} if len(factors)==1 else {(0,a) for a in range(8)}
            got = first_matching(columns,factors,B,targets,**opts)
            true = next((r for r in ordered if r.label in targets),None)
            assert got.witness == true
            h = ordered.index(true) if true else len(ordered)
            print("n8",factors,"score",score,"preceding labels",h,
                  "answer",got.witness,"caps",got.caps)


def replay_large_modulus():
    n,root,B = 32,3,10
    p = (3**n+1)//2
    q,kappa,width = p//2,7,7
    powers = [pow(root,i,p) for i in range(n)]
    assert pow(root,n,p) == p-1
    raw = [q*((kappa*v+p//2)%p-p//2) for v in powers]
    row = [(2*z+p)//(2*p) for z in raw]
    columns = [(v,) for v in row]
    in_band = lambda key: min(key[0],q-key[0]) <= width
    got = first_matching(columns,(q,),B,in_band)
    # Every word preceding (-3,1,0,...) has x_0=-3. The other energy
    # is exactly one, so direct enumeration of this entire prefix is cheap.
    prefix = []
    for j in range(1,n):
        for sign in (-1,1):
            x = [-3]+[0]*(n-1)
            x[j] = sign
            prefix.append(tuple(x))
    exact_prefix = sorted(prefix)
    feasible = [x for x in exact_prefix if in_band((sum(a*b for a,b in zip(x,row))%q,))]
    witness = (-3,1)+(0,)*(n-2)
    assert feasible == [witness]
    assert got.witness == Record((sum(a*b for a,b in zip(row,witness))%q,),witness)
    assert sum(a*b for a,b in zip(witness,powers)) % p == 0
    for i in range(28):
        assert row[i] == (7*3**i-1)//2
    # Every ten-unit 0/1 choice among these digits has a different label:
    # its base-three encoding is unique and all the label sums are below q.
    assert sum(row[:28]) < q
    width_lower_bound = comb(28,10)
    h = len({(sum(a*b for a,b in zip(row,x))%q) for x in exact_prefix[:-1]})
    assert h == 61 and got.caps[-1] == 64
    print("n32 50-bit prime",p,"modulus",q,"first band label",got.witness.label,
          "H",h,"largest cap",got.caps[-1],"peak retained",got.peak_layer,
          "transitions",got.transitions,"full layer distinct >=",width_lower_bound)
    # Exhaust the unit shell for a negative query at the same auxiliary modulus.
    all_unit_keys = {v%q for a in row for v in (-a,a)}
    target = {(q//5+i,) for i in range(-width,width+1)}
    assert all((v,) not in target for v in all_unit_keys)
    no = first_matching(columns,(q,),1,target)
    assert no.witness is None
    print("large-modulus NO",len(all_unit_keys),"outside keys; caps",no.caps)


if __name__ == "__main__":
    replay_small()
    replay_large_modulus()
