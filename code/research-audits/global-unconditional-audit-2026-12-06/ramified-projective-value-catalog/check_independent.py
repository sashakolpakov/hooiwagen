"""Independent pi-basis and full finite-projective oracle; no producer imports."""
from fractions import Fraction
from pathlib import Path
import copy
import hashlib
import json
import math
import os
import sys
import tempfile
import time

sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parent


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def atomic(path, data):
    path = Path(path)
    fd, name = tempfile.mkstemp(prefix=path.name+'.tmp.', dir=path.parent)
    with os.fdopen(fd, 'w') as f:
        json.dump(data, f, sort_keys=True, indent=2)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())
    os.link(name, path)
    os.unlink(name)


def number(x):
    q = Fraction(x)
    return q.numerator if q.denominator == 1 else q


class PiRing:
    def __init__(self, n):
        assert n in (4, 8)
        self.n = n
        self.relation = [2]+[(-1)**j*math.comb(n, j) for j in range(1, n)]
        self.zero = [0]*n
        self.one = [1]+[0]*(n-1)
        self.pi = [0, 1]+[0]*(n-2)

    def from_zeta(self, raw):
        assert len(raw) == self.n
        a = [number(x) for x in raw]
        return [(-1)**k*sum(a[j]*math.comb(j, k) for j in range(k, self.n))
                for k in range(self.n)]

    def add(self, a, b):
        return [x+y for x, y in zip(a, b)]

    def sub(self, a, b):
        return [x-y for x, y in zip(a, b)]

    def neg(self, a):
        return [-x for x in a]

    def mul(self, a, b):
        p = [0]*(2*self.n-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                p[i+j] += x*y
        for j in range(len(p)-1, self.n-1, -1):
            c = p[j]
            if c:
                for k, v in enumerate(self.relation):
                    p[j-self.n+k] -= c*v
        return p[:self.n]

    def times_pi(self, a):
        return [-a[-1]*self.relation[0]] + [a[j-1]-a[-1]*self.relation[j]
                                                       for j in range(1, self.n)]

    def divide_pi(self, a):
        assert self.residue(a) == 0
        tail = -a[0]//2 if type(a[0]) is int else -a[0]/2
        out = [a[j+1]+tail*self.relation[j+1] for j in range(self.n-1)]+[tail]
        assert self.times_pi(out) == a
        return out

    def residue(self, a):
        if all(type(c) is int for c in a):
            return a[0] % 2
        assert all(Fraction(c).denominator % 2 for c in a)
        return Fraction(a[0]).numerator % 2

    def valuation(self, a, cap=None):
        if not any(a):
            return cap
        v = 0
        while (cap is None or v < cap) and self.residue(a) == 0:
            a = self.divide_pi(a)
            v += 1
        return v

    def power(self, a, e):
        out = self.one[:]
        while e:
            if e & 1:
                out = self.mul(out, a)
            a = self.mul(a, a)
            e >>= 1
        return out

    def digits(self, digits):
        out, p = self.zero[:], self.one[:]
        for digit in digits:
            assert digit in (0, 1)
            if digit:
                out = self.add(out, p)
            p = self.times_pi(p)
        return out

    def evaluation(self, form, x, y):
        return self.add(self.mul(form[0], x), self.mul(form[1], y))


def normalized_forms(ring, forms):
    contents, normalized = [], []
    for a, b in forms:
        assert any(a) or any(b)
        c = 0
        while ring.residue(a) == 0 and ring.residue(b) == 0:
            a, b = ring.divide_pi(a), ring.divide_pi(b)
            c += 1
        contents.append(c)
        normalized.append((a, b))
    return contents, normalized


def complete_oracle(ring, forms, contents, catalog, queries):
    """Every P1 point, Gray-code evaluation, no projective-trie construction."""
    t, T = len(forms), len(forms)+1
    minima = [None]*len(queries)
    minimum_points = [None]*len(queries)
    points = valuations = comparisons = weighted_terms = dominance_checks = 0
    for chart, bits in ((0, T), (1, T-1)):
        current = [list(a if chart == 0 else b) for a, b in forms]
        increments = []
        for a, b in forms:
            value = list(b) if chart == 0 else ring.times_pi(a)
            row = []
            for _ in range(bits):
                row.append(value)
                value = ring.times_pi(value)
            increments.append(row)
        previous = 0
        for code in range(2**bits):
            gray = code ^ (code >> 1)
            if code:
                change = gray ^ previous
                j = change.bit_length()-1
                sign = 1 if gray & change else -1
                for i in range(t):
                    current[i] = [x+sign*y for x, y in zip(current[i], increments[i][j])]
            previous = gray
            vv = [contents[i]+ring.valuation(current[i], T) for i in range(t)]
            points += 1
            valuations += t
            dominated = False
            for leaf in catalog:
                dominance_checks += 1
                if all(x <= y for x, y in zip(leaf, vv)):
                    dominated = True
                    break
            assert dominated, (chart, gray, vv)
            for qi, weights in enumerate(queries):
                value = sum(x*y for x, y in zip(weights, vv))
                comparisons += 1
                weighted_terms += t
                if minima[qi] is None or value < minima[qi]:
                    minima[qi] = value
                    minimum_points[qi] = {'chart': chart, 'digit_code': gray}
    assert points == 3*2**t
    return {'points': points, 'truncated_valuations': valuations,
            'query_comparisons': comparisons, 'weighted_terms': weighted_terms,
            'catalog_domination_tests': dominance_checks, 'minima': minima,
            'minimum_points': minimum_points, 'precision': T}


def fixed_forms(ring, index):
    def full(b):
        out = []
        for code in range(2**b):
            r = ring.digits([(code >> j) & 1 for j in range(b)])
            out.append((ring.neg(r), ring.one))
        for code in range(2**(b-1)):
            r = ring.digits([0]+[(code >> j) & 1 for j in range(b-1)])
            out.append((ring.one, ring.neg(r)))
        return out
    if index < 6:
        assert ring.n == (4 if index < 3 else 8)
        return full(index % 3 + 1)
    if index == 6:
        assert ring.n == 8
        c = [2+2**1024, -1-2**1025, 2**1024]+[0]*5
        d = ring.add(ring.one, ring.times_pi(c))
        assert ring.sub(d, ring.times_pi(c)) == ring.one
        return [(ring.add(a, ring.times_pi(b)), ring.add(ring.mul(a, c), ring.mul(b, d)))
                for a, b in full(3)]
    if index == 7:
        assert ring.n == 8
        roots = [ring.zero, ring.pi, ring.one,
                 ring.add(ring.one, ring.power(ring.pi, 2))]
        forms = [(ring.neg(x), ring.one) for x in roots]
        forms += [(ring.one, ring.neg(ring.pi)),
                  (ring.one, ring.neg(ring.add(ring.pi, ring.power(ring.pi, 3))))]
        return [(ring.mul(ring.power(ring.pi, i % 3), a),
                 ring.mul(ring.power(ring.pi, i % 3), b)) for i, (a, b) in enumerate(forms)]
    if index == 8:
        assert ring.n == 8
        zeta = ring.sub(ring.one, ring.pi)
        i = ring.power(zeta, 4)
        return [(ring.one, ring.zero), (ring.zero, ring.one), (ring.one, ring.one),
                (ring.one, ring.neg(i)), (ring.one, ring.sub(ring.one, i)),
                (ring.add(ring.one, i), ring.one)]
    assert index == 9 and ring.n == 4
    return [(ring.neg(r), ring.one) for r in
            (ring.zero, ring.pi, ring.one, ring.add(ring.one, ring.power(ring.pi, 5)))]


def verify_case(envelope, expected, index, oracle=True):
    inp, result = envelope['input'], envelope['result']
    assert inp == expected
    digest = hashlib.sha256(json.dumps(inp, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    assert result['input_sha256'] == digest and result['id'] == inp['id']
    assert result['status'] == 'COMPLETE' and result['n'] == inp['n']
    ring = PiRing(inp['n'])
    forms = [(ring.from_zeta(r['a']), ring.from_zeta(r['b'])) for r in inp['forms']]
    assert all(type(x) is int for r in inp['forms'] for x in r['a']+r['b'])
    assert forms == fixed_forms(ring, index)
    t = len(forms)
    W = 2**128
    queries = [[1]*t, [W]*t, [W+j+1 for j in range(t)], [1 if j < 2 else W for j in range(t)]]
    assert inp['queries'] == queries
    contents, normalized = normalized_forms(ring, forms)
    classes = []
    coefficient_valuations = []
    assert len(result['rows']) == t
    for original, normal, content, given in zip(forms, normalized, contents, result['rows']):
        va, vb = [ring.valuation(z) for z in original]
        coefficient_valuations.append((va, vb))
        cls = ring.residue(normal[0]) if ring.residue(normal[1]) else 2
        classes.append(cls)
        assert given['content'] == content and given['coefficient_valuations'] == [va, vb]
        assert given['root_class'] == cls
        assert (ring.from_zeta(given['a']), ring.from_zeta(given['b'])) == normal
        assert ring.mul(ring.power(ring.pi, content), normal[0]) == original[0]
        assert ring.mul(ring.power(ring.pi, content), normal[1]) == original[1]
    roots = {}
    for record in result['roots']:
        i = record['row']
        assert 0 <= i < t and i not in roots
        finite = classes[i] != 2
        assert record['chart'] == ('finite' if finite else 'infinity')
        denominator = normalized[i][1 if finite else 0]
        numerator = ring.neg(normalized[i][0 if finite else 1])
        inverse = ring.from_zeta(record['inverse'])
        root = ring.from_zeta(record['root'])
        assert ring.from_zeta(record['denominator']) == denominator
        assert ring.residue(denominator) == 1 and ring.mul(denominator, inverse) == ring.one
        assert ring.mul(numerator, inverse) == root
        tail = root
        for digit in record['digits']:
            assert digit in (0, 1) and ring.residue(tail) == digit
            tail = ring.divide_pi(ring.sub(tail, [digit]+[0]*(ring.n-1)))
        assert tail == ring.from_zeta(record['final_tail'])
        assert record['digits'][0] == (classes[i] if finite else 0)
        pivots = record['inverse_pivots']
        assert len(pivots) == ring.n
        for k, p in enumerate(pivots):
            assert p['column'] == k and k <= p['row'] < ring.n and Fraction(p['pivot']) != 0
        roots[i] = record
    tree, catalog = result['tree'], result['catalog']
    assert 1 <= len(tree) <= 2*t-1 and 1 <= len(catalog) <= t
    assert all(node['id'] == i for i, node in enumerate(tree))
    groups = [[i for i, cls in enumerate(classes) if cls == k] for k in range(3)]
    assert tree[0]['groups'] == groups
    seen, leaf_sources = {0}, {}
    need = [0]*t
    branches = 0

    def leaf(node, cls, prefix, ci):
        assert ci not in leaf_sources and 0 <= ci < len(catalog)
        rec = catalog[ci]
        assert rec['source_node'] == node and rec['root_class'] == cls and rec['prefix'] == prefix
        leaf_sources[ci] = (cls, prefix)

    def visit(ni, cls, active, prefix):
        nonlocal branches
        assert ni not in seen and 0 < ni < len(tree)
        seen.add(ni)
        node = tree[ni]
        assert node['root_class'] == cls and node['active'] == active and node['prefix'] == prefix
        split = [[], []]
        for i in active:
            assert i in roots and roots[i]['digits'][:len(prefix)] == prefix
            assert len(roots[i]['digits']) > len(prefix)
            split[roots[i]['digits'][len(prefix)]].append(i)
            need[i] = max(need[i], len(prefix)+1)
        assert node['groups'] == split
        if not all(split):
            empty = 0 if not split[0] else 1
            assert node['kind'] == 'terminal' and node['empty_digit'] == empty
            leaf(ni, cls, prefix+[empty], node['catalog_index'])
        else:
            branches += 1
            assert node['kind'] == 'branch' and len(node['children']) == 2
            for digit, child in enumerate(node['children']):
                visit(child, cls, split[digit], prefix+[digit])

    if not all(groups):
        cls = next(i for i, group in enumerate(groups) if not group)
        assert tree[0]['kind'] == 'root_empty' and tree[0]['selected_class'] == cls
        leaf(0, cls, [cls if cls < 2 else 0], tree[0]['catalog_index'])
    else:
        branches += 1
        assert tree[0]['kind'] == 'root_split' and len(tree[0]['children']) == 3
        for cls, child in enumerate(tree[0]['children']):
            visit(child, cls, groups[cls], [cls if cls < 2 else 0])
    assert seen == set(range(len(tree))) and set(leaf_sources) == set(range(len(catalog)))
    assert set(roots) == {i for i, value in enumerate(need) if value}
    assert all(len(roots[i]['digits']) == need[i] for i in roots)
    assert branches <= t-1 and sum(need) <= t*(t+1)
    vals = []
    for ci, rec in enumerate(catalog):
        cls, prefix = leaf_sources[ci]
        assert len(prefix) <= t+1
        parameter = ring.digits(prefix)
        x, y = (ring.one, parameter) if cls != 2 else (parameter, ring.one)
        assert ring.from_zeta(rec['x']) == x and ring.from_zeta(rec['y']) == y
        assert ring.residue(x) or ring.residue(y)
        vv = [ring.valuation(ring.evaluation(form, x, y)) for form in forms]
        assert all(v is not None for v in vv) and rec['valuations'] == vv
        assert rec['primitive_valuations'] == [v-c for v, c in zip(vv, contents)]
        vals.append(vv)
    assert len(result['queries']) == 4
    minimums = []
    for weights, rec in zip(queries, result['queries']):
        minimum, ci = min((sum(w*v for w, v in zip(weights, row)), i) for i, row in enumerate(vals))
        base = sum(w*c for w, c in zip(weights, contents))
        assert rec == {'weights': weights, 'minimum': str(minimum), 'catalog_index': ci,
                       'weighted_content': str(base), 'primitive_excess': str(minimum-base),
                       'minimum_bits': minimum.bit_length()}
        minimums.append(minimum)
    assert minimums[0] == [1, 3, 7, 1, 3, 7, 7, 8, 2, 0][index]
    leaves, inverses = len(catalog), len(roots)
    pi_divisions = (sum(v for pair in coefficient_valuations for v in pair if v is not None)
                    + 2*sum(contents)+sum(need)+sum(sum(v) for v in vals))
    multiplications = pi_divisions + inverses*(ring.n+2) + sum(len(c['prefix']) for c in catalog)+2*t*leaves
    field_work = {'multiplications': multiplications, 'coefficient_products': multiplications*ring.n**2,
                  'pi_divisions': pi_divisions, 'inverse_pivots': inverses*ring.n,
                  'inverse_updates': inverses*ring.n*(ring.n-1)*(ring.n+1)}
    stats = {'digit_offers': sum(need), 'unit_inverses': inverses, 'branching_nodes': branches,
             'terminal_nodes': leaves, 'calibration_rows': t*leaves,
             'query_comparisons': 4*leaves, 'query_terms': 4*leaves*t,
             'tree_nodes': len(tree), 'catalog_size': leaves,
             'max_prefix_length': max(len(c['prefix']) for c in catalog), 'field': field_work}
    assert result['stats'] == stats
    input_bits = [max(1, abs(x).bit_length()) for r in inp['forms'] for x in r['a']+r['b']]
    weight_bits = [w.bit_length() for q in queries for w in q]
    assert result['input_coefficient_bits'] == sum(input_bits)
    assert result['max_input_coefficient_bits'] == max(input_bits)
    assert result['query_weight_bits'] == sum(weight_bits) and result['max_query_weight_bits'] == max(weight_bits)
    report = {'id': inp['id'], 'status': 'PASS', 'forms': t, 'catalog_size': leaves,
              'contents': contents, 'minima': [str(x) for x in minimums], 'stats': stats,
              'uncapped_witness_rows': t*leaves}
    if oracle:
        reference = complete_oracle(ring, normalized, contents, vals, queries)
        assert reference['minima'] == minimums
        reference['minima'] = [str(x) for x in reference['minima']]
        report['complete_oracle'] = reference
    return report


def check_inventory(folder, record):
    for name, item in record.items():
        p = folder/name
        assert p.is_file() and p.stat().st_size == item['bytes'] and sha(p) == item['sha256']


def main():
    started = time.perf_counter()
    folder = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT/'run'
    frozen = json.loads((ROOT/'freeze.json').read_text())
    assert frozen['status'] == 'SEALED'
    assert frozen['limits'] == {'producer_seconds': 30, 'checker_seconds': 60, 'outer_seconds': 95}
    for name, value in frozen['files'].items():
        assert sha(ROOT/name) == value, name
    panel = json.loads((ROOT/'panel.json').read_text())
    assert len(panel['cases']) == 10 and sum(len(x['forms']) for x in panel['cases']) == 70
    inventory_path = folder/'initial_inventory.json'
    check_inventory(folder, json.loads(inventory_path.read_text()))
    reports, records, missing = [], [], []
    for index, expected in enumerate(panel['cases']):
        p = folder/f'case_{index}.json'
        if not p.exists():
            missing.append(index)
            continue
        envelope = json.loads(p.read_text())
        report = verify_case(envelope, expected, index)
        report['case_index'] = index
        report['case_sha256'] = sha(p)
        reports.append(report)
        records.append((index, envelope))
    aggregate_path = folder/'results.json'
    aggregate = None
    if aggregate_path.exists():
        aggregate = json.loads(aggregate_path.read_text())
        assert aggregate['status'] == 'COMPLETE' and aggregate['panel_sha256'] == sha(ROOT/'panel.json')
        assert not missing and aggregate['cases'] == [x for _, x in records]
    process = json.loads((folder/'producer_process.json').read_text())
    assert process['script'] == 'worker.py' and process['cap_seconds'] == 30
    complete = (not missing and aggregate is not None and process['exit_code'] == 0
                and not process['timed_out'] and process['launch_or_wait_error'] is None)
    corruptions = []
    if records:
        index, original = records[0]
        changed = copy.deepcopy(original)
        changed['result']['queries'][0]['minimum'] = str(int(changed['result']['queries'][0]['minimum'])+1)
        variants = [('wrong_weighted_minimum', changed)]
        changed = copy.deepcopy(original)
        changed['result']['catalog'][0]['x'][0] += 1
        variants.append(('wrong_terminal_word', changed))
        changed = copy.deepcopy(original)
        changed['result']['tree'][0]['groups'][0].append(0)
        variants.append(('wrong_root_partition', changed))
        for label, envelope in variants:
            try:
                verify_case(envelope, panel['cases'][index], index, oracle=False)
            except (AssertionError, IndexError, KeyError, ValueError, ZeroDivisionError, StopIteration):
                corruptions.append({'name': label, 'rejected': True})
            else:
                raise AssertionError('accepted corruption '+label)
    totals = {key: sum(x['complete_oracle'][key] for x in reports)
              for key in ('points', 'truncated_valuations', 'query_comparisons', 'weighted_terms', 'catalog_domination_tests')}
    if complete:
        assert totals['points'] == 37728 and totals['truncated_valuations'] == 447312
        assert totals['query_comparisons'] == 150912 and totals['weighted_terms'] == 1789248
        assert len(corruptions) == 3
    output = {'status': 'PASS' if complete else 'PARTIAL',
              'freeze_sha256': sha(ROOT/'freeze.json'), 'panel_sha256': sha(ROOT/'panel.json'),
              'results_sha256': sha(aggregate_path) if aggregate is not None else None,
              'initial_inventory_sha256': sha(inventory_path),
              'cases': reports, 'missing_cases': missing, 'oracle_totals': totals,
              'corruptions': corruptions,
              'methods': ['independent pi-basis arithmetic', 'full finite P1 oracle by Gray-code evaluation',
                          'componentwise universal catalog domination', 'exact uncapped leaf valuations'],
              'auxiliary_producer_instrumentation': ['seconds', 'inverse Gaussian-elimination pivot values'],
              'seconds': time.perf_counter()-started}
    atomic(folder/'independent_results.json', output)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
