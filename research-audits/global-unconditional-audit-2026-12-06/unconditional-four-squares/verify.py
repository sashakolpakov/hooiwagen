"""Independent certificate checks. Does not import the construction backend."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
import sys
from pathlib import Path
from time import perf_counter

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

started = perf_counter()
HERE = Path(__file__).resolve().parent
OUT = HERE/'frozen_run'
freeze = json.loads((HERE/'freeze.json').read_text())
for name, digest in freeze['sha256'].items():
    assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
panel = json.loads((HERE/'panel.json').read_text())
integers = [json.loads(line) for line in (OUT/'integers.jsonl').read_text().splitlines()]
assert len(integers) == len(panel['integers']) == 223
for index, (record, fixture) in enumerate(zip(integers,panel['integers'])):
    assert record['index'] == index and record['input'] == fixture['value']
    assert record['label'] == fixture['label']
leaves = [json.loads(p.read_text()) for p in sorted((OUT/'leaves').glob('leaf_*.json'))]

def check_integer(record):
    value, coordinates = record['input'], record['squares']
    assert type(value) is int and value >= 0
    assert len(coordinates) == 4 and all(type(x) is int for x in coordinates)
    assert sum(x*x for x in coordinates) == value
    assert value.bit_length() == record['input_bits']

for record in integers+leaves:
    check_integer(record)

def multiply(a,b):
    result = [Fraction(0) for _ in range(8)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            result[(i+j)%8] += (1 if i+j < 8 else -1)*x*y
    return result

field_records = []
stdout = (OUT/'gp.stdout').read_text()
for line in stdout.splitlines():
    if not line.startswith('FIELD '):
        continue
    name,target,coordinates = json.loads(line[6:])
    target = list(map(Fraction,target))
    coordinates = [list(map(Fraction,v)) for v in coordinates]
    assert len(target) == 8 and len(coordinates) == 4
    assert all(len(v) == 8 for v in coordinates)
    total = [Fraction(0) for _ in range(8)]
    for v in coordinates:
        total = [a+b for a,b in zip(total,multiply(v,v))]
    assert total == target
    if name == 'large_rational':
        expected = [Fraction(2**128+51,2**64+13)]+[Fraction(0)]*7
    elif name == 'nonrational_quartic':
        expected = [Fraction(2**160),Fraction(1)]+[Fraction(0)]*5+[Fraction(-1)]
    else:
        raise AssertionError(name)
    assert target == expected
    field_records.append({'label':name,'exact_negacyclic_norm_identity':True,
                          'maximum_coordinate_numerator_bits':max(abs(x.numerator).bit_length() for v in coordinates for x in v),
                          'maximum_coordinate_denominator_bits':max(x.denominator.bit_length() for v in coordinates for x in v)})
assert {r['label'] for r in field_records} == {'large_rational','nonrational_quartic'}
assert 'all exact checks passed' in stdout and 'ADAPTER_ALL_CHECKS_PASSED' in stdout
assert not (OUT/'gp.stderr').read_text().strip()
summary = json.loads((OUT/'summary.json').read_text())
assert summary['status'] == 'PASS'

def aggregate(records):
    result = Counter()
    for record in records:
        for key,value in record['work'].items():
            if key in ('max_observed_integer_bits','random_modulus_bits'):
                result[key] = max(result[key],value)
            else:
                result[key] += value
    return dict(sorted(result.items()))

result = {'status':'PASS','independent_integer_identity_count':len(integers)+len(leaves),
          'panel_integer_count':len(integers),'tower_leaf_count':len(leaves),
          'maximum_integer_input_bits':max(r['input_bits'] for r in integers),
          'maximum_tower_leaf_input_bits':max(r['input_bits'] for r in leaves),
          'integer_work':aggregate(integers),'leaf_work':aggregate(leaves),
          'total_work':aggregate(integers+leaves),'field_certificates':field_records,
          'integer_arithmetic_seconds':sum(r['seconds'] for r in integers),
          'leaf_arithmetic_seconds':sum(r['seconds'] for r in leaves),
          'phase_timing':summary,'verification_seconds':perf_counter()-started,
          'verifier_imports_backend':False,
          'fixed_seed_is_test_source_only':True}
with (HERE/'verification.json').open('x') as handle:
    json.dump(result,handle,indent=2,sort_keys=True)
    handle.write('\n')
print(json.dumps({'verification':'PASS','integer_identities':len(integers)+len(leaves),
                  'field_identities':len(field_records)},sort_keys=True))
