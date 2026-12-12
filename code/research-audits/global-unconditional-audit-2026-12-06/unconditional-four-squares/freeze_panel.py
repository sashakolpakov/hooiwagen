"""Create the fixed panel/GP adapter and seal source hashes, without running it."""
from datetime import datetime, timezone
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import shlex
import sys

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
ORIGINAL = HERE/'../../../experiments/dyadic_four_squares.gp'
assert not (HERE/'freeze.json').exists()
seed = 202612070413
fixtures = [{'label':f'exhaustive_{n}','value':n} for n in range(201)]
for bits in (64,128,256,512,1024):
    fixtures.extend([
        {'label':f'power_two_{bits}','value':2**(bits-1)},
        {'label':f'square_{bits}','value':(1+isqrt(2**(bits-1)))**2},
        {'label':f'composite_{bits}','value':(2**(bits//2)-1)*(2**(bits//2-1)+1)},
        {'label':f'fixed_sum_{bits}','value':2**(bits-1)+2**(bits-3)+12345}])
fixtures.extend([{'label':'power_three_40','value':3**40},
                 {'label':'power_three_646','value':3**646}])
assert len(fixtures) == 223
panel = {'seed':seed,'integers':fixtures,'wall_cap_seconds':30,
         'field_targets':['original 4+T1 and 1301-bit quaternion rotation',
                          '(2^128+51)/(2^64+13)', '2^160+T1 in degree 4 real subfield of Q(zeta_16)']}
with (HERE/'panel.json').open('x') as handle:
    json.dump(panel,handle,indent=2,sort_keys=True)
    handle.write('\n')

source = ORIGINAL.read_text()
begin = source.index('\\\\ An exhaustive integer four-square base case')
end = source.index('\\\\ Normalize a supplied four-square solution',begin)
command_start = shlex.quote(sys.executable)+' -B '+shlex.quote(str(HERE/'leaf_worker.py'))+' '
record_prefix = str(HERE/'frozen_run'/'leaves'/'leaf_')
# Shell quoting covers the invariant path before the generated numeric suffix.
# GP JSON string literals provide GP escaping; shell quoting is done separately.
replacement = '''\\\\ Isolated adapter: unconditional Section 4 randomized integer leaves.
four_leaf_counter = 0;
four_integer(m) = {
  four_leaf_counter++;
  extern(Str(COMMAND_START, m, " --seed ", SEED+four_leaf_counter,
             " --record ", RECORD_PREFIX, four_leaf_counter, ".json"))
};

'''.replace('COMMAND_START',json.dumps(command_start)).replace('SEED',str(seed)).replace('RECORD_PREFIX',json.dumps(shlex.quote(record_prefix)))
adapter = source[:begin]+replacement+source[end:]
adapter += '''
\\\\ Additional frozen high-height targets. Return exact coefficient certificates.
emit_field(label,delta,v) = {
  print("FIELD ", [label, vector(8,k,Str(polcoef(lift(delta),k-1))),
        vector(4,j,vector(8,k,Str(polcoef(lift(v[j]),k-1))))])
};
run_added() = {
  my(delta=(2^128+51)/(2^64+13), v, begin_calls=calls,
     begin_splits=splits, begin_steps=normal_steps, begin_leaves=four_leaf_counter);
  v=four_tower(delta,1);
  require(quart_norm(v)==delta,"large rational identity");
  emit_field("large_rational",delta,v);
  print("ADAPTER_RATIONAL_WORK ", [calls-begin_calls,splits-begin_splits,
        normal_steps-begin_steps,four_leaf_counter-begin_leaves]);
  delta=2^160+basis(4)[2];
  require(poldegree(minpoly(delta))==4,"high target has smaller degree");
  begin_calls=calls; begin_splits=splits;
  begin_steps=normal_steps; begin_leaves=four_leaf_counter;
  v=four_tower(delta,4);
  require(quart_norm(v)==delta,"high quartic norm identity");
  emit_field("nonrational_quartic",delta,v);
  print("ADAPTER_QUARTIC_WORK ", [calls-begin_calls,splits-begin_splits,
        normal_steps-begin_steps,four_leaf_counter-begin_leaves]);
  print("ADAPTER_ALL_CHECKS_PASSED")
};
run_added();
'''
with (HERE/'tower_adapter.gp').open('x') as handle:
    handle.write(adapter)
names = ['PROTOCOL.md','four_squares.py','leaf_worker.py','run_panel.py',
         'run_once.py','verify.py','freeze_panel.py','panel.json','tower_adapter.gp',
         '../../../experiments/dyadic_four_squares.gp']
freeze = {'frozen_utc':datetime.now(timezone.utc).isoformat(),
          'source':'https://www.pollack-math.net/finding4squares.pdf',
          'algorithm':'Section 4 amended trial; bit-length small-prime cutoff',
          'sha256':{name:sha256((HERE/name).read_bytes()).hexdigest() for name in names}}
with (HERE/'freeze.json').open('x') as handle:
    json.dump(freeze,handle,indent=2,sort_keys=True)
    handle.write('\n')
print(json.dumps({'frozen':True,'integer_count':len(fixtures),'source_count':len(names)}))
