"""Single frozen run, with saved per-case outcomes before independent checking."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time
import traceback

if hasattr(sys,'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
ROOT=Path(__file__).resolve().parent


def bits(value):
    if isinstance(value,dict):
        return max([0]+[bits(x) for x in value.values()])
    if isinstance(value,list):
        return max([0]+[bits(x) for x in value])
    if isinstance(value,int):
        return abs(value).bit_length()
    if isinstance(value,str) and re.fullmatch(r'-?\d+(?:/\d+)?',value):
        q=Fraction(value)
        return max(abs(q.numerator).bit_length(),q.denominator.bit_length())
    return 0


def main():
    start=time.monotonic()
    frozen=json.loads((ROOT/'freeze.json').read_text())
    for name,digest in frozen['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
    raw=(ROOT/'panel.json').read_bytes()
    panel=json.loads(raw)
    import solver
    setup_start=time.monotonic()
    prepared=solver.prepare(panel)
    report=dict(panel_sha256=hashlib.sha256(raw).hexdigest(),prepared=prepared[3],
                import_and_binding_seconds=setup_start-start,
                cases=[],actual_profile_acquisition=False,
                maximum_input_rational_bits=bits(panel))
    with (ROOT/'case_records.jsonl').open('x') as records:
        for case in panel['cases']:
            started=time.monotonic()
            try:
                result=solver.solve_case(panel,case,prepared)
            except Exception as error:
                result=dict(id=case['id'],status='error',error=repr(error),
                            traceback=traceback.format_exc(),seconds=time.monotonic()-started)
            report['cases'].append(result)
            records.write(json.dumps(result)+'\n'); records.flush()
    report['maximum_output_rational_bits']=bits(report)
    report['worker_before_check_seconds']=time.monotonic()-start
    with (ROOT/'results.json').open('x') as out:
        json.dump(report,out,indent=2); out.write('\n')
    check_start=time.monotonic()
    check=subprocess.run([sys.executable,'-B',str(ROOT/'check_independent.py')],cwd=ROOT)
    summary=dict(independent_returncode=check.returncode,
                 independent_process_seconds=time.monotonic()-check_start,
                 worker_seconds=time.monotonic()-start,
                 all_cases_completed=all(r['status']=='complete_family_search' for r in report['cases']))
    summary['status']='PASS' if check.returncode==0 and summary['all_cases_completed'] else 'FAIL'
    with (ROOT/'summary.json').open('x') as out:
        json.dump(summary,out,indent=2); out.write('\n')
    return 0 if summary['status']=='PASS' else 1


if __name__=='__main__':
    raise SystemExit(main())
