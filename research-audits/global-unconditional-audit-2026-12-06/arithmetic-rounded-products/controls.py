"""Small API checks, separate from the eight lattice outcomes."""
import copy,json,sys,time
from pathlib import Path
from processor import solve
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();data=json.loads((HERE/'panel.json').read_text())['cases'][0]
    zero=solve(data,work_limit=0);assert zero['status']=='UNKNOWN' and zero['phase']=='budget'
    invalid=copy.deepcopy(data);invalid['J'][0][0]=str(int(invalid['J'][0][0])+1)
    rejected=False
    try:solve(invalid,work_limit=0)
    except (AssertionError,ValueError):rejected=True
    assert rejected
    write(Path(sys.argv[1])/'controls.json',dict(status='PASS',zero_budget=zero,invalid_action_rejected=rejected,seconds=time.perf_counter()-started))
if __name__=='__main__':main()
