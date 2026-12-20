"""Replay the portable exact-form cost comparison without a solver."""
import gzip
import json
from pathlib import Path
from statistics import median

from native_cost import expected_visits

D=Path(__file__).resolve().parent


def replay():
    record=json.loads(gzip.decompress((D/'measurements.json.gz').read_bytes()))
    summaries=[]
    for group in record['groups']:
        rates=[]
        visits=estimate=reached_guards=0
        for case in group['strata']:
            n,scale,cap,cap_visits,fixed=case['header']
            assert scale>0 and n==len(case['weights'])
            cost=expected_visits(case['weights'],cap,fixed)
            calls=case['visits']
            if case['status']=='complete':
                assert calls<=cap_visits
                visits+=calls
                estimate+=cost
                rates.append(calls/cost)
            else:
                assert case['status']=='node budget exhausted' and calls==cap_visits+1
                reached_guards+=int(cost>=calls)
        summaries.append(dict(scope=group['scope'],complete_strata=len(rates),modeled_guards=reached_guards,
                              measured_visits=visits,expected_visits=estimate,aggregate_ratio=visits/estimate,
                              median_individual_ratio=median(rates)))
    print(json.dumps(summaries,indent=2))


if __name__=='__main__':
    replay()
