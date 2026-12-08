#!/usr/bin/env python3
from fractions import Fraction
import hashlib,json,math,time
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def main():
    start=time.perf_counter()
    frozen=json.loads((HERE/'freeze.json').read_text())
    for name,digest in frozen['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    source=HERE.parent/'descent-class-count/results.json'
    records=json.loads(source.read_text())['relative_class_numbers']
    output=[]
    for row in records:
        n,h=row['n'],row['h_minus']
        if n<32: continue
        for c in (2,100):
            x=math.isqrt((h-1)//(4*c))
            assert 4*c*x*x<h and 4*c*(x+1)*(x+1)>=h
            bound=Fraction(4*x*x,h)
            k=x.bit_length()-1 if x else None
            simple=1<<k if k is not None else 0
            simple_bound=Fraction(4*simple*simple,h)
            assert simple_bound<=bound<Fraction(1,c)
            output.append({'n':n,'relative_class_number_bits':h.bit_length(),
                           'covered_fraction_less_than_1_over':c,
                           'largest_integer_chart_index_threshold':x,
                           'exact_covered_fraction_upper_bound':[bound.numerator,bound.denominator],
                           'power_of_two_threshold_exponent':k,
                           'power_of_two_covered_fraction_upper_bound':[simple_bound.numerator,simple_bound.denominator]})
    result={'status':'PASS','records':output,'elapsed_seconds':time.perf_counter()-start,
            'new_class_number_computations':0,'ideals_enumerated':0,
            'scope':'Ordinary unitary classes admitting any norm-one chart below an index threshold.'}
    (HERE/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    for row in output:
        print(row['n'],row['covered_fraction_less_than_1_over'],row['power_of_two_threshold_exponent'],
              str(row['largest_integer_chart_index_threshold']) if row['n']<=128 else '(exact value in JSON)')

if __name__=='__main__': main()
