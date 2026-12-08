"""Independent exact rational replay of the separately frozen all-cuts ratios."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def saving(ratio):
    k=0
    if ratio<=1:
        while ratio*2<=1:
            ratio*=2;k+=1
        assert ratio<=1<2*ratio
    return k

def check_ratio(record,expected):
    assert expected==Fraction(record['numerator'],record['denominator'])
    k=saving(expected)
    assert k==record['power_of_two_saving']
    return k

if __name__=='__main__':
    source=HERE/'results.json'; prior=json.loads((HERE/'independent_results.json').read_text())
    assert prior['all_independent_checks_passed']
    assert sha256(source.read_bytes()).hexdigest()==prior['source_sha256']
    original=json.loads(source.read_text());vals={r['n']:r for r in original['relative_class_numbers']}
    file=HERE/'all_cuts_results.json';data=json.loads(file.read_text());rows=[]
    for row in data['records']:
        n=row['n'];parent=vals[n]['h_minus'];child=vals[n//2]['h_minus']
        image=Fraction(parent,child);assert image.denominator==1
        assert image.numerator==row['image_size']
        count=4*2**(n//2);assert count==row['correction_count_upper_bound']
        first=check_ratio(row['any_proper_first_cut'],Fraction(count*child,parent))
        result={'n':n,'relative_class_number_quotient_exact':True,
                'any_proper_first_cut_power_of_two_saving':first}
        if 'chain_to_degree_at_most_16' in row:
            covered=4*sum(b['class_number']*2**(n//b['n']) for b in original['base_class_numbers'])
            result['chain_to_degree_at_most_16_power_of_two_saving']=check_ratio(
                row['chain_to_degree_at_most_16'],Fraction(covered,parent))
        rows.append(result)
    expected={512:43,1024:216,2048:689,4096:1891}
    assert {r['n']:r['any_proper_first_cut_power_of_two_saving'] for r in rows if r['n'] in expected}==expected
    output={'source_sha256':sha256(file.read_bytes()).hexdigest(),
            'independent_class_number_replay_sha256':sha256((HERE/'independent_results.json').read_bytes()).hexdigest(),
            'method':'Rational ratios and repeated doubling; source class numbers independently recomputed in the preceding replay.',
            'records':rows,'all_independent_arithmetic_checks_passed':True,
            'frozen_source_hashes_match_current':{p:sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in data['source_sha256'].items()}}
    (HERE/'independent_all_cuts_results.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))
