#!/usr/bin/env python3
"""Independent ordinary Gram-ball control; imports no generic solver code."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
RUN='run_20261206T223906_637674Z.json'

def write(name,data):
    (HERE/name).write_text(json.dumps(data,indent=2)+'\n')

def gram(fixture):
    a=fixture['basis_numerator']; d=fixture['basis_denominator']; n=len(a)
    g=[[Fraction(sum(a[k][i]*a[k][j] for k in range(n)),d*d)
        for j in range(n)] for i in range(n)]
    assert all(x.denominator==1 for row in g for x in row)
    return [[int(x) for x in row] for row in g]

def energy(g,z):
    return sum(z[i]*g[i][j]*z[j] for i in range(len(z)) for j in range(len(z)))

def main():
    started=time.perf_counter()
    freeze=json.loads((HERE/'independent_freeze.json').read_text())
    for name,digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    tiny=json.loads((HERE/'tiny_fixtures.json').read_text())['fixtures']
    fixtures={f['name']:f for name in ('main_fixtures.json','tiny_fixtures.json')
              for f in json.loads((HERE/name).read_text())['fixtures']}
    saved=json.loads((HERE/RUN).read_text())
    cases={c['name']:c['result'] for c in saved['cases']}
    helper=(ROOT/'experiments/exact_gram_ball.gp').read_text()
    helper=helper.replace('visit(level,slack)={','visit(level,slack)={nodes++;')
    helper=helper.replace('ball(gram,cap)={','ball(gram,cap)={nodes=0;')
    driver=[helper]
    grams=[]
    for i,fixture in enumerate(tiny):
        g=gram(fixture); grams.append(g)
        literal='['+';'.join(','.join(map(str,row)) for row in g)+']'
        driver.append('G='+literal+';V=ball(G,'+str(fixture['cap'])+');')
        driver.append('print(['+str(i)+',nodes,vector(#V,k,Vec(V[k]))]);')
    gp_input='\n'.join(driver)+'\nquit;\n'
    (HERE/'independent_driver.gp').write_text(gp_input)
    gp_started=time.perf_counter()
    try:
        process=subprocess.run(['gp','-fq'],input=gp_input,text=True,capture_output=True,timeout=30)
        process_record={'status':'PASS' if process.returncode==0 else 'FAIL',
                        'returncode':process.returncode,'elapsed_seconds':time.perf_counter()-gp_started,
                        'stdout':process.stdout,'stderr':process.stderr}
    except subprocess.TimeoutExpired as exc:
        process_record={'status':'TIMEOUT','elapsed_seconds':time.perf_counter()-gp_started,
                        'stdout':str(exc.stdout),'stderr':str(exc.stderr)}
    write('independent_process.json',process_record)
    assert process_record['status']=='PASS' and not process_record['stderr'],process_record
    lines=[json.loads(line) for line in process_record['stdout'].splitlines() if line.strip()]
    assert len(lines)==len(tiny)
    controls=[]
    for i,nodes,coordinates in lines:
        fixture=tiny[i]; g=grams[i]; n=len(g); cap=fixture['cap']
        assert len({tuple(z) for z in coordinates})==len(coordinates)
        theta=[0]*(cap+1)
        for z in coordinates:
            assert len(z)==n and all(type(x) is int for x in z)
            e=energy(g,z)
            assert 0<=e<=cap
            theta[e]+=1
        assert theta==cases[fixture['name']]['theta']
        assert next((e for e in range(1,cap+1) if theta[e]),None)==cases[fixture['name']]['minimum']
        controls.append({'name':fixture['name'],'status':'PASS','theta':theta,
                         'ordinary_enumeration_nodes':nodes,'complete_ball_points':len(coordinates),
                         'all_original_basis_coordinates':coordinates})
    witness_checks=[]; occupancy=[]
    for name,result in cases.items():
        fixture=fixtures[name]; a=fixture['basis_numerator']; d=fixture['basis_denominator']; n=len(a)
        for grade,witness in result['witnesses_by_energy'].items():
            z=witness['original_basis_coordinates']
            assert len(z)==n and all(type(x) is int for x in z)
            physical=[Fraction(sum(a[i][j]*z[j] for j in range(n)),d) for i in range(n)]
            reported=[Fraction(x,witness['denominator']) for x in witness['numerator']]
            assert physical==reported
            assert sum(x*x for x in physical)==int(grade)==witness['energy']
            assert any(physical)==(int(grade)!=0)
            witness_checks.append({'name':name,'energy':int(grade),'status':'PASS',
                                   'largest_original_coordinate_bits':max(abs(x).bit_length() for x in z)})
        orbits=result['orbits']
        eligible=[o for o in orbits if o['cost_cap']>=0]
        occupied=[o for o in orbits if sum(o['theta_one_fiber'][1:])>0]
        occupied_including_zero=[o for o in orbits if sum(o['theta_one_fiber'])>0]
        occupancy.append({'name':name,'N':result['N'],'cap':result['cap'],
                          'orbit_count':len(orbits),'baseline_eligible_orbits':len(eligible),
                          'baseline_eligible_cosets':sum(o['orbit_size'] for o in eligible),
                          'positive_energy_occupied_orbits':len(occupied),
                          'positive_energy_occupied_cosets':sum(o['orbit_size'] for o in occupied),
                          'occupied_cosets_including_origin':sum(o['orbit_size'] for o in occupied_including_zero)})
    result={'status':'PASS','ordinary_ball_controls':controls,
            'all_saved_witness_checks':witness_checks,'saved_output_occupancy':occupancy,
            'gp_seconds':process_record['elapsed_seconds'],'whole_check_seconds':time.perf_counter()-started,
            'imports_generic_solver':False,'reruns_generic_solver':False,
            'freeze_sha256':hashlib.sha256((HERE/'independent_freeze.json').read_bytes()).hexdigest()}
    write('independent_results.json',result)
    print(json.dumps({'status':result['status'],'ordinary_ball_points':sum(x['complete_ball_points'] for x in controls),
                      'witness_checks':len(witness_checks),'occupancy':occupancy,
                      'whole_check_seconds':result['whole_check_seconds']},indent=2))

if __name__=='__main__':
    main()
