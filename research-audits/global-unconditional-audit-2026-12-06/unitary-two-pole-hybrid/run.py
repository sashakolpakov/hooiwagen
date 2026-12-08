#!/usr/bin/env python3
"""Freeze-aware build, bounded run, and independent archived-output comparison."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def write(name, value):
    (HERE/name).write_text(json.dumps(value,indent=2)+"\n")

def archived():
    result={}
    current=None
    for line in (HERE/'original_check.out').read_text().splitlines():
        match=re.fullmatch(r'(F|E|FE) cutoff (\d+) denominator (\d+) cosets (\d+) center_pass (\d+) DFS_nodes (\d+)',line)
        if match:
            name,*values=match.groups()
            current={key:int(value) for key,value in zip(
                ('cutoff','denominator','cosets','center_pass','DFS_nodes'),values)}
            result[name]=current
        elif current is not None and line.startswith('  signed '):
            current['theta']=list(map(int,line.split()[1:]))
        elif current is not None and line.startswith('  integral '):
            current['integral_theta']=list(map(int,line.split()[1:]))
    assert set(result)=={'F','E','FE'}
    return result

def integral_ball(n,B):
    counts=[1]+[0]*B
    for _ in range(n):
        new=[0]*(B+1)
        for e,ways in enumerate(counts):
            for u in (-2,-1,0,1,2):
                if e+u*u<=B:
                    new[e+u*u]+=ways
        counts=new
    return sum(counts)

def lift(root,modulus):
    p=257
    precision=p
    while precision<modulus:
        assert (root**64+1)%precision==0
        digit=-((root**64+1)//precision)*pow(64*root**63,-1,p)%p
        root+=precision*digit
        precision*=p
    assert pow(root,64,modulus)==modulus-1
    return root

def check_witness(case):
    p=257
    roots={'F':({9,248},{200,57}),'E':({9,57},{200,248}),'FE':({9},{200})}
    positive,negative=roots[case['name']]
    numerator=case['witness_numerator']
    q=case['witness_denominator']
    assert len(numerator)==64 and all(type(x) is int for x in numerator)
    assert q==case['denominator'] and any(numerator)
    assert sum(x*x for x in numerator)==q*q*case['minimum']
    checks=0
    for k in range(64):
        root=pow(9,2*k+1,p)
        if root in negative:
            continue
        modulus=q*q if root in positive else q
        lifted=lift(root,modulus)
        value=0
        for coefficient in reversed(numerator):
            value=(value*lifted+coefficient)%modulus
        assert value==0,(case['name'],root)
        checks+=1
    return checks

def main():
    overall=time.perf_counter()
    freeze=json.loads((HERE/'freeze.json').read_text())
    for name,digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    build_start=time.perf_counter()
    compile_command=['clang++','-O3','-std=c++17','-Wall','-Wextra',str(HERE/'hybrid.cpp'),'-o',str(HERE/'hybrid')]
    try:
        build=subprocess.run(compile_command,text=True,capture_output=True,timeout=30)
        build_record={'status':'PASS' if build.returncode==0 else 'FAIL','elapsed_seconds':time.perf_counter()-build_start,
                      'command':compile_command,'returncode':build.returncode,'stdout':build.stdout,'stderr':build.stderr}
    except subprocess.TimeoutExpired as error:
        build_record={'status':'TIMEOUT','elapsed_seconds':time.perf_counter()-build_start,'error':str(error)}
    write('build.json',build_record)
    if build_record['status']!='PASS':
        print(json.dumps(build_record,indent=2)); return 1
    started=time.perf_counter()
    try:
        process=subprocess.run([str(HERE/'hybrid')],text=True,capture_output=True,timeout=30)
        record={'status':'PASS' if process.returncode==0 else 'FAIL','elapsed_seconds':time.perf_counter()-started,
                'returncode':process.returncode,'stdout':process.stdout,'stderr':process.stderr}
    except subprocess.TimeoutExpired as error:
        record={'status':'TIMEOUT','elapsed_seconds':time.perf_counter()-started,
                'stdout':str(error.stdout),'stderr':str(error.stderr)}
    write('process.json',record)
    if record['status']!='PASS':
        print(json.dumps(record,indent=2)); return 1
    control_start=time.perf_counter()
    result=json.loads(record['stdout'])
    write('results.json',result)
    expected=archived()
    comparisons=[]
    for case in result['cases']:
        old=expected[case['name']]
        for field in ('theta','integral_theta','cutoff','denominator','cosets','center_pass'):
            assert case[field]==old[field],(case['name'],field)
        minimum=next(e for e,count in enumerate(old['theta']) if e and count)
        assert case['minimum']==minimum
        assert case['signed_minimum_count']==old['theta'][minimum]
        ball=integral_ball(64,case['cutoff'])
        w=case['work']
        assert w['fractional_nodes']==old['DFS_nodes']-ball
        tasks=(case['center_pass']-1)//128
        assert w['fractional_child_attempts']==w['fractional_cap_rejects']+w['fractional_nodes']-tasks
        assert w['fractional_syndrome_updates']==(w['fractional_nodes']-tasks)*(1 if case['name']=='FE' else 2)
        assert w['dp_transition_attempts']==5*w['dp_active_states']
        assert w['dp_transition_attempts']==w['dp_updates']+w['dp_energy_rejects']
        assert w['dp_cells_scanned']==w['dp_count_cells_cleared']==64*(case['cutoff']+1)*257**2
        assert w['dp_cells_initialized']==4*(case['cutoff']+1)*257**2
        assert w['dp_witness_codes_stored']==w['dp_created_states']
        assert w['ids_scanned']==w['orbit_marks']==257**2
        assert w['representatives']==517 and w['centered_coefficients']==517*64
        root_checks=check_witness(case)
        comparisons.append({'name':case['name'],'status':'PASS','all_theta_coefficients_match':True,
                            'all_integral_coefficients_match':True,'minimum':minimum,
                            'signed_minimum_count':case['signed_minimum_count'],
                            'independent_witness_root_checks':root_checks,
                            'replaced_zero_coset_DFS_nodes':ball,
                            'retained_fractional_DFS_nodes':w['fractional_nodes'],
                            'original_total_DFS_nodes':old['DFS_nodes']})
    for name,digest in freeze['sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    check={'status':'PASS','comparisons':comparisons,
           'independent_comparison_seconds':time.perf_counter()-control_start,
           'compile_excluded_executable_wall_seconds':record['elapsed_seconds'],
           'build_seconds':build_record['elapsed_seconds'],
           'whole_workflow_seconds':time.perf_counter()-overall,
           'binary_sha256':hashlib.sha256((HERE/'hybrid').read_bytes()).hexdigest(),
           'freeze_sha256':hashlib.sha256((HERE/'freeze.json').read_bytes()).hexdigest()}
    write('comparison.json',check)
    print(json.dumps(check,indent=2))
    return 0

if __name__=='__main__':
    sys.exit(main())
