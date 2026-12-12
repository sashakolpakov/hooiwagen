"""Frozen finite checks for a nonscalar denominator in two fractional image ideals."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from time import perf_counter

if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path,value):path.write_text(json.dumps(value,indent=2)+"\n")


def freeze():
    files=[HERE/name for name in ('cases.json','protocol.json','manifest.json')]
    if any(p.exists() for p in files):raise FileExistsError("Prior freeze")
    save(files[0],[{'n':4,'p':17,'omega':2},{'n':32,'p':193,'omega':94}])
    save(files[1],{
        'scope':'Algebraic-denominator image and primitive representative checks on two retrospective inputs. w=1, U0=(8+X+X^-1)/12, F=8+centered idempotent/p, x=p, retained reference u=pF. No complete source ball, shortestness, high Fourier peak or unit minimization.',
        'height':'d0=12,d=p,C=d0^2*d*abs(N(dF)), beta=C*(M+X). Basis S is column fractional HNF of D=R+FR. T=coefficient squared norm of u, G=max(1,ceil(2*||S^-1||_infinity^2*T)), using max absolute row-sum norm. MF=max(1,sum(abs(power coefficients of F))), M=1+max(ceil(2*MF),G*(16*n+3)). This applies only to the fixed reference, with h=4.',
        'image':'Verify D=P^-1 by P multiplier domain and covolume; compute actual fractional column HNF of beta*a on all 2n native columns; require exact equality to S, certifying actual J=beta^-1 D. Check integral Bezout prerequisites and graph residual equation.',
        'primitivization':'In integral D-basis form v=u/content_D(u), g=content_D((M+X)v), z=(M+X)v/g. Check g divides gcd of all two-column minors, g<=G, content_D(beta*u)=C*content_D(u)*g and z=beta*u/content_D(beta*u). Compare exact projection norms for z and v in transported weight (1+1/(aa*))/abs(beta)^2. Identify actual primitive image representative z/beta.',
        'decoys':'Saturate the two-plane spanned by v and Xv in D via double integer kernel and maximal minors. Extend v and center b in transported projected metric. Test exactly j=0..15, fix the unit e=1. Verify primitive D coordinates of b+jv, honest J membership after inverse beta, strict projected cost below q(z), and norm agreement before/after transport. Record all exact norm values, number distinct overall and number differing from reference norm. The analytic worst-case 16-direction guarantee uses 16*n points; this bounded replay tests only 16.',
        'budget':'Serial cold GP invocations, 256M stack, 60 wall seconds per case; no retries. Retain any partial records and all failures; point list not started until exact HNF and plane checks complete.',
    })
    gp=Path(shutil.which('gp')).resolve();src=[HERE/'run.py',HERE/'gate.gp',*files[:2]]
    save(files[2],{'files':{p.name:sha(p)for p in src},'gp':str(gp),'gp_sha256':sha(gp)})


def run():
    mf=HERE/'manifest.json';res=HERE/'results.json'
    if res.exists():raise FileExistsError('Existing ledger')
    m=json.loads(mf.read_text())
    for nm,h in m['files'].items():assert sha(HERE/nm)==h
    gp=m['gp'];assert sha(Path(gp))==m['gp_sha256']
    reports=[]
    for case in json.loads((HERE/'cases.json').read_text()):
        start=perf_counter()
        proc=subprocess.Popen([gp,'-fq','-s','256M',str(HERE/'gate.gp')],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        try:
            out,err=proc.communicate('rungate({n},{p},{omega});\n'.format(**case).encode(),timeout=max(.001,60-(perf_counter()-start)))
            status='error' if err.strip() or proc.returncode else 'ok'
        except subprocess.TimeoutExpired:
            proc.kill();out,err=proc.communicate();status='timeout'
        rec={**case,'status':status,'wall_seconds':perf_counter()-start,'stderr':err.decode(errors='replace'),'points':[]}
        for line in out.splitlines(keepends=True):
            if not line.endswith(b'\n'):continue
            tag,*v=json.loads(line)
            if tag=='setup':
                keys='n p omega C M content_upper_G reference_T inverse_basis_row_bound MF content_D_u g content_D_beta_u initial_plane_index betaJ_covolume qv_over_qz primitive_v_D_coordinates primitive_z_D_coordinates z_over_beta_coefficients centered_b_coefficients'.split()
                rec['setup']=dict(zip(keys,v,strict=True))
            elif tag=='point':rec['points'].append(dict(zip(['j','pass','q_over_qz','field_norm_in_D'],v,strict=True)))
            elif tag=='end':
                rec['summary']=dict(zip('strictly_cheaper count_distinct_field_norms norms_different_from_reference failed largest_q_over_qz reference_field_norm_in_D'.split(),v,strict=True))
        rec['unfinished_points']=16-len(rec['points'])
        if status=='ok':assert len(rec['points'])==16 and 'summary' in rec and all(x['pass']for x in rec['points'])
        reports.append(rec)
        save(res,{'manifest_sha256':sha(mf),'cases':reports})
        print(case['n'],status,len(rec['points']),rec.get('summary',{}).get('count_distinct_field_norms'),round(rec['wall_seconds'],2),flush=True)


if __name__=='__main__':{'freeze':freeze,'run':run}[sys.argv[1]]()
