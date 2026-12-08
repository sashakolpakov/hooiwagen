"""Reproducible Gaussian convolution selector and small independent rational controls."""
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from time import perf_counter
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
TAG='random-convolution-selector-v1-2026-12-06'
LARGE='large-gaussian'
SMALL='small-rounded'


def save(p,data):
    p.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def draw(c):
    g=np.random.Generator(np.random.PCG64(int(c['seed_hex'],16)))
    a=g.standard_normal((c['k'],c['n']),dtype=np.float64)/math.sqrt(c['n'])
    if c['family']==SMALL:
        return np.asarray(np.rint(a*2**20),dtype='<i8')
    return np.asarray(a,dtype='<f8',order='C')


def freeze():
    files=[HERE/name for name in ('cases.json','protocol.json','manifest.json')]
    if any(p.exists() for p in files):raise FileExistsError('Existing freeze')
    cases=[]
    for fam in (LARGE,SMALL):
        for n in ((32,64,128,256,512,1024) if fam==LARGE else (8,)):
            for k in range(1,5):
                for r in range(20 if fam==LARGE else 4):
                    tag=f'{TAG}/{fam}/n{n}/k{k}/rep{r}'
                    c={'family':fam,'n':n,'k':k,'r':r,'seed_hex':hashlib.sha256(tag.encode()).hexdigest()}
                    c['input_array_sha256']=hashlib.sha256(draw(c).tobytes()).hexdigest()
                    cases.append(c)
    save(files[0],cases)
    save(files[1],{
        'panel':'6 powers of two (32..1024), 1..4 filters, 20 independent cases per cell, 480 cases. Additional separate rounded n=8 controls, 4 per filter count (16 cases). Known power basis. No large exact SVP or quantum run.',
        'distribution':'Real independent Gaussian coefficients variance 1/n. SHA256 of random-convolution-selector-v1-2026-12-06/{family}/n{n}/k{k}/rep{r} interpreted as unsigned big-endian seed to NumPy PCG64; standard_normal((k,n))/sqrt(n). Every family/degree/filter count/replicate has a different seed. Large array SHA as little-endian float64 checked before outcomes. Rounded controls SHA of signed little-endian int64 coefficients rint(2^20*draw), ties even. Separate seed tag.',
        'arithmetic':'H=sum M_f^t M_f in Z[X]/(X^n+1) coordinates, real Gaussian filters. Float64 signed Fourier convolution, twiddle exp(-pi*i*j/n), abs squared sum at each odd frequency. Untwist inverse FFT of spectrum and of its reciprocal. T,d are the two diagonals, f and c maximum absolute off-diagonal lags of H and H inverse respectively. Record positive spectrum, floating imaginary residual and direct-T discrepancy.',
        'selector':'Nonfinite/nonpositive eigenvalues -> numerical_failure. Tc>=1 -> tc_ge_1; else B=T(d-c)/(1-Tc). If B<2 -> pass_cap_2; else if B>=3 -> cap_ge_3; else if 2(T-f)>T -> pass_pair_check; else pair_check_failed. Fixed strict inequalities; all metrics recorded. No threshold tuning or retry.',
        'controls':'Compute same float decisions on rounded arrays. Independent PARI exact rational matrix computation and exact LLL/LDL ellipsoid through axis energy T, both signs and zero, no maximum number of solutions. Record all signed shortest sets equality to native +/-axes, true shell size, minimum/axis energy. Exact control common scaling 2^40 cancels in invariant metrics. 10s per control inclusive of startup, 256M stack; keep errors/timeouts.',
        'limits':'Failure of a certificate is inconclusive about actual shortestness. Only rounded controls are exact SVP certificates. Test power bases are supplied; no prevalence or runtime statements for different ensembles.',
    })
    gp=Path(shutil.which('gp')).resolve()
    src=[HERE/'run.py',HERE/'exact.gp',ROOT/'experiments/exact_gram_ball.gp',*files[:2]]
    save(files[2],{'sources':{str(p.relative_to(ROOT)):sha(p) for p in src},'gp':str(gp),
                   'gp_sha256':sha(gp),'numpy':np.__version__,'python':platform.python_version(),'platform':platform.platform()})


def floating(a):
    k,n=a.shape
    tw=np.exp((-np.pi*1j/n)*np.arange(n,dtype=np.float64))
    eigen=np.sum(np.abs(np.fft.fft(a*tw,axis=1))**2,axis=0)
    if not np.all(np.isfinite(eigen)) or not np.all(eigen>0):
        return {'status':'numerical_failure'}
    x=np.fft.ifft(eigen)*np.conj(tw)
    y=np.fft.ifft(1/eigen)*np.conj(tw)
    T=float(x[0].real);d=float(y[0].real)
    f=float(np.max(np.abs(x[1:].real)));c=float(np.max(np.abs(y[1:].real)))
    B=None
    if T*c>=1:s='tc_ge_1'
    else:
        B=T*(d-c)/(1-T*c)
        if B<2:s='pass_cap_2'
        elif B>=3:s='cap_ge_3'
        elif 2*(T-f)>T:s='pass_pair_check'
        else:s='pair_check_failed'
    return {'status':s,'T':T,'d':d,'c':c,'fwd':f,'Tc':T*c,'Td':T*d,'fwd_over_T':f/T,'B':B,
            'lambda_min':float(eigen.min()),'lambda_max':float(eigen.max()),
            'max_relative_imaginary':float(max(np.max(abs(x.imag))/T,np.max(abs(y.imag))/d)),
            'direct_T_rel_error':abs(T-float(np.sum(a*a)))/T}


def exact(a,gp):
    start=perf_counter()
    p=subprocess.Popen([gp,'-fq','-s','256M',str(ROOT/'experiments/exact_gram_ball.gp'),str(HERE/'exact.gp')],
                       stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    text='checkcase('+str(a.tolist())+');\n'
    try:
        o,e=p.communicate(text.encode(),timeout=max(.001,10-(perf_counter()-start)))
        status='error' if p.returncode or e.strip() else 'ok'
    except subprocess.TimeoutExpired:
        p.kill();o,e=p.communicate();status='timeout'
    v={'status':status,'wall_seconds':perf_counter()-start,'diagnostic':e.decode(errors='replace')}
    if status=='ok':
        s,vals,ball,shell,axes=json.loads(o)
        v.update(selector=s,ball_count=ball,shell_count=shell,axes_exactly=bool(axes))
        v.update(zip(['Tc','B_or_zero_if_inapplicable','fwd_over_T','Td','minimum_over_T'],vals,strict=True))
    return v


def run():
    mf=HERE/'manifest.json';out=HERE/'results.json'
    if out.exists():raise FileExistsError('Existing ledger')
    m=json.loads(mf.read_text());gp=m['gp']
    for f,h in m['sources'].items():assert sha(ROOT/f)==h
    assert sha(Path(gp))==m['gp_sha256'] and np.__version__==m['numpy']
    rec=[]
    for c in json.loads((HERE/'cases.json').read_text()):
        a=draw(c);assert hashlib.sha256(a.tobytes()).hexdigest()==c['input_array_sha256']
        v={k:c[k] for k in ('family','n','k','r')}
        start=perf_counter();v['float']=floating(a.astype(np.float64));v['float_seconds']=perf_counter()-start
        if c['family']==SMALL:v['exact']=exact(a,gp)
        rec.append(v)
    save(out,{'manifest_sha256':sha(mf),'cases':rec})


if __name__=='__main__':
    {'freeze':freeze,'run':run}[sys.argv[1]]()
