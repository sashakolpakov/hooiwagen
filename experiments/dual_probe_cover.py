"""Certify and exhaust a cover by balls in integral dual trace coordinates.

For a row c let M have rows c J^i. With B a witnessed upper bound, a positive
definite difference G - B sum_i w_i M_i^t M_i/(K_i+1), where the positive
weights sum to one, places every integer word through B in at least one of
the balls ||M_i x||² <= K_i. Each search enumerates that entire pulled-back
ball before discarding points above the original bound.

The check uses Python, SymPy, PARI/GP and a C compiler. Optional proposal
discovery also uses NumPy/SciPy. The original Gram supplies the incumbent.
"""
import argparse
from collections import Counter
import json
import math
import os
import subprocess
import tempfile
import time
from pathlib import Path

from sympy import Matrix, eye, zeros


HERE = Path(__file__).resolve().parent


def gp_matrix(M):
    return '['+';'.join(','.join(map(str,row)) for row in M.tolist())+']'


def gp(code):
    proc = subprocess.run(['gp','-s','128M','-q','-f'],input=code,text=True,
                          capture_output=True,check=True)
    if proc.stderr.strip():
        raise ValueError(proc.stderr)
    return json.loads(proc.stdout)


def discover(G,J,B,limit=14):
    """Propose a cover. Floating point is used only before exact verification."""
    import itertools
    import numpy as np
    from scipy.optimize import linprog
    n = G.rows
    basis = gp('U=qflllgram('+gp_matrix(G)+'^-1);print(vector('+str(n)+
               ',i,Vec(U[,i])));\n')
    G,J = (np.array(M.tolist(),dtype=np.float64) for M in (G,J))
    shifts = np.stack([np.linalg.matrix_power(J,i) for i in range(n)])
    e = np.eye(n)[0]
    M = e @ shifts
    raw = e @ np.linalg.solve(G,M.T)
    fft = np.vander(np.exp(1j*np.pi*(2*np.arange(n//2)+1)/n),n,increasing=True)
    modes = (fft @ np.linalg.inv(M).T)*np.sqrt((fft@raw).real)[:,None]
    candidates = {}
    basis = np.array(basis,dtype=np.int64)
    trials = 0
    for k in (1,2,3):
        for indices in itertools.combinations(range(n),k):
            for signs in itertools.product((-1,1),repeat=k-1):
                trials += 1
                c = np.array((1,)+signs) @ basis[list(indices)]
                spec = abs(modes@c)**2
                key = tuple(np.round(spec,8))
                if spec.mean() <= .53 and min(key)>0:
                    candidates.setdefault(key,c)
    spectrum = np.array(list(candidates))
    rows = np.array(list(candidates.values()))
    logdet = np.log(spectrum).sum(axis=1)+np.log(np.diag(np.linalg.cholesky(G))).sum()
    logball = n/2*math.log(math.pi)-math.lgamma(n/2+1)
    for size in (100,300,1000,3000,10000,30000,100000,300000,1000000,3000000):
        caps = np.clip(np.exp(2*(math.log(size)+logdet-logball)/n),0,limit).astype(int)
        S = spectrum/(caps[:,None]+1)
        ans = linprog(np.r_[np.zeros(n//2),-1],
                      A_ub=np.column_stack((-S,np.ones(len(S)))),b_ub=np.zeros(len(S)),
                      A_eq=[np.r_[np.ones(n//2),0]],b_eq=[1],
                      bounds=(0,None),method='highs')
        if not ans.success or -ans.fun*B >= 1:
            continue
        weights = np.rint(-ans.ineqlin.marginals*10**6).astype(int)
        probes = [dict(row=rows[i].tolist(),cap=int(caps[i]),weight=int(w))
                  for i,w in enumerate(weights) if w>0]
        return dict(proposal_trials=trials,distinct_spectra=len(S),
                    last_volume_target=size,probes=probes)
    raise ValueError('No cover proposed by this menu')


# Integer-only sphere traversal after exact triangular reduction. At each index
# a lower bound on that exact LDL term determines the outgoing integer interval.
_C = r'''
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
typedef int64_t Z;
static int n;
static Z scale, cap, bound, *bb, *diag, *error, *tri, *h, *g, *v;
static uint64_t nodes, leaves, inside, retained;
static Z readz(void) { Z x; if(scanf("%" SCNd64,&x)!=1) exit(3); return x; }
static Z *array(size_t k) {
    Z *a=calloc(k,sizeof(Z)); if(!a) exit(4);
    for(size_t i=0;i<k;i++) a[i]=readz();
    return a;
}
static Z root(Z a) {
    Z r=(Z)sqrt((double)a);
    while((r+1)<=a/(r+1)) r++;
    while(r && r>a/r) r--;
    return r;
}
static Z floor_div(Z a,Z b) { return a/b - (a%b<0); }
static void visit(int i,Z budget,Z image,Z physical) {
    nodes++;
    if(i<0) {
        leaves++;
        if(image>cap || image==0) return;
        inside++;
        if(physical<=bound) {
            retained++;
            printf("%" PRId64,physical);
            for(int j=0;j<n;j++) printf(" %" PRId64,v[j]);
            putchar('\n');
        }
        return;
    }
    const int row=i*n;
    Z off=0, in_cross=0, orig_cross=0;
    for(int j=i+1;j<n;j++) {
        off+=tri[row+j]*v[j];
        in_cross+=h[row+j]*v[j]; orig_cross+=g[row+j]*v[j];
    }
    Z width=root(budget/diag[i])+error[i];
    Z lo=-floor_div(width+off,scale), hi=floor_div(width-off,scale);
    if(lo < -bb[i]) lo=-bb[i];
    if(hi > bb[i]) hi=bb[i];
    for(Z a=lo;a<=hi;a++) {
        Z residual=llabs(off+scale*a)-error[i]; if(residual<0) residual=0;
        Z term=diag[i]*residual*residual;
        v[i]=a;
        visit(i-1,budget-term,image+a*(h[row+i]*a+2*in_cross),
              physical+a*(g[row+i]*a+2*orig_cross));
    }
}
int main(void) {
    n=(int)readz(); cap=readz(); bound=readz(); scale=readz(); Z ds=readz();
    bb=array(n); diag=array(n); error=array(n); tri=array(n*n);
    h=array(n*n); g=array(n*n); v=calloc(n,sizeof(Z)); if(!v) return 4;
    visit(n-1,cap*scale*scale*ds,0,0);
    printf("# %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           nodes,leaves,inside,retained);
    return 0;
}
'''


def prepare(G,M,K):
    """Exact LDL identity, proven coordinate bounds, certified rounded terms."""
    n = G.rows
    code = 'M='+gp_matrix(M)+';G='+gp_matrix(G)+';\n'
    code += f'n={n};k={K};ss=8192;ds=4096;\n'
    code += '''
U=qflllgram(M~*M);if(abs(matdet(U))!=1,error("LLL basis"));
H=U~*M~*M*U;GG=U~*G*U;T=qfgaussred(H);
A=matrix(n,n,i,j,if(i==j,1,if(i<j,T[i,j],0)));
D=matdiagonal(vector(n,i,T[i,i]));
if(A~*D*A!=H || vecmin(vector(n,i,D[i,i]))<=0,error("LDL"));
HI=H^-1; bb=vector(n,i,sqrtint(floor(k*HI[i,i])));
dd=vector(n,i,floor(ds*D[i,i]));if(vecmin(dd)<=0,error("increase LDL scale"));
C=matrix(n,n,i,j,round(ss*A[i,j]));
rr(A)=vector(n,i,Vec(A[i,]));
print([abs(matdet(M)),bb,dd,rr(C),rr(H),rr(GG),rr(U)]);
'''
    det,bb,dd,C,H,GG,U = gp(code)
    er = [(sum(bb[i+1:])+1)//2 for i in range(n)]
    # Explicitly bound signed arithmetic in the C inner loop. Nonnegative
    # term values there cannot exceed the remaining budget by the radius rule.
    span = max(sum(abs(C[i][j])*bb[j] for j in range(n)) for i in range(n))
    energies = [sum(abs(T[i][j])*max(1,bb[i])*max(1,bb[j])
                    for i in range(n) for j in range(n)) for T in (H,GG)]
    if max(span+max(er)+K*8192**2*4096,4*max(energies)) >= 2**61:
        raise OverflowError('This representation exceeds the integer traversal range')
    return det,bb,dd,er,C,H,GG,Matrix(U)


def enumerate_probe(exe,G,M,K,B):
    det,bb,dd,er,C,H,GG,U = prepare(G,M,K)
    n = G.rows
    flat = [n,K,B,8192,4096]+bb+dd+er
    for data in (C,H,GG):
        flat.extend(x for row in data for x in row)
    proc = subprocess.run([exe],input=' '.join(map(str,flat)),text=True,
                          capture_output=True,check=True)
    lines = proc.stdout.splitlines()
    tag,ns,lf,pts,kept = lines.pop().split()
    assert tag=='#' and int(kept)==len(lines)
    words = {}
    for row in lines:
        a,*v = map(int,row.split())
        x = U*Matrix(v)
        if (x.T*G*x)[0]!=a or (M*x).dot(M*x)>K or not any(x):
            raise ArithmeticError('Invalid retained physical word')
        words[tuple(x)] = a
    assert len(words)==len(lines)
    least=min(words.values(),default=None)
    return words,dict(index=det,cap=K,nodes=int(ns),leaves=int(lf),
                      ball=int(pts),retained=int(kept),least_retained=least,
                      least_count=sum(a==least for a in words.values()))


def check(case,certificate):
    G,J = Matrix(case['G']),Matrix(case['J'])
    n = G.rows
    if G!=G.T or J.T*G*J!=G or not (n>=2 and n&(n-1)==0 and J**n==-eye(n)):
        raise ValueError('A dyadic invariant rank-one Gram and action are required')
    B = min(G.diagonal())
    probes = certificate['probes']
    projections = []
    common = math.lcm(*(p['cap']+1 for p in probes))
    total = sum(p['weight'] for p in probes)
    slack = total*common*G
    for p in probes:
        k,w = p['cap'],p['weight']
        if k<0 or w<=0:
            raise ValueError('Invalid cap or weight')
        c = Matrix([p['row']])
        orbit = [c]
        for _ in range(1,n):
            orbit.append(orbit[-1]*J)
        M = Matrix.vstack(*orbit)
        slack -= int(B)*w*(common//(k+1))*M.T*M
        projections.append(M)
    if gp('print(qfsign('+gp_matrix(slack)+'));\n') != [n,0]:
        raise ValueError('Failed exact positive-definiteness certificate')
    print(f'Visible diagonal incumbent {B}; coverage inertia ({n},0).',flush=True)
    start = time.monotonic()
    all_words,work = {},[]
    with tempfile.TemporaryDirectory() as temp:
        src,exe = Path(temp)/'sphere.c',Path(temp)/'sphere'
        src.write_text(_C)
        subprocess.run([os.environ.get('CC','cc'),'-O3','-std=c99',str(src),
                        '-lm','-o',str(exe)],check=True)
        for j,(p,M) in enumerate(zip(probes,projections)):
            words,record = enumerate_probe(exe,G,M,p['cap'],B)
            all_words.update(words)
            work.append(record)
            print(f'Probe {j+1}: '+json.dumps(record),flush=True)
    mu = min(all_words.values())
    shell = [list(map(int,w)) for w,a in all_words.items() if a==mu]
    return dict(incumbent=int(B),minimum=int(mu),minimizers=len(shell),
                witness=min(shell),distinct_through_incumbent=len(all_words),
                energy_counts=dict(sorted(Counter(all_words.values()).items())),
                probes_at_minimum=sum(r['least_retained']==mu for r in work),
                total_nodes=sum(r['nodes'] for r in work),total_leaves=sum(r['leaves'] for r in work),
                ball_occurrences=sum(r['ball'] for r in work),
                discarded_occurrences=sum(r['ball']-r['retained'] for r in work),
                retained_occurrences=sum(r['retained'] for r in work),
                enumeration_seconds=round(time.monotonic()-start,3))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,default=HERE/'acquisition_inputs.json')
    parser.add_argument('--case',default='fresh-nonfree-2')
    parser.add_argument('--certificate',type=Path,default=HERE/'dual_probe_cover.json')
    parser.add_argument('--discover',action='store_true')
    parser.add_argument('--save-certificate',type=Path)
    args=parser.parse_args()
    case=next(c for c in json.loads(args.inputs.read_text()) if c['id']==args.case)
    if args.discover:
        G,J=Matrix(case['G']),Matrix(case['J'])
        certificate=discover(G,J,int(min(G.diagonal())))
        print(f"Proposed {len(certificate['probes'])} of {certificate['distinct_spectra']} "
              f"distinct spectra from {certificate['proposal_trials']} trials.")
    else:
        certificate=json.loads(args.certificate.read_text())
    result=check(case,certificate)
    if args.save_certificate:
        args.save_certificate.write_text(json.dumps(certificate,separators=(',',':'))+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
