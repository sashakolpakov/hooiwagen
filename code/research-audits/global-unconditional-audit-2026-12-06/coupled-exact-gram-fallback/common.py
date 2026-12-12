"""Small new exact/provenance utilities; no historical executable import."""
import hashlib,json,sys
from pathlib import Path
from fractions import Fraction
from math import gcd
from flint import fmpz_mat,fmpq_mat,fmpq
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
COUNTERS=['processed_nodes','candidate_offers','leaf_nodes','nonzero_leaves','used_rejections','empty_intervals','grid_tightenings','improvements','events']

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def load(path):return json.loads(Path(path).read_text())
def mat(a):return fmpz_mat([[int(x) for x in row] for row in a])
def rows(a):return [[int(x) for x in row] for row in a.tolist()]
def qm(a):return fmpq_mat([[fmpq(str(x)) for x in row] for row in a])
def eye(d):return mat([[int(i==j) for j in range(d)] for i in range(d)])
def literal(a):return '['+';'.join(','.join(str(x) for x in row) for row in a)+']'
def energy(g,w):return sum(int(w[i])*int(g[i][j])*int(w[j]) for i in range(len(w)) for j in range(len(w)))
def word(g,best,w):
    assert type(best) is int and best>0 and len(w)==len(g) and any(w)
    assert all(type(x) is int for x in w) and energy(g,w)==best
def grid(g):return gcd(*(int(g[i][j])*(1 if i==j else 2) for i in range(len(g)) for j in range(i,len(g))))

def bindings():
    sealed=load(HERE/'freeze.json')
    for name,digest in sealed['hashes'].items():assert sha(HERE/name)==digest,name
    return sealed

def validate_input(data):
    src=data['input'];n=int(src['n']);g,j,u=map(mat,(src['G'],src['J'],data['U']));d=2*n
    assert n==16 and all(a.nrows()==a.ncols()==d for a in (g,j,u))
    assert g==g.transpose() and j**n==-eye(d) and j.transpose()*g*j==g
    assert abs(int(u.det()))==1
    h=u.transpose()*g*u;assert rows(h)==data['saved_gram']
    word(rows(g),data['incumbent'],data['witness'])
    assert data['incumbent']==45 and data['lower_bound']==34
    return rows(g),rows(j),rows(u),rows(h),grid(rows(g))

def verify_completion(h,tri):
    d=len(h);t=[[Fraction(x) for x in row] for row in tri]
    assert len(t)==d and all(len(row)==d for row in t) and all(t[i][i]>0 for i in range(d))
    r=[[0 if j<i else 1 if i==j else t[i][j] for j in range(d)] for i in range(d)]
    diag=[[t[i][i] if i==j else 0 for j in range(d)] for i in range(d)]
    assert qm(r).transpose()*qm(diag)*qm(r)==qm(h)
    return t
