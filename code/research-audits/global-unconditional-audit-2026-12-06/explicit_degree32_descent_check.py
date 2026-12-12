"""Arithmetic-only replay of the obstruction; no fresh SVP enumeration."""
from pathlib import Path
import hashlib,json
from flint import fmpz_mat

HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
source=ROOT/'experiments/nonfree_class_data.json';ledger=ROOT/'experiments/nonfree_class.json'
data=json.loads(source.read_text());old=json.loads(ledger.read_text())
n=data['field_degree'];p=data['prime'];omega=data['root'];conjugate=data['conjugate_root']
assert (n,p,omega,conjugate)==(32,193,94,154)
assert all(p%d for d in range(2,14)) and omega*conjugate%p==1
N=fmpz_mat(data['coefficient_basis_numerator']);G=fmpz_mat(old['gram'])
assert data['basis_denominator']==p and N.transpose()*N==p*p*G
assert abs(int(N.det()))==p**n and int(G.det())==1
v=fmpz_mat([[int(x)] for x in old['norm_three_witness']])
assert int((v.transpose()*G*v)[0,0])==3
S=fmpz_mat([[int(i==j+1)-int(i==0 and j==n-1) for j in range(n)] for i in range(n)])
assert S*N==N*fmpz_mat(old['action'])

def evaluate(coefficients,root,modulus):
 value=0
 for a in reversed(coefficients):value=(value*root+int(a))%modulus
 return value

def lift_root(exponent):
 root=omega;modulus=p
 for _ in range(1,exponent):
  value=root**n+1;assert value%modulus==0
  digit=-(value//modulus)*pow(n*pow(root,n-1,p)%p,-1,p)%p
  root+=digit*modulus;modulus*=p
  assert pow(root,n,modulus)==modulus-1
 return root,modulus

roots=[a for a in range(p) if pow(a,n,p)==p-1]
assert len(roots)==n and omega in roots and conjugate in roots
root2,modulus2=lift_root(2)
for j in range(n):
 column=[int(N[i,j]) for i in range(n)]
 assert all(evaluate(column,a,p)==0 for a in roots if a!=conjugate)
 assert evaluate(column,root2,modulus2)==0
beta=data['seventeenth_power_generator']
M=fmpz_mat([[beta[(i-j)%n]*(1 if i>=j else -1) for j in range(n)] for i in range(n)])
assert int(M.det())==p**17
root17,modulus17=lift_root(17)
assert evaluate(beta,root17,modulus17)==0
assert old['all_checks_passed'] and old['minimum']==3
assert old['all_energy_at_most_two_points']=={'0':1}
assert old['ordinary_class_order_from_principality_square_argument']==17
assert old['conditional_class_group_data_used'] is False

base_source=HERE/'descent-class-count/results.json'
base_replay=HERE/'descent-class-count/independent_results.json'
bases=json.loads(base_source.read_text())['base_class_numbers']
independent=json.loads(base_replay.read_text())['base_class_numbers']
assert {a['n']:a['class_number'] for a in bases}=={1:1,2:1,4:1,8:1,16:1}
assert all(a['n']==1 or a['bnfcertify']==1 for a in bases)
assert {a['n']:a['class_number'] for a in independent}=={1:1,2:1,4:1,8:1,16:1}
assert all(a['independently_certified'] for a in independent)
assert 16<65 and 32<81 and 2<9
paths=[source,ledger,ROOT/'experiments/nonfree_class.py',ROOT/'experiments/gibbs_lift.py',
       base_source,base_replay,ROOT/'WITTPIC_ALLOCATION.md',HERE.parent/'dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md']
out=dict(status='PASS',field_degree=n,ideal='(193,X-94)/(193,X-154)',
         ideal_identity_rechecked_by_containment_and_index=True,
         gram_determinant_rechecked=1,witness_energy_rechecked=3,power17_certificate_rechecked=True,
         reused_minimum_absence=dict(source=str(ledger.relative_to(ROOT)),cap=2,points={'0':1},archived_nodes=old['exact_exclusion_nodes']),
         reused_full_base_class_numbers={str(a['n']):1 for a in bases},
         proper_standard_cuts_excluded=[1,2,4,8,16],all_scalar_charts=True,
         new_svp_enumeration_nodes=0,new_class_number_calls=0,
         source_sha256={str(a.relative_to(ROOT)):hashlib.sha256(a.read_bytes()).hexdigest() for a in paths},
         checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(HERE/'explicit_degree32_descent_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='source_sha256'},indent=2))
