"""Write fixed algebraic fixtures only; no tensor-kernel execution."""
from copy import deepcopy
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

HERE=Path(__file__).resolve().parent
assert not (HERE/'panel.json').exists()

def diagonal(d,value):return [[value*int(i==j) for j in range(d)] for i in range(d)]
def product(*pairs):return [{'form':list(v),'multiplicity':m} for v,m in pairs if m]
def certificate(name,g,lattice,delta,products,weights,threshold,status,excludes,expand=False):
    panel.append(dict(name=name,kind='certificate',gram=g,kernel_basis=lattice,coset=delta,
                      products=products,weights=[str(x) for x in weights],threshold=str(threshold),
                      expected_status=status,expected_excludes=excludes,direct_expansion=expand))
def kernel(name,g,left,right,expand=False,**extra):
    panel.append(dict(name=name,kind='kernel',gram=g,left=left,right=right,
                      expected_status='computed',direct_expansion=expand,**extra))

panel=[]
x,y=(1,0),(0,1)
kernel('normalization-xy',diagonal(2,1),product((x,1),(y,1)),product((x,1),(y,1)),True,expected_kernel='1/2')
g3=[[2,1,0],[1,3,1],[0,1,2]]
forms=[(1,0,0),(1,1,1),(3,-1,2),(1,-2,-1)]
for k in range(1,5):
    polys=[product((forms[0],k)),product((forms[1],k-1),(forms[2],1)),
           product((forms[2],k//2),(forms[3],k-k//2)),product((forms[0],1),(forms[1],k-1))]
    certificate(f'coupled-degree-{k}',g3,diagonal(3,2),[1,0,0],polys,[F(1,2**(20*k))]*4,
                1,'verified',False,True)

plus,minus=(1,1),(1,-1)
gaussian_kernel=[[1,1],[-1,1]]
for k in (1,2,4):
    polys=[product((plus,j),(minus,k-j)) for j in range(k+1)]
    certificate(f'gaussian-boundary-{k}',diagonal(2,2),gaussian_kernel,[1,0],polys,
                [comb(k,j) for j in range(k+1)],1,'verified',True,True)
base=deepcopy(panel[-1])
case=deepcopy(base);case.update(name='gaussian-threshold-equality',threshold='2',expected_excludes=False);panel.append(case)
case=deepcopy(base);case.update(name='gaussian-overweight',expected_status='rejected',expected_excludes=False)
case['weights'][2]=str(2*int(case['weights'][2]));panel.append(case)
case=deepcopy(base);case.update(name='gaussian-parity-error',expected_status='invalid',expected_excludes=False)
case['products'][0]=product((x,4));case['direct_expansion']=False;panel.append(case)
case=deepcopy(base);case.update(name='gaussian-negative-weight',expected_status='invalid',expected_excludes=False)
case['weights'][0]='-1';case['direct_expansion']=False;panel.append(case)
case=deepcopy(base);case.update(name='gaussian-zero-weight-removal')
case['products'].append(product(((2,0),4)));case['weights'].append('0');panel.append(case)

g=[[int(i==j)+1 for j in range(3)] for i in range(3)]
axes=[tuple(int(i==j) for i in range(3)) for j in range(3)]
coordinate_products=[product((axes[i],1),(axes[j],1)) for i,j in ((0,1),(0,2),(1,2))]
certificate('quartic-fixed-gram-declines',g,diagonal(3,2),[1,1,1],coordinate_products,
            [F(10,3)]*3,3,'rejected',False,True)
g8=[[8*g[i][j]+int(i==j==0) for j in range(3)] for i in range(3)]
certificate('perturbed-coordinate-quadratic',g8,diagonal(3,2),[1,1,1],
            [product((axis,1)) for axis in axes],[9,8,8],25,'verified',False,True)
certificate('perturbed-full-odd-linear',g8,diagonal(3,2),[1,1,1],
            [product((axis,1)) for axis in axes]+[product(((1,1,1),1))],
            [9,8,8,8],25,'verified',True,True)

for k in (128,512,1024):
    p=product((plus,k//2),((3,1),k//2))
    kernel(f'nonorthogonal-repeated-{k}',diagonal(2,2),p,p,
           closed_binomial={'multiplicity':k//2,'u':5,'v':4})
kernel('pure-power-1024',diagonal(2,2),product((plus,1024)),product(((3,1),1024)),
       expected_kernel_power={'base':2,'exponent':1024})

d=64;k=1024
ones=(1,)*d;alternating=tuple((-1)**i for i in range(d))
j=[[int(i==h+1)-int(i==0 and h==d-1) for h in range(d)] for i in range(d)]
kernel_basis=[[int(i==h)-j[i][h] for h in range(d)] for i in range(d)]
polys=[product((ones,k)),product((alternating,k)),product((ones,k//2),(alternating,k//2))]
weights=[1,1,comb(k,k//2)]
certificate('high-dimensional-repeated-1024',diagonal(d,d),kernel_basis,[1]+[0]*(d-1),
            polys,weights,1,'verified',True)
panel[-1]['symmetric_tensor_dimension']=str(comb(d+k-1,k))
case=deepcopy(panel[-1]);case.update(name='high-dimensional-overweight',expected_status='rejected',expected_excludes=False)
case['weights'][2]=str(2*int(case['weights'][2]));panel.append(case)
case=deepcopy(next(c for c in panel if c['name']=='nonorthogonal-repeated-128'))
case.update(name='work-budget-stop',work_limit=16,expected_status='incomplete');panel.append(case)
case=deepcopy(next(c for c in panel if c['name']=='nonorthogonal-repeated-128'))
case.update(name='bit-budget-stop',bit_limit=64,expected_status='incomplete');panel.append(case)
certificate('zero-pivot-nonzero-row',diagonal(2,2),gaussian_kernel,[1,0],
            [product((plus,1)),product((plus,1))],[1,F(1,2)],1,'rejected',False,True)

a=[[F(32*int(i==j)+4,9) for j in range(3)] for i in range(3)]
c=[[F(-20*int(i==j)+36,9) for j in range(3)] for i in range(3)]
b=[[F(14*int(i==j)+56,9) for j in range(3)] for i in range(3)]
m=[a[i]+c[i] for i in range(3)]+[c[i]+b[i] for i in range(3)]
amplification={'gram':g,'perturbed_gram':g8,'monomials':[[2,0,0],[0,2,0],[0,0,2],[0,1,1],[1,0,1],[1,1,0]],
               'corrected_gram':[[str(x) for x in row] for row in m],
               'coordinate_product_weight':'10/3','witness':[1,1,-1],
               'base_affine_residue':4,'perturbed_affine_residue':1,'affine_modulus':8,
               'base_quadratic_floor':3,'perturbed_quadratic_floor':25,
               'base_minimum':4,'perturbed_minimum':33}
with (HERE/'panel.json').open('x') as handle:
    json.dump(panel,handle,indent=2,sort_keys=True);handle.write('\n')
with (HERE/'amplification.json').open('x') as handle:
    json.dump(amplification,handle,indent=2,sort_keys=True);handle.write('\n')
print(json.dumps({'cases':len(panel),'fixed_degree_max':1024,'largest_ambient_dimension':64}))
