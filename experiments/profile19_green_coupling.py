"""A direct finite Riesz-block hit on the nonfree PROFILE19 fixture.

Replay: python3 experiments/profile19_green_coupling.py
Dependency: python-flint==0.9.0 (rigorous Arb interval arithmetic).

The included dual basis was computed once by deterministic exact LLL.
This script only replays its exact unimodularity and reduction checks.
It certifies continuum coefficients, a sufficient finite-grid exponent,
and a direct block-encoding hit probability. No grid is enumerated, no
inverse expansion is used, and no uniform drift theorem is claimed.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import hashlib
import json
import sys
import time
import flint

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from binary_nearest_plane import prepare, choices
from exact_svp import energy, ldl
from scalar_schur import congruence, inverse, matrix_vector, transpose
from sunit_probe import determinant
from flint import arb, ctx, fmpq

CACHE = Path(__file__).with_name('profile19_dual_basis.json')
OUT = Path(__file__).with_suffix('.json')
ctx.prec = 512
assert flint.__version__ == '0.9.0', 'Exact replay requires python-flint==0.9.0'


def ceil_q(x):
    x=F(x)
    return -((-x.numerator)//x.denominator)


def ceil_sqrt_q(x):
    x=F(x)
    z=isqrt(x.numerator//x.denominator)
    return z+int(z*z<x)


def inner(g, x, y):
    return sum(a*b for a,b in zip(x, matrix_vector(g,y)))


def support(basis, delta):
    mu, center = prepare(g, basis, delta)
    z = [0]*32
    result = []
    def go(i):
        if i<0:
            result.append(tuple(a+b for a,b in zip(delta,matrix_vector(basis,z))))
            return
        c = center[i]-sum(mu[j][i]*(z[j]-center[j]) for j in range(i+1,32))
        for zi in choices(c):
            z[i]=zi
            go(i-1)
    go(31)
    return result


started = time.monotonic()
probe_path = ROOT/'experiments/profile_cover_probe.json'
base_path = ROOT/'experiments/nonfree_class.json'
certificate_path=ROOT/'experiments/profile_cover_counterexample.json'
probe = json.loads(probe_path.read_text())['records'][-1]
base = json.loads(base_path.read_text())
g = tuple(map(tuple, probe['metric']))
j = tuple(map(tuple, base['action']))
assert congruence(g,j)==g
v = (0,)*8+(-1,)+(0,)*23
delta = (1,)+(0,)*31
assert energy(g,v)==19
anchor_basis = tuple(map(tuple, probe['basis_audits'][6]['kernel_basis']))
anchors = [x for x in support(anchor_basis,delta) if energy(g,x)==23]
assert anchors
a = min(anchors)
ramified=tuple(tuple(int(i==k)-j[i][k] for k in range(32)) for i in range(32))
assert abs(determinant(ramified))==2
ramified_inv=inverse(ramified)
assert any(z.denominator!=1 for z in matrix_vector(ramified_inv,delta))
# Thus K=(1-J)L has index two and K+Z*delta=L: this is the actual M.
ginv = inverse(g)
metric_hash = hashlib.sha256(json.dumps(g).encode()).hexdigest()
cached=json.loads(CACHE.read_text())
assert cached['metric_sha256']==metric_hash
u=tuple(map(tuple,cached['dual_lll_basis']))
print('Replaying the cached exact dual LLL basis; no LLL run.',flush=True)
assert abs(determinant(u))==1
mu,d = ldl(congruence(ginv,u))
assert all(z>0 for z in d)
assert all(abs(mu[i][k])<=F(1,2) for i in range(32) for k in range(i))
assert all(d[i]>=(F(3,4)-mu[i][i-1]**2)*d[i-1] for i in range(1,32))


def pairings(x):
    h=matrix_vector(transpose(u),x)
    p=[]
    for i in range(32):
        p.append(h[i]-sum(mu[i][k]*p[k] for k in range(i)))
    return tuple(p)


def orbit(x):
    result=[]
    for _ in range(64):
        result.append(x)
        x=matrix_vector(j,x)
    assert x==result[0]
    return result


vo,ao=orbit(v),orbit(a)
assert all(vo[t+32]==tuple(-z for z in vo[t]) for t in range(32))
assert all(ao[t+32]==tuple(-z for z in ao[t]) for t in range(32))
pv,pa=list(map(pairings,vo)),list(map(pairings,ao))
pi=arb.pi()
def ball(q):
    return arb(fmpq(q.numerator,q.denominator))


def raw(p):
    integer_nonzero=[i for i,z in enumerate(p) if z and z.denominator==1]
    assert integer_nonzero, 'k != 0 has a first nonzero integral GS pairing'
    if len(integer_nonzero)>1:
        return arb(0),len(integer_nonzero)
    i=integer_nonzero[0]
    m=p[i].numerator
    value=ball(d[i])/(2*pi*pi*m*m)
    if m%2:
        value=-value
    for k,z in enumerate(p):
        if k!=i:
            value*=ball(z).sinc_pi()
    return value,1


records=[]
crossings=[]
for s in range(64):
    terms=[]
    zeros=0
    classifications=[]
    for t in range(32):
        p=tuple(x-y for x,y in zip(pv[(s+t)%64],pa[t]))
        value,count=raw(p)
        terms.append(value)
        zeros+=count>1
        classifications.append(count)
    coeff=sum(terms,arb(0))/32
    pairing=inner(g,vo[s],a)
    crossing=coeff*pairing/(19*23)
    crossings.append(crossing)
    records.append({'witness_rotation':s,'inner_product':str(pairing),
                    'raw_exact_zero_terms_out_of_32':zeros,
                    'raw_integer_nonzero_counts':classifications,
                    'root_average_coefficient_arb':str(coeff),
                    'crossing_arb':str(crossing),
                    'coefficient_certified_nonzero':not coeff.contains(0),
                    'crossing_certified_nonzero':not crossing.contains(0)})
assert crossings[20]>arb(fmpq(-1139,10**9))
assert crossings[20]<arb(fmpq(-1138,10**9))
assert all(abs(value)>arb(fmpq(3,10**11)) for value in crossings if not value.is_zero())

# Direct, finite Riesz block C_U = R^*(F^*diag(U)F tensor I)R.
# Here U=(B/Lcap)*T_average, with the exact tight Babai covering cap.
# Its target entry equals (B/Lcap)*sqrt(q(v)q(a))*crossing.
B=19
D=n=32
Lraw=sum(d,F(0))/4
Lcap=ceil_q(B*Lraw)
assert Lcap==24

# A constructive uniform-grid quadrature bound. Hyperplanes include
# every rational rounding-cell boundary and every cube face. Root
# averaging adds these boundaries; no minimum-boundary terms occur.
Jmax=max(abs(z) for row in j for z in row)
Jpowentry=(D*Jmax)**(2*n)
uinv=inverse(u)
assert all(z.denominator==1 for row in uinv for z in row)

# The unrounded GS target coefficient is mu^T U^-1 xi. In particular
# bounding U^-1 xi alone would omit later-target terms in Babai's
# backwards recursion. Every rotated xi-coordinate has magnitude at
# most D*Jpowentry on the original unit cube.
target_rows=tuple(tuple(sum(mu[k][i]*uinv[k][col] for k in range(i,D))
                        for col in range(D)) for i in range(D))
Ui=[D*Jpowentry*sum(abs(z) for z in row) for row in target_rows]
Zi=[0]*D
for i in reversed(range(D)):
    Zi[i]=ceil_q(1+Ui[i]+sum(abs(mu[k][i])*Zi[k] for k in range(i+1,D)))
output_count=1
for z in Zi:
    output_count*=2*z+3
hyperplanes=2*D+(2*n)*2*D*output_count
Umax=max(abs(z) for row in u for z in row)
Ginvmax=max(abs(z) for row in ginv for z in row)
residual_bound=D*Jpowentry+D*Umax*max(Zi)
M1=ceil_q(2*D*D*Jpowentry*Ginvmax*residual_bound)
k_l1=max(sum(abs(x-y) for x,y in zip(w,a)) for w in vo)
quadrature_bound=D*M1+8*Lraw*k_l1+2*Lraw*(D+2)*hyperplanes
scaled_quad=ceil_q(10**6*quadrature_bound)
h_quad=scaled_quad.bit_length()

# Guard every true vector of energy <=23, including the source anchor
# and all rotations of the shortest witness. N=2^h is only specified;
# the N^D grid is never constructed or enumerated.
coordinate_guard=max(ceil_sqrt_q(23*ginv[i][i]) for i in range(D))
h_guard=max(2,(2*coordinate_guard).bit_length())
h=max(h_quad,h_guard)
assert 10**6*quadrature_bound < 2**h
assert 2*coordinate_guard < 2**h

# The interval certificate at rotation20 gives |continuum crossing|>
# 1138/10^9. The Fourier coefficient error <=10^-6 yields this finer
# lower bound on its finite-grid counterpart, before taking a coarser
# simple bound for the stated probability.
s=20
assert inner(g,vo[s],a)==7
assert all(z.denominator==1 for z in matrix_vector(ramified_inv,tuple(x-y for x,y in zip(vo[s],delta))))
assert all(z.denominator==1 for z in matrix_vector(ramified_inv,tuple(x-y for x,y in zip(a,delta))))
continuum_cross_lower=F(1138,10**9)
coefficient_error=F(1,10**6)
cross_error=F(7,19*23)*coefficient_error
finite_cross_fine_lower=continuum_cross_lower-cross_error
finite_cross_lower=F(1138,2*10**9)
assert finite_cross_fine_lower>finite_cross_lower>0
direct_probability=(F(B,Lcap)**2)*(19*23)*(finite_cross_lower**2)
assert direct_probability==F(51075564077,576000000000000000000)

# The unified j=1 Riesz block uses F_Q=sqrt(B/2)*Q^-1/2:
# W1=(1/2)F_Q C_U F_Q, W1(v,a)=(B^2/(4Lcap))*crossing_finite.
# This is still a direct block, with no inverse-series cancellation.
w1_probability=F(B**4*1138**2,64*Lcap**2*10**18)
assert w1_probability==F(42192857281,9216000000000000000000)
geometric_j1_weight=F(3,4)
average_chart_choice_weight=F(1,2)
w1_weighted_probability=geometric_j1_weight*average_chart_choice_weight*w1_probability
walk_k1_probability=4*w1_probability

# Even a complete block implementation with operator error <=10^-6
# retains the same deliberately loose probability lower bound. Use
# sqrt(437)>20 to verify its amplitude margin by rational arithmetic.
block_error=F(1,10**6)
assert F(B,Lcap)*20*(finite_cross_fine_lower-finite_cross_lower)>block_error
assert F(B*B,4*Lcap)*(finite_cross_fine_lower-finite_cross_lower)>block_error

output={'scope':'One PROFILE19 E23 to min19 DIRECT finite Riesz-block hit; not a uniform drift theorem or inverse argument.',
        'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'profile_probe_sha256':hashlib.sha256(probe_path.read_bytes()).hexdigest(),
        'base_sha256':hashlib.sha256(base_path.read_bytes()).hexdigest(),
        'primitive_certificate_sha256':hashlib.sha256(certificate_path.read_bytes()).hexdigest(),
        'primitive_gap_dependency':'profile_cover_counterexample.md and its existing nonfree minimum/kernel certificates',
        'primitive_threshold_B':19,'certified_primitive_kernel_lower_bound':20,
        'actual_M_equals_L_verified_by_index_two_and_delta':True,
        'dual_basis_cache':str(CACHE.relative_to(ROOT)),'dual_basis_cache_sha256':hashlib.sha256(CACHE.read_bytes()).hexdigest(),
        'dual_basis_computed_once_previously':True,'lll_runs_in_this_replay':0,'arb_precision_bits':ctx.prec,
        'python_flint_version':flint.__version__,
        'dependency':'python-flint==0.9.0',
        'witness':v,'witness_energy':19,'anchor':a,'anchor_energy':23,
        'raw_formula':'d_i*(-1)^m/(2*pi^2*m^2)*prod_{j!=i}sinc_pi(p_j), exactly zero for >=2 nonzero integral p_j',
        'root_average_uses_evenness_pairing':True,'records':records,
        'any_certified_nonzero_crossing':any(r['crossing_certified_nonzero'] for r in records),
        'all_nonzero_crossings_abs_strictly_above':'3/100000000000',
        'rotation20_rational_enclosure':['-1139/1000000000','-1138/1000000000'],
        'direct_finite_riesz_block':{
            'target_rotation':s,'target':vo[s],
            'source_and_target_in_original_primitive_coset_verified':True,
            'matrix_entry_identity':'C_U(v,a)=(B/Lcap)*sqrt(19*23)*crossing_finite',
            'B':B,'tight_raw_cap':str(Lraw),'scaled_cap_ceiling_L':Lcap,
            'Fourier_coefficient_error_bound':str(coefficient_error),
            'finite_crossing_abs_strict_lower_bound':str(finite_cross_lower),
            'finite_crossing_abs_finer_strict_lower_bound':str(finite_cross_fine_lower),
            'joint_herald_and_target_probability_strict_lower_bound':str(direct_probability),
            'block_operator_error_allowed':str(block_error),
            'same_probability_lower_bound_survives_block_error':True,
            'inverse_perturbation_or_Neumann_series_used':False},
        'unified_W1_and_walk_k1':{
            'F_Q_definition':'sqrt(B/2)*Q^(-1/2), zero at zero',
            'W1_definition':'(1/2)*F_Q*C_U*F_Q',
            'target_entry_identity':'W1(v,a)=(B^2/(4*Lcap))*crossing_finite',
            'W1_joint_target_probability_strict_lower_bound':str(w1_probability),
            'W1_probability_formula':'B^4*1138^2/(64*Lcap^2*10^18)',
            'geometric_j1_branch_weight':str(geometric_j1_weight),
            'average_chart_pool_choice_weight':str(average_chart_choice_weight),
            'joint_with_both_explicit_branch_choices_strict_lower_bound':str(w1_weighted_probability),
            'walk_k1_target_entry_identity':'(1/2)*F_Q*(2*C_U-I)*F_Q has off-diagonal entry 2*W1(v,a)',
            'walk_k1_joint_target_probability_strict_lower_bound':str(walk_k1_probability),
            'same_W1_probability_bound_survives_full_block_operator_error':str(block_error)},
        'constructive_grid':{
            'grid_is_N_equals_2_power_h':True,'h':h,'h_quadrature':h_quad,'h_guard':h_guard,
            'position_register_qubits_D_times_h':D*h,
            'grid_enumerated':False,'record_N_explicitly':False,
            'guard_energy':23,'coordinate_guard':coordinate_guard,
            'all_true_energy_le_23_vectors_are_unwrapped':True,
            'all_64_target_coefficient_errors_strictly_below_1e_minus_6':True,
            'GS_target_coefficient_matrix':'mu^T * U^-1',
            'rotation_entry_bound_bits':Jpowentry.bit_length(),
            'max_backward_output_coordinate_bound_bits':max(Zi).bit_length(),
            'candidate_output_count_bits':output_count.bit_length(),
            'hyperplane_count_bound_bits':hyperplanes.bit_length(),
            'coordinate_gradient_bound_bits':M1.bit_length(),
            'scaled_quadrature_bound_ceiling_bits':scaled_quad.bit_length(),
            'max_target_frequency_l1':k_l1,
            'quadrature_bound_formula':'D*M1+8*Lraw*||k||1+2*Lraw*(D+2)*H',
            'hyperplane_bound_formula':'2*D+(2*n)*2*D*product_i(2*Zi+3)'},
        'elapsed_seconds':time.monotonic()-started}
OUT.write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps({'report':str(OUT.relative_to(ROOT)),'anchor':a,
                  'certified_nonzero_crossings':sum(r['crossing_certified_nonzero'] for r in records),
                  'rotation20_rational_enclosure':output['rotation20_rational_enclosure'],
                  'finite_grid_h':h,'direct_joint_probability_lower_bound':str(direct_probability),
                  'W1_joint_probability_lower_bound':str(w1_probability),
                  'elapsed_seconds':output['elapsed_seconds']}),flush=True)
