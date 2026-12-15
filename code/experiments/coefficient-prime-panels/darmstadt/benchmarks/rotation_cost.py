"""Verify the cost of covering complete rotation orbits in the official rank-256 ideal."""
import argparse
import gzip
import json
import math
import resource
import time
import subprocess
import sys
from pathlib import Path

from flint import ctx, fmpz_mat

from rotation_suffix import MASS_SCALE, ceil_div, fourier_masses

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from count_panel import numbers
from triangular_bound import GSO_SCALE, squared_gso_bounds, theta_products

CAP = 31_360_003
SCALE = 1024


def check_weights(table, weights):
    assert len(table) == len(weights) and all(isinstance(k,int) and k > 0 for k in weights)
    peak = max(sum(w*v for w, v in zip(weights, column)) for column in zip(*table))
    assert peak <= MASS_SCALE * SCALE
    return peak


def fit(table, lengths, temperatures):
    """Propose rational weights. The integer column sums certify any proposal."""
    import numpy as np
    from scipy.optimize import minimize
    from scipy.special import logsumexp

    n = len(lengths)
    ng = 32
    groups = np.arange(n)*ng//n
    matrix = np.asarray(table,dtype=float).T/MASS_SCALE
    load = np.array([matrix[:,groups==j].sum(axis=1) for j in range(ng)]).T
    k = np.array(temperatures)
    base = np.outer(k,np.array(lengths)/(GSO_SCALE*CAP))
    valid = np.triu(np.ones((n,n),dtype=bool))

    def objective(group_weights):
        w = group_weights[groups]
        u = base*w
        small = (u < np.pi)
        v = np.where(small,np.pi**2/u,u)
        tail = np.exp(-3*v)
        a = 2*np.exp(-v)/(1-tail)
        h = np.log1p(a)+np.where(small,0.5*np.log(np.pi/u),0.)
        h_slope = -a/(1+a)*(1+3*tail/(1-tail))*v
        grad = np.where(small,-0.5-h_slope,h_slope)/w
        profiles = k+(h*valid).sum(axis=1)
        total = logsumexp(profiles)
        gradient = (np.exp(profiles-total)[:,None]*valid*grad).sum(axis=0)
        return total,np.bincount(groups,weights=gradient,minlength=ng)

    res = minimize(objective,np.full(ng,.99),jac=True,method="SLSQP",
                   constraints=[dict(type="ineq",fun=lambda w:1-load@w,jac=lambda w:-load)],
                   bounds=[(.02,16.)]*ng,options=dict(maxiter=75,ftol=1e-8))
    proposal = res.x[groups]
    # Normalize the result even if the numerical optimizer stopped early.
    weights = [max(1,math.floor(SCALE*w/(max(1.,max(matrix@proposal))*1.00001))) for w in proposal]
    check_weights(table,weights)
    return weights


def shallow_trials(descriptor, radii, weights, kernel):
    """Count all signed-pair representatives of the last three-coordinate tests."""
    runs = {}
    for name, cap in radii.items():
        form = descriptor[-3:]
        if name == "fitted":
            weighted = []
            for line, w in zip(form, weights[-3:]):
                diagonal, _, shifts = line.partition(" ")
                weighted.append(f"{int(diagonal)*w//SCALE} {shifts}")
            form = weighted
        payload = f"3 {cap} 1200\n" + "\n".join(form) + "\n"
        start = time.monotonic()
        cpu = resource.getrusage(resource.RUSAGE_CHILDREN)
        run = subprocess.run([kernel.resolve()], input=payload, stdout=subprocess.DEVNULL,
                             stderr=subprocess.PIPE, text=True, check=True, timeout=1260)
        done = resource.getrusage(resource.RUSAGE_CHILDREN)
        status, nodes, leaves, timer = run.stderr.splitlines()[0].split()
        assert status == "complete"
        runs[name] = dict(cap=cap, nodes=int(nodes), signed_pairs_including_zero=int(leaves),
                          wall_seconds=time.monotonic()-start, kernel_seconds=float(timer),
                          cpu_seconds=done.ru_utime+done.ru_stime-cpu.ru_utime-cpu.ru_stime)
    return runs


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance",type=Path)
    parser.add_argument("form",type=Path,help="compiled bounded_form.c")
    parser.add_argument("cholesky",type=Path,help="compiled triangular_cholesky.c")
    parser.add_argument("--refit",action="store_true",help="fit new weights with scipy before exact verification")
    parser.add_argument("--receipt",type=Path,default=HERE/"rotation-cost.json")
    parser.add_argument("--prefix-kernel",type=Path,help="also count all suffixes at depth three in the integer walker")
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec=128
    basis=HERE.parent/"hnf-bkz40.fplll.gz"
    lengths,precision,digest=squared_gso_bounds(args.instance,basis,args.cholesky.resolve())
    rows=[numbers(line) for line in gzip.decompress(basis.read_bytes()).splitlines() if numbers(line)]
    matrix=fmpz_mat(rows)
    gram=(matrix*matrix.transpose()).tolist()
    payload="256\n"+"\n".join(" ".join(map(str,r)) for r in gram+rows)
    result=subprocess.run([args.form.resolve(),"--affine"],input=payload,text=True,capture_output=True,check=True)
    desc=result.stdout.splitlines()
    assert len(desc)==512
    readings=[list(map(int,r.split())) for r in desc[256:]]
    table=fourier_masses(readings)
    s=148
    mass=max(sum(column) for column in zip(*table[-s:]))
    radius=ceil_div(mass*CAP,MASS_SCALE)
    assert radius==20_254_542
    # Each orbit has a word with q<=B and suffix squared norm <=C.
    # Their convex combination also costs at most B.
    mix=[radius+(3*CAP if i>=256-s else 0) for i in range(256)]
    suffix=theta_products([v*w for v,w in zip(lengths,mix)],4*radius*GSO_SCALE,CAP)
    if args.refit:
        result=suffix
        passes=[]
        best=None
        for i in range(3):
            weights=fit(table,lengths,result['depth_temperature_k'])
            result=theta_products([v*w for v,w in zip(lengths,weights)],GSO_SCALE*SCALE,CAP)
            score=result['total_nodes_less_than_2_to']
            passes.append(score)
            if best is None or score<best[0]:
                best=(score,weights)
        weights=best[1]
    else:
        weights=json.loads(args.receipt.read_text())['weights']
        passes=None
    bound=theta_products([v*w for v,w in zip(lengths,weights)],GSO_SCALE*SCALE,CAP)
    outcome=dict(basis_sha256=digest,cap=CAP,precision=precision,suffix_dimension=s,
                 suffix_mass_upper_numerator=mass,suffix_mass_denominator=MASS_SCALE,suffix_cap=radius,
                 suffix_combination_weight="3/4",maximum_weighted_mass_numerator=check_weights(table,weights),
                 weighted_mass_denominator=MASS_SCALE*SCALE,weight_scale=SCALE,weights=weights,
                 **bound)
    if passes is not None:
        outcome["fit_node_exponents"]=passes
    outcome['suffix_only_node_exponent']=suffix['total_nodes_less_than_2_to']
    outcome['suffix_only_leaf_exponent']=suffix['leaf_count_less_than_2_to']
    if args.prefix_kernel:
        outcome["three_coordinate_counts"]=shallow_trials(
            desc[:256], {"ordinary":CAP, "suffix":radius, "fitted":CAP}, weights,args.prefix_kernel)
    print(json.dumps(outcome,indent=2))


if __name__=="__main__":
    main()
