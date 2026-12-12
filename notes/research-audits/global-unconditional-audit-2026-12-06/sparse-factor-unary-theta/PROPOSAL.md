# Sparse spectral recognition and canonical theta transfer

New fixed experiment; public input is only integral `G,J`. No archived minimum, ideal basis, short word, spectral factor, class order, or old runner enters the solver.

## Panel

In order: the sole unary child's `gram,action` from arithmetic-rounded-products/run/case_{1,4,5,6}.json; `I_2` and `3I_2` with standard negacyclic action; degree-eight and degree-32 multiplication Grams of `h=1+t+t^2`, `t=zeta+zeta^-1`, with standard action. Only matrix fields are copied. Source hashes and inherited process costs are recorded separately. No new LLL or shear.

## Operations

Validate integral symmetric positive `G`, integral `J`, `J^n=-I`, and invariance. Select the first least-energy written basis vector, energy `K`, and acquire its orbit matrix `C` and autocorrelation `alpha`. Spectral budget is `K<=3`; larger `K` declines.

For `n>=4,K=3`, the odd sum of odd-index real-basis autocorrelation coefficients is an input-only dyadic norm obstruction. The reviewed low-energy classification then excludes energies one and two. Record this exact-minimum-three branch separately from canonical recognition.

Otherwise enumerate all coefficient-norm-`K` integral cyclotomic words modulo root-of-unity phase. For `K<=3`, all nonzero coefficients are ±1; phase fixes one +1 coefficient at index zero. Test `beta*bar(beta)=alpha` exactly. A found factor gives `B=M_beta C^-1`; verify `B^T B=G` and scalar action. A miss is only a decline.

If the newly acquired basis B is coefficientwise integral, enumerate ALL ordinary integral coefficient words of norm at most K-1 (at most two), testing exact membership by B^-1. This covers every candidate without a unitary assumption or numerical index. Otherwise, only for integral unimodular scalar-stable lattices, call pinned generic-unitary-theta/solver.py::theta_from_basis through `K-1`. Preflight intersection index before quotient allocation and require `N<=512`. Other nonunitary input, excess index, recognition miss, and timeout remain unresolved. A complete prefix plus the selected original basis word certifies the minimum.

## Verification and limits

Independent checker imports neither producer nor pinned theta solver: source bindings, complete bounded factor search, local gate, embedding identities, witnesses; complete coefficient shells for integral B; otherwise all denominator cosets with exact coordinate-cost/full-syndrome transfer and no orbit shortcut. Tiny Gaussian controls also use direct boxes.

Eight worker process groups: 20 seconds each including startup. Independent checker: 45 seconds. Aggregate: 220 seconds including fixture construction and verification. Exclusive atomic phase records preserve partial work. Seal once, run once, retain failures and version repairs. No experiment arithmetic has run.

Recognition costs `n^{O(K)}` and can decline even on canonical lattices. Theta cost depends polynomially on numerical `N`, not `log N`. This does not prove a uniform quasipolynomial SVP bound.
