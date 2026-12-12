# Exact all-rank half-norm tensor kernel

Freeze this protocol, implementation, checker and deterministic fixture builder
before one 30-second process-group-capped run. Preserve every output and failure.

For a validated integral marked Gram (G,J), dyadic n>=2, dimension rn, define
h(u,v)=sum_k <u,J^k v> zeta^k. Compute the degree-n symmetric dual pairing of
P_u(x,t)=Norm_{K^+/Q} h(x+tu,x+tu) in G direct-sum lambda from

    1/n! sum_j j! [z^j] Norm_{K^+/Q}(
        n^2 r + n(h(u,v)+h(v,u))z/lambda
        + h(u,u)h(v,v)z^2/lambda^2).

Production norms use a signed rational Pfaffian of M_f J0^(n/2); interpolate
the degree-at-most-n profile at 0,...,n by finite differences. Save profiles
and stored coefficient bit sizes. No square root or symmetric tensor allocation.

The independent checker uses real-field multiplication determinants in the
basis 1,zeta^j+zeta^-j (1<=j<n/2), at every interpolation point, checking signs.
For n=2,4 also expand P as q and q^2-2<x,Jx>^2 respectively and contract by
inverse-metric substitution and coefficient factorials. It imports no backend.
For larger n this checks the norm-profile formula, not an independent expansion
of the whole symmetric tensor.

Fixed (n,r) pairs: (2,1),(2,3),(4,1),(4,2),(8,2),(16,2),(32,2).
Each has an invariant integral metric with field/module couplings and an
explicit unimodular written-basis transport. The n=4,r=2 transport has a 40-bit
shear. Transport shifts too. Compute self pairing at lambda=1 and cross pairing
at lambda=1,3/2, checking invariance. Check sample energies, h-values and orbit
Gram determinants against the half-norm square. Require rejection of a corrupted
profile. Include a negative real-field norm control.

These constructed fixtures are free modules. The operation is proved for all
module classes, but this panel supplies no empirical nonfree coverage. It does
not implement product closure, SOS compilation, certificate selection or SVP.
Charge all validation, fixture construction, checking and process startup.
No repeat or larger timing run follows a successful fixed panel.
