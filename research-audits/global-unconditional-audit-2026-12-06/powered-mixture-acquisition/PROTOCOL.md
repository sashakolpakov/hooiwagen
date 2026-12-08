# Fixed exact powered-mixture acquisition control

One execution, 120 seconds including startup. No old optimizer or checker
is run. Freeze this protocol and check.py before execution; retain any
failure or timeout rather than changing the source and rerunning it.

Use E=Q(i), H=[[2,1+i],[1-i,2]], B=2 and
f=xy(x+y)(x-iy)(x+(1-i)y)((1+i)x+y). The two supplied columns are
P1=f+x^6, P2=x^6. Search Gaussian integer coefficients for powers d=1,2.
Build exact coefficient norm polynomials. Derive the exhaustive coefficient
box from the Jensen ellipsoid kappa_1<7/64 and inverse-Gram diagonal.
Record every strict passing vector and its rational span. Success is not
required to write the report; internal inconsistency is a failure.

Acquire norms in the diagonal chart a=x+(1-i)y/2,b=y with metric
2|a|^2+|b|^2. Independently check every base/power product-Gram entry by
original inverse-metric monomial contractions. Check the six-factor square
constant, four rounded-graph power ratios and nonconvex projection example.
All polynomial coefficients and search comparisons are exact rationals.

This is complete coefficient enumeration for one tiny instance, not an
implementation of the general convex integer optimizer, arbitrary-input
SVP, or a quantum experiment. Auditor reviewed this proposal before run.
