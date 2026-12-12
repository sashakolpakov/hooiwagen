# The retained graph bank is already the full quadratic integer-valued image

Full physical-value saturation does not enlarge the three-column
relative-norm bank on the retained dense graph. A unit coefficient
minor proves this directly. Consequently its verified strict-test
floor remains valid for the ENTIRE integer-valued polynomial lattice
in that fixed quadratic span, not only for separately primitive
columns.

## Read-only certificate from the saved graph record

Source: [normalized case 2](../../../code/research-audits/global-unconditional-audit-2026-12-06/normalized-norm-relation-acquisition/run/case_2.json),
at result.relative.result.columns and monomials. The read-only file
SHA-256 is

    16581a956709e6c5d4000a21d8e98e26837be132507f4c8776e342eab5bf96e9

Call its three primitive Gaussian polynomials P0,P1,P2. In the saved
eight integer input coordinates, the following monomial coefficients
are exactly:

| Monomial | P0 | P1 | P2 | Zero-based saved row |
|---|---:|---:|---:|---:|
| x0^2 | 1 | 0 | 0 | 0 |
| x0*x2 | 0 | -1 | 0 | 2 |
| x2^2 | 0 | 0 | 1 | 15 |

The displayed Gaussian coefficient minor has determinant -1. If
c0*P0+c1*P1+c2*P2 with c_j in Q(i) is Gaussian-integer-valued, the
[homogeneous quadratic characterization](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md)
forces its physical monomial coefficients to be Gaussian integers.
The three displayed coefficients are c0,-c1,c2. Thus every c_j already
belongs to Z[i]. Conversely the saved P_j have Gaussian-integral
coefficients. Therefore, exactly,

    Int(span_(Q(i)){P0,P1,P2})
         =Z[i]*P0 + Z[i]*P1 + Z[i]*P2.                 (1)

No normal-form run, polynomial search, or optimizer rerun is needed
to prove (1). It follows from three existing coefficient rows.

## The strict-test consequence and its precise scope

The [independently checked frozen panel](normalized-norm-relation-acquisition/README.md)
has cap 5 and reports

    cap^2 * min(Gram--Schmidt squared lengths)=125/92>1.

In its integral realification basis, the last nonzero coefficient of
any nonzero integer combination gives squared norm at least the
smallest Gram--Schmidt value. By (1), this applies to every
Gaussian-integer-valued polynomial in the full quadratic span.
Consequently no member of that complete span passes the current
strict Cauchy test, and that test cannot initiate zero-lock closure.

This strengthens the fixed-bank certificate, while remaining scoped
to its declared polynomial space, kernel and cap. A different space,
same-variable mixed products, higher degrees, arithmetic constraints
or stronger reference can change the conclusion. It is not an
exact-SVP lower bound or an obstruction to those changes.

More generally, an integral coefficient matrix with a unit maximal
minor already spans the full coefficientwise integral lattice in its
rational span. In homogeneous degree two this is also the full
integer-valued lattice. Without such a minor, saturation can still
be complete; absence of this sufficient certificate is not a failure
certificate.

Only the saved coefficients and file hash were read. No frozen
experiment or archived artifact was changed or rerun.
