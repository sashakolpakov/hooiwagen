# A coefficient conic reads out a subfield ratio

An acquired mixed relation can reveal a smaller field of projective
ratios even when it does not factor into a finite union of norm columns.
This is an exact nonlinear descent; it retains the coupled metric and
original-lattice membership rather than assuming tensor separability.

Let E=Q(zeta_8), zeta_8^2=i, and write z1=a+zeta_8 b and z2=c+zeta_8 d
with a,b,c,d in Q(i). The coefficients of Norm_(E/Q(i))(z1-Z z2) are

    A0=a^2-i b^2,    A1=-2ac+2i bd,    A2=c^2-i d^2.

Direct multiplication gives

    A0 A2-A1^2/4=-i(ad-bc)^2.                        (1)

If a certified relation makes the left side zero on every through-B word,
then ad-bc=0 on those words. For z2 nonzero this is exactly z1/z2 in Q(i);
z2=0 gives infinity. The division A1/2 is justified by the displayed
integral formula on the free chart, not by arbitrary coefficient division.

## Exact rank-one readout

In O_E^2 the matrix [[a,b],[c,d]] is Gaussian-integral. Every nonzero such
matrix of determinant zero factors as u v^T with u,v in Z[i]^2: divide
a nonzero column by its Gaussian coordinate gcd, then use a Gaussian
Bezout row to recover each column's integral scalar. All these operations
have polynomial bit cost. The word becomes

    (z1,z2)=(u1,u2)(v1+zeta_8 v2).                   (2)

For an arbitrary acquired rational module chart, clear a common denominator
D and apply the same argument to D times this matrix. Substitute (2)/D
into the original inverse lattice basis and RETAIN its explicit bilinear
integrality conditions. Acquiring these equations is polynomial in written
size. Factoring a supplied word is polynomial; selecting the unknown
factor pair is a further optimization problem.

With the Gaussian Hermitian Gram G on coordinates (a,b,c,d), the exact
restricted objective in the linear-first convention is

    q(u,v)=(u tensor v)^T G conjugate(u tensor v).    (3)

This is a positive coupled biquadratic. Ring invariance does not itself
make G a Kronecker product. Recognize a separable branch by taking its
first positive diagonal two-by-two block B and testing whether every
block is a Gaussian-rational scalar multiple of B. If so, G=A tensor B
with A,B positive Hermitian. Also verify the integral lattice is the
declared tensor-product module by integer normal forms. Only with BOTH
metric and lattice factorization do the existing binary Gaussian minimum
algorithms immediately optimize (3) and return a simple tensor witness.
This is a recognized use of the existing Gaussian minimum-product theorem,
not new unrestricted coverage. Solving each conditional factor problem
separately does not establish joint optimization for a coupled G.

## Tower extension and scope

Over any characteristic-zero field F, for E=F(eta), eta^2=delta, the
coefficients B_j of Norm_(E/F)(z1-Z z2) satisfy

    B0 B2-B1^2/4=-delta(ad-bc)^2.

Thus a zero certificate descends the projective ratio from E to F.
When F is a growing cyclotomic field, integral factorizations may require
fractional-ideal factors; O_F need not be a PID. The Gaussian integral
factorization cannot be transferred unchanged. Rational field arithmetic
and exact original-module membership remain available.

Even for F=Q(i), this relation contains infinitely many E-lines, one for
each Gaussian-rational ratio, and spans E^2. It does not alone supply a
finite proper-line cover or an ordinary lower-rank SVP child. Its useful
output is the exact lower-field ratio and rank-one tensor constraint (2),
with the metric and arithmetic coupling kept explicit. Additional
certified structure is required to finish global search from that output.

No numerical experiment or frozen artifact was changed.
