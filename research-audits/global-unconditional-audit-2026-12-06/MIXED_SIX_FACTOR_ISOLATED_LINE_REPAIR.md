# A six-factor tensor certificate repairs the isolated pure-ray failure

A fixed mixed product and a compact pointwise SOS correction certify the
complete minimum of a growing dyadic-conductor family. This repairs every
pure-power failure in [the isolated-line audit](ISOLATED_RELATION_PURE_POWER_AUDIT.md).
The dictionary is input-derived for this displayed family; no uniform
capture theorem for arbitrary marked inputs is asserted.

Let E contain Q(i), [E:Q(i)]=m, and use O_E^2 with

    H_M = [ 2M          M(1+i) ]
          [ M(1-i)      2M+1   ],       M>=2.

Write q_M=M q0+q_can(y), where H0=[[2,1+i],[1-i,2]] is q0's Hermitian
matrix. The public word (1,0) has energy B=2M.

## Sharp local certificate

In the linear-first convention set

    f(x,y)=x y (x+y)(x-i y)(x+(1-i)y)((1+i)x+y).

Its zero slopes are infinity, 0, -1, i, -1+i, and (-1+i)/2. They are
conjugated under the opposite Hermitian convention. Put

    u=sqrt(2)(x+(1-i)y/2),       v=y.

Then h0=|u|^2+|v|^2 and exact expansion gives

    f=sqrt(2)(1+i) u v (u^4+v^4)/8.                 (1)

For a=|u|^2, b=|v|^2, S=a+b and w=ab/S^2, 0<=w<=1/4 and

    |f|^2 <= ab(a^2+b^2)^2/16
            = S^6 w(1-2w)^2/16 <= S^6/216,          (2)

since 2/27-w(1-2w)^2=(1-6w)^2(2-3w)/27>=0.
Equality holds at w=1/6 with phase-aligned u^4,v^4. The sharp constant
is therefore 1/216. The ordinary Fock norm is 1/48 and fails at energy
two (64/48=4/3); the corrected constant gives 64/216=8/27<1.

There is also a pure tensor-kernel acquisition AFTER choosing this mixed
product: [same-variable power reacquisition](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md)
gives ||f^2||_B^2=1/7392 and cap-two ratio 128/231<1. Inheriting the old
norm would give (4/3)^2>1. Thus the square's exact compact contraction
already certifies the same cover without a bespoke SOS search.

For I=Im(u^2 conjugate(v)^2), the explicit compact identity is

    h0^6-216|f|^2
      = (1/2)(S^2-6ab)^2(2a^2+ab+2b^2)+54ab I^2.   (3)

This is a weighted SOS: a,b are squared complex-linear norms and
ab=|uv|^2. Its original-variable coefficients are rational. Indeed,
w0=x+(1-i)y/2 gives a=2|w0|^2 and I=Im(2w0^2 conjugate(y)^2).

## Tensor across embeddings and use integrality

P=Norm_(E/Q(i))(f) is Gaussian-integer-valued on O_E^2. Applying (2)
at each relative embedding, then AM--GM to the positive local h0, gives

    |P(x,y)|^2 <= 216^(-m) q0(x,y)^(6m).

If q_M(x,y)<=2M, then q0<=2 and

    |P(x,y)|^2 <= (8/27)^m <1.

Therefore P=0 throughout the candidate ball. No additional value divisor
is needed. The norm and the product vanish only when one of the six
written E-linear factors vanishes. This acquires the six-line cover from
the public metric and public incumbent, with no unknown shortest vector.

The local proof has constant size. Field-norm multiplication/determinant
circuits, the exact rational constant 216^m, input checks and line
intersections have polynomial bit cost in m and log M. Degree 6m is
represented by the six-factor relative-norm circuit. No full degree-6m
coefficient tensor is materialized.

## Exact integral line readout

Gaussian-primitive generators for these lines are

    (1,0), (0,1), (-1,1), (i,1), (-1+i,1), (-1,1+i).

Their coordinate gcds are Gaussian units. Bezout therefore shows that
each line's intersection with O_E^2 is exactly O_E times its generator.
The inherited metric is its rational scalar energy times q_can(z).
The six scalar energies, respectively, are

    2M, 2M+1, 2M+1, 2M+1, 2M+1, 2M+2.

Since O_E's canonical coefficient minimum is one, the cover proves
minimum 2M, attained on the first line only. This gives a witness and
exact child bounds, not only a vanishing polynomial.

The family also has an elementary even-energy solution; it is not a new
hard SVP class. The result proves a stronger certificate mechanism:
six different input-derived factors and a pointwise correction succeed
where every pure power of one correct primitive relation fails. The
product and uniform success constant are proved, not a sampling promise.

The root and proof auditor independently checked all identities, constants
and integral line intersections. The separate exact symbolic verification
is recorded under [six-factor-math-verification](six-factor-math-verification/README.md).
No benchmark or frozen artifact was changed.
