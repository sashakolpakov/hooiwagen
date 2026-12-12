# Exact signs with one shared reference-root interval

This implementation note specializes the standard signed-remainder
Sturm--Tarski argument to the
[intrinsic unary sharp gate](EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md).
It introduces no candidate arithmetic or experiment. The structural
theorem keeps every comparison in the original real field; the present
method decides its signs without refining an interval separately for
each comparison.

The signed-remainder formula and certificate-based algebraic sign
decisions are standard; see Li, Passmore and Paulson,
[Deciding Univariate Polynomial Problems Using Untrusted Certificates
in Isabelle/HOL](https://link.springer.com/article/10.1007/s10817-017-9424-6),
Sections 5--6. The new use here is its composition with the original-field
reduction, rather than any new claim about Sturm--Tarski theory.

Let p be the monic irreducible minimal polynomial of
theta=zeta+zeta^(-1), and let rational l<r isolate the distinguished
largest real root. An ordinary Sturm certificate for p,p' verifies
exactly one root in (l,r), no root between r and two, and nonroot
endpoints. For the dyadic real field, p has all its roots in (-2,2).
The same interval serves every coefficient comparison in the operation.

Represent a field element as g(theta), with rational polynomial g
reduced to degree less than d=degree(p). If g is the zero polynomial,
its sign is exactly zero. Otherwise p and g are coprime, and p is
separable. Construct the signed remainder sequence beginning with

    f_0=p,
    f_1=remainder(p'*g,p),
    f_(i+1)=-remainder(f_(i-1),f_i).

The first remainder is nonzero. Each nonzero term may be multiplied
by a POSITIVE rational number to control coefficient content. An
arbitrary monic normalization can reverse signs and is not allowed.
The last term is a nonzero constant. In particular the starting
polynomial is p'*g, not p*g'.

For a rational endpoint t, evaluate all f_i(t) exactly, delete zero
entries, and let V(t) count adjacent sign changes. Then

    sign(g(theta)) = V(l)-V(r).

For nonzero g the result is necessarily +1 or -1. To verify the
identity directly, internal zeros of the sequence do not change V:
their two neighbors have opposite signs by the negative-remainder
identity. At a root alpha of p, the first term changes with p'(alpha)
and the second has sign p'(alpha)*g(alpha). The drop in V is therefore
sign(g(alpha)). There is exactly one such root in the interval.
Deleting internal endpoint zeros gives the same limiting variation.

An independent checker need not replay polynomial division. Retain
the rational quotients and positive scale constants witnessing

    p'*g = q_0*p + c_0*f_1,                 c_0>0,
    f_(i-1) = q_i*f_i - c_i*f_(i+1),        c_i>0.

Check these polynomial identities, strict degree decreases, the final
nonzero constant, and all rational endpoint signs. Together with the
shared root-isolation certificate, they prove the declared sign.
Zero comparisons carry the exact reduced zero vector instead.

The same construction with g=1 certifies ordinary root counts. A
deterministic bisection retaining the rightmost occupied interval
acquires the common reference interval; its refinement is charged.
No numerical comparison of candidate values is used to choose it.

Euclidean or subresultant signed-remainder computations over Q have
polynomial bit complexity in d and the written coefficient height.
Primitive normalization by positive content is available, and exact
rational identities make the resulting certificate independently
checkable. The implementation must charge coefficient growth and all
sequence construction/checking; it must not describe only degree or
endpoint count as its total cost.

For the proposed degree-32 unary operation, the shared real polynomial
has degree sixteen. Each row needs eight branch signs and one normalized
product sign, with exact zero shortcuts. Equality and arbitrarily small
nonzero comparisons are handled algebraically. An external process
timeout remains an incomplete computation, never a mathematical
refusal or an implicit numerical decision.

Derived and written by the parent. Independent review pending. No
producer, checker, interval calculation or candidate evaluation was run.
