# Independent sparse-tensor audit and constructive repair

The [sparse dictionary processor](SPARSE_TENSOR_DICTIONARY_ACQUISITION.md)
and [recursive tensor-JL construction](SPARSE_RECURSIVE_TENSOR_JL.md) have
been independently checked. They price operations on a written dictionary;
uniform useful capture remains an additional mathematical obligation.

For each fixed support, exact identity quotienting acquires its full
written Gaussian integer image. LLL plus enumeration through the first
vector takes 2^O(t^2) nodes in real dimension at most 2t, polynomial in
written height. It finds a passing vector if one exists. Paired primitive
Schur closure has at most 2t rank increases. Size reduction in the fixed
original metric controls lift heights, preventing an iterated height
exponent. Full integer-valued saturation is a separate priced operation.

The sign-map proof applies to nonsimple intermediate tensors: Re(YY*)
is real PSD, and Hanson--Wright gives the Frobenius-norm tail. Conditional
independence of successive tree maps is valid. Constant-radius nets of
the complex support spans have real dimension at most 2t; the union
bound proves the simultaneous sparse guarantee, including adaptive choices
inside the fixed dictionary. New sketch-dependent columns need another
argument or fresh randomness.

The exact-Gram fallback prices rational LDL, certified square roots, and
identity-preserving dependent-column reconstruction. For rational leaves,
clear common denominators before tree arithmetic; products add heights
and sums then add logarithmic dimension factors. Clearing has polynomial
written cost. Faster recursive features still require charged precision.
Exact kernels validate the final strict bound; a rejected sketch proposal
is not a lattice NO certificate.

## Six mixed factors and a rational local correction

The peer's six-factor repair has an independent direct derivation. In the
linear-first convention put

    q_M=M q0+q_can(y),
    h0=2|x|^2+2|y|^2+2 Re((1+i)x conjugate(y)),
    f=x*y*(x+y)*(x-i*y)*(x+(1-i)*y)*((1+i)*x+y).

Set u=sqrt(2)*(x+(1-i)*y/2), v=y. Pairing opposite factors yields

    h0=|u|^2+|v|^2,
    f=sqrt(2)*(1+i)*u*v*(u^4+v^4)/8.

For a=|u|^2, b=|v|^2 and s=a+b, one has the exact identity

    s^6-216|f|^2
      = (s^2-6ab)^2*(2s^2-3ab)/2
        +(27/2)*ab*((a^2+b^2)^2-|u^4+v^4|^2).       (1)

Here 2s^2-3ab=2a^2+ab+2b^2 and the last bracket equals
|u^2*conjugate(v)^2-conjugate(u)^2*v^2|^2. Thus (1) is a compact
positive-rational-weight SOS/product circuit. Substituting
u=(2x+(1-i)y)/sqrt(2) makes a and u^2 rational-coefficient polynomials;
the square root imposes no extra field assumption even when E=Q(i).

The sharp pointwise constant is 1/216: the squared ratio is bounded by
w(1-2w)^2/16, with w=ab/s^2, and its maximum occurs at w=1/6.
Aligned fourth-power phases attain it. The inherited holomorphic norm
is 1/48. Hence this local Gram correction improves the bound strictly
before tensoring over embeddings.

On O_E^2, [E:Q(i)]=m, Norm_rel(f) is Gaussian-integer-valued. At
q_M<=2M, q0<=2. Relative norms and AM--GM give

    |Norm_rel(f)|^2 <= (8/27)^m < 1.

Every candidate lies on one of the six written E-lines. Each factor has
a unit coefficient, so its evident generator gives the full integral
intersection. The scalar metrics are 2M on y=0, 2M+1 on four lines,
and 2M+2 on (1+i)x+y=0. Canonical coefficient norm has minimum one,
yielding exact minimum 2M and the unique minimum E-line y=0 at every
conductor.

This is an unconditional family theorem, not arbitrary-metric SVP. It
constructively demonstrates the user's idea: mixed tensor factors plus
a local rational correction repair the isolated pure-ray failure. Scoped
pure-product or fixed-Gram obstructions must not be extrapolated to richer
mixed and arithmetic-conditioned certificates.

No numerical experiment or frozen-artifact rerun was used in this audit.
