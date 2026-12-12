# One integer congruence on bounded digits for the primal radix graph

Alexander Kolpakov

At every fixed source ring rank r, the two-block binary radix graph gives an exact original first-minimum algorithm on one scalar homogeneous congruence in 2D integer digits. Its objective is the sum of their squared values. Here D=rn is the source's ordinary dimension. The least digit energy is at most 2g²B, where B is the coefficient source's incumbent and g is the compiler's amplification. This bound avoids the factor Q² from clearing every physical coordinate by the full public modulus Q. The carry computation below gives an input-measured running time. [Binary radix and scales](UNRESTRICTED_BINARY_RADIX_ENDPOINT.md) · [Exact public graph reconstruction](BINARY_RADIX_GRAPH_RECOVERY.md)

## Transforming both physical blocks

Let S be the signed D-cycle in interleaved coordinates, F=bI−S, Q=b^D+1, and χ(x)=Σ b^j x_j mod Q. Its kernel on Z^D is FZ^D. The written graph consists of y=F⁻¹x, x∈Z^D, and z−Hy∈Z^D. The integer R-linear matrix H has the form mF+T, where C={x∈Z^D : mx∈Z^D}, dm is integral, and ||T−gI||≤D/2+N in operator norm. Use the compiler's d,B,g,N,b. In particular b>10d g²(B+1).

All data needed to construct the scalar congruence are also recoverable from the ordered endpoint steps. The public reconstruction gives Y=M+A with YF integral, T=AF, C={x : Mx∈Z^D}, and z−Yx∈Z^D as the physical congruence. Take H=YF and m=M. Then H=mF+T and dm is integral. The centered public Y has entries in [−1/2,1/2], and ||A||≤(g+D/2+N)/(b−1)<1/2, so ||m||≤D. The source compiler's own centered m obeys this bound as well.

Set w=Hx+F(z−Hy). The map (y,z)↦(x,w) is an exact bijection onto

\[
   \Lambda=\{(x,w)\in\mathbb Z^D\times\mathbb Z^D:\ \chi(w-Hx)=0\pmod Q\}.
\]

The inverse takes y=F⁻¹x and z=Hy+F⁻¹(w−Hx). Testing the displayed equation is exactly testing that the last term is integral. Thus the public row is (−χH,χ). The dot product with the original cyclic generator tests a dual constraint. The distinction matters in general rank because H and S can fail to commute. At r=1 the transform reduces to w=Fz and gives the scalar multiplier formulation directly.

## Every digit optimizer recovers an original minimizer

For any integral pair in Λ put v=z−Ty. The inverse above gives v=mx+F⁻¹(w−Hx)∈d⁻¹Z^D and

\[
   w=Ex+Fv,\qquad E=H-Fm=T-(mS-Sm).
\]

Consequently ||E−gI||≤5D/2+N, regardless of whether the source module is free. Every x∈C has a feasible digit lift (x,Ex), since its physical lift has v=0. With ε=1/[100(B+1)], the compiler's choice of g gives (1+||E−gI||)/g≤ε. Therefore

\[
 (1-\epsilon)^2\|x\|^2\ \le\ \frac{\|x\|^2+\|Ex\|^2}{g^2}
 \ \le\ (1+\epsilon)^2\|x\|^2 .
\]

A shortest source vector gives a nonzero digit competitor at energy at most (1+ε)²g²μ(C)<2g²B. Throughout this whole digit cap, ||v||≤√(2B)g(1+||E||)/(b−1)<1/d by the scale inequality. It follows that v=0, x∈C and w=Ex. A nonzero digit pair therefore has x≠0. Comparing a least digit pair with the competitor gives ||x||²≤((1+ε)/(1−ε))² μ(C)<μ(C)+1. Its integral squared norm must be exactly μ(C). The coefficient reduction's back-map returns an original shortest vector for arbitrary input Gram and mark.

This conclusion concerns the original source. Different shortest source words can receive different physical and digit energies. The two refinements can in principle select different ties. At rank one the singular values of F give an extra one-grade bound that places every physical winner on the first digit shell. [Unary exact tie inclusion](SPARSE_SYNDROME_FIRST_MINIMUM.md#a-single-congruence-for-the-actual-two-track-radix-graph)

## Charging the search

Encode the public row (−χH,χ) in signed binary digits mod Q, allowing −1 for Q−1, and set ℓ=log₂(Q−1). Use the exact integral carry cycle from the binary-radix note. As variables are introduced, the future digit sums depend on past choices only through their readings on a basis of the remaining binary coefficient rows restricted to introduced variables. Write ρ for the maximum rational rank of these submatrices in the chosen reading order. Rational elimination computes it from the actual row. For a digit cap U, each reading and each carry has magnitude at most K=ceil(sqrt(2DU)). The seam and current carry take two additional positions. Each new variable tries all integers of magnitude at most floor(sqrt(U)) and is charged once. All rejected choices are included.

The resulting exact search takes at most
\[
   (2D+\ell)(2K+1)^{\rho+2}(2\lfloor\sqrt U\rfloor+1)
   \operatorname{poly}(\beta)
\]
bit operations for written input length \(\beta\). One may use U=ceil(2g²B) when the source is supplied, or double U until the first successful complete search on the public congruence. Doubling ends at less than twice the least digit energy, and includes all failed caps. This gives strict quasipolynomial time times a fixed polynomial in input length β when (ρ+3)log(2+DU)=O_r(log² n+log β). Polynomial numerical cap in n and ρ=O(log n) suffice. The hypotheses concern the measured row and cap. Their simultaneous bounds on unrestricted inputs remain open. [Carry recurrence and state counts](UNRESTRICTED_BINARY_RADIX_ENDPOINT.md#exact-contraction-of-a-binary-congruence-filter)

The earlier single-cycle reduction already gives a primal scalar congruence and prices a bounded-state algorithm. Its choice of radix is a multiple of the source denominator. Here the radix is a power of two, the bounded-digit transformation operates on the supplied cyclic overcube itself, and the proof applies even if the modulus has factors in common with the source index. [Earlier homogeneous integer cycle](../../HOMOGENEOUS_INTEGER_CYCLE.md)

On the degree-four, ring-rank-two public fixture with a 2,049-bit modulus, the verified H and F have a nonzero commutator. The scalar congruence passed exact checks on all 17 displayed physical generators and a nonzero lifted source word. The test uses the reconstructed public matrices; it does not enumerate the digit lattice. [Reproducible mixed-rank check](../../../code/research-audits/dyadic-single-row/check_binary_radix_graph_recovery.py)
