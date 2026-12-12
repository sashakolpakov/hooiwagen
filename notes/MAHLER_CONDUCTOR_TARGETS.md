# Finding an affine target at every conductor level from a small Mahler measure

Consider the original squared coefficient norm on the split prime ideal
\(P=\{x\in\mathbb Z[X]/(X^n+1):x(\omega)=0\bmod p\}\),
where \(n\) is dyadic and \(\omega\) has order \(2n\). Let \(1\le k<n\) and let \(K\ge1\) be an integer work parameter. Suppose there exists an integral polynomial \(g\ne0\) of degree at most \(k\) with
\[
       g(\omega)=0\pmod p,\qquad M(g)^n\le Kp .
\]
Here \(M(g)=|a|\prod_i\max(1,|\alpha_i|)\) for leading coefficient \(a\) and complex roots \(\alpha_i\), with multiplicities.

Starting with \(n,p,\omega,k,K\), one can find an original shortest word, select its two child residues, and repeat on the resulting affine problems. For a specified affine target one can minimize directly. The bit cost is
\[
   (2n)^{O(k^2)}(1+K)^{O(k+1)}\operatorname{poly}(\text{input bits}) .
\]
In particular this is quasipolynomial for polylogarithmic \(k\) and \(\log(1+K)\). The proof bounds the inverse alphabets at *every* degree by the same input quantity. It allows repeated roots and roots on the unit circle. A failure to find a filter inside the work bounds leaves the instance unresolved. Any fully priced filter gives an exact answer by covering all of the original affine lattice.

## Finding the filter

If \(n<4k\), solve each requested affine problem by fixed-dimensional integer quadratic minimization in dimension at most \(4k\). Equivalently, use integer ellipsoid feasibility and binary search in the objective, with the nonzero requirement split into at most \(2n\) inequalities. Evaluate the attaining word's two children to select their residues. If \(p\le2^{5k^2}K\), direct min-plus transfer over the \(p\) residues has the stated cost. Through each site one need only test the centered representative of each digit residue and, for a nonzero zero-residue digit, either sign of \(p\). Both routes allow a nonzero flag. [Fixed-dimensional integer minimization](SHORT_DIRECTION_QUOTIENT.md)

In the remaining case take a primitive irreducible factor \(b\) of a qualifying polynomial whose reduction vanishes at \(\omega\). Such a factor exists since content divisible by \(p\) would give \(M(g)^n/p\ge p^{n-1}>K\). Integral factors have measure at least one, so \(M(b)\le M(g)\). Test each possible degree \(1\le j\le k\) by LLL on the integral evaluation kernel on sites \(0,\ldots,j\). For the true degree of \(b\), the first polynomial \(u\) has
\[
 \|u\|_2\le 2^{j/2}\|b\|_2,\qquad \|b\|_2\le\|b\|_1\le2^j M(b).
\]
Hadamard on the Sylvester matrix gives
\[
 |\operatorname{Res}(b,u)|\le2^{5j^2/2}M(b)^{2j}
  \le2^{5k^2/2}(Kp)^{1/2}<p .
\]
The shared finite root makes the resultant divisible by \(p\), so \(b\mid u\) over \(\mathbb Q\). Its degree forces the first vector to be a scalar multiple of \(b\). Primitive normalization recovers \(b\), including a nonmonic leading coefficient. For other degrees, discard any normalized first vector failing the original modular equation. All surviving candidates undergo the same capped tests below. There are at most \(k\) of them.

## One inverse bound for the whole tower

Use \(g\) for the acquired filter of degree \(j\), and put
\(N=|\operatorname{Res}(X^n+1,g)|\), \(h=N/p\), \(V=M(g)^n/p\).
The integer \(N\) is nonzero because the cyclotomic polynomial is irreducible and \(j<n\). Factoring over \(\mathbb C\) for the proof gives \(N=|a|^n\prod_i |\alpha_i^n+1|\). In particular \(h\le2^j V\).

At degree \(d=n/e\), with \(e\) a power of two, form the iterated relative norm \(g_e\) by successively multiplying the polynomials at opposite square roots. Up to a sign it has leading coefficient \(a^e\) and roots \(\alpha_i^e\). Its norm in the degree-\(d\) field remains \(N\). It vanishes at \(\omega^e\) modulo \(p\), so the new affine evaluation lattice still consists of exactly \(h\) cosets of the filter ideal. Use its unreduced polynomial to describe the roots and reduce in the current field to compute the multiplication matrix.

For every \(\xi^d=-1\), factor \((\alpha_i^e)^d-\xi^d\) and bound each term in the geometric sum to obtain
\[
 |\xi-\alpha_i^e|\ \ge \frac{|\alpha_i^n+1|}{d\,\max(1,|\alpha_i^e|)^{d-1}} .
\]
Multiplication over all roots and the elementary upper bound give
\[
   \frac{N}{d^j M(g)^{n-e}}
      \le |g_e(\xi)|\le 2^j M(g)^e,\qquad
   \kappa(g_e)\le(2d)^j V/h .
\]
Here \(\kappa\) is the spectral condition number of multiplication on the coefficient space, diagonalized by negacyclic Fourier evaluation. A root close to one sampled embedding already lowers the same product \(N/M(g)^n\) that appears in the bound. This is why the proof needs neither a separate angular separation promise nor a test at individual complex roots.

## Exact pricing and cost on unsuccessful trials

For each candidate compute \(h\) by an integer determinant and skip it if \(h>2^kK\). At every degree \(d\ge2\) with multiplication matrix \(C\), the rationally computable bound
\(\sqrt d\,\|C\|_F\|C^{-1}\|_F\)
suffices for the absolute value of every needed inverse-coordinate digit. Indeed rounding inverse coordinates of a coset gives an affine incumbent of squared norm at most \(d\|C\|_{\rm op}^2/4\). At a nonzero zero-target node the filter supplies one of cost at most \(\|C\|_{\rm op}^2\). The exact upper bound is at most \(d^{3/2}\kappa(C)\). Check its square against the square of \(d^{3/2}(2d)^k K/h\) before opening any coset boxes. A qualifying filter passes these rational tests at every level. All matrices and their adjugates have polynomial bit length, as do the relative norms through \(e\le n\).

Use normal form to enumerate the \(h\) cosets. Within one coset each inverse digit is in a prescribed translate of \(\mathbb Z\), including for a translated physical target. The energy is the sum of squares of width-\((j+1)\) outputs of \(g_e\). Fix the first \(j\) inverse digits and keep the last \(j\) in a dynamic program, then price the signed wrap before accepting. When \(d\le j\), enumerate the full box instead. Keep parity-specific nonzero flags and one odd residue of a minimizing path per retained state and cost minimum. The selected residue \(r\) gives the physical child targets \((t-\omega^e r,r)\). Each child receives its selected zero/nonzero flag. Minimizing there preserves the parent cost by substitution. Equivalently the translated conductor involution with odd shift lifting \(2r\) cuts out this exact pair of residue classes. Summing at most \(2n-1\) calls over the binary tree, the number of digit and boundary choices gives the displayed bound. This includes all rejected candidates and depends polynomially on the bit height of the physical objective values. [Width transfer and quadratic examples](QUADRATIC_COFACTOR_TARGETS.md) · [Coset target flags](RATIONAL_BINOMIAL_TARGETS.md)

## Checks and range

A degree-two filter with both roots exactly on the unit circle, \(2-X+2X^2\), gives \(n=8,p=17\), \(N=289\). The replay compares every affine target against a separate residue optimizer. On a 242-bit prime, the filter \(A+X+(A+1)X^2\) for \(A=1073741868\) gives \(h=2\) and \(V<1\). Its nonreal roots have modulus \(\sqrt{A/(A+1)}\). The true shortest energy is \(2305843198192258851\), attained outside the integral inverse coset. The transfer needs at most three choices for one inverse digit. The replay checks a nonzero affine target on this input as well. For this 242-bit prime, on both targets the degree scan starts from the prime and root with \(k=2,K=1\). It rejects the linear candidate on its index and accepts the quadratic after checking every conductor degree. An 86-bit control rejects both candidates and reports an inconclusive search before opening any cosets. The replay implements this bounded filter search and its affine transfer. The two small-input fallback algorithms are used in the theorem. These are constructed filter families. [Generic transfer and comparisons](../code/experiments/mahler_conductor_targets.py)

In the benchmark interval \(p\asymp2^{n/4}\), the previously proved obstruction for small Mahler measure also applies here. A reciprocal irreducible native factor already contributes \(p^2\) to the resultant; for nonreciprocal irreducibles the known measure lower bound exceeds \(2^{1/4}\). In both cases \(V\) grows exponentially when \(k\) is polylogarithmic. The theorem closes acquisition and affine pricing under its stated parameter and leaves the uniform target-selection question open for this interval. [Remainder method and native obstruction](ALGEBRAIC_REMAINDER_FIBERS.md)
