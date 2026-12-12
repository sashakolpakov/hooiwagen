# A same-rank reduction to one cyclic quotient of the coefficient cube

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge2\) dyadic, and let \(D=rn\). Use the standard power basis on each of the \(r\) tracks, ordinary coefficient squared length \(q_0\), and the block negacyclic shift \(J_0\). Given an ordinary basis of a full submodule \(L\subset R^r\) and an integer incumbent \(B\ge\mu=\min_{0\ne x\in L}q_0(x)\), deterministic classical polynomial bit time at fixed \(r\) constructs \(Q>1\), an integral vector \(u\), an integer scale \(s\), and an \(R\)-linear invertible rational matrix \(F\) such that
\[
 F^{-1}L=\mathbb Z^D+\mathbb Z\frac{u}{Q},\qquad
 \operatorname{ord}(u\bmod Q)=Q .
\]
The nonzero residue of least centered squared length gives an actual shortest word of \(L\) after multiplication by \(F\). Multiplying that squared length by \(s^2\) and rounding recovers \(\mu\). The entries of \(u\bmod Q\) consist of \(r\) geometric progressions of length \(n\) with a common ratio. The degree, ring rank and ordinary dimension carry through the construction. The input coefficient model already follows deterministically from an arbitrary rational positive marked Gram at the same rank by the integer grade gap after clearing denominators. The construction also accepts a nonfree \(L\); one can take the squared length of any supplied nonzero basis word for \(B\). [Same-rank coefficient reduction](../../COEFFICIENT_REDUCTION.md)

## A pencil with a cyclic vector away from a known integer

Put \(d=[R^r:L]\), so \(dR^r\subset L\), and \(E_0=d(2D)!\). First construct \(W_0\in\operatorname{Mat}_r(R)\) with columns in \(L\) whose columns form a local \(R_{\mathfrak p}\)-basis of \(L_{\mathfrak p}\) at every \(\mathfrak p\mid E_0\). One factor-free implementation uses the ordinary input basis, which also generates \(L\) as an \(R\)-module. Try all at most \(D^r\) ordered subsets of \(r\) columns. At every prime ideal some such tuple is a basis by reduction modulo that prime, local freeness and Nakayama's lemma. Discard tuples with zero determinant over the cyclotomic field, equivalently those whose full rotation columns are rationally dependent. For each other tuple \(A\), compute \(H_A=\{z\in R:zL\subset A R^r\}\) by integral linear equations or HNF. The tuple generates at a prime ideal exactly when \(H_A\) is a local unit. Starting with the unassigned ideal \(C_0=E_0R\), put
\[
 C_{\rm bad}=C_0+H_A^{\ell},\qquad C_{\rm good}=C_0/C_{\rm bad},
 \qquad \ell=\lceil\log_2(2N C_0)\rceil .
\]
Prime valuations show that these are coprime full-primary parts of \(C_0\). Assign the tuple on \(C_{\rm good}\) and continue with \(C_{\rm bad}\). At the end all primes have been assigned. Scalar ideal CRT combines the selected tuples into one matrix, using integral linear combinations over \(R\), so its columns stay in \(L\). All these are ordinary polynomial-size ideal operations at fixed \(r\). This is the local generator construction used in earlier marked reductions. [Local generator calculation](../../SATURATED_COEFFICIENT_EMBEDDING.md#recover-an-integral-plane-for-module-membership)

Set \(e=(1,\ldots,1)\in R^r\) and \(S=\operatorname{diag}(\zeta+3j)_{0\le j<r}\), where \(\zeta=\zeta_{2n}\). Choose
\[
 W=W_0+a E_0d S,\qquad M=[e,We,\ldots,W^{D-1}e]
\]
in ordinary coordinates. The determinant of \(M\) as a polynomial in \(a\) has degree \(D(D-1)/2\) and a nonzero leading coefficient. Indeed \(S\) has \(D\) distinct eigenvalues from all \(r\) tracks and all field embeddings, and \(e\) has nonzero component in each. Its Krylov determinant is a nonzero Vandermonde determinant after extension of scalars. Test the integers from zero through \(D(D-1)/2\) to obtain \(\det M\ne0\). This addition preserves all prescribed local bases and all columns remain in \(L\).

## Removing the exceptional rational primes without factoring

Let \(C=E_0|\det M|\), \(F_t=td\,I+W\), and let \(f(t)=\det_{\mathbb Q}(F_t)/d\), using the ordinary \(D\)-dimensional determinant. It is a polynomial in \(\mathbb Z[t]\) with leading coefficient \(d^{D-1}\), since the columns of both \(dI\) and \(W\) have integral coordinates in an oriented basis of \(L\). For \(p\mid E_0\), the construction of \(W\) gives \(p\nmid f(0)\). For \(p\mid C\) outside \(E_0\), one has \(p>2D\) and \(p\nmid d\), so at most \(D\) values modulo \(p\) kill \(f\). Consequently some \(j\in\{0,\ldots,D\}\) gives \(p\nmid f(j)\) for each prime factor of \(C\).

To compute a single good residue \(t_0\bmod C\), start with \(m=C\). For successive \(j=0,\ldots,D\), set \(m'=\gcd(m,f(j)^{\lceil\log_2(2m)\rceil})\), assign \(t_0=j\bmod (m/m')\), and replace \(m\) by \(m'\). Modular powering suffices. CRT combines the pairwise coprime assigned factors, including all prime powers. Stop when \(m=1\). Thus \(\gcd(f(t),C)=1\) throughout the resulting progression. [Scalar pencil and coprime partition](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md#removing-every-exceptional-prime)

Choose \(t>0\) in this progression large enough that
\[
 s=td\ge100(B+1),\qquad \rho=\|W\|_{\rm op}/s\le 1/[100(B+1)],\qquad
 (s-\|W\|_{\rm op})^D>2d .
\]
An integral upper bound \(D\max_{ij}|W_{ij}|\) in ordinary coordinates suffices. The least member of the progression above any sufficient explicit bound is found by one integer division. All integers used have polynomial bit length, including \(C\) by Hadamard even though the ordinary Krylov matrix uses powers through \(D-1\). Let \(F=F_t\) and \(Q=|f(t)|>1\). Then \(L/FR^r\) has order \(Q\) and its specified ordinary generator is \(de\bmod FR^r\). At \(p\mid C\) the quotient is zero. At \(p\nmid C\), localizing at the rational prime gives \(L_{(p)}=R^r_{(p)}\), and the columns of \(M\) are an ordinary basis there. In the quotient \(W\) acts as \(-td\), so every Krylov column is an ordinary scalar multiple of \(e\); multiplication by \(d\) is invertible there. This proves generation across every rational prime. Neither \(Q\) nor any intermediate determinant needs to be factored.

## Recovering the original shortest word

Compute \(u=QF^{-1}de\in\mathbb Z^D\). The generator calculation shows \(F^{-1}L/\mathbb Z^D=\langle u/Q\rangle\) with order \(Q\). Every prime dividing \(Q\) is greater than \(2D\), so centered residues modulo \(Q\) have no half-integer ambiguity. Write \(r(k)\) for the centered representative of \(ku\bmod Q\). Its coordinate vector \(r(k)/Q\) has the least Euclidean length in that coset. The zero coset has least nonzero squared length one.

For each \(x\in L\),
\[
 \frac{q_0(x)}{(1+\rho)^2}\le s^2 q_0(F^{-1}x)
                       \le \frac{q_0(x)}{(1-\rho)^2}.
\]
Every source minimum therefore has an image of squared length below \(1/4\). The cube minimum is in a nonzero coset and is a centered representative. The displayed intervals strictly separate every grade at least \(\mu+1\) from grade \(\mu\), since \(\mu\le B\) and \(\rho\le1/[100(B+1)]\). They place the rescaled squared cost of every cube winner strictly within \(1/2\) of \(\mu\). Thus any minimizing label gives \(x=F r(k)/Q\in L\) at the original minimum. Different original ties may acquire different transformed costs.

The group is stable under \(J_0\). On its generator define \(\xi\) by \(J_0^{-1}u\equiv\xi u\pmod Q\); one ordinary Bezout row for \(u\bmod Q\) computes it. Then \(\xi^n=-1\bmod Q\). The positive coefficient order on each track gives \(u_{j,l}=c_j\xi^l\bmod Q\), \(0\le l<n\). The ratio has order \(2n\) at every prime dividing \(Q\), from the displayed identity at odd characteristic and dyadic \(n\). In particular each prime divisor is \(1\bmod 2n\). The mark acts inversely to this written progression ratio.

An optional ordinary basis is also explicit. Put \(v=u/\gcd_i|u_i|\); the divided scalar is coprime to \(Q\). Choose \(a\in\mathbb Z^D\) with \(a^{\mathsf T}v=1\). Then
\[
 P=I+(Q^{-1}-1)va^{\mathsf T}
\]
fixes the integral kernel of \(a^{\mathsf T}\) and takes \(v\) to \(v/Q\). Therefore \(P\mathbb Z^D=F^{-1}L\), \(\operatorname{rank}(P^{\mathsf T}P-I)\le2\), and \(\operatorname{rank}(P^{-1}J_0P-J_0)\le2\) by the commutator formula. The image Gram here is rational with determinant \(Q^{-2}\).

The ordinary cyclic-quotient reduction of Paz and Schnorr already approximates an integer lattice by one with cyclic factor group. The same-rank marked construction above retains scalar multiplication, gives the power strings and designates an additive generator without factoring. Earlier marked prime and hyperplane reductions implement membership below a cap by a kernel; here the object is a cyclic *overlattice* of the cube and is described in the original number of coordinates. The rough version incurs a separate expected quantum cost and can arrange that every affordable nonzero word generates the quotient. The deterministic reduction only needs one known generator. It does not bound \(Q\) numerically by the running time. [Ordinary cyclic prior and marked scalar comparison](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md) · [Prime-check reduction](../../EXACT_GRADE_ONE_CHECK.md) · [Optional rough variant](ROUGH_CYCLIC_CUBE_QUOTIENT.md)

The independent \(D_4\) coefficient check keeps one pencil fixed and exhausts all 4,140 nonzero labels, including all ties. It supplies the exact row transcript on request via its `--all` switch. Its small pencil realizes the quotient and the minimizing source grade directly; the conservative asymptotic size bounds on \(s\) are not required for that numerical check. [Replay](../../../code/research-audits/dyadic-single-row/cyclic_cube_spectral_check.py) · [Exact results](../../../code/research-audits/dyadic-single-row/cyclic_cube_spectral_check.out)

The second eigenfrequency of the cyclic Cayley graph also decodes. Its ordinary local moments and its primitive-frequency Galois symmetries have explicit formulas. [Spectral-gap transfer and readout](CYCLIC_CAYLEY_SPECTRAL_GAP.md)
