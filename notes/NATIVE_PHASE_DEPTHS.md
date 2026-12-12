# A finite search over every Galois derivative depth

For the native split-prime ideal there is an explicit family of phases obtained from any integral basis. Given \(r\) independent sources in this family, one can decide whether **any nonnegative iteration depth** at the precision below yields a nonzero original word of squared length at most \(B\). The physical calculation and the allowed readings eventually repeat together. Trying all such \(r\)-source subsets costs \((n(B+1))^{O(r+1)}\operatorname{poly}(\log p,\text{basis bits})\). At the native cap \(B=O(n)\), this is \(n^{O(r+1)}\) times polynomial input cost.

The theorem determines success or failure for the specified family, including after arbitrarily many repetitions. A full set of \(n/4\) independent sources covers every word. The missing uniform bound is a proof that sufficiently few sources cover a shortest word, or an algorithm that avoids enumerating the combinations. The odd-coefficient calculation and the matched choice of depth and precision came from the parallel repository discussion.

A different native translation permits any number of angular Galois differences to be tested jointly. For a supplied family the resulting target search can count symmetry classes first, or instead enumerate linear congruences in the original lattice. [Angular construction](NATIVE_ANGULAR_FILTERS.md) · [Counting and searching target classes](ANGULAR_SUPPLIER_ORBITS.md)

## Encoding the word in the odd coefficients

Let \(n\ge4\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), \(\bar X=X^{-1}\), \(\sigma X=X^5\), \(\tau X=-X\) and \(P=(p,X-\omega)\) for \(\omega\) of order \(2n\) modulo \(p\). All lengths below are ordinary coefficient lengths. For \(B\ge1\), choose the least power of two \(t>4\sqrt B\). Put \(k=1+4\log_2 t\), \(d=n/4\), and for a trial depth \(j=cd+u\) with \(0\le u<d\) use
\[
                   L=2^{c+k},\qquad m=2c+k .
\]
Choose \(C\in P\) congruent to \(t+X\) modulo \(L^2R\) by CRT on its constant coefficient. The word \(F=C+Lf\) is native exactly when \(f\) is. Write \(z=F/\bar F\) and \(z_0=(t+X)/(t+X^{-1})\) modulo \(L^2\). Both denominators are dyadic units. For \(D(z)=z/\sigma z\) and \(W=1-\sigma\), square-zero multiplication gives
\[
  D^j(z/z_0)=1+L W^j Q(f)\pmod {L^2},\qquad
  Q(f)=\frac{f}{t+X}-\frac{\bar f}{t+X^{-1}} .
\]
The derivative acts on the relative phase since \(\sigma\) moves \(X\). The dyadically integral value \(Q(f)\) is independent of \(j\). Its odd physical coefficients alone, modulo \(2^{k-1}=t^4\), determine a word through \(B\).

Expand the inverses in powers of \(-t\). The four successive odd-coefficient digits are the odd parts of
\[
                         X^{-1-h}f-X^{1+h}\bar f,\qquad h=0,1,2,3 .
\]
Each integer coefficient has absolute value at most \(2\sqrt B<t/2\). Center modulo \(t\), subtract and divide by \(-t\) to read each digit. At \(h=0,2\), these are two field-linear equations in the even part of \(f\) and its conjugate. At \(h=1,3\) the same holds for the odd part. Both determinants are \(X^{-2}-X^2\ne0\). Solve the two systems over \(\mathbb Q(X)\), then check integrality, energy, the original congruence and the actual group condition. This recovers every affordable word for the given odd reading.

## What survives each depth

In the physical basis, the odd indices form two negative signed cycles of \(\sigma\), each of length \(d\). The remaining cycles either have length at most \(d/2\) with a negative sign, or consist of the fixed Gaussian coordinates \(1,i\). This follows since the powers of 5 give the residues equal to 1 modulo 4 at each dyadic conductor. Identifying an exponent with itself plus \(n\) changes the sign. [Signed-cycle calculation](REAL_PHASE_DERIVATIVES.md)

On a negative signed cycle of length \(d\) identify \(\sigma\) with multiplication by \(Z\) in \(\mathbb Z_2[Z]/(Z^d+1)\). There \(W^d=2V\) for a unit \(V\). At \(d=1\), \(V=1\). At larger \(d\), expansion of \((1-Z)^d/2\) gives \(V\equiv Z^{d/2}\bmod2\), since \(v_2\binom{d}{a}=\log_2d-v_2(a)\) for \(0<a<d\). In particular \(V^2\equiv1\bmod2\), and successive squaring gives \(V^{2^k}\equiv1\bmod2^k\).

All coordinates of \(W^jQ(f)\) are divisible by \(2^c\). The fixed coordinates vanish at \(j>0\), and at \(j=0\) the divisor is one. On a shorter negative cycle apply the same calculation with its length. Thus every tested relative phase belongs to the deep layer \(1+2^mR\) modulo \(2^{m+k}=L^2\). Its normalized additive reading is
\[
                         Y=W^j Q(f)/2^c\pmod {2^k}.
\]
On the odd part the operator is exactly \(V^c W^u\). Invert \(V^c\) modulo \(2^k\). When \(u>0\), multiply by \(W^{d-u}V^{-1}\) to obtain twice the desired odd coefficients and divide by two, retaining \(k-1\) bits. For \(u=0\) no division is needed. This supplies all four digits above. For \(c\ge k\), the normalized even part vanishes because its negative cycles contributed at least \(2c\) factors of two before normalization, and the fixed coordinates vanish. Hence every physical reading depends only on \(u\) and \(c\bmod 2^k\) throughout this range.

## Native sources whose deep readings stabilize

Let \(v_1,\ldots,v_n\) be any integral basis of \(P\), including an input-reduced basis if desired. For each row put
\[
      s_i=p+4v_i\in P,\qquad a_i=s_i/\bar s_i,\qquad h_i=a_i/\tau(a_i).
\]
These explicit field elements have polynomial bit height. The phases \(a_i,h_i\) are dyadic units of complex norm one. Write \(a_i=1+4U_i\) locally. Then
\[
     U_i\equiv v_i-\bar v_i\pmod2,\qquad
     (h_i-1)/8= (U_i)_{\rm odd}/(1+4\tau U_i).
\]
The reduction of the basis of \(P\) spans \(R/2R\) since its index is the odd prime \(p\). On the odd sites the involution \(\bar{}\) pairs the indices \(a,n-a\). There are \(d\) disjoint pairs. Therefore the binary reductions of \((h_i-1)/8\) span the full \(d\)-dimensional space with equal bits on these pairs. Select any subset of size \(r\) independent there by binary linear algebra. Such a subset exists for every \(0\le r\le d\).

Let \(H\) be the group generated by this subset, reduced at each trial modulus. With \(v_2\) denoting common rational binary divisibility of the entire coefficient vector, independence gives
\[
       v_2\left(\prod_i h_i^{e_i}-1\right)=3+\min_{i:e_i\ne0} v_2(e_i)
\]
whenever some integer exponent is nonzero. Indeed \((h_i^{2^b}-1)/2^{3+b}\) has the same first binary digit as \((h_i-1)/8\), by repeated squaring. At the first occupied exponent bit the product adds these leading digits, and their sum is nonzero by independence. Negative exponents give the same binary test. Consequently the portion of \(H\) in \(1+2^mR\) is generated by \(h_i^{2^{m-3}}\) at every trial here. This statement also holds after reduction modulo \(2^{m+k}\).

After removing the leading 1 and dividing by \(2^m\), the allowed readings form an additive subgroup of \(R/2^kR\) of order at most \(2^{kr}\), because \(m\ge k\). To see its stabilization set \(B_{i,b}=(h_i^{2^b}-1)/2^{3+b}\). Squaring gives
\[
                B_{i,b+1}=B_{i,b}+2^{2+b}B_{i,b}^2 .
\]
Thus the normalized generators are constant modulo \(2^k\) for \(m=3+b\ge k+1\). Their stabilized values lie exactly on the odd sites and have equal physical coefficients on the conjugate pairs there. In fact write \(a_i^{2^{m-3}}=1+2^{m-1}A_i\). Then \(B_{i,m-3}=(A_i)_{\rm odd}/(1+2^{m-1}\tau A_i)\equiv(A_i)_{\rm odd}\bmod2^k\). Also \(\bar a_i=a_i^{-1}\) implies \(\bar A_i\equiv-A_i\pmod{2^k}\). The conjugate of each odd basis vector is minus its partner, giving the stated equality.

A choice of \(d\) independent sources spans the entire odd, conjugation-antisymmetric module modulo \(2^k\): in its \(d\) pair coordinates the square generator matrix is invertible modulo two and hence modulo \(2^k\). Once \(c\ge k\), every actual \(Y\) lies in precisely this module since \(\bar Q(f)=-Q(f)\) and \(W\) commutes with conjugation. This proves eventual coverage with the full set of independent sources.

## The total search

For any smaller fixed panel enumerate \(0\le u<d\) and \(0\le c<k+2^k\). These include every initial quotient and a full period in the stabilized region. Enumerate its normalized allowed group at each trial, invert the odd-sector reading and check each resulting word against the original input and the full phase condition. At \(c<k\) the final check retains the even coordinates too. At \(c\ge k\) both the accepted group and the entire normalized physical predicate repeat, so the finite search exhausts the possibilities at all later depths. Field arithmetic needs at most polynomially many bits in \(n,B,\log p\) and the written basis. Repeated squaring suffices even though the displayed group exponents can be large. Since \(2^k=2t^4=O((B+1)^2)\), charging all representatives, all group elements and at most \(n^r\) source choices gives the stated total bound. One may also retain the shortest witness found; on a panel that covers a global minimum its energy is the original minimum.

At \(r=d\) the complete enumeration can be exponential. A failure at small \(r\) certifies failure at **every depth of this construction** for the tested panels. It leaves open whether a short word lies outside their readings. In particular, source independence, bounded period and bounded verification cost do not by themselves establish the manuscript's unrestricted quasipolynomial result.

## Scope of the source choice

In a fixed independent set of \(d\) suppliers, a stabilized target has unique coordinates modulo \(2^k\) in their normalized basis. A subset covers it exactly when it contains the support of that coordinate vector. Thus the open question in this full-basis version is whether some rotation or depth gives a sparse coordinate vector for a minimum in a suitable input-derived basis.

The parallel discussion identified a limitation of the systematic HNF basis. Its rows are \(p\) and \(X^i-r_i\), where \(r_i=\omega^i\bmod p\). Across all split primes and choices of root, a single systematic source at **all** depths is determined by \(i\) and polynomially many possibilities for the low bits of \(p,r_i\). Indeed at \(c=0\) one needs the normalized generator at \(m=k\), and at later depths it has stabilized by \(m=k+1\). Evaluating the original odd-denominator source modulo \(2^{2k+1}\) suffices for both calculations. Since \(2^k=O((B+1)^2)\), the number of possible ordered \(r\)-tuples of such sources is \((n(B+1))^{O(r)}\). At fixed \(B\), every one of their physical decoding lists before the native check is independent of \(p\) once these source data are fixed. Their combined number of affordable candidate words is at most \((n(B+1))^{O(r+1)}\).

Each nonzero candidate has a nonzero integer field norm of absolute value at most \(B^{n/2}\). If it passes the native check, \(p\) divides that norm. For \(p\ge2^{n/4}\) each candidate accounts for at most \(2\log_2 B\) such primes. This bounds the entire set of successful large primes for the systematic menu, even with unlimited derivative depth. The argument permits genuinely dense, prime-dependent supplier rows to have many more distinct low-bit descriptions.

## Finite check

The replay forms both sides of the physical phase identity directly and obtains the exact normalized generator subgroup by integer arithmetic. It tests degree eight at \(p=337,\omega=191\), on all 48 nonzero native words of energy at most seven. At \(k=2,3\) it checks the two odd-cycle remainder classes and every quotient in one period against the corresponding quotient a period later. The total is 1,152 phase-value comparisons and 2,304 membership comparisons. The early-depth control detects changes before the stabilized range. These small precisions test periodicity and are below the four-digit precision used for guaranteed whole-word decoding at that energy. [Executable replay](../code/experiments/native_phase_depth_period.py)

The same replay has a full-precision decoding mode. At \(n=4,p=41,\omega=3\), the word \(X-3\) gives the input cap 10. The supplier instead comes from \(X^3-27\). At the prescribed radix 16 and 17 normalized bits, its single independent odd direction spans the full module. Iterating its 131,072 group elements and decoding the four digits returns all 16 nonzero native words through ten. The least energy is seven, attained for example by \((-2,-1,-1,-1)\). A separate 45-node enumeration checks equality of the entire output set. Here \(d=1\), so full supplier rank already has size one. Run the replay with `--full-precision` for this end-to-end check.
