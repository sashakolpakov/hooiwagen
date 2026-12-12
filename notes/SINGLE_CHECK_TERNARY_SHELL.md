# When one split-prime check has squared minimum three

Let \(n\ge2\) be a power of two, \(M=2n\), and \(p\equiv1\bmod M\) prime. For a primitive \(M\)-th root \(\omega\in\mathbb F_p\), let
\[
 P=\{f\in\mathbb Z[X]/(X^n+1):f(\omega)=0\bmod p\},
 \qquad q(f)=\sum_{j=0}^{n-1}f_j^2.
\]
The signed coefficient units evaluate bijectively onto the subgroup \(H=\langle\omega\rangle\) of order \(M\). Consequently no nonzero word of squared length one or two belongs to \(P\). At length two, two units could cancel only if they came from the same coordinate with opposite signs.

## The complete shell from a polynomial gcd

**Theorem.** Over \(\mathbb F_p[T]\) put
\[
 D=\deg\gcd(T^M-1,(1+T)^M-1),\qquad e=\mathbf1_{2^M=1\bmod p}.
\]
The number of physical coefficient vectors in \(P\) of squared length three is
\[
                       N_3=\frac{M}{6}(D-3e).
\]
Thus the exact squared minimum is three if \(D>3e\), and at least four otherwise. The gcd computes this decision and the full count deterministically in \(\operatorname{poly}(n,\log p)\) bit operations from \(n,p\). Given \(\omega\), the same bound suffices to list the entire shell.

A word of squared length three has three different coordinates, each with coefficient \(1\) or \(-1\). Order their signed evaluations and call the first one \(a\). After dividing by \(a\) the triple is \(1,u,-(1+u)\). It occurs precisely when \(u,1+u\in H\) and the three terms represent different coordinates modulo sign. The two polynomials in the gcd split with simple roots, so exactly \(D\) elements pass the subgroup test. Two opposite terms would leave a nonzero third term and cannot occur. An equal pair occurs exactly for \(u=1,-2,-1/2\). These three field elements are distinct because \(p\ge5\), and each passes the subgroup test exactly when \(2\in H\). This removes \(3e\) choices. There are \(M\) choices of \(a\) and six orderings of every physical word, proving the formula.

For vector recovery, store each element of \(H\) with its signed coordinate. Look up \(1+u\) for every \(u\in H\), discard the three repeated-coordinate ratios, and translate each surviving triple by multiplication by every \(a\in H\). Sorting the three signed indices gives an encoding for removing the six repetitions.

The associated integer
\[
               W_M=\operatorname{Res}_T(T^M-1,(T+1)^M-1)
\]
is the classical Wendt determinant. For a split prime, \(p\mid W_M\) precisely when \(D>0\). In particular \(p\mid W_M\) alone can detect a repeated-coordinate relation. At \(n=4,p=17\), one finds \(D=3,e=1\), hence \(N_3=0\). [Ford and Jha, *On Wendt's Determinant and Sophie Germain's Theorem*](https://doi.org/10.1080/10586458.1993.10504271)

For dyadic \(M\), \(W_M\ne0\). A common complex root would satisfy \(|T|=|1+T|=1\), forcing \(T\) to be a primitive cube root of unity, whose order does not divide \(M\). Taking the product over the \(M\) roots of the first polynomial gives \(|W_M|\le(2^M+1)^M\). Therefore at most \(O(n)\) distinct primes \(p\ge 2^{n/4}\) can have \(N_3>0\) in a given degree. Typical linear-minimum statements for the benchmark distribution and this sparse exceptional set are compatible. [Linear minima for typical split primes](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## A Gaussian integer supplies a short relation

Suppose \(4\mid n\) and \(p>5\). Take \(i=\omega^{n/2}\), so \(i^2=-1\) in the residue field. Since \((1+i)^2=2i\),
\[
                       (1+i)^{2n}=(2i)^n=2^n.
\]
Thus \(1+i\in H\) exactly when \(2^n=1\bmod p\). In that case \(1,i,-(1+i)\) sum to zero. Their signed coordinates are distinct because equality up to sign would give \(i=\pm1\), \(i=-2\), \(i=-1/2\), or an impossible zero term. The nontrivial exceptions with \(i^2=-1\) force \(p=5\). This proves \(\mu(P)=3\) for every split \(p>5\) dividing \(2^n-1\). One needs just a modular power to recognize this sufficient condition. The full gcd test can also succeed outside it.

**An unconditional infinite family.** Take any dyadic \(m\ge4\), choose any prime divisor \(p\) of \(2^m+1\), and set \(n=2m\). The order of \(2\bmod p\) is \(2m\), because \(2^m=-1\bmod p\) and \(2m\) is a power of two. Put \(i=2^{m/2}\) and \(r=1+i\bmod p\). The element \(r^2=2^{1+m/2}\) still has order \(2m\), since \(1+m/2\) is odd. Hence \(r\) has order \(4m=2n\), establishing directly that \(p\) splits. The preceding result gives squared minimum three for every choice of the evaluation root. In the chart \(\omega=r\), the explicit word is \(1-X+X^m\) for \(m\ge8\), since \(r^m=(2i)^{m/2}=i\). At \(m=4\) use \(1-X-X^m\). The Fermat numbers \(2^m+1\) are pairwise coprime as \(m\) runs through powers of two because the product of all earlier Fermat numbers is \(2^m-1\). Thus the family has infinitely many distinct primes. The input supplies \(p\). Producing a prime factor of a prescribed large Fermat number is a separate task. The construction does not establish that infinitely many of these divisors fall in the benchmark size window for \(n=2m\). [Conrad, *Fermat numbers and their factors*, including Lucas's splitting congruence](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)

**What a uniform benchmark lower bound would imply.** Now choose \(n=4m\). If \(p=2^m+1\) itself is prime for some dyadic \(m\ge8\), then \(8m\mid 2^m=p-1\), so \(p\) splits at this new degree. Also \(2^n=2^{4m}=1\bmod p\). It follows that
\[
                  p=2^{n/4}+1,\qquad \mu(P)=3 .
\]
Consequently even an eventual uniform lower bound \(\mu(P)\ge4\) for split primes in \([2^{n/4},2^{n/4+1})\) would prove that only finitely many Fermat numbers are prime. Whether there are infinitely many Fermat primes is open. The converse implication would require controlling other sources of length-three words. [Status of the Fermat-prime question](https://math.libretexts.org/Bookshelves/Combinatorics_and_Discrete_Mathematics/Elementary_Number_Theory_%28Barrus_and_Clark%29/01%3A_Chapters/1.14%3A_Fermat_Primes_and_Mersenne_Primes)

The degree is material to this implication. With \(n=m\) and the same Fermat prime, evaluation at \(2\) gives the ideal \((2-X)\) and squared minimum five. Passing to degree \(4m\) puts the same prime in the stated benchmark interval and places \(1+i\) in the signed-coordinate subgroup. [The \((2-X)\) minimum at the smaller conductor](TRANSLATED_CONDUCTOR_EXAMPLES.md)

## Exact finite check

The replay tests every split prime in the indicated half-open interval. There are two in degree 32 and 89 in degree 64. The table contains all primes with squared minimum three.

| Degree \(n\) | Prime \(p\) | \(D\) | Number of shortest vectors | \(2^n=1\bmod p\) |
|---:|---:|---:|---:|:---|
| 32 | 257 | 15 | 128 | yes |
| 32 | 449 | 6 | 64 | no |
| 64 | 65537 | 9 | 128 | yes |
| 64 | 65921 | 6 | 128 | no |

For every prime scanned the code compares the polynomial gcd with the subgroup intersection. At every successful prime it compares the resulting set of signed triples with independent enumeration of all three-coordinate supports and signs. It also checks the ordinary integer Wendt determinant in degrees four and eight, and the explicit conductor construction for five prime divisors, including both divisors \(641,6700417\) of \(2^{32}+1\). Run with `python3 experiments/single_check_ternary_shell.py`. [Standard-library Python replay](../code/experiments/single_check_ternary_shell.py)
