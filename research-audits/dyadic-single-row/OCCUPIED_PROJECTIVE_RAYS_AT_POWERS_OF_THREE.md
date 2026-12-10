# Occupied projective rays at powers of three

Let \(L\) be an integral unimodular lattice in the standard cubic genus, or the genus of \(E_8^{D/8}\), with \(8\mid D\). Put \(w=D/2\) and choose \(G=2^s\) with \(s\ge1+\lceil\log_2(3w-6)\rceil\). The least such \(G\) is \(O(D)\). Let \(k\ge1\), and prescribe a **primitive isotropic address** \(v\bmod 3^{k+1}L\), meaning \(v\notin3L\) and \(q(v)\equiv0\bmod 3^{k+1}\). On the original lattice,
\[
  \#\{x\in L:q(x)=9^kG,\quad x\equiv a v\bmod 3^{k+1}L
                        \text{ for some }a\equiv1\bmod3\}\ \equiv\ 1\pmod2. \tag{1}
\]
The admissible addresses form one explicitly specified scalar family with \(3^k\) members, even when \(D\) is large. The statement gives the parity for the specified ray of any allowed depth. A ternary computation in an ordinary unimodular lattice suffices. [Three prescribed shells and their full-address parities](PRESCRIBED_SHELLS_AT_EVERY_TERNARY_ADDRESS.md)

Use the original integral Gram to adjust the lift of \(v\) within \(3^{k+1}L\) until \(q(v)\equiv0\bmod 3^{2k+1}\). At each digit, correction in one direction with unit pairing against \(v\) suffices, since two is a unit. Such a direction exists by unimodularity. Set
\[
 K_k=\{z\in L:\langle v,z\rangle=0\bmod 3^k\},\qquad
 T=K_k+\mathbb Z\,v/3^k .
\]
Then \([L:K_k]=[T:K_k]=3^k\). The form on \(T\) is integral because of the lift condition and the definition of \(K_k\). It is positive and unimodular. At three it is in the ordinary genus of \(L_3\), since the forms are unimodular of the same rank and determinant square class at an odd prime. At all other primes the two lattices agree. In particular \(T\) is in the required global genus. This use of \(T\) requires only an ordinary Gram; the given mark need not preserve \(T\).

Choose \(b\in L\) with \(2\langle v,b\rangle\equiv G\bmod3\), and put \(d=v/3^k+3^k b\in T\). The first summand has squared grade divisible by three, so \(q(d)\equiv G\bmod3\). The full address \(d+3T\) has nonzero norm at three. Its raw count at \(G\) is odd by the ternary theorem.

Multiplication by \(3^k\) maps every word of this last shell to an original word on the ray (1). Indeed \(3^kT\subset L\), \(3^kd=v+3^{2k}b\), and
\[
                      3^{k+1}T=3^{k+1}K_k+3\mathbb Z v .
\]
For the converse write an original word at the indicated grade as \(x=a v+3^{k+1}z\), \(a\equiv1\bmod3,\ z\in L\). Reducing its norm modulo \(3^{2k+1}\) gives
\[
                2a\langle v,z\rangle\equiv3^{k-1}G\bmod3^k .
\]
Hence \(z-3^{k-1}b\in K_k\). Dividing the word by \(3^k\) now gives precisely an element of \(d+3T\) of squared length \(G\). This proves an exact bijection of finite physical shells. No word or choice of which scalar lift is occupied is used in forming \(T,d\).

Hensel corrections, one integral linear congruence and HNF give the new Gram and address in polynomial bit time in \(D,k\) and the original coefficient heights. The ray need not be expanded. The same bijection transports higher-precision counts whenever the ternary congruence for that precision applies. On a canonical unary source nonidentity root rotations need not preserve the ray, so (1) is stated for raw words.

Passing from the ray to the neighbor divides squared norm by \(9^k\) and multiplies back exactly into the original source. The grade \(9^kG\) in (1) was chosen to afford this division. Consequently its square root and the ray modulus both grow proportionally to \(3^k\); increasing \(k\) alone does not yield reconstruction at a fixed original cap. Arbitrary lifts at a prescribed unchanged grade can have different parities already at modulus nine. [Explicit examples at the next ternary digit](AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md)

There is an exact minimum transfer with a separate hypothesis. If the original ray contains a shortest word \(x\) and \(9^k\mid q(x)\), then \(x/3^k\in T\). Indeed writing \(x=a v+3^{k+1}z\) as above gives \(3^{k-1}\mid\langle v,z\rangle\), so \(3z\in K_k\). In the other direction \(3^kT\subset L\). These two inequalities give \(\mu(T)=\mu(L)/9^k\), and every shortest word of \(T\) scales to one of \(L\). The parity asserted in (1) does not imply that this ray contains an original shortest word.
