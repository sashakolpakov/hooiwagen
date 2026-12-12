# Recovering all intermediate congruences at both primes above five

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge2\) a power of two. The [two-track transport](FIXED_FIVE_UNITARY_TRANSPORT.md) computes a gate word \(V\) with \(V^*V=I\), least denominator \(d=5^h\), integral numerator \(A=dV\), and reference graph \(L_0=\{(x,y):y=x\bmod Q\}\) at \(Q=2^t\). The target is \(L_0\cap AR^2\). Every level of the simultaneous tower
\[
 N_j=L_0\cap(AR^2+5^jR^2),\qquad 0\le j\le 2h ,
\]
has an input-computable integral matrix \(P_j\) satisfying
\[
 P_jR^2=AR^2+5^jR^2,\qquad P_j^*P_j=5^jI .
\]
The computation costs polynomial time in the gate-word length, field degree, and binary input. Both primes are retained at every precision, including odd \(j\).

## Integral factors of squared scale five

Use \(S(a,b)=\left(\begin{smallmatrix}a&b\\-\bar b&\bar a\end{smallmatrix}\right)\) for \(a,b\in R\), with squared scale \(a\bar a+b\bar b\). Put \(T_z=S(1,2z)\) for a signed root \(z\). Direct multiplication gives
\[
 T_z^2=S(-3,4z),\quad
 T_{-z}T_1=S(1+4z,2(1-z)),\quad
 T_1T_{-z}=S(1+4\bar z,2(1-z)).
\]
The diagonal numerator is the square of \(S(1+2i,0)\). The adjoint of each factor also has squared scale five. Thus a length-\(L\) word in the denominator-five gates and their inverses becomes \(2L\) integral factors after multiplication by \(5^L\). Removing the rational five-content from their product gives \(A\).

## Computing the tower

Form prefixes by multiplying the factors on the right. For a prefix product \(C_i\) of length \(i\), put \(a_i=\max\{a:C_i\in 5^aM_2(R)\}\), \(D_i=5^{-a_i}C_i\), and \(j_i=i-2a_i\). Then \(D_i^*D_i=5^{j_i}I\). Products and normalized prefixes retain the shape \(S(a,b)\). If all entries vanished at either prime over five, they would vanish at its conjugate as well, contradicting removal of the five-content. At each prime the Smith exponents are consequently \((0,j_i)\), since the determinant is \(5^{j_i}\). At all other primes \(D_i\) is invertible.

For one additional factor \(T\), at most one five can be removed from \(D_iT\), since \((D_iT)T^*=5D_i\). Without a division the image shrinks by inclusion and the depth increases by one. When a five is removed the image expands, since \((D_iT/5)T^*=D_i\), and the depth decreases by one. At depth \(j>0\) an image \(M\) has a unique containing neighbor of depth \(j-1\) in this walk, namely \(M+5^{j-1}R^2\). The containing image adjacent in the walk contains both summands, and the local Smith exponents give it the same indices as the sum.

Store successive ancestor lattices in a stack, pushing on a depth increase and popping on a decrease. The latter can change the matrix representing the same image. Retain the actual normalized prefix at that depth. Equivalently, take the last prefix at each depth up to the endpoint. The final depth is \(2h\). Iterating the ancestor formula gives \(P_jR^2=AR^2+5^jR^2\) for the retained matrices. One may set \(P_0=I\). At all embeddings the operator norm of the unnormalized prefix is \(5^{i/2}\), so coefficientwise five-content and matrix arithmetic use polynomially many bits. Ordinary HNF can verify each reported image.

Consecutive retained images have an integral transition \(P_j^{-1}P_{j+1}\) of squared scale five. At a named level the preimage of \(N_j\) has the single dyadic congruence \((P_jw)_2-(P_jw)_1=0\bmod Q\). Its squared minimum, multiplied by \(5^j\), is exactly the minimum of \(N_j\). Both coefficients of this congruence are units modulo two since the factors are the identity there. At the endpoint its preimage is the original dyadic graph up to an integral isometry. Thus all joint levels have explicit integral coordinates with a known length scale. Selecting a shortest vector after tightening the two congruences still requires an optimization step.

[Exact one-digit minima and named differences](FIVE_ADIC_ONE_DIGIT_MINIMA.md) and [Gaussian divisibility along the gate word](FIVE_ADIC_PREFIX_CONTENT.md) examine operations on these selections.

## Cost of ordering the actual difference labels

There are polynomial-bit unary sources on which every two-track transport of the stated kind has a large first winning difference. Use an integral ideal \(I\) in a good nonprincipal class from part 2 of [the ideal class minimum theorem](../../IDEAL_CLASS_MINIMUM.md). It gives \(A_K(sv)>c n^{3/4}\) whenever \(0\ne v\in I\), \(s\ne0\), and \(sI\subseteq R\), where \(A_K\) averages absolute values over the field embeddings. One can use the ordinary coefficient metric on such an ideal.

Apply the [unary dyadic graph construction](../../DYADIC_GRAPH_LIFT.md) with a written-column incumbent and its strictly separating cap. To prescribe \(H=1\bmod 2^kR\) at any fixed \(k\), round the coefficients of \(QU\) to the prescribed classes modulo \(2^k\), take the convolution error bound \(C=n2^{k-1}\), and choose the scale \(a\) divisible by \(2^k\). Enlarge \(a,Q\) by the same inequalities in that construction. Its proof then places every minimum on a single saturated line whose lattice is isomorphic to \(I\). The fixed-five transport carries this saturated lattice isomorphically onto a saturated line \(S\) in its final target \(N\).

Let \(h_0\) be the Gaussian scalar generating the ideal of feasible differences \((y-x)/Q\) from [the two-prime fiber formula](FIVE_ADIC_ONE_DIGIT_MINIMA.md). The normalized difference \(\ell(x,y)=(y-x)/(Qh_0)\) maps \(N\) onto \(R\). Its kernel in \(N\) is the diagonal lattice \(DR(1,1)\) for a nonzero Gaussian scalar \(D\). Thus \(\ell\) cannot vanish on \(S\). Saturation would give \(S=DR(1,1)\), whereas \(S\) has nonprincipal class. Under an identification of \(S\) with \(I\), this reading is multiplication by a nonzero field element \(s\) with \(sI\subseteq R\). For every shortest word \(w\) in \(N\), Parseval and the arithmetic-quadratic mean inequality give
\[
                   q_0(\ell(w))\ \ge\ A_K(\ell(w))^2\ >\ c^2 n^{3/2}.
\]
This holds for every allowed choice of transport on these source graphs. Since \(\ell(N)=R\), all coefficient vectors with \(|z_i|\le (c/2)n^{1/4}\) are distinct feasible difference labels strictly earlier in squared-norm order than every winning label. There are \(n^{n/4}e^{-O(n)}\) of them. For this normalized difference the minimum over the real affine fiber is exactly \(Q^2|h_0|^2q_0(z)/2\), so these labels pass that lower-bound test as well. Their cheapest completions can exceed the incumbent. The count concerns unfiltered enumeration by difference norm. Given \(S\), one can restrict the labels to the proper ideal \(\ell(S)\) and invert the reading on the field line. This gives a unary ideal with the metric induced from \(S\), still in degree \(n\). The count supplies no bound on algorithms that acquire a winner using that ideal or the joint physical cost.

The same norm-order conclusion holds for any surjective \(R\)-linear reading \(f:N\to R\) on this family, even one chosen using \(N\). Here \(N\simeq L_H\simeq R^2\). A lift of \(1\) splits off a free summand, so \(\ker f\) is a rank-one projective with trivial determinant class and hence is principal. It cannot contain the saturated nonprincipal winning line. Part 2 of the same theorem applies to \(f\) on that line, and surjectivity again makes every label in the coefficient box feasible. This extension does not assert an efficient exact fiber optimizer for arbitrary \(f\).

The same family can simultaneously prevent strict shortening by the two Gaussian primes along any fixed-five unitary path. Divide \(I\) by all its common factors \(2+i,2-i\), keeping an integral ideal of the same class and polynomial height. Then \(D_I=[R:I]\) is prime to five. Each coefficient-norm minimizer \(x\in I\) is a unit at both primes: if either Gaussian prime divided \(x\), division would stay in \(I\) and divide its energy by five. In the unary construction the denominator of \(U\) divides \(D_I\). Prescribe \(H=QU\bmod5R_5\) as well as \(H=1\bmod2^kR\), where \(R_5=R\otimes\mathbb Z_5\). Joint coefficient rounding increases the stated error bound to \(5n2^{k-1}\). Thus every winning lift \(w=(x,(H-QU)x)\) has second entry in \(5R\), and \(w^*w\) is a unit at both primes. If a numerator \(B=5^bV\) of any exact unitary over \(R[1/5]\) sends \(w\) to a vector divisible by \((2+i)^u(2-i)^v\), the identity \((Bw)^*Bw=5^{2b}w^*w\) gives \(u+v\le2b\). Removing these factors cannot strictly lower its squared norm. Thus a large winning difference and a unit Hermitian profile at five coexist on actual input graphs. [Simultaneous prefix-content calculation](FIVE_ADIC_PREFIX_CONTENT.md)
