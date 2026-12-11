# Identical local observations inside every parent, with different first grades

Alexander Kolpakov

For each dyadic \(n\ge32\), take \(R=\mathbb Z[X]/(X^n+1)\), \(Q=n^3\) and \(i=X^{n/2}\). There are two unary multipliers \(H,H'\) giving graphs \(y=Hx\bmod Q\) and \(y=H'x\bmod Q\) with squared Euclidean minima \(\mu_0\) and \(4\mu_0\), where \(n/32<\mu_0\le n+1\). The graphs agree at every proper dyadic modulus. **Inside each named parent modulo \(Q/2\)**, their uniformly distributed child labels have identical joint distributions on any \(k\le\lfloor n/32\rfloor\) named physical coordinates, together with the full scalar grade modulo \(2Q\). Their exact physical grade moments through order \(k\) also agree there.

The slope is sampled with success probability greater than \(0.95\). The following argument proves existence and gives the sampling cost. It does not require running a minimum-distance test to generate a sample. The binary entropy argument and the modularly isometric top twist come from earlier analyses. Here a binary unitary slope makes the modular grade constant inside the very same parents where the small coordinate projections agree. [Binary distance for dyadic graphs](HALVING_AND_BINARY_TRELLIS.md#binary-slopes-with-large-primal-and-dual-distance) · [Top twist and modular grade](MODULAR_GRADE_TRANSFORM_AND_FIRST_MINIMUM.md#identical-residue-functions-and-different-first-grades)

## A binary self-dual graph of linear distance

Write \(A=R/2R=\mathbb F_2[\pi]/\pi^n\), \(\pi=1+X\), with conjugation \(X\mapsto X^{-1}\). Choose \(v\) uniformly in \(A^\times\), and let \(h=v/\bar v\). The sampling, unit inversion and product use polynomial bit time. Since \(h\bar h=1\), the systematic length-\(2n\) binary graph \(C_h=\{(u,hu):u\in A\}\) is self-orthogonal and has dimension \(n\), hence is self-dual.

Fix a nonzero \(u\) of \(\pi\)-valuation \(n-d\). Its annihilator is \((\pi^d)\). Reduction of units onto \(A_d^\times\), \(A_d=A/\pi^d A\), is surjective. Thus \(hu\) is uniform on an orbit whose size is the image order of \(v\mapsto v/\bar v\) on \(A_d^\times\). The fixed units form exactly half the conjugation-fixed additive subspace in \(A_d\), by reduction of its constant term in the \(\pi\) basis. Consequently the image order is \(2^{\operatorname{rank}(1+\mathrm{conj})}\). Since \(\bar\pi=\pi/(1+\pi)\), the elements \(\pi^j+\bar\pi^j\) have distinct leading terms \(\pi^{j+1}\) for odd \(1\le j\le d-2\). Every prescribed value of \(hu\) therefore has probability at most \(2^{-\lfloor(d-1)/2\rfloor}\).

Both tracks belong to the dimension-\(d\) cyclic binary code \(I_d=\pi^{n-d}A\). In the uniform distribution on pairs in \(I_d^2\) of total weight at most \(n/32\), each track has a common coordinate-one probability by cyclic symmetry. Write these as \(a,b\), so \(a+b\le1/32\). Reading an information set of \(d\) positions in each track determines the pair. Entropy subadditivity and concavity bound the number of pairs by \(2^{d(H_2(a)+H_2(b))}\le 2^{2dH_2(1/64)}<2^{d/4}\). [Balanced-code entropy bound](HALVING_AND_BINARY_TRELLIS.md#binary-slopes-with-large-primal-and-dual-distance)

For \(d\le32\), each nonzero track in \(I_d\subseteq I_{32}\) repeats a block of length 32 and has weight at least \(n/32\). Both tracks are nonzero because \(h\) is a unit. For \(d\ge33\) the union bound over the preceding pairs gives total failure probability at most \(\sum_{d\ge33}2^{1-d/4}<0.05\). Hence a sampled self-dual graph has distance greater than \(n/32\) with the claimed probability. Fix any such \(h\).

## The two actual minima

Lift \(h\) coefficientwise to the zero-one polynomial \(H\). Put \(H'=H(1+(Q/2)i)\bmod Q\), and write \(\mu_0\) for the minimum in the ordinary integer graph \(\{(x,Hx):x\in R\}\). A coordinate unit gives \(\mu_0\le n+1\). Every winner has at least one odd input coefficient, since an all-even input and its exact output can be divided by two. Its binary graph word gives \(\mu_0>n/32\).

For a physical pair of grade at most \(4(n+1)\), each coordinate of \(y-Hx\) has absolute value at most \(2(n+1)\) by Cauchy–Schwarz, using the squared row norm at most \(n\) of convolution by \(H\). This is strictly less than \(Q/2\). At both moduli \(Q/2\) and \(Q\) the graph with multiplier \(H\) therefore has \(y=Hx\) throughout this cap. In the graph of \(H'\), any odd input has \(h i x\ne0\bmod2\), so some coordinate of \(y-Hx\) is \(Q/2\bmod Q\), beyond the cap. An even input has no top correction, so every affordable \(H'\)-word is twice an integer graph word. Doubling an integer graph winner attains \(4\mu_0\).

Thus knowing one actual shortest word of the common \(Q/2\)-parent and the written multiplier suffices on this pair. That word itself wins for \(H\), and its double wins for \(H'\). This identifies the ancestry used in the construction and the information omitted by the conditional counts.

## Exact conditional laws and moments

Choose any common \(Q/2\)-parent. Its free input lifts are \(x=x_0+(Q/2)s\) for \(s\in\mathbb F_2^n\). The \(n\) input top bits and \(n\) output top bits together are an affine translate of \((s,hs)\) for both multipliers. The translate can depend on the graph and on the given parent. For each choice of \(k\le\lfloor n/32\rfloor\) physical positions the projected linear map has rank \(k\), since a dependence would give a dual word of weight at most \(k\). Every configuration of those top bits thus has exactly \(2^{n-k}\) children in either graph. The lower bits are fixed by the parent. Using the same half-open convention for the centered physical representatives gives identical distributions of those integer coordinates, including arbitrary intervals and values at the endpoints.

Let \(T\) be the integer negacyclic matrix of \(H\), \(J\) the signed shift and \(B=I+T^{\mathsf T}T\). Use the unreduced integer lift \(T(I+(Q/2)J^{n/2})\) of \(H'\). Since \(J^{n/2}\) is skew orthogonal and \(T^{\mathsf T}T\) commutes with it, the two resulting free-input Gram matrices agree modulo \(2Q\). Indeed \((I+(Q/2)J^{n/2})^{\mathsf T}(I+(Q/2)J^{n/2})=(1+Q^2/4)I\), and \(2Q\mid Q^2/4\). Replacing a physical coefficient by another representative modulo \(Q\) preserves its square modulo \(2Q\). Binary unitarity gives \(B=0\bmod2\) entrywise. It follows that
\[
        (x_0+(Q/2)s)^{\mathsf T}B(x_0+(Q/2)s)
              =x_0^{\mathsf T}Bx_0\pmod{2Q}.
\]
The entire parent therefore has one modular grade, the same in the two graphs. Conditioning jointly on that residue, all coarser data, and the \(k\) named coordinates gives the stated identical counts.

The full physical grade is a sum of centered coordinate squares. Its \(j\)-th power is a sum of products involving at most \(j\) coordinates. More generally, after multiplying by any function of \(b\) additional named coordinates, the exact conditional moment remains identical whenever \(b+j\le\lfloor n/32\rfloor\). The same statement holds after deleting the zero label, since it is the same record in both graphs. Mixtures of the parent counts give the corresponding unconditional statements.

An adaptive observer may choose which coordinate of a uniformly sampled child to read next from the named parent, the modular grade, and earlier values. Every transcript using at most \(\lfloor n/32\rfloor\) distinct physical positions has the same probability in both graphs. An observer may also inspect any number of the identical marginal-count tables. A prescribed full fine input, a dense mixed reading, or a genuine full-grade threshold count provides different information. The argument gives a fourfold discrepancy for these specific local observations on legal marked inputs. It gives no general lower bound on using the full multiplier.
