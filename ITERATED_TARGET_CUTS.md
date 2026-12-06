# Repeated character cuts on an exact shell

Let a finite list of words have a syndrome in a finite abelian group. Write
\(A\) for its size and \(M\) for the number with syndrome zero. In the native
split-prime problem the list consists of the integer words of a specified
squared Euclidean norm, and the syndrome is evaluation at \(\omega\) in
\(\mathbb F_p\). The [shell selector](FOURIER_SHELL_SELECTION.md) samples
with weight \(|K(s)|^2\) when a finite Fourier description of \(K\) is supplied.
With \(K(0)=1\), its success probability is \(M/Z\), where \(Z\) is the sum
of the weights.

## A cut with a guaranteed target distribution

Choose independent uniform characters \(\chi_1,\ldots,\chi_k\) of the syndrome
group. Use

\[
 K(s)=\prod_{j=1}^k (1+\chi_j(s))/2.
\]

Each valid word retains weight one in every round. For each nonzero syndrome,
character orthogonality gives expected squared weight \(2^{-k}\).
Consequently \(\mathbb E[Z-M]=(A-M)2^{-k}\). For a nonempty shell, take
\(k=\lceil\log_2(4A)\rceil\). With probability at least \(3/4\),
\(Z\le M+1\). If \(M\ge1\), sampling this distribution then returns a valid
word with probability at least one half. For the native input the character
choices and the ordinary shell count are inexpensive. Expanding the squared
weight for the existing suffix transfer takes up to \(3^k\) terms before
merging equal frequencies. At large \(A\) this selection theorem leaves an
exponential sampling cost.

## A limit for every finite Fourier menu

Take the true minimum shell of the native split-prime problem. Write \(s_0\)
for the smallest support of a minimum. For every choice of \(L\ge1\) additive
frequencies and complex coefficients with \(K(0)=1\),

\[
 \boxed{\displaystyle \Pr[\text{native minimum}]\le
 \min\!\left(1,2\Pr[\operatorname{Bin}(s_0,1/2)<L]\right).}
\]

The choices may depend on the entire input and on the minimum. To prove it,
consider on a Boolean cube a function

\[
 F(x)=\sum_{j=1}^L c_j\prod_{i=1}^s z_{ij}^{x_i},
 \qquad |z_{ij}|=1.
\]

Let \(T(s,L)\) bound \(|F(0)|^2/\mathbb E|F|^2\) over nonzero functions of
this form, and set \(T(s,0)=0\). Split on the last coordinate to get
\(F_0,F_1\). For the last-coordinate phase \(z\) of any one term, set
\(G_\pm=(F_0\pm\bar zF_1)/2\). The chosen term cancels in \(G_-\).
The squared mean norms of \(G_+,G_-\) add up to the squared mean norm of
\(F\). Cauchy–Schwarz applied to \(F(0)=G_+(0)+G_-(0)\) yields

\[
 T(s,L)\le T(s-1,L)+T(s-1,L-1).
\]

The initial values \(T(0,L)=1\) for \(L\ge1\) give
\(T(s,L)\le\sum_{j=0}^{L-1}\binom{s}{j}\), with out-of-range coefficients
zero.

Now vary the signs of the nonzero coordinates of a native minimum \(f\).
Only \(f\) and \(-f\) in this cube can be native. Otherwise the half-difference
between \(f\) and a third native word has nonempty proper support inside
\(f\), belongs to the kernel since \(p\) is odd, and has smaller energy.
Each additive character restricted to the sign choices is a unimodular
product as above. At the corner \(f\), \(K(0)=1\). The total weight of its
cube is therefore at least
\(1/\Pr[\operatorname{Bin}(s,1/2)<L]\). The cubes partition the minima into
antipodal pairs, are disjoint as sets of words, and may omit other words on
the shell. The binomial lower-tail probability decreases with \(s\).
Summing proves the bound.

On the [dense native prime family](FOURIER_SHELL_SELECTION.md), almost all
eligible primes have \(s_0>n/128\). Any quasipolynomial inverse success
probability therefore requires a linear number of frequencies on these
inputs. A linear number is affordable in principle. Finding a useful menu
of that size or pricing the implicit product efficiently remains open.
