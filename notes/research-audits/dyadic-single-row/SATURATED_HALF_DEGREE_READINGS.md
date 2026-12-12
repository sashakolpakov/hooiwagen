# Two half-degree readings preserve the saturated line of a shortest vector

Alexander Kolpakov

Let \(L\) have fixed rank \(r\) over \(R=\mathbb Z[X]/(X^n+1)\), with the input scalar action and positive invariant rational squared norm \(q\). Take \(n\ge4\) dyadic, \(m=n/2\), \(Z=X^2\), \(O=\mathbb Z[Z]\) inside \(R\), and \(E=\mathbb Q(Z)\). The small degrees admit fixed-dimensional exact search. After the existing quasipolynomial quantum preprocessing, a polynomial list of \(O\)-linear maps into \(O^2\) works for binary input heights and projective modules. For every shortest word \(w\), with simultaneous high probability some map carries \(L\cap Ew\) isomorphically onto the saturated line through its image in the actual image lattice. Its image is a global shortest vector for a positive rational invariant metric on that lattice. We give the metric as a function of \(w\). Computing a suitable metric from the input remains open. The final construction makes the list deterministic after the original frames and recovers the physical line from its projective slope alone.

## A first reading with exact recovery

Use the incumbent \(U\ge\mu(L)\), retained filtration prefix and two bounded integral reading arrays from the paired-frame construction. All words of squared cost at most \(U\) remain in the prefix. Continue to call the retained module \(L\), updating \(r\). Splitting each reading into even and odd coefficient lanes gives \(h=4r\) maps \(v_i:L\to O\). On every affordable word each power-basis coefficient has absolute value at most the known integer \(H=D^{O_r(1)}\), \(D=rn\), taking \(H\ge1\). The rows of both original arrays together generate the ordinary integral dual, so for every rational physical vector \(z\),
\[
       z\in L\ \Longleftrightarrow\ v_i(z)\in O\quad(1\le i\le h).
\]
For \(w\ne0\), put \(\mathfrak b=(v_1(w),\ldots,v_h(w))\). The scalars \(t\in E\) with \(tw\in L\) form precisely the fractional ideal \(\mathfrak b^{-1}\). This equality retains any nonprincipal content. Saturation in this note is in the indicated retained lattice. [Paired integral frames](../../PRIMITIVE_PAIRED_FRAMES.md)

Set \(b=2H+1\) and \(A(z)=\sum_{i=1}^h b^{i-1}v_i(z)\). For affordable \(w\), write \(a=A(w)\). Its coefficients have absolute value at most \(H_a=(b^h-1)/2\). Each coefficient of \(a\) determines its \(h\) balanced digits uniquely. Undoing the first frame and testing the other digits, membership and original cost gives polynomial-bit recovery of any named affordable word. In particular \(a\ne0\) for affordable \(w\ne0\). A single reading can map a shortest word to an integer multiple of a cheaper image word for every positive metric. [Single-reading counterexample](ORBIT_ORTHOGONALITY_AND_HALF_DEGREE_READINGS.md)

## A second reading with the original content

Sample \(s_1,\ldots,s_h\in O\) by drawing all power-basis coefficients independently from \(\{0,\dots,T-1\}\). Use \(C_s(z)=\sum s_i v_i(z)\), \(\Psi_s=(A,C_s)\), and compute the actual image \(Y_s=\Psi_s(L)\) by integer HNF. The target has \(O\)-rank at most two. Each coefficient of \(C_s(w)\) is at most \(hmTH\) in absolute value through \(U\).

Fix a nonzero affordable \(w\) for the probability argument. Every residue class modulo \((a)\) has a representative with coefficient sup norm at most \(mH_a\). For an integral representative \(x\), round each coordinate of \(x/a\) in the rational power basis of \(E\), then subtract \(a\) times the rounded word from \(x\). Translation of a uniform integer cube of side \(T\) by this representative costs at most \(m^2H_a/T\) in total variation distance. Averaging translations on the quotient gives the uniform distribution there. The joint law of the \(h\) samples modulo \((a)\) is within \(hm^2H_a/T\) of independent uniform residues.

Write \(c=C_s(w)\). In the exactly uniform residue model,
\[
   \Pr[(a,c)=\mathfrak b]
       =\prod_{\mathfrak p\mid(a)\mathfrak b^{-1}}(1-1/N\mathfrak p).
\]
At each listed prime a local generator of \(\mathfrak b\) divides every \(v_i(w)\), with at least one unit quotient. After division, avoiding extra valuation in \(c\) requires one nonzero linear form on the residue field to have nonzero value. Each such prime divides \((a)\), so CRT gives independence. At all other primes the valuation of \(a\) already equals that of \(\mathfrak b\).

There is one dyadic prime. An odd residue field contains a root of exact order \(2m\), so its size is at least \(2m+1\). Since \(1\le |N_{E/\mathbb Q}a|\le(mH_a)^m\), the number of distinct odd factors is at most \(m\log(mH_a)/\log(2m+1)\). From \(\log(1-1/q)\ge-1/(q-1)\), the product is at least \(\tfrac12\exp[-\log(mH_a)/(2\log(2m+1))]\). Take the smallest integer \(k\ge0\) with \((2m+1)^k\ge mH_a\), put \(\epsilon=2^{-k-2}\), and choose \(T\ge2hm^2H_a/\epsilon\). Then \(k=O_r(1)\), \(T\) can be taken polynomial in \(D\), and success per trial is at least \(\epsilon\). Constructing the maps requires neither factoring \(a\) nor knowing \(w\).

There are at most \(b^{mh}\) affordable words. At least \(\lceil(mh\log b+\log(1/\delta)+1)/\epsilon\rceil\) independent maps give simultaneous coverage with probability at least \(1-\delta\). HNF tests equality of the two ideals on any proposed word. The simultaneous statement uses the usual success qualification of the preceding frame construction. All postprocessing and unsuccessful draws together have polynomial bit cost in the input and \(\log(1/\delta)\) at fixed \(r\). The two-generator fact for Dedekind ideals and the CRT step are classical. Here one reading is fixed by affordable-word recovery and the random readings must serve all affordable words with polynomial numerical coefficient bounds. [Prior on finite ideal generators and recovery](ROUGH_QUOTIENT_SELECTION_AUDIT.md)

## A positive invariant metric that exposes the word

On a successful pair put \(y=(a,c)=\Psi_s(w)\), using parentheses for the vector here. If \(ty\in Y_s\), both coordinates are integral, so \(t\in(a,c)^{-1}=\mathfrak b^{-1}\) and \(tw\in L\). Conversely \(tw\in L\) gives \(ty\in Y_s\) by linearity. Hence
\[
           Y_s\cap Ey=\Psi_s(L\cap Ew)
\]
with the same scalar parameters on both sides. The kernel transverse to the line may have large rank.

For a shortest \(w\), use the rational quadratic form on \(E^2\)
\[
          Q_{w,s}(u,v)=q\big((u/a)w\big)+2U\,q_0(av-cu)
\]
where \(q_0\) is the coefficient squared norm on \(O\). Multiplication of both outputs by \(Z\) preserves it. Its extension to real coordinates is positive definite because multiplication by \(a\) is invertible and the first summand is positive definite in \(u\). On integral outputs off \(Ey\) the second term is at least \(2U\). The labels on \(Ey\) of cost at most \(U\) are exactly the images of the words \(tw\in L\) with \(q(tw)\le U\). Every shortest vector of \((Y_s,Q_{w,s})\) decodes to an original shortest word, including \(y\) itself. Given \(w\), field inversion and the written \(G,J\) compute the matrix in polynomial bit cost. A named affordable label already recovers \(w\) by the first reading.

For retained \(r\ge2\), each image has ordinary dimension at most \(n\) compared with source dimension \(rn\). At \(r=1\) a map of full \(E\)-rank transports the whole source metric by inversion, keeping its ordinary dimension. On a proper quotient, minimizing over real lifts can introduce cheaper integral labels whose short lifts are fractional. The input supplies the lattice menu, the recovery maps and the exposed-line property. Computing an appropriate metric, or selecting a line and searching it efficiently, still determines the cost of a recursive solver.

## Recovering the physical line from its slope alone

A modified pair needs only the **slope** of a successful image line. It computes a nonzero physical word on the correct line and its inherited metric. A list of candidate slopes can therefore be processed with every unsuccessful trial charged.

Use \(C(z)=\sum_i t_i v_i(z)\), with independent rational integers \(t_i\) uniform in \([0,16m)\). For a fixed nonzero affordable \(w\), write \(c=C(w)\). At each embedding \(\sigma\), condition on all coefficients except one whose \(|\sigma(v_i(w))|\) is maximal. The possible sums lie along a line. A disk of radius this maximum contains at most three of the equally spaced possibilities. The maximum is positive at each embedding. A union bound gives probability at least \(13/16\) of the simultaneous guard
\[
               |\sigma(c)|\ge\max_i|\sigma(v_i(w))| \quad\text{for every }\sigma .
\]
In particular \(c\ne0\), and the coefficient sup norm of \(c\) is at most \(H_C=16mhH\).

Choose \(T\) by the previous content proof with \(H_C\) in place of \(H_a\). Take an integer \(K_0\ge H\) bounding the coefficient norm of the element we will take from a named ideal. One choice is \(K_0=\lceil 10m\sqrt m H_C\rceil\). The coefficient lattice of a nonzero \(O\)-ideal has just one canonical slope by the irreducible isometric rotation. Theorem B(b) supplies a nonzero ideal element of length at most \(\Phi_m\lambda_1\), with \(\Phi_m\le10m\). On the intended line the ideal contains \(c\), of length at most \(\sqrt m H_C\). Alternatively use \(K_0=2^m m(H_C+H)\). Ordinary exact LLL then gives the required length deterministically in polynomial bit time per slope. The latter version permits exponential numerical labels at polynomial binary height. [Independent-vector bound](../../PUBLISHED_BOUNDARY.md)

Set \(b_0=2K_0+1\), \(F=1+2hm(T-1)K_0\). Independently draw \(s_i\in O\) from the coefficient box of side \(T\). Form
\[
 A(z)=F\sum_i b_0^{i-1}v_i(z)+\sum_i s_i v_i(z),\qquad \Psi(z)=(C(z),A(z)).
\]
For arrays whose digits have magnitude at most \(K_0\), round \(A(z)/F\) coefficientwise and read the balanced digits to recover the arrays. Conditional on the guard, the residues of \(s_i+F b_0^{i-1}\) modulo \((c)\) obey the same uniform approximation. Thus \((c,A(w))=\mathfrak b\) with probability bounded below at fixed \(r\). Both conditions hold on a constant fraction of trials for each affordable word. Repeating independently as before gives simultaneous coverage with high probability. The polynomial version has polynomial numerical coefficient bounds for both output readings on all affordable words.

For a proposed finite slope \(\lambda\in E\), compute by kernel, projection and HNF the ideal
\[
       J_\lambda=\{u\in O:(u,\lambda u)\in \Psi(L)\}.
\]
Reject a zero ideal. Otherwise take a nonzero \(c_0\in J_\lambda\) by the chosen short-vector procedure. If \(\|c_0\|_2>K_0\), discard this trial. For the true slope \(\lambda=A(w)/c\) on a successful pair, the bound holds on success of that procedure. The equality of scalar multiplier ideals gives \(tw\in L\) for \(t=c_0/c\). The guard and Parseval give
\[
       \|v_i(tw)\|_2^2=m^{-1}\sum_\sigma|\sigma(c_0)|^2
                 |\sigma(v_i(w))/\sigma(c)|^2\le\|c_0\|_2^2.
\]
All digits lie within \(K_0\), even when \(tw\) costs more than \(U\). Linearity gives \(A(tw)=\lambda c_0\). Round this known integral element after dividing by \(F\), unpack and solve for the physical word in the original frame. Check integrality, digit bounds and both image coordinates. Every accepted branch gives a genuine nonzero source word. At the intended slope it is precisely \(tw\). Compute the saturated source line, its Gram and the induced action by rational elimination and integer HNF. Its minimum equals the original minimum on a branch through a source minimizer. Other slopes may return lines with larger minima.

One can also compute an exposing metric from this slope. Write \(\lambda=p/d\) for \(p,d\in O\), \(d\ne0\), by clearing denominators. For the decoded \(z=tw\), use
\[
              q\big((u/c_0)z\big)+2Uq_0(dv-pu).
\]
The first term equals \(q((u/c)w)\). Thus metric construction is priced before a shortest label is known. The LLL version processes each supplied slope in time polynomial in the original input and its written bit length after the paired-frame preprocessing. Selecting a suitable slope and solving the resulting degree-\(m\) unary SVP remain separate costs.

The polynomial numerical version gives one finite positive case. Suppose a successful slope lies in a standard dyadic subfield of \(E\) of degree \(g\). Expand \(A(w),c\) in the relative power basis over that subfield by grouping coefficients. For any nonzero block \(c_j\) the relation gives \(\lambda=A(w)_j/c_j\) with both heights bounded by the public polynomial output bounds. Enumerating all such fractions costs \(D^{O_r(g)}\) including duplicates and rejections. At \(g=O(\log D)\) the candidate source lines and their inherited metrics can be produced in quasipolynomial time, amplifying the preceding bounded-error calls as necessary. Arbitrary inputs lack a corresponding coverage theorem for the degree of a winning slope.

## Searching all small subfields

The small-degree slope enumeration works for **every** subfield of degree at most \(g\). The dyadic cyclotomic Galois group is abelian of rank at most two. Enumerate its subgroups by generator pairs, retaining index at most \(g\). For each subgroup take the orbit sums of \(Z^{-j}A(w)\) and \(Z^{-j}c\), \(0\le j<m\). If the slope is fixed by the subgroup the ratio is that same slope whenever the denominator is nonzero. Some denominator is nonzero by the nondegenerate relative trace pairing. Automorphisms permute the power basis with signs, so each sum has coefficient height at most \(m\) times the known output bound. Invariant arrays have one free integer per consistent signed orbit and zero on sign-inconsistent orbits. Their rational dimension is the field degree. Enumerating the numerator and denominator therefore still costs \(D^{O_r(g)}\), without knowing the field or a nonzero block.

## A deterministic polynomial list after the original frames

Enumerate the \((16m)^h\) possible archimedean coefficient tuples. The guard proof ensures one works for every affordable word. For the second reading, the following deterministic list of noise vectors works for all nonzero \(c\) of coefficient height at most \(H_C\). It applies also to the earlier construction with its packed modulus.

Write \(l=mh\) and \(G_c=(O/(c))^h\). A nontrivial additive character has some coefficient phase of distance at least \(1/(mH_C)\) from an integer. Reduce its phases into \([-1/2,1/2]\). In a nontrivial block the transpose of the multiplication matrix of \(c\) sends this vector to a nonzero integer vector. Each row has absolute sum at most \(mH_C\). Start with all \(k e_j\), \(1\le j\le l,\ 0\le k<L_0\), choosing the least \(L_0\ge2mH_C\) of the form \(l u^2\), so the list size is a polynomial square. The normalized geometric sum at the separated coordinate is at most \(1/(2L_0\|\theta_j\|_{\mathbb R/\mathbb Z})\le1/4\). Thus each nontrivial character has bias at most \(1-3/(4l)\).

On any square list take the 64th power of the lazy Margulis–Gabber–Galil walk, of nonconstant operator norm at most \(((1+5\sqrt2/8)/2)^{64}<1/8\) and square degree \(d_0=16^{64}\). Replace the list by sums of endpoint labels over all directed edges. Its size is multiplied by \(d_0\) and stays square. For phases of mean magnitude \(a\), the new bias is at most \(a^2+(1-a^2)/8\), by splitting off the constant part. Above \(a=1/2\), the gap from one grows by a factor at least \(21/16\). The interval \([0,1/2]\) is invariant for the upper bound. Thus \(O(\log(2l))\) iterations give bias at most \(1/2\). The list stays polynomial, and coefficients at most double per iteration. [Graph construction and bound, Theorem 8.2](https://www.ias.edu/sites/default/files/math/csdm/05-06/shoory_expander_graphs_and_their_applications.pdf#page=69) · [Derandomized squaring](https://arxiv.org/pdf/1304.5010#page=5)

On the final index graph write its normalized walk as \(P=\Pi+R\), where \(\Pi\) is the constant projection and \(\|R\|\le1/8\). For the diagonal matrix \(D_f\) of any nontrivial character's phases, \(\|P D_f P\|\le1/2+2/8+1/64<4/5\). Enumerate all walks of \(2t\) edges, emitting the sum of their \(2t+1\) labels. The mean phase is a constant-vector matrix element of \(D_f P D_f P\cdots P D_f\). Grouping disjoint \(P D_f P\) factors bounds its magnitude by \((4/5)^t\). For desired bias \(\eta\), listing takes polynomial size and time in \(l,H_C,1/\eta\), with polynomial numerical coefficients. In the masked reading set \(T\) equal to one plus the largest output coefficient before choosing \(F\).

Let \(k\) be the above log-norm bound using \(H_C\), \(N_0=1+mk\), \(S_0=1+k\). There are at most \(N_0\) bad prime events whose uniform probabilities sum to at most \(S_0\). The uniform probability of avoiding them is at least \(\epsilon=2^{-k-2}\). Take an odd \(s=O_r(1)\) with \(S_0^{s+1}/(s+1)!<\epsilon/4\). The lower Bonferroni truncation through \(s\) differs from the uniform avoidance probability by at most that error, by CRT independence. Each intersection is a coset of an additive subgroup in \(G_c\). Its indicator has normalized Fourier coefficient absolute sum one by character orthogonality. Each intersection probability therefore changes by at most \(\eta\) on the constructed multiset, including after translating by the packed coefficients. Choose \(\eta=\epsilon/[4(N_0+1)^s]\). A positive fraction of list entries succeeds for **every** eligible \(c,w\). No prime list, hidden ideal, factorization or simultaneous probabilistic test enters this step. All post-frame map construction is deterministic polynomial time at fixed \(r\). With the larger LLL radix, named-slope processing is deterministic too. The original frame construction retains its quantum and success-probability qualifications.

## Composition and bit cost

Suppose an input procedure supplies at most \(d^{O_r(1)}\) map-and-slope pairs per node of ordinary dimension \(d\), with one successful branch through a shortest vector. Suppose its running time is \(2^{O_r(\log^2 d)}\) times a polynomial in written input length, including incorrect guesses. This would suffice for the original target. Apply the decoder to every pair, then recurse on the saturated source lines in degree \(n/2\). After the first step their field rank is one. At the last degrees use fixed-dimensional search. Verify leaf words against the original lattice and Gram. A minimum-bearing branch remains available at each level. The product of polynomial branch counts across dyadically decreasing degrees is \(2^{O_r(\log^2 n)}\). Error probabilities can be budgeted across the tree with \(O_r(\log^2 n)\) additional bits in their logarithms.

Keep each subspace in coordinates of the original source and resaturate there. A correct nested subspace at degree \(e\) is spanned by \(w,J^{n/e}w,\ldots,J^{(e-1)n/e}w\) for a source word through the original incumbent \(U\). Its coordinates are bounded by \(\sqrt{U\max_i(G^{-1})_{ii}}\). Compute bounds for the powers of the original \(J\) through \(n\). Hadamard now gives a common polynomial bit bound for the minors of every such spanning matrix. Divide by any nonzero pivot minor to obtain a rational coordinate chart whose reduced numerators and denominators satisfy that bound. Reject charts exceeding it. Compute a fresh saturated basis, induced Gram and action from the bounded chart and original input. This keeps all recursive input lengths, including those on unsuccessful branches, under one polynomial in the original size. A different shortest vector can be chosen at a later successful node since it still has the original minimum. The unproved hypothesis is the slope-selection procedure.

## Exact check on a proper image

Take degree eight over the rationals, two original tracks, and \(E=\mathbb Q(\zeta_8)\) of degree four. In the four coefficient lanes over \(O\), numbered \(0,\ldots,3\), first use the source squared cost \(2q_0(x)+q_0(y)\) on the two original tracks. Take readings with columns \((3^j,(j+1)+Z)\). Only the \(y\)-track axes minimize the source form. The single first reading sends them to 9 or 27 times a signed monomial in its full image \(O\). The joint image HNF has index one in \(O^2\). Exact enumeration with each of the two exposing forms gave minimum one and eight signed minima. Unpacking the two shells recovered all sixteen source minima.

To test slope-only recovery beyond the source cap, replace the \(y\)-track cost by \(q_0(y/g)\) with \(g=1+Z+Z^2\), a unit of determinant one. Use normalizing coefficients \(3,5,7,11\), base 2001, and rounding factor 160001. The two successful slopes were supplied to the decoder. HNF returned the ideals \(7O,11O\). Ordinary LLL and digit recovery produced a source vector of cost **three** on each of the two true lines. Their inherited metrics both have minimum **one**, witnessed by \(g\) in the corresponding lane. This checks that the decoder can recover the right subproblem even when its output word exceeds the incumbent. The fixture uses explicit maps and supplied slopes. [Exact PARI/GP check](../../../code/research-audits/dyadic-single-row/half-degree-slope-check.gp) · [Independent quotient-metric analysis](TWO_READING_QUOTIENT_METRICS.md)
