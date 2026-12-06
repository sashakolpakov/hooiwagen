# Folded midpoint markers and exact ambiguous buckets

Fix an integral guide \(g\) and an adjacent-rounding chart around \(g/2\). A physical record consists of an allowed rounding \(x\) and a companion \(y\), with \(q(x)\le H_L,\ q(y)\le H_R,\ q(f)=B\) for \(f=x-y\). All three coefficient energies are original integer energies. The native test is \(\sigma(f)=0\) for the original prime. A companion may be otherwise unrestricted or subject to additional written additive guards. Each record has exactly one physical difference \(f\), and for a fixed \(f,x\) its \(y=x-f\) is determined.

## Cancel before measuring the error

For a sign mark \(\chi(x)\) define
\[
      d(f)=\sum_{\substack{x\ {\rm eligible}\\(x,x-f)\ {\rm in\ chart}}}\chi(x).
\]
The desired signed bucket is \(\sum_{\sigma(f)=0}d(f)\). Folding at the *same physical word* is exact because native status depends only on \(f\). In particular positive and negative occurrences of the same \(f\) cancel before taking an absolute error bound. A signed bucket can have small folded error even when its ordinary pair population or its unmarked foreign mass is large.

There is an exact small-counter price for
\[
L=\sum_f (1-K(f))d(f)^2 .
\]
Here \(K=1\) on native words and \(0\le K\le\epsilon<1\) on foreign words. In the coefficient case one can use an exact rational filter with fixed \(\epsilon=1/4\). Let \(a(f)\) be the raw centered prime reading, \(|a(f)|\le H\), and let \(J=\{jp:|jp|\le H\}\). Average the tests \(a(f)\bmod\ell\in J\bmod\ell\) over \(M\) distinct small primes not dividing \(p\). Each foreign raw reading passes at no more than \(|J|\log_2(2H+1)\) of those primes, by the prime divisors of the nonzero differences \(a(f)-v\), \(v\in J\). Take \(M\) more than four times this bound. Each term uses one numerical small residue counter, and the pool and largest numerical modulus are polynomial in the original bit length and the numerical cap \(B\). The \(M\) tests are contracted by summation, not intersection.

For one term, concurrently choose the common difference digit \(f_i\) and the two local rounding digits \(x_i,x_i'\), each with at most two choices. Use the four partial energies of \(x,x',x-f,x'-f\) and the one common difference energy of \(f\). Accumulate the small residue along the common \(f\). Multiply the two signs along the path. If a mark is not a product of local signs, include its written state complexity. This is a polynomial-size transfer in \(n,B,H_L,H_R,\ell\) and the numerical guard widths of both copies. It uses neither a p-state counter nor a square of the original prime label set. The sum of terms above is nonnegative and rational, despite the individual signed path weights.

For integral signs use \(|d(f)|\le d(f)^2\). Thus
\[
      \sum_{\sigma(f)\ne0}|d(f)|\le L/(1-\epsilon).
\]
If \(L\le T\), contract the one-copy signed bucket with a tighter filter satisfying \(\epsilon'<(1-\epsilon)/(4(1+T))\) and round to the nearest integer. This obtains the exact native signed count, of any magnitude. The running time is polynomial in numerical \(T\) and the same written transfer resources. A coefficient-wise cross version of the synchronized transfer calculates the exact rational Gram \(G_{ij}=\sum_f (1-K(f))d_i(f)d_j(f)\). Its kernel gives every rational linear combination of the written marks vanishing on every foreign physical difference individually.

The tighter filter can be avoided even when \(L\) is large. Use the fixed filter above and a packed injective nonnegative integer \(z(f)\), formed in any radix large enough for the physical digit alphabet. Attach the powers of \(z(f)\) through order \(2k\) to the five-counter transfer by binomial translation. Their moments have the exact positive measure \((1-K(f))d(f)^2\). The \((k+1)\)-square Hankel matrix has rank \(\min(k+1,s)\), where \(s\) is the number of foreign physical differences with nonzero folded sign. A Vandermonde factorization proves the rank test. If \(s\le k\), solve for the monic support annihilator from the moments through order \(2s\), factor it over the rationals, and unpack its integer roots. Ordinary polynomial factorization and rational elimination cost polynomially in \(k\) and the input bit lengths. At a listed \(f\), compute \(d(f)\) by the two-budget rounding transfer with that \(f\) fixed, then subtract all the listed foreign contributions from the unfiltered signed total. The cost of a failed rank test is included. The same method with \(1-K\) replaced by one lists all nonzero folded signed contributors, and each listed name is checked at the original prime. This version can follow a single cheap modular gate and does not even need the filter family.

An alternative certificate uses a written bank of small-residue pass flags, all one on native words. Let \(Z(f)\) be their sum. If the transfer gives
\[
\sum_f (1-K(f))d(f)^2\binom{Z(f)}{k+1}=0 ,
\]
then on every foreign \(f\) with \(d(f)\ne0\) at most \(k\) tests pass. Multiplying \(d(f)\) by \(\binom{Z(f)}{k+1}/\binom{M'}{k+1}\), where \(M'\) is the bank size, gives its exact native-only sum. Both contractions expand over flag subsets of size \(k+1\) and pay their simultaneous numerical counter sizes. They do not need small folded mass or a small signed support if this low-degree incidence certificate holds.

## Branch only on ambiguous anchor prefixes

Order the \(m\) fractional rounding bits. At an anchor prefix \(\pi\), define \(d_\pi(f)\) as the number of its admissible continuations with next bit zero minus the number with next bit one, with the same difference \(f\) on both sides. This is a signed mark on the prefix chart. Its native count \(D_\pi\) equals \(N_{\pi0}-N_{\pi1}\) for the two unknown genuine counts.

Whenever a cutoff declares the signed count affordable by either method above, compute it exactly. Follow the zero child for \(D_\pi\ge0\) and the one child otherwise. If the parent is occupied, this child is occupied, including a tie. At a cutoff failure follow both children. At a leaf solve the actual named companion fiber and verify the original grade and budgets. If there is no verified leaf, the chart is empty provided every queried leaf is priced. No unmarked count and no singleton hypothesis is needed.

If \(h\) visited nodes fail the cutoff, there are at most \(h+1\) named leaves and at most \((m+1)(h+1)\) visited nodes. For the mass cutoff \(L_\pi>T\), an input certificate can bound the number of all possible failed nodes at each depth. Constrain both rounded anchors to have the same bits through that depth and mark the product of the next-bit signs. The two-copy transfer returns \(\sum_{|\pi|=j}L_\pi\), with an extra common shorter prefix pin if desired. This gives \(h_j\le \sum_{|\pi|=j}L_\pi/T\). Heavy prefixes can also be found by positive additive mass descent through these pins. It is unnecessary to evaluate every lighter prefix. The price of a complete named leaf is separate, and the proof requires an actual bound on the visited ambiguous nodes or the measured masses for a uniform fast conclusion.

## Physical cancellations at the middle grade

With no additional constraints on companions, a full reflection \(x\mapsto g-x\), \(y\mapsto g-x-f\) keeps \(f\) fixed and complements every rounding bit. It is free of double occurrences at the first shell if \(g\) is sufficiently near-short. Let \(G=q(g)\), \(o=o(g)\). The two companion energies add to
\[
q(x-f)+q(g-x-f)=2B+q(g-f)-B+(o-G)/2.
\]
If \(B=\mu\), \(g\) is not a minimum and \(2H_R<2B+(o-G)/2\), a native \(f\) cannot have both companions affordable, since \(q(g-f)\ge B\). Remove both members of each reflected pair on their intersection, using the extra additive reflected left and right energies. Every native remains and every odd Walsh marker had total weight zero on that removed pair. A stronger sound guard \(q(g-f)\ge B\) itself removes all such pairs by one additive score test. These cuts need a certified lower bound when used on a trial grade rather than on the first shell.

For a ternary difference \(f\) at even grade \(B=2H\) and caps \(H_L=H_R=H\), every local split is disjoint and conformal. Hence \(x_i\in\{0,f_i\}\). A free rounding site has \(|g_i|=1\) and \(f_i=g_i\). If there are \(t\) free sites and the forced digits spend \(b\) of the left budget, exactly \(H-b\) are chosen for the left arm. For a sign-normalized Walsh mask meeting these sites in \(s\) positions, its folded count up to its deterministic sign is
\[
\sum_j(-1)^j\binom{s}{j}\binom{t-s}{H-b-j}.
\]
In particular it vanishes for odd \(s\) when \(t=2(H-b)\). Three small counters price this local cancellation directly.

For an ordinary relative mark, take two fractional sites of equal sign-normalized guide magnitude and orientation. Swapping their choices preserves both energies whenever the two sign-normalized difference digits agree. Thus the folded difference of the two one-bit signs vanishes on this whole word class, at any grade. A transfer for the relative mark can cheaply add the inequality between those two difference digits. On a singleton anchor chart exact relative marks against a pivot in each equal-guide class determine every bit, except possibly one common bit in a class where all signs agree. Trying all of these common bits costs exponential only in the number of classes. Each admitted output is verified on the original fiber.

There is a fully input-dependent limitation. For a ternary guide of support size \(s\ge H\), choose \(H\) of its own sites with its signs and another \(H\) signed sites outside the guide. Their two half words give a distinct \(f\) at grade \(2H\), with exactly one eligible anchor. Every Walsh mark has folded magnitude one on every such \(f\). At most \(2n\) companions for each anchor can be native at the first shell, by the pairwise obtuse bound on a same-key half-ball. Thus the squared folded foreign mass of every Walsh mask is at least
\[
\binom{s}{H}\left(2^H\binom{n-s}{H}-2n\right)
\]
on this family. These words also pass \(q(g-f)\ge B\) for \(q(g)\ge B\). Even arbitrary anchor-only weights cannot eliminate the foreign exterior choices at an anchor they retain. This is a barrier for folding only at the same physical difference and reweighting by the anchor. Opposite-dependent gates and cancellation across distinct differences at a common raw label are outside it.
