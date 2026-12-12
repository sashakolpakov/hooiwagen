# Written support after two adversarial shear passes

Fix any even modulus and invertible slope in the [systematic graph model](SHUFFLED_SHEAR_GRAPH_SVP.md). For every sufficiently large degree n there are two legal passes after which every nonzero vector on either native coordinate line uses at least floor(n^(1/3)/16) written coordinates. One arbitrary pass always leaves a pure-line word of written one-norm at most three. This gives a boundary for acquiring a line by testing short written supports.

**First pass.** Let D=2n. Denote the systematic pure second-track indices by b₁,…,bₙ and the oblique first-track indices by r₁,…,rₙ. Modulo two, changing a target column by adding a source column converts coefficients by adding the target coordinate to the source coordinate. Apply this operation in chronological order. Visit all blue indices bᵢ first, using rᵢ as source. Then visit red indices in increasing order. Use bₙ as source for r₁ and use rᵢ₋₁ as source for rᵢ when i>1. The blue unit at b₁ becomes supported on b₁,r₁,bₙ. Every other blue unit becomes supported on bᵢ,rᵢ,rᵢ₋₁. Each triple has one private coordinate and shares exactly two coordinates with its neighbors on the cycle of blue indices. Thus, up to reordering, the image of the blue space is the binary code
\[
  (x,\partial x),\qquad (\partial x)_i=x_i+x_{i+1}.
\]
For message weight 0<s<n with r cyclic runs of ones, its weight is w=s+2r. There are at most \(\binom nr\binom{s-1}{r-1}\) messages with these parameters. The run starts and the ordered list of run lengths determine each message.

**Second pass.** Choose a uniform order of the D indices. Use the following index as source at each target and the first as source at the last target. In visit order, the inverse action on coordinates takes prefix sums and then adds the last bit to the first. For a fixed word of weight w the positions of its ones are uniform. Let \(u=\lfloor w/2\rfloor,\ l=\lceil w/2\rceil\). The prefix-sum word has l positive runs. For odd w its final run ends at the last position. Weight at most K requires w≤2K. At most \(\binom K l\) choices of positive run lengths and \(\binom D u\) choices of free run starts suffice. For K≤D/4 this yields
\[
 \Pr[\operatorname{wt}(\mathrm{prefix})\le K]
 \le \frac{\binom D u\binom K l}{\binom D w}
 =\binom w u\frac{\binom K l}{\binom{D-u}l}
 \le 2^w(2K/D)^{w/2}=(4K/n)^{w/2}.
\]
The terminal addition changes weight by at most one. Sum over the runs, using \(\binom n r\le n^r\). For each fixed s<n the resulting bound is
\[
 (4K/n)^{s/2}\sum_{r=1}^s\binom{s-1}{r-1}(4K)^r
 \le (16K^{3/2}/\sqrt n)^s.
\]
The all-ones message has w=n>2K. Taking \(K=\lfloor n^{1/3}/16\rfloor\), the geometric sum over s≥1 is at most 1/3. Some order therefore gives final weight at least K for every nonzero blue word. For \(K=o(n^{1/3})\) this holds with probability tending to one over these constrained orders. Uniform-interleaver counts for a prefix-sum encoder are classical, as is the one-third exponent for serial concatenation with outer free distance three. Here the two passes realize a cyclic-difference outer code and the prefix-sum encoder, with a single terminal correction. [Kahale and Urbanke](https://doi.org/10.1109/ISIT.1998.708611) · [Kliewer and coauthors](https://arxiv.org/abs/0810.3422)

**Transfer to the lattice.** The two native lanes have systematic coefficients (0,a) and (ma,−fa). Both reduce into the blue space modulo two. Divide the written coefficients of any nonzero lane word by their common power of two. This preserves the support, lattice membership and rational line. Its reduction is now nonzero, so the original support has size at least K. The signs of all additions may be positive. When the native signed axes are exactly the shortest shell at squared norm m, every line trial passing at scale ≤m must be a native line, since it contains one of these shortest axes. The bound then excludes every passing trial restricted to polylogarithmic written support. It leaves dense and Gram-dependent methods open. The positive random-presentation theorem uses independent source choices. The bad presentations constructed here correlate the sources with the visit order.

A finite arithmetic check tested the first-pass weight identity on all 65,812 messages in degrees 2, 4, 8 and 16. Exhaustive prefix-sum counts at lengths 4, 8 and 16 passed all 364 comparisons to the displayed run-count numerator. These checks validate the shear and end-of-chain conventions.
