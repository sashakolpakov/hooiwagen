# A scale-invariant finite interval criterion

This explicitly prices exact SVP, not just a supplied boundary. It is a finite corollary of the collaborator's [first-harmonic argument](../../../ACOUSTIC_FIRST_SHELL.md), independently checked together with the [sharper asymptotic endpoint](CRITICAL_BAND_INTERVAL_AUDIT.md). It does not give arbitrary-target CVP.

Let n≥256 be dyadic and J the negacyclic shift. Put

    q(x)=A||x||²−B<x,(J+Jᵀ)x>,
    δ=A−2Bcos(π/n)>0,              K=B/δ.

Assume B>0, A<2B and K≤3^(n/16). Then the entire nonzero integer ball through energy 2B consists of the signed rotations of 1+X+⋯+X^(k−1), 1≤k<n. Its minimum is 2B+(A−2B)(n−1), attained by exactly 2n words. Coefficients A,B may be rational: the criterion is invariant under common scaling.

Write y=(1−J)x=s+r, with s the real first Fourier harmonic, s_j=Ycos(jπ/n+φ). Let λ_a=2−2cos(aπ/n). Any word through 2B satisfies

    ||r||²≤C=2/(1−λ_1/λ_3)<5/2,
    Y²≤4Kλ_1/n≤4π²K/n³.

The first bound follows by diagonalizing q in y-coordinates. The second uses q≥δ||x||² and ||s||²=nY²/2≤λ_1||x||². For C<5/2 use sin(3t)/sin(t)=3−4sin²(t)≥1+√2>√5 at t=π/(2n)≤π/8.

Split coefficients into eight residue classes, each of length d=n/8. One residual block has norm ε²≤C/8. The corresponding signal is a first harmonic of amplitude Y on the degree-d field. If its integer y-block z is nonzero, its norm is a nonzero integer. Parseval and the geometric-mean inequality at the d−2 nonfirst embeddings give

    1≤|N(z)|≤(dY/2+√d ε)² (dε²/(d−2))^((d−2)/2).

For d≥32 the second base is less than 1/3. By (u+v)²≤2u²+2v² the first factor is less than π²K/(32n)+5n/64<K/n+n. Thus

    |N(z)|<(K/n+n)3^(1−n/16)
           ≤3/n+3n·3^(−n/16)<1.

The last inequality holds at n=256 and both terms decrease on doubling. This contradiction forces the chosen integer block to vanish.

On a zero block dY²/2≤ε², hence global orthogonality gives ||y||²≤8ε²+C≤2C<5. The coefficient sum of y is even, so its nonzero integer squared norm is 2 or 4. In the latter case ||y||_1≤4 and (1−J)^(-1)=(1+J+⋯+J^(n−1))/2 imply |x_j|≤2. Consequently

    q(x)≥4B−4n(2B−A)>4B−4π²B/n>2B,

a contradiction. Squared variation two means exactly two signed unit jumps, which give a signed proper interval. Conversely each such interval has energy 2B+(A−2B)k. This proves the complete ball, all ties and the minimum formula.

## Hidden inputs

The interval criterion can also be used after recovering a hidden free rank-one chart. Put D=n/2 and Ψ(T)=2T_D(T/2), the monic minimal polynomial of ζ+ζ^(-1). At its largest root β₁, Ψ′(β₁)=D/sin(π/n)≥D. Factoring Ψ gives

    N_+(A−B(ζ+ζ^(-1)))≥δ B^(D−1) D.

The mean-to-geometric-mean ratio is therefore less than 2K^(1/D)≤2·3^(1/8)<3. The [determinant-based resultant search](TWO_INDEX_BAND_SPECTRAL_FLOOR.md#the-determinant-suffices-for-the-chart-search) and prescribed-generator test recover a chart in deterministic polynomial bit time. Each candidate is verified before optimization. The condition K≤3^(n/16) is an exact positive-semidefiniteness test for its coefficient Gram minus (B/3^(n/16))I. No approximate spectral comparison is needed.

Thus this is also a deterministic polynomial-time hidden-input shortest-shell theorem with exponentially poor spectral conditioning. It retains the free rank-one and width-one hypotheses. The constant-gap family B=2^n is outside the criterion and remains unresolved here. The peer's finite B≤2^(n/10), δ≥1 theorem has a slightly larger exponential range and starts at n=128; the independent asymptotic endpoint reaches (32/9)^(n/16) times a linear factor. This version supplies a simple explicit scale-invariant test.
