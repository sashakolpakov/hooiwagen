"""Two unknown cyclic steps: isolated pairs, whole coordinate lines and a plane."""

from fractions import Fraction
from itertools import permutations
from math import comb, gcd
from time import perf_counter

from flint import fmpz_mod_poly_ctx, nmod_mpoly_ctx

from mixed_jump_pivot import candidate_steps, diff, green2, prony, sparse_diff
from native_jump_direction import difference_moments, independent_rows, prony as signed_prony
from packed_graph_moments import power_sums


def mixed_moment_polynomials(moments, ctx):
    y, z = ctx.gens()
    # (1-tau_y)(1-tau_z) acts by translation on the powers.
    shifts = [ctx.constant(0)] + [(y+z)**i - y**i - z**i for i in range(1,len(moments))]
    return [sum((comb(j,i)*moments[j-i]*shifts[i] for i in range(j+1)), ctx.constant(0))
            for j in range(len(moments))]


def hankel_determinant(entries, rows, columns):
    size = len(rows)
    result = entries[0]*0
    for perm in permutations(range(size)):
        term = 1
        for r, c in enumerate(perm):
            term *= entries[rows[r]+columns[c]]
            if not term:
                break
        parity = sum(perm[i]>perm[j] for i in range(size) for j in range(i+1,size))
        result += -term if parity%2 else term
    return result


def univariate(poly, prime):
    terms = poly.to_dict()
    assert all(j==0 for i,j in terms)
    return fmpz_mod_poly_ctx(prime)([int(terms.get((i,0),0)) for i in range(poly.degrees()[0]+1)])


def nonzero_factors(poly, ctx):
    y,z = ctx.gens()
    return [(factor,exp) for factor,exp in poly.factor()[1] if factor not in (y,z)]


def isolated_steps(moments, prime, cap):
    """Only these measurements and public bounds enter the acquisition."""
    ctx = nmod_mpoly_ctx.get(('Y','Z'),prime)
    mixed = mixed_moment_polynomials(moments,ctx)
    rows = list(range(cap+1))
    first = hankel_determinant(mixed, rows, rows)
    if not first:
        raise ValueError("leading minor identically zero")
    components = nonzero_factors(first,ctx)
    candidates = set()
    certificate = []
    for component, exponent in components:
        if component.degrees()[1]==0:
            candidates.update(int(r) for r,_ in univariate(component,prime).roots() if r)
            certificate.append(('vertical', int(component.total_degree()), exponent))
            continue
        shifted = list(range(1, cap+2))
        tests = [(shifted, shifted)]
        tests.extend((rows, rows[:-1]+[extra]) for extra in range(cap+1,len(mixed)-cap))
        for rows2, columns2 in tests:
            second = hankel_determinant(mixed, rows2, columns2)
            if not second:
                continue
            factors = nonzero_factors(second,ctx)
            if any(g == component for g,_ in factors):
                continue
            result_degrees = []
            for g,_ in factors:
                resultant = component.resultant(g,'Z')
                if not resultant:
                    raise AssertionError("common component requires a separate branch")
                test = univariate(resultant,prime)
                result_degrees.append(test.degree())
                candidates.update(int(r) for r,_ in test.roots() if r)
            certificate.append(('isolated',int(component.total_degree()),exponent,(tuple(rows2),tuple(columns2)),result_degrees))
            break
        else:
            raise ValueError("positive-dimensional branch requires the structural theorem")
    proposed = {}
    for first_step in sorted(candidates):
        partial = diff(moments,first_step,prime)
        # The one-unknown helper interpolates its own nonzero obstruction.
        for second_step in candidate_steps(partial,prime,cap):
            try:
                atoms = prony(diff(partial,second_step,prime),prime,cap)
            except ValueError:
                continue
            proposed[first_step,second_step] = atoms
    return proposed,certificate,sorted(candidates)


def box_moments(prime, steps, widths, top):
    (a,b),(left,right) = steps,widths
    x = power_sums(0,left-1,top)
    y = power_sums(0,right-1,top)
    return [sum(comb(j,i)*x[i]*pow(a,i,prime)*y[j-i]*pow(b,j-i,prime)
                for i in range(j+1)) % prime for j in range(top+1)]


def apply_steps(terms, steps, prime):
    for step in steps:
        terms = sparse_diff(terms,step,prime)
    return terms


def exact_verifier(proposed, known_steps, widths, prime):
    # Multiply the two candidate sides by the original two AP denominators.
    # Away from frequency 0 the multiplier has no kernel. Both sides of the
    # original difference equation have zero augmentation.
    ends = [h*w for h,w in zip(known_steps,widths)]
    accepted = {}
    for steps, weights in proposed.items():
        if (sum(weights.values()) == 0 and
                apply_steps(weights,known_steps,prime) == apply_steps({0:1},[*steps,*ends],prime)):
            accepted[steps]=weights
    return accepted


def coordinate_roots(poly, axis, prime):
    """Univariate content in one axis, without specializing the other."""
    coeffs = {}
    for exps, coeff in poly.to_dict().items():
        coeffs.setdefault(exps[1-axis], {})[exps[axis]] = int(coeff)
    ctx = fmpz_mod_poly_ctx(prime)
    content = ctx([0])
    for row in coeffs.values():
        content = content.gcd(ctx([row.get(i, 0) for i in range(max(row)+1)]))
    return sorted(int(r) for r,_ in content.roots() if r)


def line_models(moments, prime, cap):
    ctx = nmod_mpoly_ctx.get(('Y','Z'),prime)
    mixed = mixed_moment_polynomials(moments,ctx)
    rows = list(range(cap+1))
    minor = hankel_determinant(mixed, rows, rows)
    assert minor
    xroots, zroots = (coordinate_roots(minor, axis, prime) for axis in (0,1))
    proposals = []
    for step in sorted(set(xroots+zroots)):
        partial = diff(moments,step,prime)
        # Over the open component, the other coordinate is still indeterminate.
        formal = difference_moments(partial, prime)
        augmented = [[formal[j+i] for i in range(cap+1)] for j in range(len(formal)-cap)]
        _,pivots = independent_rows(augmented,prime)
        if cap in pivots:
            continue
        for atoms in signed_prony(partial,prime,cap//2):
            proposals.append((step,len(pivots),atoms))
    return xroots,zroots,proposals


def line_replay():
    p, cap = 2**61-1,4
    width,hidden = 2**25,778897
    start = perf_counter()
    sums = power_sums(0,width-1,8*cap)
    moments = [v*pow(hidden,j,p)%p for j,v in enumerate(sums)]
    xroots,zroots,proposals = line_models(moments,p,cap)
    certified = {}
    for step,rank,atoms in proposals:
        # Verify the intermediate itself. Hence ALL second steps work.
        rhs = apply_steps({0:1},(step,hidden*width),p)
        if sum(atoms.values()) == 0 and sparse_diff(atoms,hidden,p) == rhs:
            certified[step] = len(atoms),rank
    expected = sorted([hidden,p-hidden])
    assert xroots==zroots==sorted(certified)==expected
    assert all(value==(2,4) for value in certified.values())
    print(f"single progression of length 2^25: univariate content on both axes gave "
          f"±{hidden}, both specialized generic ranks 4, each exact intermediate had two atoms. "
          f"All four nonzero-coordinate lines certified in {perf_counter()-start:.4f} s")


def generic_plane_model(moments, augmentation, prime, cap):
    ctx = nmod_mpoly_ctx.get(('Y','Z'),prime)
    M = mixed_moment_polynomials(moments,ctx)
    rows = list(range(cap))
    base = hankel_determinant(M,rows,rows)
    if not base:
        raise ValueError("fixture tests full generic coefficient rank")
    # Cramer's rule. Replacing a column by -M[j+K] negates its determinant.
    numerators = []
    for i in rows:
        columns = rows[:]
        columns[i] = cap
        numerators.append(-hankel_determinant(M,rows,columns))
    for j in range(len(M)-cap):
        if base*M[j+cap] + sum(q*M[j+i] for i,q in enumerate(numerators)):
            raise ValueError("recurrence inconsistent over the plane")
    models = []
    for atoms in signed_prony(moments,prime,cap):
        constant,rem = divmod(augmentation-sum(atoms.values()),prime)
        if not rem:
            models.append((constant,atoms))
    return models,len(M)-cap


def plane_replay():
    p, cap = 2**61-1,4
    background = 11
    spikes = {27182818285:-7}
    augmentation = background*p+sum(spikes.values())
    # Every modular moment of the constant vanishes through 8K<p-1,
    # including degree zero. These are the only raw data seen by acquisition.
    moments = [sum(v*pow(x,j,p) for x,v in spikes.items())%p for j in range(8*cap+1)]
    start = perf_counter()
    models,row_checks = generic_plane_model(moments,augmentation,p,cap)
    # The source is given in integer sparse-plus-uniform form solely here;
    # compare both the augmentation and the nonconstant primitive reading.
    verified = [(c,a) for c,a in models if c*p+sum(a.values())==augmentation
                and apply_steps(a,(1,),p)==apply_steps(spikes,(1,),p)]
    assert verified == [(background,spikes)]
    print(f"generic plane: all {row_checks} recurrence equations checked identically; "
          f"uniform background {background}, signed exception {spikes}, every nonzero "
          f"ordered step pair has ≤4 atoms; {perf_counter()-start:.4f} s")


def run():
    prime = 2**61-1
    cap = 4
    widths = (2**25,2**25)
    hidden = (65537,536870909)
    assert gcd(*hidden)==1
    moments = box_moments(prime, hidden, widths, 3*cap+1)
    start = perf_counter()
    proposed,certificate,candidates = isolated_steps(moments,prime,cap)
    duration=perf_counter()-start
    accepted = exact_verifier(proposed,hidden,widths,prime)
    expected = {(s*u%prime,t*v%prime) for u,v in permutations(hidden)
                for s in (-1,1) for t in (-1,1)}
    assert set(accepted)==expected
    steps=next(iter(accepted))
    for key, answer in [(0,1),(hidden[0]*11+hidden[1]*117,1), (1,0)]:
        count=Fraction(widths[0]*widths[1],prime)+sum(
            weight*green2(key-r,*steps,prime) for r,weight in accepted[steps].items())
        assert count==answer
    print(f"prime={prime}, empirical measure size=2^50; acquisition gets only "
          f"{len(moments)} modular power sums, p and support cap {cap}")
    print(f"non-axis first-minor components {certificate}; first candidates {candidates}")
    print(f"{len(proposed)} proposals, {len(accepted)} signed ordered pairs certified "
          f"by integer sparse identities; absolute steps {hidden}")
    print(f"three exact Green reads, including mass 2^-50; "
          f"finite isolated-component elimination in {duration:.4f} s")


if __name__ == '__main__':
    run()
    line_replay()
    plane_replay()
