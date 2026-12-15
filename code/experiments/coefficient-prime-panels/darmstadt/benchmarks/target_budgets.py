"""Verify theoretical Approx-SVP targets on two official HNFs, with no lattice search."""
import argparse
import json
import math
import re
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq

from packing_bound import code_bound
from rank_scaling import load, verify

HERE = Path(__file__).resolve().parent
EPSILON = fmpq(1, 64)


def floor_bound(value):
    result = value.floor().unique_fmpz()
    if result is None:
        raise ArithmeticError("Insufficient precision for the integer endpoint")
    return int(result)


def blichfeldt(dimension):
    """Universal squared Hermite constant upper bound in even dimension."""
    assert dimension >= 2 and dimension % 2 == 0
    return 2 * arb(math.factorial(dimension//2+1)).root(dimension//2) / arb.pi()


def sphere(dimension, degree, cosine):
    # The same finite spherical-polynomial certificate applies to every lattice
    # of this Euclidean dimension. The ball volume uses Gamma(d/2+1) also for odd d.
    s, population = code_bound(dimension, degree, cosine)
    cs = arb(fmpq(s.numerator,s.denominator))
    volume_term = (arb(dimension)/2+1).gamma()
    upper = 2*(1-cs)*(volume_term*population)**arb(fmpq(2, dimension))/arb.pi()
    return upper, dict(polynomial_degree=degree, cosine=str(s), spherical_code_upper=str(population))


def dbkz(rank, block_rank, hermite_bound, squared_scale, name, epsilon=EPSILON):
    # Li–Walter, ePrint 2023/140, Appendix A, Algorithm 4 and Theorem 7.
    # Start with the transposed original row HNF and apply size-reduced 3/4-LLL.
    # Each forward step uses primal projected SVP, each backward step reversed-dual SVP.
    assert rank > block_rank >= 2 and 0 < epsilon < fmpq(1, 10)
    multiplier = (1+arb(epsilon)) * hermite_bound**arb(fmpq(rank-1, 2*(block_rank-1)))
    assert multiplier < rank
    coefficient = arb(fmpq(rank**2, 8*block_rank*(block_rank-1))+fmpq(1, 2))
    # Use natural logs for this sufficient schedule. If the inner 'log' of the
    # theorem is read in base 2, take the smaller theorem slack 2^ln(1+eps)-1:
    # it gives the same tour count and a strictly stronger length guarantee.
    clock = coefficient * (rank / (4*(1+arb(epsilon)).log())).log()
    tours = int(clock.ceil().unique_fmpz())
    assert tours-1 < clock <= tours
    return dict(block_rank=block_rank, hermite_bound=name, slack=str(epsilon),
                forward_primal_calls_per_tour=rank-block_rank,
                reverse_dual_calls_per_tour=rank-block_rank+1, final_primal_calls=1,
                tours=tours, exact_block_svp_calls=tours*(2*rank-2*block_rank+1)+1,
                original_squared_grade_upper=floor_bound(multiplier**2*squared_scale))


def one_case(rank, cache):
    raw, url, member = load(rank, cache)
    info = verify(rank, raw, url, member)
    p = int(re.findall(rb"-?\d+",raw.splitlines()[0])[0])
    scale = arb(p).root(rank//2)
    board = info["approx_board_max_grade"]
    assert board**(rank//2) < rank**rank*p < (board+1)**(rank//2)

    # The signed cyclic shift is the unary field action. Lemma 11.5 gives
    # semistability, so every normalized determinant in Theorem B(b) is P^(1/n).
    phi = (arb(rank).sqrt()+7)**2 / (2*arb.pi())
    assert phi < rank
    quantum = floor_bound(phi**2*scale)

    if rank == 512:
        models = [dbkz(rank, 112, blichfeldt(112), scale, "Blichfeldt")]
        dimension, smaller_section = 314, (312, 19, Fraction(397,1000))
        smaller_block = (110, 6, Fraction(13,40), EPSILON)
    else:
        assert rank == 1024
        gamma, certificate = sphere(256, 15, Fraction(1192617,3125000))
        first = dbkz(rank, 256, gamma, scale, "spherical code")
        first["packing_certificate"] = certificate
        models = [first, dbkz(rank, 258, blichfeldt(258), scale, "Blichfeldt")]
        dimension, smaller_section = 606, (604, 37, Fraction(417,1000))
        smaller_block = (251, 15, Fraction(77,200), fmpq(1,128))
    k, degree, cosine, epsilon = smaller_block
    gamma, certificate = sphere(k, degree, cosine)
    extra = dbkz(rank, k, gamma, scale, "spherical code", epsilon)
    extra["packing_certificate"] = certificate
    models.append(extra)

    # Restrict to any dimension coordinates including the constant coordinate.
    # Evaluation onto Z/P is still surjective. In the coordinate Euclidean metric
    # this section has determinant P; its nonzero vectors embed by zero padding.
    section_upper = floor_bound(blichfeldt(dimension)*arb(p).root(dimension//2))
    m, degree, cosine = smaller_section
    gamma, certificate = sphere(m, degree, cosine)
    smaller_upper = floor_bound(gamma*arb(p).root(m//2))
    assert m%2 == 0
    for q in [quantum, section_upper, smaller_upper]+[model["original_squared_grade_upper"] for model in models]:
        assert 0 < q <= board and q**(rank//2) < rank**rank*p
    # E is the degree-128 coefficient subfield. Take E, a diagonal copy
    # of E on two distinct tracks (opposite signs and a child rotation are
    # allowed), then unit tracks disjoint from these. Before the evaluation
    # constraint the metric has one 2I block and all other blocks I.
    # Surjectivity by constants multiplies the covolume by exactly P.
    q_rank = 384 if rank == 512 else 640
    q_cov = p * 2**64
    native_upper = floor_bound(blichfeldt(q_rank) * arb(q_cov).root(q_rank//2))
    assert 0 < native_upper <= board
    return dict(rank=rank, conductor=2*rank, seed=0, source=url, member=member,
                official_hnf_sha256=info["hnf_sha256"], squared_approx_board_cap=board,
                quantum_theorem_b_squared_grade_upper=quantum, classical_dbkz=models,
                diagonal_child_section=dict(real_dimension=q_rank, child_degree=128,
                    doubled_blocks=1, determinant="P*2^64", squared_grade_upper=native_upper),
                one_exact_coordinate_section_svp=dict(section_dimension=dimension,
                    determinant="P", original_squared_grade_upper=section_upper),
                smaller_coordinate_section_svp=dict(section_dimension=m, determinant="P",
                    original_squared_grade_upper=smaller_upper, packing_certificate=certificate))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, help="official HNF cache as for rank_scaling.py")
    parser.add_argument("--output", type=Path, help="save new results; default checks the archived JSON")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    ctx.prec = 256
    report = dict(
        scope="Theorem budgets for returning a nonzero original word qualifying for the Approx-SVP length criterion. This replay performs only exact integer and interval arithmetic.",
        quantum_source="https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=63",
        quantum_contract="Definition 11.7, Theorem B(b), Lemmas 11.5 and 9.6(c), Corollary 1.5 and Definition 9.8. Zero-error expected quantum 2^O(log^2 n) poly(input bits) by repeating flagged failures.",
        classical_source="https://eprint.iacr.org/2023/140.pdf#page=20",
        spherical_packing_source="https://arxiv.org/abs/1212.5966",
        classical_contract="Li–Walter Theorem 7 and Algorithm 4 for Micciancio–Walter DBKZ, with exact block-SVP, polynomial bit work and a 3/4-LLL-reduced starting basis. Each query solves a projected block or its reversed dual. Each coordinate-section bound uses one exact SVP call and the stated packing inequality. Block and section dimensions are sufficient.",
        cases=[one_case(n,args.input_dir) for n in (512,1024)])
    if args.output:
        args.output.write_text(json.dumps(report,indent=2)+"\n")
    else:
        assert report == json.loads((HERE/"target-budgets.json").read_text())
    print(json.dumps(report,indent=2))


if __name__ == "__main__":
    main()
