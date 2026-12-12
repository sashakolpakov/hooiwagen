"""An equivalent presentation of the fourth ramified layer on which the flag selector fails."""
import json
from pathlib import Path

from flint import fmpz_mat
from lower_field_acquisition import eye, int_rows, lll_basis
from ramified_flag_acquisition import select

HERE = Path(__file__).resolve().parent
CASE = "fresh-nonfree-2"


def main():
    data = json.loads((HERE / "acquisition_inputs.json").read_text())
    public = next(row for row in data if row["id"] == CASE)
    g, j = fmpz_mat(public["G"]), fmpz_mat(public["J"])
    n = g.nrows()
    layer = ((eye(n) - j) ** 4).transpose().hnf().transpose()
    # Read the same column-HNF basis beginning with its second column.
    b = fmpz_mat([[layer[i, (col+1) % n] for col in range(n)] for i in range(n)])
    act, den = (b.inv()*j*b).numer_denom()
    assert den == 1 and abs(b.det()) == 16
    case = {"id": "fourth-layer-cyclic-basis", "G": int_rows(b.transpose()*g*b), "J": int_rows(act)}
    result = select(case)

    # The old complete reference shell transfers iff its word is in the new lattice.
    truth = json.loads((HERE / "acquisition_truth.json").read_text())
    reference = next(row for row in truth if row["id"] == CASE)
    rows = fmpz_mat(reference["minima"]).transpose()
    preimages, den = (b.inv()*rows).numer_denom()
    assert den == 1 and b*preimages == rows
    inv_step = (eye(n)-act).inv()
    v = inv_step * preimages
    in_first_layer = sum(all(v[i,c].denominator == 1 for i in range(n)) for c in range(v.ncols()))
    # Count every reduced basis column that generates a quartic line through a minimum.
    # The independent parent shell in this example is one signed rotation orbit.
    start = fmpz_mat(n, 1, [preimages[i,0] for i in range(n)])
    orbit = [(act**k)*start for k in range(2*n)]
    assert {tuple(w.entries()) for w in orbit} == {
        tuple(preimages[i,col] for i in range(n)) for col in range(preimages.ncols())}
    kernels = []
    for shift in range(n//4):
        line = fmpz_mat([list(orbit[shift+n//4*k].entries()) for k in range(4)])
        kernel, nullity = line.nullspace()
        assert line.rank() == 4 and kernel.rank() == nullity == n-4
        kernels.append(kernel)
    matrix = fmpz_mat(case["G"])
    basis = eye(n)
    columns_on_winning_lines = []
    for j in range(n):
        subgram = basis.transpose()*matrix*basis
        columns = basis*fmpz_mat(lll_basis(int_rows(subgram)))
        hits = set()
        for kernel in kernels:
            residual = columns.transpose()*kernel
            hits.update(i for i in range(n) if not any(residual[i,l] for l in range(n-4)))
        columns_on_winning_lines.append(len(hits))
        basis = ((eye(n)-act)*basis).transpose().hnf().transpose()
    print(json.dumps({"parent_minimum": reference["minimum"], "minima_in_new_lattice": rows.ncols(),
                      "minima_in_first_proper_layer": in_first_layer,
                      "level_zero": result["layer_minima_among_columns"][0],
                      "selected_level": result["best"]["level"], "selected_energy": result["best"]["energy"],
                      "columns_on_winning_quartic_lines": columns_on_winning_lines,
                      "layer_column_minima": result["layer_minima_among_columns"]}, indent=2))
    assert in_first_layer == 0 and result["best"]["energy"] > reference["minimum"]


if __name__ == "__main__":
    main()
