"""Compare exact Gram-LLL columns with the degree-64 graph's certified minimum."""
from ast import literal_eval

from hidden_quaternary_acquisition import graph, pari, scrambled


def main():
    slope = "2100221320203021113312331223303203103331310210102323212212101133"
    gram, scalar = graph(64, [int(digit) for digit in slope])
    for seed in (314, 315, 316):
        hidden_gram, _ = scrambled(gram, scalar, seed)
        program = """
B=qflllgram(G,1);
H=B~*G*B;
D=vector(matsize(H)[1],i,H[i,i]);
print([vecmin(D),sum(i=1,#D,D[i]==4)]);
"""
        minimum, hits = literal_eval(pari({"G": hidden_gram}, program)[0])
        print(f"seed {seed}, least squared column length {minimum}, norm-four columns {hits}")


if __name__ == "__main__":
    main()
