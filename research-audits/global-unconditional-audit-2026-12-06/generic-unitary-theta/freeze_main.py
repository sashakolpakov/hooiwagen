"""Freeze the archived nonfree ideal and deterministic large basis shears."""
from pathlib import Path
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def main():
    source = ROOT/'experiments/nonfree_input.json'
    data = json.loads(source.read_text())
    original = data['coefficient_basis_numerator']
    denominator = data['basis_denominator']
    shears = [(0,31,2**80+3), (7,4,-2**96+5), (31,15,2**112+7),
              (2,19,2**88+11), (15,7,-2**104+13)]
    transformed = [row[:] for row in original]
    for source_column, target_column, multiplier in shears:
        for row in transformed:
            row[target_column] += multiplier*row[source_column]
    fixtures = []
    for name, matrix, description in (
        ('archived_n32', original, 'Archived degree-32 canonical nonprincipal ideal basis.'),
        ('sheared_n32', transformed, 'Same ideal after five frozen elementary column shears.'),
    ):
        fixtures.append({'name': name, 'basis_numerator': matrix,
                         'basis_denominator': denominator, 'cap': 4,
                         'expected_index_for_postcheck': 193,
                         'description': description,
                         'archive_sha256': sha256(source.read_bytes()).hexdigest(),
                         'shears': shears if name == 'sheared_n32' else []})
    output = {'basis_convention': 'vectors are columns',
              'per_case_timeout_seconds': 30, 'fixtures': fixtures}
    (HERE/'main_fixtures.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'frozen': [x['name'] for x in fixtures], 'shears': shears}))


if __name__ == '__main__':
    main()
