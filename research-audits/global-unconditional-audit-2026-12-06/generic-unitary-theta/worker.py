"""One isolated frozen case. The parent enforces its subprocess deadline."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import time
import traceback

from solver import theta_from_basis


HERE = Path(__file__).resolve().parent


def main():
    fixture_path, case_index, output_path, progress_path = sys.argv[1:]
    fixture = json.loads(Path(fixture_path).read_text())['fixtures'][int(case_index)]
    target = Path(output_path)
    checkpoint = Path(progress_path)
    progress_state = {'stage': 'not_started'}

    def progress(value):
        nonlocal progress_state
        progress_state = value
        # Atomic replacement leaves a complete, independently readable last
        # checkpoint if the parent kills this process inside FLINT or a layer.
        temporary = checkpoint.with_suffix('.tmp')
        temporary.write_text(json.dumps(value)+'\n')
        temporary.replace(checkpoint)

    started = time.monotonic()
    record = {
        'name': fixture['name'], 'fixture_file': Path(fixture_path).name,
        'input_entry_max_bits': max(abs(int(x)).bit_length()
                                    for row in fixture['basis_numerator'] for x in row),
        'input_denominator_bits': fixture['basis_denominator'].bit_length(),
    }
    progress(progress_state)
    try:
        output = theta_from_basis(fixture['basis_numerator'], fixture['basis_denominator'],
                                  fixture['cap'], progress=progress)
        record['result'] = output
        # Expectations are read only after the new solver has completed.
        assert output['N'] == fixture['expected_index_for_postcheck']
        record['index_postcheck'] = True
        if fixture['name'] in ('archived_n32', 'sheared_n32'):
            prior_path = HERE.parent/'unitary-neighbor-dp/results.json'
            prior = json.loads(prior_path.read_text())
            assert output['theta'] == prior['theta_coefficients'][:fixture['cap']+1]
            record['postcompute_archived_theta_comparison'] = True
            record['comparison_artifact_sha256'] = sha256(prior_path.read_bytes()).hexdigest()
        record['status'] = 'PASS'
    except Exception as error:
        record['status'] = 'FAIL'
        record['error'] = repr(error)
        record['traceback'] = traceback.format_exc()
        record['last_progress'] = progress_state
    record['worker_seconds_including_postchecks'] = time.monotonic()-started
    target.write_text(json.dumps(record, indent=2)+'\n')


if __name__ == '__main__':
    main()
