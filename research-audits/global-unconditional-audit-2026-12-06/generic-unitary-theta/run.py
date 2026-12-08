"""Run frozen fixtures, retaining every run and failure with a 30-second cap."""
from argparse import ArgumentParser
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time
import traceback

from solver import prepare, theta_from_basis


HERE = Path(__file__).resolve().parent


def validation_controls():
    # Rational orthogonality alone does not imply the marked ideal condition.
    invalid = [
        ('nonintegral_gram', [[1,0],[0,4]], 2),
        ('nonunimodular_gram', [[2,0],[0,1]], 1),
        ('unmarked_rational_isometry', [[3,-4,0,0],[4,3,0,0],[0,0,5,0],[0,0,0,5]], 5),
    ]
    outcomes = []
    for name, numerator, denominator in invalid:
        try:
            prepare(numerator, denominator)
        except ValueError as error:
            outcomes.append({'name': name, 'correctly_rejected': True, 'reason': str(error)})
        else:
            raise AssertionError(f'invalid input accepted: {name}')
    identity = [[int(i == j) for j in range(4)] for i in range(4)]
    ordinary = theta_from_basis(identity, 1, 2)
    assert ordinary['theta'] == [1,8,24]
    return {'invalid_inputs': outcomes, 'ordinary_Z4_theta': ordinary['theta']}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--fixture', action='append', help='fixture JSON filename in this directory')
    args = parser.parse_args()
    names = args.fixture or ['main_fixtures.json', 'tiny_fixtures.json']
    started = datetime.now(timezone.utc)
    run_name = 'run_'+started.strftime('%Y%m%dT%H%M%S_%fZ')+'.json'
    path = HERE/run_name
    case_directory = HERE/path.stem
    case_directory.mkdir()
    result = {
        'started_utc': started.isoformat(), 'per_case_timeout_seconds': 30,
        'solver_sha256': sha256((HERE/'solver.py').read_bytes()).hexdigest(),
        'runner_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
        'worker_sha256': sha256((HERE/'worker.py').read_bytes()).hexdigest(),
        'deadline_mechanism': 'isolated subprocess; subprocess.run timeout=30 kills and waits',
        'scope': 'Exact arbitrary written canonical-unitary-ideal DP; numerical-index cost, not uniform QP.',
        'fixture_files': [], 'cases': [],
    }
    def save():
        path.write_text(json.dumps(result, indent=2)+'\n')
    save()
    try:
        result['validation_controls'] = validation_controls()
    except Exception as error:
        result['validation_control_failure'] = {'error': repr(error), 'traceback': traceback.format_exc()}
        save()
        raise
    for filename in names:
        fixture_path = HERE/filename
        raw = fixture_path.read_bytes()
        frozen = json.loads(raw)
        result['fixture_files'].append({'name': filename, 'sha256': sha256(raw).hexdigest()})
        for fixture_index, fixture in enumerate(frozen['fixtures']):
            case_started = time.monotonic()
            record = {'name': fixture['name'], 'fixture_file': filename, 'status': 'RUNNING'}
            result['cases'].append(record)
            save()
            case_output = case_directory/(fixture['name']+'.json')
            checkpoint = case_directory/(fixture['name']+'.progress.json')
            try:
                child = subprocess.run(
                    [sys.executable, str(HERE/'worker.py'), str(fixture_path), str(fixture_index),
                     str(case_output), str(checkpoint)],
                    capture_output=True, text=True, timeout=30, check=True)
                record.update(json.loads(case_output.read_text()))
                record['worker_stdout'] = child.stdout
                record['worker_stderr'] = child.stderr
            except Exception as error:
                record['status'] = 'TIMEOUT' if isinstance(error, subprocess.TimeoutExpired) else 'FAIL'
                record['error'] = repr(error)
                record['traceback'] = traceback.format_exc()
                if checkpoint.exists():
                    record['last_progress'] = json.loads(checkpoint.read_text())
                if isinstance(error, subprocess.CalledProcessError):
                    record['worker_stdout'] = error.stdout
                    record['worker_stderr'] = error.stderr
            finally:
                record['elapsed_seconds_including_postchecks'] = time.monotonic()-case_started
                save()
            print(json.dumps({
                'name': record['name'], 'status': record['status'],
                'seconds': record['elapsed_seconds_including_postchecks'],
                'N': record.get('result', {}).get('N'),
                'theta': record.get('result', {}).get('theta'),
                'error': record.get('error'),
            }), flush=True)
    result['finished_utc'] = datetime.now(timezone.utc).isoformat()
    result['all_passed'] = all(case['status'] == 'PASS' for case in result['cases'])
    save()
    print('Artifact: '+str(path))


if __name__ == '__main__':
    main()
