"""Read-only artifact review; no producer, checker or optimizer replay.

Parse sources, bind frozen files/inventories, inspect all saved decisions,
and evaluate the three already supplied original-coordinate witness words.
The initial markup-parser failure and source are preserved. This corrected
review skips inline/fenced code when finding Markdown links and publishes
one exclusive result. It does not rerun any experiment or prior verifier.
"""
import ast
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import time
import traceback
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parent
CASE = ROOT / 'unary-trace-square-acquisition'
RUN = CASE / 'run'
OUTPUT = ROOT / 'scalar_tensor_verification.json'
DOCS = [
    'FOUR_LINEAR_NORMS_AFTER_COEFFICIENT_NORMALIZATION.md',
    'SCALAR_SLOPE_COEFFICIENT_NORMALIZED_RESIDUES.md',
    'SCALAR_SLOPE_ALL_PRECISION_VALUE_MODULES.md',
    'GLOBAL_SCALAR_SLOPE_NORM_VALUE_MODULES.md',
    'TENSOR_CORRECTION_OF_SCALAR_SLOPE_MODULES.md',
    'EQUIVARIANT_UNARY_POLYNOMIAL_DESCENT.md',
    'SCALAR_NORM_AND_UNARY_DESCENT_CONTINUATION.md',
    'README.md', 'USEFUL_TRICKS_LEDGER.md', 'SOCRATIC_DISCUSSION.md',
    'unary-trace-square-acquisition/PROPOSAL.md',
    'unary-trace-square-acquisition/PROTOCOL.md',
    'unary-trace-square-acquisition/SOURCE_REVIEW.md',
    'unary-trace-square-acquisition/README.md',
    'unary-trace-square-acquisition/INDEPENDENT_REVIEW.md',
]


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bind(base, item):
    path = base / item['path']
    assert path.is_file()
    assert sha(path) == item['sha256']
    assert path.stat().st_size == item['bytes']


def energy(gram, word):
    assert len(word) == len(gram) and any(word)
    v = list(map(Fraction, word))
    assert all(x.denominator == 1 for x in v)
    return sum(Fraction(a) * v[i] * v[j]
               for i, row in enumerate(gram) for j, a in enumerate(row))


def main():
    assert not OUTPUT.exists(), 'This corrected review must not be repeated.'
    started = time.monotonic()
    report = {'status': 'FAIL', 'scope': __doc__, 'source_sha256': sha(Path(__file__))}
    initial = ROOT / 'scalar_tensor_verification.initial_failure.json'
    assert initial.exists() and read(initial)['status'] == 'FAIL'
    report['preserved_initial_failure_sha256'] = sha(initial)
    report['preserved_initial_source_sha256'] = sha(ROOT / 'verify_scalar_tensor_continuation.initial.py')
    try:
        frozen = read(CASE / 'freeze.json')
        assert frozen['status'] == 'SEALED'
        parsed = 0
        for item in frozen['files']:
            bind(CASE, item)
            path = CASE / item['path']
            if path.suffix == '.py':
                ast.parse(path.read_text(), filename=str(path))
                parsed += 1
        assert len(frozen['files']) == 23 and parsed == 13
        report['frozen_files'] = len(frozen['files'])
        report['parsed_sources'] = parsed
        inventories = {}
        for name in ('initial_inventory.json', 'final_inventory.json'):
            data = read(RUN / name)
            for item in data['files']:
                bind(RUN, item)
            inventories[name] = {'count': len(data['files']),
                                 'bytes': sum(x['bytes'] for x in data['files'])}
        report['inventories'] = inventories
        panel = read(CASE / 'panel.json')
        results = read(RUN / 'results.json')
        checked = read(RUN / 'independent_results.json')
        aggregate = read(RUN / 'panel_results.json')
        outer = read(RUN / 'outer_process.json')
        completion = read(RUN / 'completion.json')
        assert all(x['status'] == 'PASS' for x in (results, checked, aggregate, outer, completion))
        assert completion['outer_process_sha256'] == sha(RUN / 'outer_process.json')
        assert aggregate['independent_sha256'] == sha(RUN / 'independent_results.json')
        assert outer['panel_results_sha256'] == sha(RUN / 'panel_results.json')
        assert outer['freeze_sha256'] == checked['freeze_sha256'] == sha(CASE / 'freeze.json')
        assert checked['results_sha256'] == sha(RUN / 'results.json')
        assert checked['panel_sha256'] == sha(CASE / 'panel.json')
        assert outer['exit_code'] == 0 and not outer['timed_out']
        for channel in ('stdout', 'stderr'):
            assert outer[channel + '_sha256'] == sha(RUN / ('outer.' + channel))
        cases = []
        scores = 0
        for i, item in enumerate(results['cases']):
            assert item['sha256'] == sha(RUN / item['path'])
            assert item['process_sha256'] == sha(RUN / item['process_path'])
            record = read(RUN / item['path'])
            data = panel['cases'][i]
            result = record['result']
            assert record['status'] == 'completed' and result['original_input'] == data
            assert result['status'] == 'UNKNOWN' and result['acquisition_status'] == 'no_passing_row'
            assert result['passing_rows'] == [] and result['children'] == []
            assert 'readout' not in result and 'child_search' not in result
            assert len(result['candidates']) == len(data['gram'])
            assert energy(data['gram'], result['incumbent']['word']) == Fraction(result['incumbent']['energy'])
            exact_scores = []
            for row in result['candidates']:
                score = (Fraction(row['norm_kappa']) * int(data['cap']) ** (len(data['gram']) // 2)
                         / Fraction(row['value_ideal']['norm']))
                assert score == Fraction(row['score']) and score >= 1 and not row['accepted']
                exact_scores.append(score)
                scores += 1
            assert record['checkpoint_count'] == len(list(RUN.glob(f'checkpoint_{i}_*.json')))
            assert checked['cases'][i]['lower'] == result['lower']
            assert Fraction(checked['cases'][i]['upper']) == Fraction(result['incumbent']['energy'])
            cases.append({'id': data['id'], 'lower': result['lower'],
                          'upper': result['incumbent']['energy'], 'rows': len(exact_scores),
                          'best_saved_score': str(min(exact_scores)), 'lll_status': result['lll']['status']})
        assert scores == 40
        assert cases[0]['best_saved_score'] == '1165752/638401'
        assert (cases[0]['lower'], cases[0]['upper']) == (6, '7')
        assert (cases[1]['lower'], cases[1]['upper']) == (3, '9')
        controls = read(RUN / 'controls.json')['result']
        assert controls['status'] == 'PASS'
        tree = controls['tree']
        assert energy(tree['gram'], tree['search']['word']) == 2
        assert tree['search']['lower'] == 2 and tree['search']['nodes'] == 8
        assert checked['controls']['controls'] == 4 and len(checked['corruptions']) == 3
        docs = []
        links = 0
        for name in DOCS:
            path = ROOT / name
            content = path.read_text()
            content = re.sub(r'```.*?```', '', content, flags=re.S)
            content = re.sub(r'`[^`]*`', '', content)
            for target in re.findall(r'\]\(([^\n)]+)\)', content):
                if target.startswith(('http:', 'https:', '#', 'mailto:')):
                    continue
                target = unquote(target.split('#', 1)[0].strip('<>'))
                assert (path.parent / target).exists(), (name, target)
                links += 1
            docs.append({'path': name, 'sha256': sha(path)})
        report.update(status='PASS', cases=cases, saved_scores_checked=scores,
                      direct_original_words_checked=3, document_snapshots=docs,
                      local_links_checked=links,
                      experiment_outer_seconds=outer['outer_seconds'],
                      constructor_seconds=frozen['constructor_seconds'],
                      prepublication_seal_seconds=frozen['constructor_and_prepublication_seconds'])
    except BaseException as exc:
        report['error'] = repr(exc)
        traceback.print_exc()
    report['seconds'] = time.monotonic() - started
    with OUTPUT.open('x') as out:
        json.dump(report, out, indent=2, sort_keys=True)
        out.write('\n')
    print(json.dumps({k: report[k] for k in ('status', 'seconds')}))
    return int(report['status'] != 'PASS')


if __name__ == '__main__':
    raise SystemExit(main())
