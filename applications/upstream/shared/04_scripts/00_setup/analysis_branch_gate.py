"""Additional, fail-closed authorization for mean-effect runs; never overrides H gates."""
import argparse
import csv
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
from provenance import digest
from science_gate import check as check_science, review_hash, ACCEPTED

REGISTRY = '05_analysis/cross_dataset/ANALYSIS_BRANCH_GATES.json'
STATUS = '05_analysis/cross_dataset/ANALYSIS_BRANCH_STATUS_V2.csv'
REQUIRED_EVIDENCE = {'inputs', 'design', 'assumptions', 'method', 'implementation'}


def artifact(root, item):
    path = (root / item['path']).resolve()
    if root.resolve() not in path.parents or not path.is_file():
        raise ValueError('Branch evidence missing or outside project')
    if path.relative_to(root.resolve()).parts[0] not in ('00_admin', '02_metadata', '04_scripts', '05_analysis', '06_results', 'environments'):
        raise ValueError('Use reviewed reports, not original data, as branch evidence')
    if path.stat().st_size > 2 * 1024**2:
        raise ValueError('Branch evidence must be a small report or code artifact')
    if digest(path) != item['sha256']:
        raise ValueError('Branch evidence hash changed')
    return item


def check(root, branch, dataset, gate, environment, acknowledge_warnings=False):
    if not re.fullmatch(r'[A-Za-z0-9_]+', branch):
        raise ValueError('Invalid branch identifier')
    if gate != 'H8' or environment != 'mean_models_python':
        raise ValueError('Mean branch requires H8 and mean_models_python')
    registry = json.loads((root / REGISTRY).read_text(encoding='utf8'))
    if registry.get('schema_version') != 1:
        raise ValueError('Unknown branch registry schema')
    record = registry['branches'].get(branch)
    if not record or record.get('dataset') != dataset or record.get('analysis') != 'mean_scores':
        raise ValueError('Unknown or mismatched mean branch')
    if record['status'] not in ('APPROVED', 'APPROVED_WITH_WARNINGS'):
        raise ValueError('Branch not authorized for inference: ' + record['status'])
    with (root / STATUS).open(encoding='utf8', newline='') as stream:
        rows = [r for r in csv.DictReader(stream) if r['branch'] == branch]
    if len(rows) != 1 or rows[0]['dataset'] != dataset or rows[0]['status'] != record['status']:
        raise ValueError('Branch status registers disagree')
    review = record.get('review') or {}
    if any(not str(review.get(k, '')).strip() for k in ('reviewer', 'reviewed_utc', 'note', 'scope')):
        raise ValueError('Explicit branch review is missing')
    warnings = review.get('warnings', [])
    if record['status'] == 'APPROVED_WITH_WARNINGS' and not warnings:
        raise ValueError('Warning-bearing approval needs explicit warnings')
    if warnings and not acknowledge_warnings:
        raise ValueError('Acknowledge branch warnings')
    if set(review.get('evidence', {})) != REQUIRED_EVIDENCE:
        raise ValueError('Incomplete branch evidence roles')
    for item in review['evidence'].values():
        artifact(root, item)
    artifact(root, review['protocol'])
    if not review.get('code'):
        raise ValueError('Branch code files missing')
    for item in review['code']:
        artifact(root, item)
    artifact(root, review['environment_lock'])
    if review['environment_lock']['path'] != 'environments/mean_models_python/requirements-windows.lock':
        raise ValueError('Unsupported branch platform lock; review new platform explicitly')
    science = check_science(root, dataset, gate, acknowledge_warnings, starting=True)
    state_path = root / '02_metadata/harmonized' / dataset / 'STAGE_GATES.json'
    state = json.loads(state_path.read_text(encoding='utf8'))
    h8 = state['gates']['H8']
    if h8['status'] not in ACCEPTED or not h8.get('evidence'):
        raise ValueError('Accepted H8 representation review required')
    for item in h8['evidence']:
        artifact(root, item)
    if h8.get('manifest_sha256') != science['manifest_sha256']:
        raise ValueError('H8 review predates manifest')
    if h8.get('prerequisite_review_hashes', {}).get('H4') != review_hash(state['gates']['H4']):
        raise ValueError('H8 review predates H4')
    if review.get('stage_gates_sha256') != digest(state_path):
        raise ValueError('Branch review predates scientific gates')
    if h8['status'] == 'PASS_WITH_WARNINGS' and not acknowledge_warnings:
        raise ValueError('Acknowledge H8 representation warnings')
    return {'branch': branch, 'status': record['status'], 'review_sha256': review_hash(record),
            'stage_gates_sha256': digest(state_path), 'environment_lock': review['environment_lock'],
            'scope': review['scope'], 'warnings': warnings}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--branch', required=True); p.add_argument('--dataset', required=True)
    p.add_argument('--gate', default='H8'); p.add_argument('--environment', default='mean_models_python')
    p.add_argument('--acknowledge-warnings', action='store_true')
    a = p.parse_args()
    try:
        print(json.dumps(check(ROOT, a.branch, a.dataset, a.gate, a.environment, a.acknowledge_warnings), indent=2))
    except (KeyError, ValueError, OSError) as e:
        p.exit(1, f'{type(e).__name__}: {e}\n')


if __name__ == '__main__':
    main()
