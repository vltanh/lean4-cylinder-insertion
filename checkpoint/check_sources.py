"""Inventory baseline proof paths and compare their Git blobs with the source commit."""

import csv
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent.parent
ROOK_INPUTS = (
    'classification/eight_extensions/README.md',
    'classification/geometry/skew46/rook_graph.py',
    'classification/geometry/skew46/replay.py',
    'classification/geometry/skew46/propagate.py',
    'classification/geometry/skew46/check_other_words.py',
    'classification/geometry/skew46/other_words.csv',
    'classification/geometry/skew46/seven874/README.md',
)


def git_hash(*args):
    result = subprocess.run(['git', *args], cwd=ROOT, text=True, capture_output=True)
    return result.stdout.strip() if result.returncode == 0 else ''


def main():
    snapshot = json.loads((ROOT / 'checkpoint/ledger_snapshot.json').read_text())
    source = snapshot['source_commit']
    has_commit = bool(git_hash('rev-parse', '--verify', f'{source}^{{commit}}'))
    paths = set(snapshot['whole_partition_exclusions'].values())
    for groups in snapshot['partial_partitions'].values():
        paths.update(groups)

    output = csv.writer(sys.stdout, lineterminator='\n')
    output.writerow(('path', 'role', 'source_commit', 'workspace_blob', 'source_blob', 'availability'))
    for role, files in [('ledger_proof', sorted(paths)), ('rook_replay_input', ROOK_INPUTS)]:
        for path in files:
            expected = git_hash('rev-parse', '--verify', f'{source}:{path}') if has_commit else ''
            actual = git_hash('hash-object', '--no-filters', '--', path) if (ROOT / path).is_file() else ''
            if not actual:
                status = 'missing'
            elif not expected:
                status = 'present_source_blob_unavailable'
            elif expected == actual:
                status = 'matches_source_blob'
            else:
                status = 'differs_from_source_blob'
            output.writerow((path, role, source, actual, expected, status))


if __name__ == '__main__':
    main()
