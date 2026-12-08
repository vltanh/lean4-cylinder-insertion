"""Audit one surviving grouped frame per listed two-doublet chirality class."""
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
ROOT = RESEARCH.parent
TWO = ROOT / 'classification/geometry/two_pairs'
sys.path.insert(0, str(RESEARCH / 'two-pair-refinement'))
import replay
from exterior_limit import counts, impossible_upgraded, upgrade_exterior
from mutually_exterior import NARROW_PIVOT, SWAPPED, WIDE_FAMILIES, WIDE_PIVOT
from normalized_pair import FAMILIES as NORMALIZED
from separated_width import excluded
from signed_pair import FAMILIES as NESTED


def archive(folder, filename='certificates.json'):
    return json.loads((RESEARCH / folder / filename).read_text())


def write_rows(path, rows):
    with path.open('w') as output:
        for row in rows:
            print(*row, file=output)


def check(work):
    witnesses = {}
    with (HERE / 'witnesses.csv').open() as stream:
        for row in csv.DictReader(stream):
            label, shape, word = int(row['label']), row['shape'], int(row['word'])
            if not (0 <= label < 1024 and label not in witnesses and 0 <= word < 1 << 35):
                raise ValueError(f'Invalid witness for label {label}')
            upgraded = replay.upgrade(shape, word)
            if max(counts(shape)) > 5 or impossible_upgraded(upgraded, word):
                raise ValueError(f'Straddler or exterior-capacity exclusion for label {label}')
            upgraded = upgrade_exterior(upgraded, word)
            if excluded(upgraded):
                raise ValueError(f'Separated-width exclusion for label {label}')
            witnesses[label] = (shape, word, upgraded)
    ledger = subprocess.check_output([sys.executable, ROOT/'checkpoint/live_ledger.py', '--csv'], text=True)
    open_labels = {int(row['sign_class_id']) for row in csv.DictReader(ledger.splitlines())
                   if row['parallel_multiplicities'] == '2+2+1+1+1+1+1' and row['status'] == 'open'}
    if set(witnesses) != open_labels:
        raise ValueError('Witness labels and the open two-doublet ledger differ')

    def build(name, source, *flags):
        binary = work / name
        subprocess.run(['c++', '-O3', '-std=c++17', '-fsanitize=undefined',
                        '-fno-sanitize-recover=all', *flags, source, '-o', binary], check=True)
        return binary

    labels = build('labels', ROOT / 'checkpoint/enumerate_chiralities.cpp')
    masks = subprocess.check_output([labels, '--up-to-reflection']).splitlines()
    if len(set(masks)) != 1024 or len(masks) != 1024:
        raise ValueError('Invalid nine-axis sign census')
    selected = b''.join(f'{label} '.encode() + masks[label] + b'\n' for label in witnesses)
    groupings = build('groups', RESEARCH / 'three-doublet-hemispheres/groupings.cpp', '-I', TWO)
    grouped = subprocess.check_output([groupings], input=selected)
    shapes = build('shapes', RESEARCH / 'two-doublet-coverage/shape_rows.cpp', '-I', TWO)
    forms = set(subprocess.check_output([shapes], input=grouped).decode().splitlines())
    if any(f'{label},{frame[0]}' not in forms for label, frame in witnesses.items()):
        raise ValueError('A listed shape does not occur for its primary label')
    subprocess.run([build('determinants', TWO / 'generate7.cpp')], cwd=work, check=True)
    projected = archive('two-doublet-coverage', 'projection_certificates.json')
    forbidden = set(projected['farkas']) | set(projected['angle']) | set(projected['weakened'])
    write_rows(work / 'forbidden', ((s,) for s in sorted(forbidden)))

    # The diagnostic tests archived keys; proof replay for those keys is separate.
    keys = {tuple(row[:2]) for row in archive('two-doublet-coverage')['kernels']}
    for folder in ('half-side-cells', 'order-cover', 'two-pair-refinement',
                   'separated-pair-widths', 'singleton-replacement'):
        data = archive(folder)
        keys.update(replay.half.record_key(row) for row in data['kernels'])
        keys.update(tuple(row[:2]) for row in data['terminal'])
    # A restriction of this partition has at most two paired directions.
    keys = {(s, w) for s, w in keys if sum(c != '3' for c in s.split('-')[0]) <= 2}
    write_rows(work / 'keys', sorted(keys))
    full = (1 << 35) - 1
    cubes = [row[:3] for row in (*NORMALIZED, *NESTED, *WIDE_FAMILIES)]
    cubes.extend((shape, 0, full) for shape in (NARROW_PIVOT, WIDE_PIVOT, SWAPPED))
    write_rows(work / 'layouts', cubes)
    write_rows(work / 'frames', ((label, *row) for label, row in witnesses.items()))
    audit = build('audit', HERE / 'audit.cpp')
    subprocess.run([audit, work / 'om7.dat', work / 'forbidden', work / 'keys',
                    work / 'layouts', work / 'frames'], check=True)


if __name__ == '__main__':
    with TemporaryDirectory() as tempdir:
        check(Path(tempdir))
