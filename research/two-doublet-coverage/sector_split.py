"""Split the shortest foot-sector disjunction of the angular formula."""
import re


def split_sectors(source):
    lines = source.splitlines()
    choices = []
    prefix = '(assert (or '
    foot_pattern = re.compile(r'^\(assert \(or \(and \(<= z\d+_\d+ a(\d+)\)')
    for row, line in enumerate(lines):
        foot = foot_pattern.match(line)
        if foot is None:
            continue
        body = line[len(prefix):-2]
        cases = []
        depth = 0
        start = 0
        for j, char in enumerate(body):
            if char == '(':
                if depth == 0:
                    start = j
                depth += 1
            elif char == ')':
                depth -= 1
                if depth == 0:
                    cases.append(body[start:j+1])
        if not cases or depth != 0 or line != prefix + ' '.join(cases) + '))':
            raise ValueError('Malformed foot-sector disjunction')
        choices.append((len(cases), int(foot.group(1)), row, cases))
    if not choices:
        raise ValueError('No foot-sector disjunction found')
    _, _, row, cases = min(choices)
    for case in cases:
        yield '\n'.join(lines[:row] + ['(assert ' + case + ')'] + lines[row+1:])
