"""Two independent extrema on one fixed frame of direction groups."""
import re


def formula(shape, word):
    from enhanced import formula as angular
    from extrema import constraints as contacts
    from safe_caps import constraints as safe_intervals
    from side_order import comparisons
    from split_caps import split_constraints

    base = angular(shape, word)
    clauses = split_constraints(shape) + '\n' + safe_intervals(shape, word)
    foot_symbol = re.compile(r'(?<![a-zA-Z0-9_])(?:a\d+|h\d+_\d+|'
                             r'(?:act|bound|cw|slack[LR]|leftUpper|safeDiff)[a-zA-Z0-9]+)'
                             r'(?![a-zA-Z0-9_])')
    declaration = re.compile(r'^\((?:declare-fun|declare-const|define-fun) (\w+) ')
    lines = []
    for copy, sense in enumerate((21,106)):
        constraints = clauses + '\n' + contacts(shape,word,sense,4)
        for line in base.replace('(check-sat)', constraints).splitlines():
            defined = declaration.match(line)
            if defined and not (foot_symbol.fullmatch(defined[1])
                                or re.fullmatch(r'z\d+_\d+', defined[1])):
                raise ValueError(f'Unknown shared-frame symbol {defined[1]}')
            if copy and not foot_symbol.search(line):
                continue
            lines.append(foot_symbol.sub(lambda name:f'k{copy}{name[0]}',line))
    return '\n'.join(lines) + '\n' + comparisons(shape,word) + '\n(check-sat)'
