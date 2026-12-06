"""Rule out ten axes at the same clearance used by the four-antipodal theorem."""
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'rotation-kernel'))
from verify import check, generate


if __name__ == '__main__':
    for polynomial in generate('ten750.json', 10):
        check(polynomial, Fraction(1), clearance=Fraction(3, 4))
