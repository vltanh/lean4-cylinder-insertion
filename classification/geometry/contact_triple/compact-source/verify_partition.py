import sys
from pathlib import Path

def core(path):
    with path.open() as stream:
        header = stream.readline().split()
        assert len(header) == 6 and header[0] == "N"
        rows = []
        assignments = 0
        for line in stream:
            cells = line.split()
            if cells[0] == "end":
                assert cells[1:] == [str(len(rows)), str(assignments)]
                assert not stream.read()
                return header, rows
            assert cells[0] == "E" and len(cells) == int(cells[3]) + 4
            assignments += int(cells[3])
            rows.append(line)
    raise ValueError(f"missing terminal record in {path}")

parent = Path(sys.argv[1])
segments = Path(sys.argv[2])
header, expected = core(parent)
offset = 0
parts = sorted(segments.glob("in_*.dat"))
for path in parts:
    child_header, batch = core(path)
    assert child_header == header and batch == expected[offset:offset+len(batch)]
    offset += len(batch)
    result_header, survivors = core(segments / path.name.replace("in_", "out_"))
    assert int(result_header[1]) == 2 * int(header[1])
    assert result_header[2:] == header[2:] and not survivors
assert offset == len(expected)
print(f"{len(parts)} chunks checked, {offset} parent groups, zero surviving children")
