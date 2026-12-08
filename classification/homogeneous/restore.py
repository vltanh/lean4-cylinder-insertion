"""Unpack the row-index deltas and multiplier table for the Farkas witnesses."""
from pathlib import Path
import gzip
import hashlib
import json
import lzma
import struct

HERE = Path(__file__).resolve().parent


def natural(stream):
    value = 0
    shift = 0
    while True:
        byte = next(stream)
        value += (byte & 127) << shift
        if byte < 128:
            return value
        shift += 7


def main():
    payload = lzma.decompress((HERE / 'homogeneous-farkas.bin.xz').read_bytes())
    assert payload[:4] == b'HF01'
    sizes = struct.unpack_from('>4I', payload, 4)
    start = 20
    pieces = []
    for size in sizes:
        pieces.append(iter(memoryview(payload)[start:start + size]))
        start += size
    assert start == len(payload)
    header, lengths, deltas, codes = pieces
    values = [natural(header) for _ in range(natural(header))]
    order_count = natural(header)
    assert order_count == 3314
    output = HERE / 'proofs'
    output.mkdir(exist_ok=True)
    digest = hashlib.sha256()
    for _ in range(order_count):
        order = natural(header)
        certificates = []
        for _ in range(natural(header)):
            pairs = []
            index = 0
            for _ in range(natural(lengths)):
                index += natural(deltas)
                pairs.append([index, values[natural(codes)]])
            certificates.append(pairs)
        data = json.dumps(certificates, separators=(',', ':')).encode()
        digest.update(struct.pack('>II', order, len(data)))
        digest.update(data)
        (output / f'{order}.json.gz').write_bytes(gzip.compress(data, compresslevel=1, mtime=0))
    assert all(next(s, None) is None for s in pieces)
    assert digest.hexdigest() == '95ac32f221074506a2178d50c4af44bd774568a5396fb163fe65f8198662c958'
    print(f'Restored {order_count} original certificate payloads.')


if __name__ == '__main__':
    main()
