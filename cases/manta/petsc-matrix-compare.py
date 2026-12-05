#!/usr/bin/env python3
"""Compare the matrices of two binary files of PETSc (-ksp_view_mat
binary:<file>, one matrix per resolution, appended): for each pair of
matrices of the same rank in the two files, the sizes, the pattern (row
lengths and columns), the number of values which differ bit for bit, the
maximum absolute difference, the maximum relative difference (|a - b| /
max(|a|, |b|) over the entries where one of them is not zero) and the
relative difference in the Frobenius norm. The files are those of PETSc
built with 64-bit indices and real double precision scalars (big-endian).

usage: petsc-matrix-compare.py <file a> <file b> [max matrices]
"""

import sys

import numpy as np

MAT_FILE_CLASSID = 1211216
INT = np.dtype(">i8")
REAL = np.dtype(">f8")


def matrices(path):
    """the matrices of a file: (rows, columns, row lengths, column indices,
    values), read one after the other"""
    data = np.memmap(path, dtype=np.uint8, mode="r")
    offset = 0
    while offset < data.size:
        header = np.frombuffer(data, INT, 4, offset)
        offset += 4 * INT.itemsize
        if int(header[0]) != MAT_FILE_CLASSID:
            raise ValueError(f"{path}: not a matrix at byte {offset}")
        m, n, nz = (int(x) for x in header[1:])
        lengths = np.frombuffer(data, INT, m, offset)
        offset += m * INT.itemsize
        columns = np.frombuffer(data, INT, nz, offset)
        offset += nz * INT.itemsize
        values = np.frombuffer(data, REAL, nz, offset)
        offset += nz * REAL.itemsize
        yield m, n, lengths, columns, values


def main(a, b, count=None):
    for k, (ma, mb) in enumerate(zip(matrices(a), matrices(b))):
        if count is not None and k >= count:
            break
        (m, n, la, ca, va), (mb_, nb, lb, cb, vb) = ma, mb
        line = f"matrix {k}: {m} x {n}, {va.size} entries"
        if (m, n, va.size) != (mb_, nb, vb.size):
            print(f"{line}: sizes differ ({mb_} x {nb}, {vb.size} entries)")
            continue
        if not (np.array_equal(la, lb) and np.array_equal(ca, cb)):
            print(f"{line}: patterns differ")
            continue
        bits = np.count_nonzero(va.view(">u8") != vb.view(">u8"))
        d = np.abs(va - vb)
        scale = np.maximum(np.abs(va), np.abs(vb))
        nonzero = scale > 0
        relative = (d[nonzero] / scale[nonzero]).max() if nonzero.any() else 0.0
        frobenius = np.sqrt((d * d).sum()) / np.sqrt((va * va).sum())
        print(f"{line}: same pattern, {bits} values differ bit for bit "
              f"({100.0 * bits / va.size:.3g} %), max |a - b| {d.max():.3e}, "
              f"max relative {relative:.3e}, relative Frobenius "
              f"{frobenius:.3e}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2],
         int(sys.argv[3]) if len(sys.argv) > 3 else None)
