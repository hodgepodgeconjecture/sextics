"""Bound the normal quintic rank using two binary digits of each integral row."""
from math import comb
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np

from octic_global_quartics import product_columns, quartic_basis
from octic_quartic_jets import monomials


def export_rows(path, data):
    n = 32
    targets = monomials(n, 5)
    groups = (
        (data.forms, monomials(n, 3), monomials(n, 2)),
        (np.stack(list(data.divided.values())), monomials(n, 1), data.terms),
    )
    row_count = sum(len(forms) * len(multipliers) for forms, multipliers, _ in groups)
    assert (len(targets), row_count) == (376992, 386656)
    with path.open('wb') as output:
        output.write(struct.pack('=II', len(targets), row_count))
        for forms, multipliers, source in groups:
            columns = product_columns(multipliers, source, targets).astype(np.uint32)
            binary = forms % 2
            for i in np.argsort(np.count_nonzero(binary, axis=1)):
                coefficients = forms[i] % 4
                support = np.flatnonzero(coefficients)
                rows = np.empty((len(multipliers), len(support) + 1), dtype=np.uint32)
                rows[:, 0] = len(support)
                rows[:, 1:] = 4 * columns[:, support] + coefficients[support]
                output.write(rows.tobytes())


def main():
    data = quartic_basis(normal_only=True)
    ceiling = 62 * comb(34, 3) - 32 * comb(62, 2)
    source = Path(__file__).with_suffix('.cpp')
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        program = work / 'binary-rank'
        matrix = work / 'normal-quintics'
        subprocess.run(['c++', '-std=c++20', '-O3', '-march=native', str(source), '-o', str(program)],
                       check=True)
        export_rows(matrix, data)
        result = subprocess.run([str(program), str(matrix), str(work / 'operations')],
                                check=True, text=True, stdout=subprocess.PIPE)
    rank, lifted_rank = map(int, result.stdout.split())
    print('Normal quintic binary rank', rank, 'rational ceiling', ceiling,
          'lifted rank lower bound', lifted_rank, 'maximum excess syzygy dimension',
          ceiling - lifted_rank, flush=True)
    assert (rank, lifted_rank, ceiling) == (309817, 310496, 310496)


if __name__ == '__main__':
    main()
