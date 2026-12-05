"""Recompute saved augmented determinants directly, without row reduction."""
import argparse
import hashlib
import json
import time
from pathlib import Path
import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache-dir', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--include-degree7', action='store_true')
    args = parser.parse_args()
    started = time.monotonic()
    cases = [('frame-covariant-quartic-18', 'frame-covariant-quartic-minor.json')]
    cases += [(f'frame-covariant-plucker{p}', f'frame-covariant-plucker{p}.json')
              for p in ['01', '02', '23']]
    cases += [('frame-covariant-character-quartic', 'frame-covariant-character-quartic.json')]
    if args.include_degree7:
        cases += [('frame-covariant-character-degree7', 'frame-character-degree7-minor.json')]
    results = []
    for stem, filename in cases:
        report = json.loads((ROOT/filename).read_text())
        packet = report.get('augmented_minor', report)
        expected_hash = report.get('matrix_sha256', packet.get('matrix_sha256'))
        matrix = np.load(args.cache_dir/(stem+'.npz'), allow_pickle=True)['matrix']
        assert hashlib.sha256(matrix.astype('uint8').tobytes()).hexdigest() == expected_hash
        rows, cols = packet['rows'], packet['columns']
        assert len(set(rows)) == len(set(cols)) == packet['order']
        assert matrix.shape[1]-1 in cols
        determinant = int(nmod_mat(matrix[np.ix_(rows, cols)].tolist(), 13).det())
        assert determinant == packet['determinant'] and determinant != 0
        item = {'case': stem, 'order': packet['order'], 'determinant_mod_13': determinant,
                'matrix_sha256': expected_hash, 'status': 'PASS'}
        results.append(item)
        print(json.dumps(item), flush=True)
    output = {'status': 'PASS', 'replays': results, 'seconds': round(time.monotonic()-started, 3)}
    args.output.write_text(json.dumps(output, indent=2)+'\n')


if __name__ == '__main__':
    main()
