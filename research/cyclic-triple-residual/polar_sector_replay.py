"""Replay ten saved rank minors and the exact universal equation reduction."""
import argparse
import json
import tempfile
import time
from pathlib import Path
import sympy as s

from polar_support_screen import replay

ROOT = Path(__file__).resolve().parent


def universal_check():
    z = s.symbols('z0:5')
    w = s.Symbol('w')
    B, C, D = [s.Function(name)(*z) for name in ['B', 'C7', 'D']]
    U = [s.Function(f'U{i}')(*z) for i in range(5)]
    V = [s.Function(f'V{i}')(*z) for i in range(5)]
    F7 = 7*w**6 + 5*B*w**3 + C
    BV = sum(s.diff(B, t)*v for t, v in zip(z, V))
    N = [u+w**3*v for u, v in zip(U, V)] + [-s.Rational(5, 42)*w*BV]
    eq0 = sum(s.diff(C, t)*u for t, u in zip(z, U))
    eq1 = sum(70*s.diff(B, t)*u + (14*s.diff(C, t)-25*B*s.diff(B, t))*v
              for t, u, v in zip(z, U, V))
    eq2 = sum(D*s.diff(v, t)-s.diff(D, t)*v for t, v in zip(z, V))
    eq3 = 42*sum(D*s.diff(u, t)-s.diff(D, t)*u for t, u in zip(z, U))-5*D*BV
    normal = sum(s.diff(F7, t)*n for t, n in zip((*z, w), N))
    divergence = sum(D*s.diff(n, t)-s.diff(D, t)*n for t, n in zip((*z, w), N))
    assert s.expand(normal-eq0-w**3*eq1/14) == 0
    assert s.expand(42*divergence-eq3-42*w**3*eq2) == 0
    # Normal target 7*(A0+w^3 A1)*D therefore has RHS (7 A0 D,98 A1 D).
    return {'normal_equation_decomposition': 'PASS',
            'cleared_divergence_decomposition': 'PASS',
            'source_scales': [7, 98],
            'method': 'Exact identities with arbitrary functions B,C7,D,U_i,V_i.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--packet', type=Path, default=ROOT/'polar-sector-minors.json')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    packet = json.loads(args.packet.read_text())
    assert len(packet['minors']) == 10
    assert {x['support'] for x in packet['minors']} == {
        f'H{i}{j}' for i in range(5) for j in range(i+1, 5)}
    checks = universal_check()
    results = []
    with tempfile.TemporaryDirectory(prefix='polar-replay-', dir=ROOT) as folder:
        path = Path(folder)/'minor.json'
        for minor in packet['minors']:
            path.write_text(json.dumps(minor))
            results.append(replay(path, None))
    result = {'status': 'PASS', 'equation_reduction': checks, 'minor_replays': results,
              'seconds': round(time.monotonic()-started, 3)}
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
