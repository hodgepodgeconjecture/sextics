"""Compile, audit, and independently replay the partial-current research module.

This does not run the protected instance verifier or assert HasCertificate.
The repository's pinned Lean version, dependency revision, and options are used.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import tempfile
import time
import tomllib

ROOT = Path(__file__).resolve().parent


def main(lake):
    formal = ROOT.parents[1] / 'formal/lean'
    lake = Path(lake).resolve()
    env = os.environ.copy()
    env['PATH'] = str(lake.parent) + os.pathsep + env.get('PATH', '')

    def run(arguments, additions=None):
        result = subprocess.run(list(map(str, arguments)), cwd=formal,
                                env=env | (additions or {}), capture_output=True, text=True)
        text = result.stdout + result.stderr
        if result.returncode:
            raise RuntimeError(text)
        return text

    version = run([lake.parent / 'lean', '--version']).strip()
    assert 'version 4.36.0,' in version
    assert (formal / 'lean-toolchain').read_text().strip() == 'leanprover/lean4:v4.36.0'
    manifest = json.loads((formal / 'lake-manifest.json').read_text())
    revision = next(item['rev'] for item in manifest['packages'] if item['name'] == 'mathlib')
    assert revision == 'fc4f59e577feb1a4956671bc04ac18aaaf8cd842'
    options = tomllib.loads((formal / 'lakefile.toml').read_text())['leanOptions']
    flags = [f'-D{key}={str(value).lower() if isinstance(value, bool) else value}'
             for key, value in options.items()]
    lean_path = run([lake, 'env', 'printenv', 'LEAN_PATH']).strip()
    source = ROOT / 'lean/DiscriminantFreeCurrent.lean'
    with tempfile.TemporaryDirectory(prefix='partial-current-', dir=ROOT) as temp:
        temp = Path(temp)
        start = time.monotonic()
        compile_log = run([lake.parent / 'lean', *flags, '-R', source.parent,
                           '-o', temp / 'DiscriminantFreeCurrent.olean', source],
                          {'LEAN_PATH': lean_path})
        compile_seconds = time.monotonic() - start
        assert 'warning:' not in compile_log and 'sorryAx' not in compile_log, compile_log
        axioms = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", compile_log)
        assert len(axioms) == 10, compile_log
        allowed = {'propext', 'Classical.choice', 'Quot.sound'}
        for name, values in axioms:
            assert set(item.strip() for item in values.split(',')) <= allowed, name
        start = time.monotonic()
        replay_log = run([lake.parent / 'leanchecker', '--verbose', 'DiscriminantFreeCurrent'],
                         {'LEAN_PATH': str(temp) + os.pathsep + lean_path})
        replay_seconds = time.monotonic() - start
    report = {
        'toolchain': version, 'mathlib_revision': revision,
        'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
        'compile': 'PASS; no warnings', 'kernel_replay': 'PASS',
        'axioms': {name: [item.strip() for item in values.split(',')] for name, values in axioms},
        'compile_seconds': round(compile_seconds, 3),
        'kernel_replay_seconds': round(replay_seconds, 3),
        'peak_child_rss_kib': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'scope': 'Universal root derivative, rational profiles, exact partial-current identity, '
                 'Jacobian frame, divergence correction, and second weighted derivative. '
                 'The remainder is retained. No target HasCertificate theorem or protected instance verification.'
    }
    (ROOT / 'partial-current-lean-checks.json').write_text(json.dumps(report, indent=2) + '\n')
    (ROOT / 'partial-current-lean-compile.log').write_text(compile_log)
    (ROOT / 'partial-current-lean-replay.log').write_text(replay_log)
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--lake', required=True)
    main(parser.parse_args().lake)
