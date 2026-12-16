"""Run ordinary msolve F4 with explicit input, time and address-space limits.

This records a computation, not a checked Groebner-basis certificate.
Set LD_LIBRARY_PATH externally if the supplied binary needs local libraries.
"""
import argparse
import hashlib
import json
import os
import resource
import subprocess
import time
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument('--msolve', required=True)
p.add_argument('--input', required=True)
p.add_argument('--output', required=True)
p.add_argument('--seconds', type=int, default=60)
p.add_argument('--threads', type=int, default=2)
p.add_argument('--memory-gib', type=int, default=2)
p.add_argument('--linear-algebra', type=int, choices=[1, 2], default=2)
args = p.parse_args()
assert min(args.seconds, args.threads, args.memory_gib) > 0
out = Path(args.output)
out.mkdir(parents=True, exist_ok=True)
raw = Path(args.input).read_bytes()
assert not (out/'report.json').exists(), 'Use a fresh output directory.'
(out/'input.ms').write_bytes(raw)
cmd = [args.msolve, '-g', '2', '-l', str(args.linear_algebra), '-t', str(args.threads), '-v', '2',
       '-m', '1000', '-f', str(out/'input.ms'), '-o', str(out/'basis.out')]
def limit():
    size = args.memory_gib*1024**3
    resource.setrlimit(resource.RLIMIT_AS, (size, size))
env = os.environ.copy()
env['OPENBLAS_NUM_THREADS'] = '1'
start = time.monotonic()
with (out/'solver.log').open('w') as log:
    try:
        result = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT,
                                timeout=args.seconds, preexec_fn=limit)
        status = 'completed' if result.returncode == 0 else 'solver_error'
        code = result.returncode
    except subprocess.TimeoutExpired:
        status, code = 'timeout', None
report = {'input_sha256': hashlib.sha256(raw).hexdigest(),
          'prime': int(raw.decode().splitlines()[1]),
          'variables': raw.decode().splitlines()[0].split(','),
          'solver_options': ['-g', '2', '-l', str(args.linear_algebra), '-v', '2', '-m', '1000'],
          'threads': args.threads, 'timeout_seconds': args.seconds,
          'address_space_GiB': args.memory_gib, 'status': status,
          'exit_code': code, 'elapsed_seconds': time.monotonic()-start,
          'peak_RSS_KiB': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
          'scope': 'Output requires independent verification; no trace computed.'}
(out/'report.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
