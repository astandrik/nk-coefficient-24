"""Offline verification of the NK research companion."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
CHECKS = (
    'check_board', 'check_shape', 'gap_check', 'check_gamma',
    'check_uniform', 'check_skew', 'check_strong', 'check_schur', 'check_span',
    'check_exp', 'check_tails', 'check_limits', 'check_marked', 'check_bounds',
    'check_normalization', 'check_trace', 'check_box', 'check_normal', 'check_direct'
)


def verify_files() -> int:
    manifest = ROOT / 'SHA256SUMS'
    files = set()
    for row in manifest.read_text(encoding='utf-8').splitlines():
        digest, rel = row.split('  ', 1)
        path = (ROOT / rel).resolve()
        if (len(digest) != 64 or path in files or
                not path.is_relative_to(ROOT) or not path.is_file()):
            raise ValueError(f'Invalid manifest entry for {rel}')
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f'SHA-256 mismatch for {rel}')
        files.add(path)
    if any(ROOT / 'checks' / (name + '.py') not in files for name in CHECKS):
        raise ValueError('Incomplete check list')
    return len(files)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stdlib', action='store_true', help='skip the two NumPy suites')
    parser.add_argument('--hash-only', action='store_true', help='only verify the manifest')
    options = parser.parse_args()
    if sys.version_info < (3, 10):
        raise SystemExit('Python 3.10 or later is required.')
    try:
        count = verify_files()
    except (OSError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    print(f'OK: SHA-256 for {count} files', flush=True)
    if options.hash_only:
        return 0
    wanted = CHECKS[:-2] if options.stdlib else CHECKS
    for label in wanted:
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                   MKL_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
        proc = subprocess.run(
            [sys.executable, '-IB', str(ROOT / 'checks' / (label + '.py'))],
            cwd=ROOT, env=env, capture_output=True, text=True, timeout=180,
        )
        if proc.returncode:
            print(f'FAILED: {label}', file=sys.stderr)
            print(proc.stderr, file=sys.stderr)
            return proc.returncode
        report = json.loads(proc.stdout)
        print(f'OK: {label} {json.dumps(report, sort_keys=True)}', flush=True)
    print(f'Passed {len(wanted)} of {len(CHECKS)} suites.')
    if options.stdlib:
        print('NumPy-only Gaussian and direct simulation suites intentionally omitted.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
