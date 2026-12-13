"""Reproduce every arithmetic verification in the paper, offline."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

if not __debug__ or sys.version_info < (3, 10):
    raise SystemExit("Use Python 3.10+ with assertions enabled.")
base = Path(__file__).resolve().parent
# Compare after normalizing line endings, as for the TeX source.
digests = {
    'quant55.json':
        '2bf0bb7be5655689149945da12a4c12c188980d7b981fe12c7cdca637b7c11a1',
    'sharp8.json':
        '53f9cba420c1dcc83ab2456bb72ebfc2b5a9c8d964449ffb8b2cf1abe5654a31',
    'phase_short.json':
        '2b220b81f4bc7bda72b739a762a11dbfe293adb5f8d20acd75b21061a8654486',
    'exchange.json':
        '7a54c5bb17ebf2f7b1c68688fcfb23eb70a41b34ca3f93ccb7864c8f9735228f',
    'corners.json':
        '7278c670b57109f84a126246552c55bdce3688d7487cbcf00dc77fe522a5b575',
}
for name, digest in digests.items():
    raw = (base / name).read_text(encoding='ascii').encode('ascii')
    if sha256(raw).hexdigest() != digest:
        raise SystemExit('Input mismatch: ' + name)
print('PASS: all five certificate digests', flush=True)
scripts = (
    'high.py',
    'check_sharp8.py',
    'check_curveplus8.py',
    'check_phase_short.py',
    'check_compact_low.py',
    'check_gapwide.py',
    'check_tilt8.py',
    'check_projection.py',
    'check_outer.py',
    'check_thin.py',
    'check_sharp.py',
    'check85.py',
    'middle.py',
)
for name in scripts:
    print('Checking', name, flush=True)
    subprocess.run([sys.executable, '-B', str(base / name)],
                   cwd=base, check=True)
print('PASS: all arithmetic checks completed.')
