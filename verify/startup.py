"""Startup check: manifest digests, completeness, no assertions, interpreter and pinned packages."""
import ast
import hashlib
from importlib.metadata import version, PackageNotFoundError
from pathlib import Path
import sys


def require(test, msg):
    if not test:
        raise SystemExit(msg)


REQUIRED = set('certificate.py verify.py regions.py controls.py data.py crosscheck_random.py pep.py scan.py '
               'startup.py requirements.txt requirements-discovery.txt README.md verify.sh simplex.json random.json '
               'pepn.py n3_search.py n3_boundary.py n3_recheck.py retune.py figure.py LICENSE-CODE '
               'n3_random.json n3_near.json n3_boundary.json n3_recheck.json retune.json '
               'obstruction.py obstruction.json obstruction_controls.py '
               '../AI_INDEX.md ../CHECKS.md ../README.md ../paper/averaging.tex ../paper/averaging.pdf ../paper/regions.pdf'.split())
listed = set()
for line in Path('SHA256SUMS').read_text().splitlines():
    digest, name = line.split('  ', 1)
    require(name not in listed, 'duplicate ' + name)
    listed.add(name)
    require(hashlib.sha256(Path(name).read_bytes()).hexdigest() == digest, 'checksum mismatch ' + name)
require(listed == REQUIRED, 'incomplete manifest')
for name in sorted(listed):
    if name.endswith('.py'):
        tree = ast.parse(Path(name).read_bytes(), name)
        require(not any(isinstance(x, ast.Assert) for x in ast.walk(tree)), name + ' uses assertion')
print('PASS SHA-256 and syntax', len(listed), 'files in manifest')
require(sys.implementation.name == 'cpython' and sys.version_info >= (3, 13),
        'CPython 3.13 or later is required (tested: 3.13.5 and 3.14)')
for dist, pin in (('sympy', '1.14.0'), ('mpmath', '1.3.0')):
    try:
        found = version(dist)
    except PackageNotFoundError:
        raise SystemExit('missing ' + dist + '==' + pin)
    require(found == pin, 'required ' + dist + '==' + pin + ', found ' + found)
print('Python', sys.version.split()[0], 'SymPy', version('sympy'), 'mpmath', version('mpmath'))
