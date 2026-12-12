"""Executable compatibility shared by the orthology and tree entry points."""

import re
import shlex
import shutil
import subprocess
from pathlib import Path


ORTHOFINDER_VERSION = '3.1.5'
ORTHOFINDER_NUMPY = 'numpy>=1.26.4,<2.5'
IQTREE_NAMES = ('iqtree2', 'iqtree3', 'iqtree')
ANSI_ESCAPE = re.compile(r'\x1b\[[0-?]*[ -/]*[@-~]')


def version_number(banner, tool):
    plain = ANSI_ESCAPE.sub('', banner)
    match = re.search(rf'{tool}(?:\s+multicore)?(?:\s+version)?\s*:?\s*v?\s*(\d+\.\d+(?:\.\d+)?)(?![\d.])', plain, re.I)
    return match.group(1) if match else None


def probe(executable, *options):
    result = subprocess.run([executable, *options], capture_output=True, text=True,
                            encoding='utf-8', errors='replace', timeout=30)
    return result.returncode, result.stdout + result.stderr


def require_orthofinder(executable='orthofinder'):
    try:
        status, banner = probe(executable, '-v')
    except subprocess.TimeoutExpired as exc:
        raise ValueError('OrthoFinder version check timed out; check the active environment') from exc
    version = version_number(banner, 'OrthoFinder')
    if status or version != ORTHOFINDER_VERSION:
        detail = ANSI_ESCAPE.sub('', banner).strip()[-500:]
        raise ValueError(f'This inference workflow requires OrthoFinder {ORTHOFINDER_VERSION}; '
                         f'detected {version or "an unrecognized version"} (exit {status}). '
                         f'Use config/orthology_phylogeny/environment.yml. {detail}'.strip())
    return version


def require_core_assignment_numpy(executable='orthofinder'):
    """Check the Python interpreter used by the OrthoFinder command wrapper."""
    launcher = shutil.which(executable)
    if not launcher:
        raise ValueError(f'OrthoFinder executable not found on PATH: {executable}')
    with Path(launcher).open('rb') as stream:
        shebang = stream.readline(4096)
    if not shebang.startswith(b'#!'):
        return  # An external wrapper can use a different environment from this process.
    words = shlex.split(shebang[2:].decode('utf-8', errors='replace'))
    if not words:
        return
    if Path(words[0]).name == 'env':
        words = [word for word in words[1:] if word != '-S']
    if not words or not Path(words[0]).name.startswith('python'):
        return
    try:
        status, banner = probe(words[0], *words[1:], '-W', 'ignore::DeprecationWarning', '-c',
                               'import numpy; print(numpy.__version__); numpy.chararray')
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ValueError(f'Cannot check NumPy in the OrthoFinder interpreter {words[0]}: {exc}') from exc
    if status:
        raise ValueError(f'OrthoFinder {ORTHOFINDER_VERSION} core assignment needs numpy.chararray. '
                         f'Install {ORTHOFINDER_NUMPY} in its environment before inference. '
                         f'Interpreter output: {banner.strip()[-400:]}')


def orthofinder_log_error(logfile):
    """Detect errors printed by OrthoFinder builds that still exit zero."""
    traceback_seen = False
    with Path(logfile).open(encoding='utf-8', errors='replace') as stream:
        for line in stream:
            line = ANSI_ESCAPE.sub('', line).strip()
            if line.startswith('ERROR:') or 'Sequences must all be the same length' in line:
                return line
            if re.match(r'(?:[\w.]+(?:Error|Exception):|No module named |module .+ has no attribute )', line):
                return line
            if line.startswith('Traceback (most recent call last):'):
                traceback_seen = True
    return 'Python traceback in OrthoFinder output' if traceback_seen else None


def resolve_iqtree(requested=None):
    """Check the executable generation, including installs named just iqtree."""
    diagnostics = []
    for name in (requested,) if requested else IQTREE_NAMES:
        executable = shutil.which(name)
        if executable is None:
            continue
        try:
            status, banner = probe(executable, '--version')
        except (OSError, subprocess.TimeoutExpired) as exc:
            diagnostics.append(f'{name}: {exc}')
            continue
        version = version_number(banner, 'IQ-TREE')
        if not status and version and version.split('.')[0] in ('2', '3'):
            return executable, banner
        diagnostics.append(f'{name}: {ANSI_ESCAPE.sub("", banner).strip()[-300:]} (exit {status})')
    detail = '; '.join(diagnostics) or 'no matching executable on PATH'
    raise ValueError(f'IQ-TREE 2 or 3 is required ({requested or ", ".join(IQTREE_NAMES)}); {detail}. '
                     'Use config/orthology_phylogeny/environment-phylogeny.yml or --iqtree PATH for a standalone run.')


def iqtree_completed(prefix):
    files = [prefix.with_suffix(suffix) for suffix in ('.treefile', '.iqtree', '.log')]
    return (all(path.is_file() and path.stat().st_size for path in files)
            and any(line.startswith('Date and Time:') for line in files[-1].read_text(
                encoding='utf-8', errors='replace').splitlines()))
