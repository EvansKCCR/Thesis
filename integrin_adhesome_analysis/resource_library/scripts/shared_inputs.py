"""Share read-only inputs and publish complete HMMER indexes for reuse."""

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile


def sha256(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def stage_readonly(source, destination, *, portable=False):
    """Provide a tool-required filename for an immutable input."""
    source = Path(source).resolve(strict=True)
    destination = Path(destination)
    try:
        destination.hardlink_to(source)
        return 'hardlink'
    except FileExistsError:
        raise
    except OSError:
        pass
    if not portable:
        try:
            destination.symlink_to(os.path.relpath(source, destination.parent.resolve()))
            return 'symlink'
        except FileExistsError:
            raise
        except (OSError, ValueError):
            pass
    # Exclusive creation keeps an interrupted/parallel staging operation from
    # overwriting an existing file or writing through an existing symlink.
    with source.open('rb') as reader:
        writer = destination.open('xb')
        try:
            with writer:
                shutil.copyfileobj(reader, writer)
        except BaseException:
            destination.unlink()
            raise
    return 'copy'


def pressed_hmm(source, source_sha256, run_press):
    """Cache a frozen split profile and its indexes by library and tool checksum."""
    if not re.fullmatch('[0-9a-f]{64}', source_sha256):
        raise ValueError(f'Invalid HMM library checksum: {source}')
    tool = shutil.which('hmmpress')
    if tool is None:
        raise ValueError('hmmpress is required to build the Pfam scan indexes')
    configured = os.environ.get('SCHISTO_HMM_CACHE')
    cache_home = Path(os.environ.get('XDG_CACHE_HOME') or Path.home()/'.cache')
    root = Path(configured).expanduser() if configured else cache_home/'schisto-adhesome'/'hmmer'
    root = root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    key = f'{source_sha256}-{sha256(tool)}'
    settled = root/key
    names = ['profiles.hmm', *(f'profiles.hmm.h3{x}' for x in 'fimp')]

    def verify(folder):
        receipt = json.loads((folder/'checksums.json').read_text(encoding='utf-8'))
        if (set(receipt) != set(names) or receipt['profiles.hmm'] != source_sha256
                or any(sha256(folder/name) != receipt[name] for name in names)):
            raise ValueError(f'Changed HMMER cache entry: {folder}. Use a fresh SCHISTO_HMM_CACHE directory.')

    if not settled.exists():
        with tempfile.TemporaryDirectory(prefix='press-', dir=root) as temporary:
            stage = Path(temporary)/'index'
            stage.mkdir()
            # Own this single cache copy so future library updates cannot
            # silently change a profile that already has matching indexes.
            shutil.copyfile(source, stage/names[0])
            if sha256(stage/names[0]) != source_sha256:
                raise ValueError(f'HMM library changed while preparing its index: {source}')
            run_press([tool, str(stage/names[0])])
            if any(not (stage/name).is_file() or not (stage/name).stat().st_size for name in names):
                raise ValueError(f'hmmpress did not produce every expected index: {source}')
            (stage/'checksums.json').write_text(json.dumps({name:sha256(stage/name) for name in names}),encoding='utf-8')
            try:
                stage.rename(settled)
            except OSError:
                # A parallel branch may have published the same index first.
                if not settled.is_dir():
                    raise
    verify(settled)
    return settled/names[0]
