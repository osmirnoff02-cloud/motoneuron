"""[codex] 2026-12-01. Append-only run artifacts and local input provenance."""
from contextlib import contextmanager
from dataclasses import asdict, is_dataclass
from hashlib import sha256
from pathlib import Path
import importlib.util
import json
import os
import sys
import time
import uuid
import zipfile


def plain(value):
    if is_dataclass(value):
        return asdict(value)
    if hasattr(value, 'tolist'):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    raise TypeError('Not JSON serializable: ' + type(value).__name__)


def digest(path):
    with Path(path).open('rb') as stream:
        return sha256(stream.read()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def write(path, value):
    """Never replace an artifact. A partial write is not a commit marker."""
    with Path(path).open('x', encoding='utf-8') as stream:
        json.dump(value, stream, default=plain, ensure_ascii=False, allow_nan=False, indent=1)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())


def event(path, **value):
    with Path(path).open('a', encoding='utf-8', buffering=1) as stream:
        stream.write(json.dumps(dict(unix_s=time.time(), **value), default=plain, allow_nan=False) + '\n')


@contextmanager
def run_lock(directory):
    """OS releases the lock after a crash; the lock file is retained, not deleted."""
    path = Path(directory) / 'run_codex.lock'
    with path.open('a+b') as stream:
        if path.stat().st_size == 0:
            stream.write(b'0')
            stream.flush()
        stream.seek(0)
        if os.name == 'nt':
            import msvcrt
            msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            yield
        finally:
            stream.seek(0)
            if os.name == 'nt':
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream, fcntl.LOCK_UN)


class Inputs:
    """Record actual local reads; pin them across blocks and process restarts.

    No model monkeypatch, no network, no reading patient material. Hashes refer
    to source files, including modules imported from existing bytecode caches.
    """
    def __init__(self, root, output, expected=None):
        self.root = Path(root).resolve()
        self.output = Path(output).resolve()
        self.files = dict(expected or {})
        self.busy = False
        self.enabled = True
        self.archived = set()

    def record(self, path):
        if self.busy or not self.enabled:
            return
        self.busy = True
        try:
            p = Path(path).resolve()
            if p.suffix == '.pyc':
                try:
                    p = Path(importlib.util.source_from_cache(str(p)))
                except ValueError:
                    return
            if (not p.is_relative_to(self.root) or p.is_relative_to(self.output)
                    or p.suffix.lower() not in ('.py', '.json', '.csv', '.tsv', '.swc', '.md', '.npz')):
                return
            key = p.relative_to(self.root).as_posix()
            if key.startswith(('pacient/', 'tmp/')) or not p.is_file():
                return
            actual = digest(p)
            if key in self.files and self.files[key] != actual:
                raise ValueError('Changed model input: ' + key)
            self.files[key] = actual
        finally:
            self.busy = False

    def audit(self, name, args):
        if name == 'open' and isinstance(args[0], (str, bytes)):
            mode = args[1]
            if mode is None or (isinstance(mode, str) and not any(c in mode for c in 'wax+')):
                self.record(os.fsdecode(args[0]))

    def install(self):
        self.verify()
        sys.addaudithook(self.audit)
        for module in list(sys.modules.values()):
            path = getattr(module, '__file__', None)
            if path:
                self.record(path)

    def verify(self):
        self.busy = True
        try:
            for key, expected in self.files.items():
                if digest(self.root / key) != expected:
                    raise ValueError('Changed model input: ' + key)
        finally:
            self.busy = False

    def snapshot(self, directory, label):
        """Archive only newly consumed files; preserve earlier ZIPs verbatim."""
        self.verify()
        new = sorted(set(self.files) - self.archived)
        if new:
            with zipfile.ZipFile(Path(directory) / (label + '_inputs_codex.zip'), 'x', zipfile.ZIP_DEFLATED) as archive:
                for key in new:
                    contents = (self.root / key).read_bytes()
                    if sha256(contents).hexdigest() != self.files[key]:
                        raise ValueError('Input changed during snapshot: ' + key)
                    archive.writestr(key, contents)
            self.archived.update(new)
        write(Path(directory) / (label + '_sources.json'), self.files)


def committed(directory):
    """Return only a contiguous, hash-verified chain of completed blocks."""
    directory = Path(directory)
    rows = []
    cursor = None
    predecessor = None
    for path in sorted(directory.glob('commit_*.json')):
        item = read(path)
        if digest(directory / 'protocol.json') != item['protocol_sha256']:
            raise ValueError('Committed protocol changed')
        if item['index'] != len(rows) or (cursor is not None and item['start_s'] != cursor):
            raise ValueError('Noncontiguous block history: ' + str(path))
        if predecessor is not None and item['input_checkpoint_sha256'] != predecessor:
            raise ValueError('Broken checkpoint ancestry: ' + str(path))
        for key, expected in item['artifacts'].items():
            if digest(directory / key) != expected:
                raise ValueError('Corrupt run artifact: ' + key)
        cp = read(directory / item['checkpoint'])
        if cp['time_s'] != item['end_s']:
            raise ValueError('Checkpoint clock mismatch')
        cursor = item['end_s']
        predecessor = item['artifacts'][item['checkpoint']]
        rows.append(item)
    return rows


def attempt_name(index):
    return 'block_%05d_%s' % (index, uuid.uuid4().hex[:10])
