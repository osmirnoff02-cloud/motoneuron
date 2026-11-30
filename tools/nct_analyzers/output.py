"""[claude] 2026-11-28. Writing of analysis results into an explicitly given directory (N07.2.1).

The scripts of this package write only through Output: into the directory passed as --output, never outside it, and never over a file
that this package did not write there itself (and over its own files only with --replace).  Importing this module writes nothing.
"""
from pathlib import Path
import json
import numpy as np
from schema import SchemaError


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (float, np.floating)):
        return float(o) if np.isfinite(o) else str(float(o))
    if isinstance(o, Path):
        return str(o)
    return o


class Output:
    INDEX = 'outputs_index.json'

    def __init__(self, path, replace=False):
        self.path = Path(path).resolve()
        self.path.mkdir(parents=True, exist_ok=True)
        idx = self.path / self.INDEX
        self.own = set(json.loads(idx.read_bytes())['files']) if idx.exists() else set()
        self.replace = replace
        self.written = []

    def write(self, name, obj=None, text=None):
        target = self.path / name
        if target.parent != self.path:
            raise SchemaError('output outside the declared directory')
        if target.exists() and not (self.replace and name in self.own):
            raise SchemaError('%s exists and was not written by this package (or --replace was not given): nothing is overwritten' % target)
        data = text if text is not None else json.dumps(jsonable(obj), ensure_ascii=False, indent=1) + '\n'
        target.write_text(data, encoding='utf8', newline='\n')
        self.written.append(name)
        self.own.add(name)
        (self.path / self.INDEX).write_text(json.dumps(dict(author='claude', note='files written by the scripts of this package into this directory', files=sorted(self.own)), indent=1) + '\n',
                                            encoding='utf8', newline='\n')
        return target
