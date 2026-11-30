"""Resolve native NEB source hashes through separately bound redacted members."""
from hashlib import sha256
from pathlib import Path
import re

from hop_input import read_json, require

SHA256 = re.compile(r'[0-9a-f]{64}')
PREFIX = 'ORIGINAL-SHA256SUMS-'


def manifest(path, redacted_sha=None):
    data = path.read_bytes()
    if redacted_sha is not None:
        require(sha256(data).hexdigest() == redacted_sha, f'Changed original-source manifest: {path}')
    files = {}
    for line in data.decode().splitlines():
        digest, name = line.split('  ', 1)
        rel = Path(name)
        require(SHA256.fullmatch(digest) and not rel.is_absolute() and '..' not in rel.parts
                and bool(rel.parts) and rel not in files, f'Invalid manifest entry: {line}')
        files[rel] = digest
    return files


class Transfers:
    """The caller verifies the outer asset hash; this checks the referenced member bytes."""

    def __init__(self, roots):
        self.members = {}
        self.originals = {}
        for root in roots:
            root = root.resolve()
            sent = manifest(root / 'SHA256SUMS')
            for rel, manifest_sha in sent.items():
                if len(rel.parts) != 1 or not rel.name.startswith(PREFIX):
                    continue
                case = rel.name.removeprefix(PREFIX)
                require(case not in ('', '.', '..'), f'Invalid original case label: {rel}')
                for entry, original in manifest(root / rel, manifest_sha).items():
                    if entry.suffix != '.json':
                        continue  # Only native JSON records are addressed by this reader.
                    member = entry.relative_to(case) if entry.parts[0] == case else entry
                    archived = Path(case) / member
                    require(archived in sent, f'Missing redacted counterpart for {rel}/{entry}')
                    self.members.setdefault((case, member, original), (root / archived, sent[archived]))
                    self.originals[root / archived] = original, sent[archived]

    def terminal(self, path):
        """Return record and its two identities for a verified archived terminal."""
        real = path.resolve()
        require(real in self.originals, f'Terminal is not in a bound transfer: {path}')
        original, archived = self.originals[real]
        record, _ = read_json(real, archived)
        return record, original, archived

    def point(self, pin):
        source = Path(pin['path'])
        key = (source.parent.name, Path(source.name), pin['sha256'])
        require(key in self.members, f'Missing original source binding for {source}')
        path, archived = self.members[key]
        record, _ = read_json(path, archived)
        return record, archived
