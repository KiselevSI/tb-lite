"""Reusable evidence for scientific task outputs; manifests remain authoritative."""
from pathlib import Path

from .storage import FileChecks, file_stamp, stat_token, valid_artifacts


def members(artifact, out):
    path = Path(artifact['path'])
    kind = artifact.get('kind')
    if kind in ('directory', 'publications'):
        for name, checksum in artifact['files'].items():
            yield path / name, checksum
        if kind == 'directory':
            for name, checksum in artifact.get('publications', {}).items():
                yield out / name, checksum
    else:
        yield path, artifact['sha256']


class ResultCache:
    def __init__(self, state, out, *, rehash=False):
        self.state = state
        self.out = out
        self.rehash = rehash
        self.metadata = self.reused = self.reads = self.bytes_read = 0

    def remember(self, key, artifacts, checks):
        for alias, artifact in artifacts.items():
            if artifact.get('pruned'):
                continue
            records = {}
            for path, checksum in members(artifact, self.out):
                # Private trees were renamed from work to cache during publication.
                # Bind the final path only to an identity whose bytes we verified.
                stamp = file_stamp(path.lstat())
                if checksum.startswith('stat-v1:'):
                    if stat_token(stamp) != checksum:
                        return False
                    continue
                if checks.verified.get(stamp) != checksum:
                    if checks.checksum(path) != checksum:
                        return False
                    stamp = file_stamp(path.lstat())
                    if checks.verified.get(stamp) != checksum:
                        return False
                records[str(path)] = [*stamp, checksum]
            self.state.note_result_stamps(key, alias, records)
        return True

    def valid(self, key, artifacts, checks, *, allow_pruned=False):
        saved = self.state.result_stamps(key) if not self.rehash else {}
        proofs = {}
        count = metadata = 0
        try:
            for alias, artifact in artifacts.items():
                if artifact.get('pruned'):
                    continue
                records = saved.get(alias, {})
                for path, checksum in members(artifact, self.out):
                    if checksum.startswith('stat-v1:'):
                        metadata += 1
                        if self.rehash:
                            return False  # no previous content digest to compare; rebuild strictly
                        continue
                    count += 1
                    record = records.get(str(path))
                    if isinstance(record, list) and len(record) == 6 and record[-1] == checksum:
                        proofs[str(path)] = record
        except (ValueError, KeyError, TypeError):
            return False
        # The normal verifier still checks membership, paths and required hashes.
        verifier = FileChecks(checks.progress, verified=checks.verified, saved=proofs)
        valid = valid_artifacts(artifacts, checks=verifier, allow_pruned=allow_pruned)
        if valid:
            self.metadata += metadata
        self.reused += verifier.reused
        self.reads += verifier.reads
        self.bytes_read += verifier.bytes_read
        if valid and verifier.reused != count:
            try:
                return self.remember(key, artifacts, checks)
            except (FileNotFoundError, NotADirectoryError):
                return False
        return valid
