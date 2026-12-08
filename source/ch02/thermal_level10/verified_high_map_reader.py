"""Read audited exact cyclic substitutions without scanning unrelated components."""

import json
from functools import lru_cache
from pathlib import Path
import sqlite3

import higher_exact_component as exact


class VerifiedHighMap:
    def __init__(self, root, stage):
        proof_file = root / stage / 'result.json'
        witness = exact.hashfile(proof_file)
        folder = root / 'high-scalar-adjoint-exact/source-map-indices'
        receipt = folder / (stage + '-' + witness[:16] + '.json')
        certificate = json.loads(receipt.read_text())
        assert certificate['Passed'] and certificate['OriginalProofSHA256'] == witness
        self.path = Path(certificate['IndexPath'])
        assert certificate['IndexSHA256'] == exact.hashfile(self.path)
        self.connection = sqlite3.connect(self.path.as_uri() + '?mode=ro', uri=True)
        self.verified_files = set()
        self.certificate = certificate
        # Each worker processes nearby native coordinates together. Bound the
        # memory used by decoded coefficients regardless of the source size.
        self._cached_get = lru_cache(maxsize=2048)(self._read_coordinate)

    def close(self):
        self._cached_get.cache_clear()
        self.connection.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, trace):
        self.close()

    def _read_coordinate(self, coordinate):
        location = self.connection.execute("""
            SELECT files.id, files.path, files.sha256, pivots.offset, pivots.length
            FROM pivots JOIN files ON files.id = pivots.file_id WHERE pivots.coordinate = ?
        """, (coordinate,)).fetchone()
        if location is None:
            return None
        identifier, path, digest, offset, length = location
        path = Path(path)
        if identifier not in self.verified_files:
            assert digest == exact.hashfile(path)
            self.verified_files.add(identifier)
        with path.open('rb') as stream:
            stream.seek(offset)
            row = json.loads(stream.read(length))
        assert row['OriginalHighCoordinate'] == coordinate
        return ({j: exact.E.decode(a) for j, a in row['HighTerms']},
                exact.decode_rhs(row['PolynomialRHS']))

    def substitute(self, high, polynomial):
        mapping = {}
        for coordinate in high:
            replacement = self._cached_get(coordinate)
            if replacement is not None:
                mapping[coordinate] = replacement
        return exact.substitute(high, polynomial, mapping)
