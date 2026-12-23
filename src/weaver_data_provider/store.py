"""Read a store: gene bundles by symbol, accession, protein, digest or position.

A store is a directory or `gs://` prefix holding a manifest, the bundle shards it names, and the key
and interval tables over them, written by `weaver_data_provider.build`. Open reads the manifest,
refuses a format version it does not know, checks every shard and both tables against the digests the
manifest records and the shards against its record count, and loads the tables whole. A lookup is
then an in-memory search and one ranged read.

Over a caller's `RangedFiles` an open reads the manifest alone. Each key table, the interval tables and
each shard's record offsets are read by the first lookup that needs them, so a process that asks for one
transcript does not pay for the tables it never searches. Nothing has compared these files with a digest, so
a table is held to its structure (`BundleStore` says how far that goes), and a bundle to the digests it states
for its sequences and to the key or the placement that found it.
"""

from __future__ import annotations

import array
import bisect
import itertools
import operator
import re
import threading
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING

import weaver_data_provider
from weaver_data_provider import _files, keytable, ranged, refget
from weaver_data_provider import cache as cache_mod
from weaver_data_provider.v1 import bundle_pb2, index_pb2, store_pb2

if TYPE_CHECKING:  # the client doubles the package's import time, and only gs:// paths use it
    from google.cloud import storage

MANIFEST = 'manifest.bagz'
KEYS = 'keys.bagz'
INTERVALS = 'intervals.bagz'
SYMBOL, ACCESSION, PROTEIN, DIGEST = 'symbol', 'accession', 'protein', 'digest'
KINDS = (SYMBOL, ACCESSION, PROTEIN, DIGEST)
_NOT_SYMBOL = re.compile(r'[^A-Z0-9]')


class StoreError(ValueError):
    """A store that does not match its own manifest, or a manifest this version cannot read."""


def symbol_key(symbol: str) -> str:
    """A gene symbol in the shape the index stores it: upper-case ASCII alphanumerics only.

    Papers print `DNM1l` and `XP-C` for symbols stored as `DNM1L` and `XPC`, and an HGNC alias that
    ends in a Greek letter reduces to its ASCII stem; a caller normalises what a paper prints the same way.
    """
    return _NOT_SYMBOL.sub('', symbol.upper())


def _index_keys(kind: str, bundle: bundle_pb2.GeneBundle) -> set[bytes]:
    """The keys of one kind that a store files a bundle under."""
    if kind == SYMBOL:
        gene = bundle.gene
        symbols = (symbol_key(name) for name in (gene.symbol, *gene.previous_symbols, *gene.alias_symbols))
        return {symbol.encode('ascii') for symbol in symbols if symbol}
    if kind == ACCESSION:
        return {f'{t.accession}.{t.version}'.encode('ascii') for t in bundle.transcripts}
    if kind == PROTEIN:
        return {f'{p.accession}.{p.version}'.encode('ascii') for p in bundle.proteins}
    if kind == DIGEST:
        return {refget.raw(s.digest) for s in bundle.sequences}
    raise ValueError(f'{kind!r} is not a kind of key; a store has {KINDS}')


def _placed_span(alignment: bundle_pb2.Alignment) -> tuple[int, int]:
    """The first and last base, 0-based, that a store's interval tables file an alignment over."""
    exons = alignment.exons
    return min(e.genome_start for e in exons), max(e.genome_end_inclusive for e in exons)


def read_manifest(root: str, *, files: ranged.RangedFiles | None = None) -> store_pb2.StoreManifest:
    """A store's manifest, refused if its format version is not one this package reads."""
    path = _files.join(root, MANIFEST)
    manifest = _files.parse(store_pb2.StoreManifest, _files.read_record(path, files, StoreError), path, StoreError)
    if not weaver_data_provider.MIN_FORMAT_VERSION <= manifest.format_version <= weaver_data_provider.FORMAT_VERSION:
        raise StoreError(
            f'{root}: format version {manifest.format_version}; this package reads versions '
            f'{weaver_data_provider.MIN_FORMAT_VERSION} to {weaver_data_provider.FORMAT_VERSION}'
        )
    return manifest


def _check_digest(path: str, digest: str, algorithm: str, crc32c_of: Callable[[str], str | None]) -> None:
    if algorithm != 'crc32c':
        raise StoreError(f'{path}: cannot check a {algorithm} digest')
    if (found := crc32c_of(path)) not in (None, digest):
        raise StoreError(f'{path}: crc32c {found}, the manifest records {digest}')


class _Intervals:
    """One chromosome's placements sorted by start, with the running maximum of their ends.

    A position query bisects twice: `starts` bounds the placements that begin at or before the
    position, and the running maximum bounds those that could still reach it, so no scan runs over
    the placements that ended long before.
    """

    def __init__(self, table: index_pb2.ChromosomeIntervals) -> None:
        self.starts = array.array('I', table.start)
        self.ends = array.array('I', table.end_inclusive)
        self.records = array.array('I', table.record)
        if not len(self.starts) == len(self.ends) == len(self.records):
            raise ValueError('the interval arrays are inconsistent')
        self.max_end_so_far = array.array('I', itertools.accumulate(self.ends, max))

    def check(self, bundles: int) -> None:
        """Hold the table to what the builder writes: a query of one that is not so can miss a placement."""
        if not all(itertools.starmap(operator.le, itertools.pairwise(self.starts))):
            raise ValueError('the starts of the intervals do not ascend')
        if not all(map(operator.le, self.starts, self.ends)):
            raise ValueError('an interval ends before it starts')
        if max(self.records, default=0) >= max(bundles, 1):
            raise ValueError(f'a record number is not below {bundles}')

    def overlapping(self, start: int, end: int) -> list[tuple[int, int, int]]:
        """Record, first and last base of the placements overlapping the 0-based closed interval [start, end]."""
        hi = bisect.bisect_right(self.starts, end)
        lo = bisect.bisect_left(self.max_end_so_far, start, 0, hi)
        return sorted({(self.records[k], self.starts[k], self.ends[k]) for k in range(lo, hi) if self.ends[k] >= start})


class BundleStore:
    """One assembly's gene bundles and the tables over them. Safe to share between threads."""

    def __init__(
        self,
        root: str,
        *,
        cache_size: int | None = None,
        storage_client: storage.Client | None = None,
        files: ranged.RangedFiles | None = None,
        cache: cache_mod.RecordCache | None = None,
    ) -> None:
        """Open a store and check it against its manifest.

        Args:
            root: The store's directory or `gs://` prefix.
            cache_size: Bundles kept decoded, by record number; 4096 when neither this nor `cache` is given.
            storage_client: A `google.cloud.storage.Client`, used on `gs://` only, to read each shard's and
                index file's recorded crc32c. When omitted, the open makes one for all of them and closes it.
            files: The caller's access to the store's files, in place of reading `root` through bagz. The tables
                and the shards' offsets are then read, and checked, by the first lookup that needs them. A
                lookup raises `StoreError` for a file that is not what the manifest and the tables say, and
                what `files` raises for a read that fails, and neither is ever answered as an absent key. A table
                is checked for its structure: offsets that fit its arrays, keys and starts in order, record
                numbers the store has. Damage that keeps the structure, a changed letter in a key that still
                sorts between its neighbours, say, passes, and a key the store holds can then be answered as
                absent. Only the file's crc32c rules that out, which `files` states or the caller has compared.
            cache: A cache shared with other stores and genomes, in place of the store's own; not together with
                `cache_size`.

        Raises:
            StoreError: If the manifest's format version is unknown, or a shard's or index file's
                digest, or the record count, disagrees with the manifest.
            ValueError: If `cache_size` is below 1, or given together with `cache`.
        """
        # Serialized, so no caller holds a message another caller is also given.
        self._cache = cache_mod._own_or_shared(cache, 'cache_size', cache_size, default=4096)
        self._owner = object()  # names this reader in a shared cache, without keeping it alive there
        self.root = root.rstrip('/')
        self.manifest = read_manifest(self.root, files=files)
        self.assembly = self.manifest.assembly

        self._checks_contents = files is not None
        paths = [_files.join(self.root, shard.path) for shard in self.manifest.shards]
        with _files.digests(self.root, storage_client, files) as crc32c_of:
            for shard, path in zip(self.manifest.shards, paths, strict=True):
                _check_digest(path, shard.digest, shard.digest_algorithm, crc32c_of)
            index_files = {f.path: f for f in self.manifest.index_files}
            if missing_files := {KEYS, INTERVALS} - index_files.keys():
                raise StoreError(f'{self.root}: the manifest records no digest for {sorted(missing_files)}')
            for name in (KEYS, INTERVALS):
                entry = index_files[name]
                _check_digest(_files.join(self.root, name), entry.digest, entry.digest_algorithm, crc32c_of)
        # One reader over every shard, in manifest order; record numbers run across them in that order.
        counted = [(path, shard.records) for path, shard in zip(paths, self.manifest.shards, strict=True)]
        self._bundles = _files.open_counted(counted, files, StoreError)
        expected = sum(shard.records for shard in self.manifest.shards)
        if len(self._bundles) != expected:
            raise StoreError(f'{self.root}: shards hold {len(self._bundles)} records, the manifest {expected}')
        self._shard_ends = list(itertools.accumulate(shard.records for shard in self.manifest.shards))

        self._files = files
        self._tables: dict[str, keytable.KeyTable] = {}
        self._tables_read = 0
        self._intervals: dict[str, _Intervals] | None = None
        # Held across a table's read, so that threads asking for it together read it once.
        self._tables_lock = threading.RLock()
        self._key_records = _files.open_file(
            _files.join(self.root, KEYS), files, StoreError, first_read_records=len(KINDS)
        )
        if files is None:
            for kind in KINDS:
                self._table(kind)
            self._interval_tables()

    def _table(self, kind: str) -> keytable.KeyTable:
        """The key table of one kind, reading the file's tables in order up to it if it has not been read."""
        if (held := self._tables.get(kind)) is not None:
            return held
        path = _files.join(self.root, KEYS)
        with self._tables_lock:
            while kind not in self._tables:
                if self._tables_read == len(self._key_records):
                    raise StoreError(f'{self.root}: {KEYS} lacks the {kind} table')
                (raw,) = self._key_records.read_indices([self._tables_read])
                message = _files.parse(index_pb2.KeyTable, raw, path, StoreError)
                if message.kind in self._tables:
                    raise StoreError(f'{self.root}: {KEYS} holds two {message.kind} tables')
                try:
                    table = keytable.KeyTable(message)
                    if self._checks_contents:
                        table.check(len(self))
                except (TypeError, ValueError) as error:  # TypeError: an array of no whole number of uint32
                    raise StoreError(f'{path}: the {message.kind} table is not a key table ({error})') from error
                self._tables[message.kind] = table
                self._tables_read += 1
            return self._tables[kind]

    def _interval_tables(self) -> dict[str, _Intervals]:
        """Every chromosome's interval table, by chromosome; held only once all of them are read and checked."""
        if self._intervals is not None:
            return self._intervals
        path = _files.join(self.root, INTERVALS)
        with self._tables_lock:
            if self._intervals is None:
                tables: dict[str, _Intervals] = {}
                records = _files.open_file(path, self._files, StoreError)
                for raw in records.read_indices(range(len(records))):
                    table = _files.parse(index_pb2.ChromosomeIntervals, raw, path, StoreError)
                    if table.assembly != self.assembly:
                        raise StoreError(
                            f'{self.root}: an interval table on {table.assembly} in a store on {self.assembly}'
                        )
                    if table.chromosome in tables:
                        raise StoreError(f'{self.root}: {INTERVALS} holds two tables of {table.chromosome}')
                    try:
                        intervals = _Intervals(table)
                        if self._checks_contents:
                            intervals.check(len(self))
                    except ValueError as error:
                        raise StoreError(f'{path}: {table.chromosome}: {error}') from error
                    tables[table.chromosome] = intervals
                self._intervals = tables
            return self._intervals

    def __len__(self) -> int:
        return len(self._bundles)

    def release_of(self, record: int) -> str:
        """The annotation release a record number came from, via the shard it falls in."""
        if not 0 <= record < len(self):
            raise IndexError(f'record {record} is outside a store of {len(self)}')
        return self.manifest.shards[bisect.bisect_right(self._shard_ends, record)].release

    def bundles(self, records: Sequence[int]) -> list[bundle_pb2.GeneBundle]:
        """The bundles at these record numbers, each a message of the caller's own to keep or change.

        The ones not cached are read in one batch.
        """
        found = self._cache.records(self._owner, records, self._read_bundles)
        return [bundle_pb2.GeneBundle.FromString(found[r]) for r in records]

    def _read_bundles(self, records: Sequence[int]) -> list[bytes]:
        read = [bytes(raw) for raw in self._bundles.read_indices(records)]
        if self._checks_contents:
            for record, raw in zip(records, read, strict=True):
                bundle = _files.parse(bundle_pb2.GeneBundle, raw, f'{self.root}: record {record}', StoreError)
                for sequence in bundle.sequences:
                    if (found := refget.digest(sequence.residues)) != sequence.digest:
                        raise StoreError(f'{self.root}: record {record} states {sequence.digest} for {found}')
        return read

    def _found(self, kind: str, records: Sequence[int], asked: Callable[[bytes], bool]) -> list[bundle_pb2.GeneBundle]:
        """The bundles that the table of a kind gives for the keys `asked` accepts."""
        bundles = self.bundles(records)
        if self._checks_contents:
            for record, bundle in zip(records, bundles, strict=True):
                if not any(asked(key) for key in _index_keys(kind, bundle)):
                    raise StoreError(f'{self.root}: record {record} holds no {kind} key it is indexed under')
        return bundles

    def _versioned_or_all(self, kind: str, accession: str) -> tuple[tuple[int, ...], Callable[[bytes], bool]]:
        """Records under an exact `NM_000059.4`, or every version of a bare `NM_000059`, and which keys those are."""
        accession = accession.strip()
        if not accession.isascii():
            return (), lambda _: False  # every key is ASCII
        if '.' in accession:
            key = accession.encode('ascii')
            return self._table(kind).lookup(key), key.__eq__
        prefix = f'{accession}.'.encode('ascii')
        return self._table(kind).prefixed(prefix), lambda key: key.startswith(prefix)

    def by_symbol(self, symbol: str) -> list[bundle_pb2.GeneBundle]:
        """Bundles whose approved, previous or alias symbol matches, symbol normalised.

        More than one is a real answer, not an error: a spelling can be one gene's symbol and another's alias.
        """
        key = symbol_key(symbol).encode('ascii')
        return self._found(SYMBOL, self._table(SYMBOL).lookup(key), key.__eq__) if key else []

    def by_accession(self, accession: str) -> list[bundle_pb2.GeneBundle]:
        """Bundles holding a transcript with this accession, versioned or not."""
        return self._found(ACCESSION, *self._versioned_or_all(ACCESSION, accession))

    def by_protein(self, accession: str) -> list[bundle_pb2.GeneBundle]:
        """Bundles holding a protein with this accession, versioned or not."""
        return self._found(PROTEIN, *self._versioned_or_all(PROTEIN, accession))

    def holds_transcript(self, accession: str) -> bool:
        """Whether a transcript with this accession, versioned or not, is in the store; no bundle is read."""
        records, _ = self._versioned_or_all(ACCESSION, accession)
        return bool(records)

    def holds_protein(self, accession: str) -> bool:
        """Whether a protein with this accession, versioned or not, is in the store; no bundle is read."""
        records, _ = self._versioned_or_all(PROTEIN, accession)
        return bool(records)

    def by_digest(self, digest: str) -> list[bundle_pb2.GeneBundle]:
        """Bundles holding a sequence with this refget `SQ.` digest."""
        key = refget.raw(digest)
        return self._found(DIGEST, self._table(DIGEST).lookup(key), key.__eq__)

    def overlapping(self, chromosome: str, start: int, end: int | None = None) -> list[bundle_pb2.GeneBundle]:
        """Bundles with a transcript placed over a 0-based position, or the closed interval [start, end].

        A chromosome with no placements answers empty; the store is on one assembly, so there is no
        other assembly for a caller to have meant.
        """
        if end is None:
            end = start
        if end < start:
            raise ValueError(f'interval end {end} precedes start {start}')
        table = self._interval_tables().get(chromosome)
        if table is None:
            return []
        placed = table.overlapping(start, end)
        found = dict.fromkeys(record for record, _, _ in placed)
        bundles = self.bundles(list(found))
        if self._checks_contents:
            held = {
                (record, *_placed_span(alignment))
                for record, bundle in zip(found, bundles, strict=True)
                for transcript in bundle.transcripts
                for alignment in transcript.alignments
                if alignment.chromosome == chromosome and alignment.exons
            }
            for record, first, last in placed:
                if (record, first, last) not in held:
                    raise StoreError(
                        f'{self.root}: record {record} holds no transcript on {chromosome} from {first} to {last}, '
                        'where it is indexed'
                    )
        return bundles
