"""Read a derived genome: any slice of any sequence, and the refget identity of each.

A genome is a directory or `gs://` prefix holding a blocks file — every sequence cut into fixed-size
blocks of bases, one zstd-compressed bagz record each — and a catalogue naming every sequence with its
length and refget digest, written by `weaver_data_provider.build`. A slice is the blocks it touches,
read in one batch; `fetch_many` gathers several slices of one sequence, a transcript's exons say, in
one batch too. Decoded blocks are kept in a bounded cache, since the reads one variant needs cluster
on a few blocks.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from typing import TYPE_CHECKING

import weaver_data_provider
from weaver_data_provider import _files, ranged
from weaver_data_provider import cache as cache_mod
from weaver_data_provider.v1 import genome_pb2

if TYPE_CHECKING:  # the client doubles the package's import time, and only gs:// paths use it
    from google.cloud import storage

BLOCKS = 'genome.bagz'
CATALOGUE = 'sequences.bagz'


class GenomeError(ValueError):
    """A genome this version cannot read, or one that disagrees with its own catalogue."""


def read_catalogue(root: str, *, files: ranged.RangedFiles | None = None) -> genome_pb2.SequenceCatalogue:
    """A genome's catalogue, refused if its format version is not one this package reads."""
    path = _files.join(root, CATALOGUE)
    raw = _files.read_record(path, files, GenomeError)
    catalogue = _files.parse(genome_pb2.SequenceCatalogue, raw, path, GenomeError)
    if not weaver_data_provider.MIN_FORMAT_VERSION <= catalogue.format_version <= weaver_data_provider.FORMAT_VERSION:
        raise GenomeError(
            f'{root}: format version {catalogue.format_version}; this package reads versions '
            f'{weaver_data_provider.MIN_FORMAT_VERSION} to {weaver_data_provider.FORMAT_VERSION}'
        )
    return catalogue


class Genome:
    """One assembly's sequences, sliceable by name, with their lengths and refget digests.

    Safe to share between threads.
    """

    def __init__(
        self,
        root: str,
        *,
        cache_blocks: int | None = None,
        storage_client: storage.Client | None = None,
        files: ranged.RangedFiles | None = None,
        cache: cache_mod.RecordCache | None = None,
    ) -> None:
        """Open a genome and check its blocks file against its catalogue.

        Args:
            root: The genome's directory or `gs://` prefix.
            cache_blocks: Decoded blocks kept, least recently used evicted first; 256 when neither this nor
                `cache` is given.
            storage_client: A `google.cloud.storage.Client`, used on `gs://` only, to read the blocks
                file's recorded digest. When omitted, the open makes one and closes it.
            files: The caller's access to the genome's files, in place of reading `root` through bagz. The open
                then reads the catalogue alone, and the first slice reads the blocks' offsets and checks their
                count. A slice raises `GenomeError` for a file that is not what the catalogue says, and what
                `files` raises for a read that fails. A block is held to its number of bases, so other bases
                in their place show only in the file's crc32c, which `files` states or the caller has compared.
            cache: A cache shared with other stores and genomes, in place of the genome's own; not together
                with `cache_blocks`.

        Raises:
            GenomeError: If the catalogue's format version is unknown, or the blocks file's digest or
                block count disagrees with the catalogue.
            ValueError: If `cache_blocks` is below 1, or given together with `cache`.
        """
        self._cache = cache_mod._own_or_shared(cache, 'cache_blocks', cache_blocks, default=256)
        self._owner = object()  # names this reader in a shared cache, without keeping it alive there
        self.root = root.rstrip('/')
        self.catalogue = catalogue = read_catalogue(self.root, files=files)
        self.assembly = catalogue.assembly
        self.block_size = catalogue.block_size
        if self.block_size < 1:
            raise GenomeError(f'{self.root}: the catalogue states blocks of {self.block_size} bases')
        path = _files.join(self.root, BLOCKS)
        if catalogue.digest_algorithm != 'crc32c':
            raise GenomeError(f'{path}: cannot check a {catalogue.digest_algorithm} digest')
        with _files.digests(self.root, storage_client, files) as crc32c_of:
            found = crc32c_of(path)
        if found not in (None, catalogue.digest):
            raise GenomeError(f'{path}: crc32c {found}, the catalogue records {catalogue.digest}')

        self._entries = {entry.name: entry for entry in catalogue.sequences}
        self._by_digest = {entry.digest: entry.name for entry in catalogue.sequences}
        self._first_block: dict[str, int] = {}
        total = 0
        for entry in catalogue.sequences:
            self._first_block[entry.name] = total
            total += -(-entry.length // self.block_size)
        self._blocks = _files.open_counted([(path, total)], files, GenomeError)
        if len(self._blocks) != total:
            raise GenomeError(f'{path}: holds {len(self._blocks)} blocks, the catalogue implies {total}')

    @property
    def names(self) -> list[str]:
        return list(self._entries)

    def __contains__(self, name: str) -> bool:
        return name in self._entries

    def length(self, name: str) -> int:
        return self._entries[name].length

    def digest(self, name: str) -> str:
        """The `SQ.` refget identifier of a sequence."""
        return self._entries[name].digest

    def name_for_digest(self, digest: str) -> str | None:
        return self._by_digest.get(digest)

    def _read(self, name: str, blocks: Iterable[int]) -> dict[int, bytes]:
        """These blocks of a sequence, counted from its first, upper-cased; the ones not cached are one batch."""
        first, length = self._first_block[name], self._entries[name].length

        def read(records: Sequence[int]) -> list[bytes]:
            out = []
            for record, raw in zip(records, self._blocks.read_indices(records), strict=True):
                due = min(self.block_size, length - (record - first) * self.block_size)
                if len(raw) != due:
                    raise GenomeError(
                        f'{self.root}: block {record} holds {len(raw)} bases, not the {due} of {name} recorded'
                    )
                if not raw.isascii():
                    raise GenomeError(f'{self.root}: block {record} holds bytes that are not bases')
                out.append(bytes(raw).upper())
            return out

        return self._cache.records(self._owner, (first + block for block in blocks), read)

    def fetch_many(self, name: str, ranges: Sequence[tuple[int, int | None]]) -> list[str]:
        """Residues of `name` over each range, with every block the ranges touch read in one batch.

        Each range is 0-based and half-open; an end of None, or a negative one, runs to the end of the
        sequence. Residues are upper-cased and clipped to the sequence at both ends, so a negative start
        reads from its first base.

        Raises:
            KeyError: If the catalogue has no such sequence.
        """
        length = self._entries[name].length
        first, size = self._first_block[name], self.block_size
        clipped = [(max(start, 0), length if end is None or end < 0 else min(end, length)) for start, end in ranges]
        blocks = self._read(
            name,
            (b for start, stop in clipped if start < stop for b in range(start // size, (stop - 1) // size + 1)),
        )
        out = []
        for start, stop in clipped:
            if start >= stop:
                out.append('')
                continue
            lo, hi = start // size, (stop - 1) // size
            joined = b''.join(blocks[first + b] for b in range(lo, hi + 1))
            out.append(joined[start - lo * size : stop - lo * size].decode('ascii'))
        return out

    def fetch(self, name: str, start: int, end: int | None = None) -> str:
        """Residues of `name` over the 0-based half-open range, upper-cased; clipped to the sequence.

        Raises:
            KeyError: If the catalogue has no such sequence.
        """
        return self.fetch_many(name, [(start, end)])[0]
