"""bagz files read in ranges through a caller's `RangedFiles`, without bagz.

A bagz file is its records one after another, each a zstd frame of its own, then the end offset of each record
as 8 little-endian bytes. The last offset is where the offsets begin.
"""

from __future__ import annotations

import bisect
import itertools
import struct
from collections.abc import Iterable, Iterator, Sequence

import zstandard

from weaver_data_provider import ranged

_OFFSET = 8
# The first read of a file whose record count nothing states. It holds a manifest or a catalogue whole.
_FIRST_READ = 64 * 1024
# protobuf's bound on a message, and so on a record: a frame claiming more is not one, and is not allocated for.
_LARGEST_RECORD = 2**31 - 1


class RangedFile:
    """The records of one file: its end offsets are read on first use, once, then each run of records in one read."""

    def __init__(
        self,
        files: ranged.RangedFiles,
        path: str,
        *,
        error: type[ValueError],
        records: int | None = None,
        first_read: int = _FIRST_READ,
    ) -> None:
        """Name the file; nothing is read.

        Args:
            files: The access to it.
            path: Its path.
            error: What is raised when the file is not a bagz file, or not the one described.
            records: The number of records another file states for it, where one does.
            first_read: The bytes the first read asks for when `records` is not given.
        """
        self._files = files
        self._path = path
        self._error = error
        self._records = records
        self._first_read = first_read if records is None else records * _OFFSET
        self._limits: tuple[int, ...] | None = None
        self._end = (0, b'')

    def __len__(self) -> int:
        return self._records if self._records is not None else len(self._record_limits()) - 1

    def _span(self, start: int, end: int) -> bytes:
        """The bytes from `start` to `end`, out of the file's first read where it holds them."""
        held_from, held = self._end
        if start >= held_from and end <= held_from + len(held):
            return held[start - held_from : end - held_from]
        content = self._files.span(self._path, start, end)
        if len(content) != end - start:
            raise self._error(f'{self._path}: a read of {end - start} bytes at {start} gave {len(content)}')
        return content

    def _record_limits(self) -> tuple[int, ...]:
        """Where each record begins, and where the last ends."""
        if self._limits is not None:
            return self._limits
        asked = max(self._first_read, _OFFSET)  # a file recorded as empty too, so that one holding records is refused
        end, size = self._files.tail(self._path, asked)
        if len(end) != min(asked, size):
            raise self._error(f'{self._path}: a read of the last {asked} bytes of {size} gave {len(end)}')
        if size:
            begin = struct.unpack('<Q', end[-_OFFSET:])[0] if size >= _OFFSET else size
            if begin > size - _OFFSET or (size - begin) % _OFFSET:
                raise self._error(f'{self._path}: not a bagz file: {size} bytes, with record offsets from {begin}')
            count = (size - begin) // _OFFSET
        else:
            begin = count = 0  # bagz writes a file of no records as no bytes
        if self._records is not None and count != self._records:
            raise self._error(f'{self._path}: holds {count} records, not the {self._records} recorded')
        self._end = (size - len(end), end)
        limits = (0, *struct.unpack(f'<{count}Q', self._span(begin, size) if count else b''))
        if any(stop < start for start, stop in itertools.pairwise(limits)):
            raise self._error(f'{self._path}: not a bagz file: a record ends before it begins')
        if self._records is not None:
            self._end = (0, b'')  # it was the offsets alone, and they are unpacked
        self._limits = limits
        return limits

    def _record(self, stored: bytes, index: int) -> bytes:
        """One record decompressed: a single whole zstd frame of the size it states, or nothing for an empty one."""
        if not stored:
            return b''
        try:
            stated = zstandard.frame_content_size(stored)
            if not 0 <= stated <= _LARGEST_RECORD:
                raise self._error(f'{self._path}: record {index} states no size a record can have ({stated})')
            record = zstandard.ZstdDecompressor().decompress(stored, allow_extra_data=False)
        except (zstandard.ZstdError, MemoryError) as error:
            raise self._error(f'{self._path}: record {index} is not one whole zstd frame ({error})') from error
        if len(record) != stated:
            raise self._error(f'{self._path}: record {index} holds {len(record)} bytes and states {stated}')
        return record

    def read_indices(self, indices: Sequence[int]) -> list[bytes]:
        """The records at these indices, in their order; neighbouring records are one read."""
        limits = self._record_limits()
        read: dict[int, bytes] = {}
        for first, last in _runs(indices):
            if last >= len(limits) - 1:
                raise self._error(f'{self._path}: record {last} asked of {len(limits) - 1}')
            begin, end = limits[first], limits[last + 1]
            content = self._span(begin, end) if begin < end else b''
            for index in range(first, last + 1):
                read[index] = self._record(content[limits[index] - begin : limits[index + 1] - begin], index)
        return [read[index] for index in indices]


class RangedShards:
    """Several files' records as one sequence, numbered across the files in their order, as bagz reads a file list."""

    def __init__(self, shards: Sequence[RangedFile], *, error: type[ValueError]) -> None:
        self._shards = shards
        self._error = error
        self._ends = list(itertools.accumulate(len(shard) for shard in shards))

    def __len__(self) -> int:
        return self._ends[-1] if self._ends else 0

    def read_indices(self, indices: Sequence[int]) -> list[bytes]:
        by_shard: dict[int, list[int]] = {}
        for index in indices:
            if not 0 <= index < len(self):
                raise self._error(f'record {index} asked of shards holding {len(self)}')
            by_shard.setdefault(bisect.bisect_right(self._ends, index), []).append(index)
        read: dict[int, bytes] = {}
        for shard, wanted in by_shard.items():
            first = self._ends[shard - 1] if shard else 0
            records = self._shards[shard].read_indices([index - first for index in wanted])
            read.update(zip(wanted, records, strict=True))
        return [read[index] for index in indices]


def _runs(indices: Iterable[int]) -> Iterator[tuple[int, int]]:
    """The first and last of each run of neighbouring indices."""
    for _, run in itertools.groupby(enumerate(sorted(set(indices))), key=lambda item: item[1] - item[0]):
        neighbours = [index for _, index in run]
        yield neighbours[0], neighbours[-1]
