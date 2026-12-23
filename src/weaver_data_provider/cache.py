"""The records a reader keeps decoded, least recently used evicted first."""

from __future__ import annotations

import collections
import threading
from collections.abc import Callable, Iterable, Sequence


class RecordCache:
    """Bundles and blocks of bases kept decoded, up to a number of records, of bytes, or both.

    Every store and genome makes one of its own. A caller that has a budget for all of them together makes one
    and hands it to each. Safe to share between threads.
    """

    def __init__(self, *, max_records: int | None = None, max_bytes: int | None = None) -> None:
        if max_records is None and max_bytes is None:
            raise ValueError('a cache is bounded by max_records, max_bytes or both')
        self._max_records = max_records
        self._max_bytes = max_bytes
        self._bytes = 0
        self._records: collections.OrderedDict[tuple[object, int], bytes] = collections.OrderedDict()
        # Held only around bookkeeping, never across a read.
        self._lock = threading.Lock()

    def records(
        self, owner: object, numbers: Iterable[int], read: Callable[[Sequence[int]], Sequence[bytes]]
    ) -> dict[int, bytes]:
        """The records of these numbers, those not kept read in one batch.

        Args:
            owner: Whose numbers they are: two readers sharing the cache never share an owner.
            numbers: The record numbers.
            read: Reads the records of the numbers it is given, in their order.
        """
        wanted = list(dict.fromkeys(numbers))
        with self._lock:
            found = {number: kept for number in wanted if (kept := self._records.get((owner, number))) is not None}
        missing = [number for number in wanted if number not in found]
        if missing:
            found.update(zip(missing, read(missing), strict=True))
        with self._lock:
            for number in wanted:
                self._bytes += len(found[number]) - len(self._records.pop((owner, number), b''))
                self._records[owner, number] = found[number]
            while self._over():
                _, dropped = self._records.popitem(last=False)
                self._bytes -= len(dropped)
        return found

    def _over(self) -> bool:
        over_records = self._max_records is not None and len(self._records) > self._max_records
        return over_records or (self._max_bytes is not None and self._bytes > self._max_bytes)


def _own_or_shared(shared: RecordCache | None, name: str, size: int | None, *, default: int) -> RecordCache:
    """The cache a reader was given, or one of its own of `size` records, the caller's argument `name`.

    Raises:
        ValueError: If both are given, or `size` is below 1.
    """
    if shared is not None:
        if size is not None:
            raise ValueError(f"{name} bounds a cache of the reader's own; give it or a cache, not both")
        return shared
    if size is not None and size < 1:
        raise ValueError(f'{name} must be at least 1')
    return RecordCache(max_records=default if size is None else size)
