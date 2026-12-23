"""A caller's own access to the files of a store or a genome.

A store or a genome under a path or a `gs://` prefix is opened through bagz. A caller whose files are reached
another way, over HTTP or through a service of its own, hands `BundleStore` and `Genome` a `RangedFiles`
instead: the end of a file, and an exact span of one, are all a look-up needs. Reading through it takes the
`ranged` extra and never imports bagz.
"""

from __future__ import annotations

from typing import Protocol


class RangedFiles(Protocol):
    """Reads of files by path, each path the root a store or a genome was opened at joined with a file's name.

    A read gives exactly the bytes asked for or raises. What it raises reaches the caller of a store, a genome or
    a provider as it is, so it must not be a `weaver.DataProviderError`: that is how the provider says that an
    accession is not in the reference data.

    weaver does not pass it on. A call of `weaver.VariantMapper` can raise a `weaver.DataProviderError` for a
    read that failed, or answer without the transcript it was for. Inside `provider.raising_failures` the call
    raises what the read raised.

    A file keeps its bytes for as long as a store or a genome is open over it. An implementation that can see a
    file replaced between two reads raises. A store or a genome shared between threads reads from all of them.
    """

    def tail(self, path: str, length: int) -> tuple[bytes, int]:
        """The last `length` bytes of the file, or all of a shorter one, and the file's size."""
        ...

    def span(self, path: str, start: int, end: int) -> bytes:
        """The bytes from the offset `start` up to, not including, `end`; `start` is always below `end`."""
        ...

    def crc32c(self, path: str) -> str | None:
        """The crc32c of the whole file as 8 hex characters, as its storage records it.

        An open compares it with the digest the manifest or the catalogue records. None says that the access
        knows no digest: the open then compares nothing, and holding the file to `BundleStore.manifest` or
        `Genome.catalogue` is the caller's.
        """
        ...
