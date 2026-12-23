"""Opening a store's or genome's files: a path or `gs://` through bagz, or through a caller's `RangedFiles`.

Whichever way a file is reached, the readers see its records by index. bagz is imported where a path is
opened or written and not before, so a reader over `RangedFiles` runs where bagz has no wheel.

Metadata files (a store's manifest, a genome's catalogue) are single-record bagz files so they are read
through the same GCS client as the bundles themselves. Only a data file's digest (a shard, a genome's
blocks) needs object metadata, and only on `gs://`; that is the one place a Google Cloud Storage
client is used.
"""

from __future__ import annotations

import base64
import contextlib
import functools
import hashlib
import pathlib
import posixpath
import types
from collections.abc import Callable, Iterator, Sequence
from typing import TYPE_CHECKING, Protocol, TypeVar

import google_crc32c
from google.protobuf import message as protobuf_message

from weaver_data_provider import ranged

if TYPE_CHECKING:  # the client doubles the package's import time, and only gs:// paths use it
    from google.cloud import storage

_OFFSET_BYTES = 8  # of one record's end offset in a bagz file
_Message = TypeVar('_Message', bound=protobuf_message.Message)


class Records(Protocol):
    """Records by index, of one file or of several as one sequence: what a `bagz.Reader` is."""

    def __len__(self) -> int: ...

    def read_indices(self, indices: Sequence[int], /) -> Sequence[bytes]: ...


def join(root: str, *parts: str) -> str:
    """`root` joined with relative `parts`, `..` resolved, on a local path or a `gs://` URL alike.

    A manifest names its shards relative to itself, and a layout may keep shards beside the directory
    the manifest is in; nothing resolves `..` inside a URL, so it is resolved here.

    Raises:
        ValueError: If a part is absolute, or the result climbs above the bucket.
    """
    for part in parts:
        if part.startswith('/') or '://' in part:
            raise ValueError(f'{part!r} is absolute; a store names its files relative to itself')
    scheme, sep, rest = root.partition('://') if '://' in root else ('', '', root)
    joined = posixpath.normpath(posixpath.join(rest, *parts))
    # Under a URL the first component is the bucket; if normalising changed it, a `..` climbed out.
    if sep and joined.split('/')[0] != rest.split('/')[0]:
        raise ValueError(f'{root} joined with {parts} climbs out of the bucket')
    return f'{scheme}{sep}{joined}'


def is_remote(path: str) -> bool:
    return path.startswith('gs://')


def check_readable(path: str) -> None:
    """A `gs://` path needs the `gcs` extra; said before any read, so the message names the extra, not a backend.

    Raises:
        ImportError: If `path` is remote and the extra is not installed.
    """
    if not is_remote(path):
        return
    try:
        from google.cloud import storage  # noqa: F401 — installed by bagz[gcs], with bagz's GCS backend
    except ImportError as error:
        raise ImportError(f"{path}: reading gs:// needs the gcs extra: pip install 'hgvs-weaver-data[gcs]'") from error


def _bagz() -> types.ModuleType:
    import bagz  # imported on first use, for the reason the module gives

    return bagz


def _ranged_bagz() -> types.ModuleType:
    try:
        from weaver_data_provider import _ranged_bagz  # imported on first use: zstandard comes with an extra
    except ImportError as error:
        raise ImportError("RangedFiles needs the ranged extra: pip install 'hgvs-weaver-data[ranged]'") from error
    return _ranged_bagz


def open_file(
    path: str,
    files: ranged.RangedFiles | None = None,
    error: type[ValueError] = ValueError,
    *,
    first_read_records: int | None = None,
) -> Records:
    """One file's records.

    Args:
        path: The file.
        files: The caller's access to it; None opens the path through bagz.
        error: Raised by a read through `files` that shows the file cut short or not a bagz file.
        first_read_records: Size the first read through `files` for the end offsets of this many records,
            where a file larger than its first read is known to hold about as many.
    """
    if files is None:
        check_readable(path)
        return _bagz().Reader(path)
    if first_read_records is None:
        return _ranged_bagz().RangedFile(files, path, error=error)
    return _ranged_bagz().RangedFile(files, path, error=error, first_read=first_read_records * _OFFSET_BYTES)


def open_counted(
    counted: Sequence[tuple[str, int]], files: ranged.RangedFiles | None, error: type[ValueError]
) -> Records:
    """The records of several files as one sequence, each file given with the number recorded for it.

    Through bagz the caller compares the number held with the numbers recorded. Through `files` nothing is
    read here, and the first read of a file that holds another number raises `error`.
    """
    if files is None:
        bagz = _bagz()
        # Record limits in memory: a record is then one request, not a limits read and a data read.
        options = bagz.Reader.Options(limits_storage=bagz.LimitsStorage.IN_MEMORY)
        return bagz.Reader(','.join(path for path, _ in counted), options)
    reader = _ranged_bagz()
    return reader.RangedShards(
        [reader.RangedFile(files, path, error=error, records=records) for path, records in counted], error=error
    )


def read_record(path: str, files: ranged.RangedFiles | None = None, error: type[ValueError] = ValueError) -> bytes:
    """The only record of a single-record bagz file.

    Raises:
        ValueError: `error`, if the file holds other than exactly one record.
    """
    records = open_file(path, files, error)
    if len(records) != 1:
        raise error(f'{path}: expected exactly one record, found {len(records)}')
    return bytes(records.read_indices([0])[0])


def parse(kind: type[_Message], raw: bytes, path: str, error: type[ValueError]) -> _Message:
    """The message that a record of `path` is.

    Raises:
        ValueError: `error`, if it is no such message.
    """
    try:
        return kind.FromString(raw)
    except protobuf_message.DecodeError as undecodable:
        raise error(f'{path}: a record is not a {kind.DESCRIPTOR.name} ({undecodable})') from undecodable


def write_record(path: pathlib.Path, data: bytes) -> None:
    bagz = _bagz()
    with bagz.Writer(str(path), bagz.Writer.Options(compression=bagz.CompressionZstd())) as writer:
        writer.write(data)


def md5_of_local(path: pathlib.Path) -> str:
    h = hashlib.md5()  # noqa: S324 — identifies a build input, not a security digest
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def crc32c_of_local(path: pathlib.Path) -> str:
    """A file's crc32c as 8 hex characters: the checksum GCS records on every object."""
    h = google_crc32c.Checksum()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.digest().hex()


def _crc32c_of_object(path: str, client: storage.Client) -> str:
    bucket, _, name = path.removeprefix('gs://').partition('/')
    blob = client.bucket(bucket).get_blob(name)
    if blob is None:
        raise FileNotFoundError(path)
    if blob.crc32c is None:
        raise ValueError(f'{path}: the object records no crc32c')
    return base64.b64decode(blob.crc32c).hex()


def _crc32c_of_file(path: str) -> str:
    return crc32c_of_local(pathlib.Path(path))


@contextlib.contextmanager
def crc32c_reader(root: str, storage_client: storage.Client | None) -> Iterator[Callable[[str], str]]:
    """A function giving the crc32c of a file of the store or genome at `root`, for the length of one open.

    Every file of an open is local when `root` is, and an object when `root` is under `gs://`. A local file's
    crc32c is computed. An object's is read from its metadata: crc32c rather than md5, because GCS records no
    md5 for a composite object, which is what `gcloud storage cp` makes of a large upload. The function
    raises `FileNotFoundError` for an object that does not exist and `ValueError` for one that records no
    crc32c.

    Metadata is read through `storage_client` when one is handed in, and that client is left open. Without
    one, the open gets a client for all of its files, closed when the block ends: each client looks up
    credentials and opens a connection of its own, so a client per file repeats both for every file.

    Raises:
        ImportError: If `root` is remote, no client is handed in, and the `gcs` extra is not installed.
    """
    if not is_remote(root):
        yield _crc32c_of_file
    elif storage_client is not None:
        yield functools.partial(_crc32c_of_object, client=storage_client)
    else:
        check_readable(root)
        from google.cloud import storage  # imported on first use, for the reason the TYPE_CHECKING import gives

        with contextlib.closing(storage.Client()) as client:
            yield functools.partial(_crc32c_of_object, client=client)


def digests(
    root: str, storage_client: storage.Client | None, files: ranged.RangedFiles | None
) -> contextlib.AbstractContextManager[Callable[[str], str | None]]:
    """`crc32c_reader`, or the caller's own function, which answers None for a file whose digest it does not know."""
    return crc32c_reader(root, storage_client) if files is None else contextlib.nullcontext(files.crc32c)
