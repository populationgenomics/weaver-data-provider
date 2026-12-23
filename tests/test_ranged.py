"""A store and a genome over a caller's own file access: the same answers, few reads, and no failed read as an absence.

The reference set is `weaver_data_provider.testing`'s, written by the builder through bagz, so the file reader
under test reads files it had no part in writing. FWD's transcript is NM_000001.1 on the plus strand of
NC_000099.1 from 100 to 211, 0-based, with the protein NP_000001.1; REV's is NM_000002.1.
"""

from __future__ import annotations

import concurrent.futures
import contextlib
import pathlib
import struct
import subprocess
import sys
import threading
from collections.abc import Callable, Sequence

import bagz
import pytest
import weaver
import zstandard

from weaver_data_provider import _files, _ranged_bagz, cache, refget, testing
from weaver_data_provider import genome as genome_mod
from weaver_data_provider import provider as provider_mod
from weaver_data_provider import store as store_mod
from weaver_data_provider.build import genome as genome_build
from weaver_data_provider.v1 import bundle_pb2, index_pb2

_FWD_DIGEST = refget.digest(testing.bundles()[1].encode())


class _LocalFiles:
    """`RangedFiles` over local disk, counting its reads; a test can change what one of them gives."""

    def __init__(self, change: Callable[[int, bytes], bytes] = lambda _, content: content) -> None:
        self.reads: list[tuple[str, int]] = []
        self.crc32cs: dict[str, str] = {}
        self._change = change

    def _given(self, path: str, content: bytes) -> bytes:
        self.reads.append((pathlib.Path(path).name, len(content)))
        return self._change(len(self.reads) - 1, content)

    def tail(self, path: str, length: int) -> tuple[bytes, int]:
        content = pathlib.Path(path).read_bytes()
        return self._given(path, content[-length:]), len(content)

    def span(self, path: str, start: int, end: int) -> bytes:
        return self._given(path, pathlib.Path(path).read_bytes()[start:end])

    def crc32c(self, path: str) -> str | None:
        return self.crc32cs.get(pathlib.Path(path).name)


@pytest.fixture
def built(tmp_path: pathlib.Path) -> testing.Reference:
    return testing.build(tmp_path)


@pytest.fixture
def small_blocks(tmp_path: pathlib.Path, built: testing.Reference) -> pathlib.Path:
    """The reference set's genome in blocks of 64 bases, so that a slice spans several."""
    out = tmp_path / 'small'
    genome_build.build_genome(tmp_path / 'genome.fa.gz', out, assembly=testing.ASSEMBLY, block_size=64)
    return out


def _provider(
    built: testing.Reference, files: _LocalFiles, genome: pathlib.Path | None = None
) -> provider_mod.BundleProvider:
    return provider_mod.BundleProvider(
        store_mod.BundleStore(built.store.root, files=files),
        genome_mod.Genome(str(genome or built.genome.root), files=files),
    )


_Ask = Callable[[provider_mod.BundleProvider], object]
_QUESTIONS: list[tuple[str, _Ask]] = [
    ('transcript', lambda p: p.get_transcript('NM_000001.1', None)),
    ('transcript sequence', lambda p: p.get_seq('NM_000002.1', 0, None, 'transcript')),
    ('protein sequence', lambda p: p.get_seq('NP_000001.1', 1, 3, 'protein')),
    ('genomic sequence', lambda p: p.get_seq(testing.CHROM, 60, 200, 'genomic')),
    ('transcripts of a symbol', lambda p: p.get_symbol_accessions('OLDFWD', 'gene', 'c')),
    ('protein of a transcript', lambda p: p.get_symbol_accessions('NM_000001.1', 'c', 'p')),
    ('transcripts of a protein', lambda p: p.get_symbol_accessions('NP_000002.1', 'p', 'c')),
    ('kind of a symbol', lambda p: p.get_identifier_type('FWD')),
    ('transcripts of a region', lambda p: p.get_transcripts_for_region(testing.CHROM, 211, 300)),
    ('digest of a transcript', lambda p: p.get_refget_accession('NM_000001.1')),
    ('digest of a protein', lambda p: p.get_refget_accession('NP_000001.1')),
    ('accession of a digest', lambda p: p.get_accession_for_refget(_FWD_DIGEST)),
]
_asked = pytest.mark.parametrize('ask', [ask for _, ask in _QUESTIONS], ids=[name for name, _ in _QUESTIONS])


# ---- the same answers ------------------------------------------------------------------------------


@_asked
def test_an_answer_is_the_one_read_through_bagz(
    built: testing.Reference, small_blocks: pathlib.Path, ask: _Ask
) -> None:
    answer = ask(_provider(built, _LocalFiles(), small_blocks))
    assert answer
    assert answer == ask(built.provider())


def test_absent_keys_are_absent(built: testing.Reference) -> None:
    provider = _provider(built, _LocalFiles())
    with pytest.raises(weaver.DataProviderError, match='not in the reference data'):
        provider.get_transcript('NM_000009.1', None)
    assert provider.get_symbol_accessions('NOSUCHGENE', 'gene', 'c') == []
    assert provider.get_transcripts_for_region(testing.CHROM, 212, 300) == []
    assert provider.get_accession_for_refget(refget.digest(b'ABSENT')) is None
    assert provider.get_accession_for_refget('SQ.malformed') is None


def test_records_are_those_bagz_reads(tmp_path: pathlib.Path) -> None:
    # More end offsets than the first read holds, and empty records, which are stored as no bytes.
    records = [b'%d' % i * (i % 7) for i in range(9000)]
    path = str(tmp_path / 'many.bagz')
    with bagz.Writer(path, bagz.Writer.Options(compression=bagz.CompressionZstd())) as writer:
        for record in records:
            writer.write(record)
    ranged = _ranged_bagz.RangedFile(_LocalFiles(), path, error=ValueError)
    assert len(ranged) == 9000
    assert ranged.read_indices(range(9000)) == [bytes(raw) for raw in bagz.Reader(path)]
    assert ranged.read_indices([8999, 3, 4, 3]) == [records[8999], records[3], records[4], records[3]]


def test_a_file_of_no_records_is_read_as_one(tmp_path: pathlib.Path) -> None:
    with bagz.Writer(str(tmp_path / 'none.bagz')):
        pass
    assert len(_ranged_bagz.RangedFile(_LocalFiles(), str(tmp_path / 'none.bagz'), error=ValueError)) == 0


def test_a_reader_runs_where_bagz_cannot_be_imported(built: testing.Reference) -> None:
    script = f"""
import pathlib, sys
sys.modules['bagz'] = None
from weaver_data_provider import genome, provider, store
class Files:
    def tail(self, path, length):
        content = pathlib.Path(path).read_bytes()
        return content[-length:], len(content)
    def span(self, path, start, end):
        return pathlib.Path(path).read_bytes()[start:end]
    def crc32c(self, path):
        return None
opened = provider.BundleProvider(
    store.BundleStore({built.store.root!r}, files=Files()), genome.Genome({built.genome.root!r}, files=Files()))
print(opened.get_seq('NM_000001.1', 0, None, 'transcript'), opened.get_seq({testing.CHROM!r}, 0, 4, 'genomic'))
"""
    ran = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True, check=True)  # noqa: S603
    assert ran.stdout.split() == [built.fwd, 'ACGT']


def test_reading_without_the_ranged_extra_names_the_extra(
    built: testing.Reference, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setitem(sys.modules, 'weaver_data_provider._ranged_bagz', None)
    monkeypatch.delattr('weaver_data_provider._ranged_bagz')
    with pytest.raises(ImportError, match=r'hgvs-weaver-data\[ranged\]'):
        store_mod.BundleStore(built.store.root, files=_LocalFiles())


# ---- what is read, and when ------------------------------------------------------------------------


def test_an_open_reads_the_manifest_and_the_catalogue_alone(built: testing.Reference) -> None:
    files = _LocalFiles()
    _provider(built, files)
    assert [name for name, _ in files.reads] == ['manifest.bagz', 'sequences.bagz']


def test_a_lookup_reads_no_table_past_the_one_it_searches(built: testing.Reference) -> None:
    files = _LocalFiles()
    store = store_mod.BundleStore(built.store.root, files=files)
    store.by_accession('NM_000001')
    # The offsets of the four tables, the symbol and the accession table, then the shard's offsets and one bundle.
    assert [name for name, _ in files.reads[1:4]] == ['keys.bagz'] * 3
    assert files.reads[1] == ('keys.bagz', 32)
    assert len(files.reads) == 6
    store.by_accession('NM_000001')
    assert len(files.reads) == 6


def test_neighbouring_blocks_are_one_read(built: testing.Reference, small_blocks: pathlib.Path) -> None:
    files = _LocalFiles()
    genome = genome_mod.Genome(str(small_blocks), files=files)
    genome.fetch(testing.CHROM, 60, 260)  # blocks 0 to 4
    assert [name for name, _ in files.reads] == ['sequences.bagz', 'genome.bagz', 'genome.bagz']


# ---- failed and wrong reads ------------------------------------------------------------------------


def _reads_of(built: testing.Reference, ask: _Ask) -> int:
    files = _LocalFiles()
    ask(_provider(built, files))
    return len(files.reads)


@_asked
def test_a_read_that_fails_at_any_step_is_raised_and_the_next_lookup_reads_again(
    built: testing.Reference, ask: _Ask
) -> None:
    expected = ask(built.provider())
    steps = range(2, _reads_of(built, ask))  # after the two of the open
    assert steps
    for step in steps:

        def fail(number: int, content: bytes, step: int = step) -> bytes:
            if number == step:
                raise ConnectionError(f'read {step} failed')
            return content

        provider = _provider(built, _LocalFiles(fail))
        with pytest.raises(ConnectionError, match=f'read {step} failed'):
            ask(provider)
        assert ask(provider) == expected


@_asked
@pytest.mark.parametrize(
    'damage',
    [
        pytest.param(lambda content: content[:-1], id='a byte short'),
        pytest.param(lambda _: b'', id='no bytes'),
        pytest.param(lambda content: content + b'\0', id='a byte long'),
        pytest.param(lambda content: bytes(len(content)), id='zeros'),
        pytest.param(lambda content: b'\xff' * len(content), id='ones'),
    ],
)
def test_a_read_that_gives_other_bytes_at_any_step_is_an_error(
    built: testing.Reference, ask: _Ask, damage: Callable[[bytes], bytes]
) -> None:
    for step in range(_reads_of(built, ask)):

        def change(number: int, content: bytes, step: int = step) -> bytes:
            return damage(content) if number == step else content

        with pytest.raises((store_mod.StoreError, genome_mod.GenomeError)):
            ask(_provider(built, _LocalFiles(change)))


@_asked
def test_a_failed_read_that_is_caught_on_the_way_is_raised_at_the_end_of_the_block(
    built: testing.Reference, ask: _Ask
) -> None:
    last = _reads_of(built, ask) - 1

    def fail(number: int, content: bytes) -> bytes:
        if number == last:
            raise ConnectionError('the last read failed')
        return content

    provider = _provider(built, _LocalFiles(fail))
    with (
        pytest.raises(ConnectionError, match='the last read failed'),
        provider_mod.raising_failures(),
        contextlib.suppress(ConnectionError),
    ):
        ask(provider)


def _an_error(step: int, content: bytes) -> bytes:
    raise ConnectionError(f'read {step} failed')


@pytest.mark.parametrize(
    'change',
    [_an_error, lambda _, content: content[:-1], lambda _, content: bytes(len(content))],
    ids=['an error', 'a byte short', 'zeros'],
)
@pytest.mark.parametrize(
    'ask',
    [
        pytest.param(lambda m, p: m.g_to_c_all(weaver.parse(f'{testing.CHROM}:g.105A>G'), p), id='g_to_c_all'),
        pytest.param(lambda m, _: m.normalize_variant(weaver.parse('NM_000001.1:c.2A>G')), id='normalize_variant'),
        pytest.param(lambda m, _: m.c_to_g(weaver.parse('NM_000001.1:c.2A>G')), id='c_to_g'),
        pytest.param(lambda m, _: m.c_to_p(weaver.parse('NM_000001.1:c.2A>G')), id='c_to_p'),
        pytest.param(lambda m, _: m.vrs_id(weaver.parse('NM_000001.1:c.2A>G')), id='vrs_id'),
    ],
)
def test_a_wrong_read_at_any_step_of_a_call_of_weaver_is_raised(
    built: testing.Reference,
    ask: Callable[[weaver.VariantMapper, provider_mod.BundleProvider], object],
    change: Callable[[int, bytes], bytes],
) -> None:
    def called(files: _LocalFiles) -> None:
        provider = _provider(built, files)
        with provider_mod.raising_failures():
            ask(weaver.VariantMapper(provider, refget=provider), provider)

    working = _LocalFiles()
    called(working)
    steps = range(2, len(working.reads))  # after the two of the open
    assert steps
    for wrong in steps:
        files = _LocalFiles(lambda step, content, wrong=wrong: change(step, content) if step == wrong else content)
        with pytest.raises((ConnectionError, store_mod.StoreError, genome_mod.GenomeError)):
            called(files)


def _rewrite(path: pathlib.Path, records: Sequence[bytes]) -> None:
    path.unlink()
    with bagz.Writer(str(path), bagz.Writer.Options(compression=bagz.CompressionZstd())) as writer:
        for record in records:
            writer.write(record)


def _shard(built: testing.Reference) -> pathlib.Path:
    return pathlib.Path(_files.join(built.store.root, built.store.manifest.shards[0].path))


@pytest.mark.parametrize(
    ('ask', 'refusal'),
    [
        pytest.param(lambda s: s.by_symbol('FWD'), 'holds no symbol key', id='symbol'),
        pytest.param(lambda s: s.by_accession('NM_000001.1'), 'holds no accession key', id='accession'),
        pytest.param(lambda s: s.by_accession('NM_000001'), 'holds no accession key', id='bare accession'),
        pytest.param(lambda s: s.by_protein('NP_000001.1'), 'holds no protein key', id='protein'),
        pytest.param(lambda s: s.by_digest(_FWD_DIGEST), 'holds no digest key', id='digest'),
        pytest.param(
            lambda s: s.overlapping(testing.CHROM, 105),
            'holds no transcript on NC_000099.1 from 100 to 211',
            id='position',
        ),
    ],
)
def test_a_bundle_that_is_not_the_one_indexed_is_refused(
    built: testing.Reference, ask: Callable[[store_mod.BundleStore], object], refusal: str
) -> None:
    _rewrite(_shard(built), [bytes(raw) for raw in reversed(list(bagz.Reader(str(_shard(built)))))])
    with pytest.raises(store_mod.StoreError, match=refusal):
        ask(store_mod.BundleStore(built.store.root, files=_LocalFiles()))


def test_a_bundle_whose_sequence_is_not_its_digests_is_refused(built: testing.Reference) -> None:
    bundles = [bundle_pb2.GeneBundle.FromString(bytes(raw)) for raw in bagz.Reader(str(_shard(built)))]
    for bundle in bundles:
        bundle.sequences[0].residues = b'T' + bundle.sequences[0].residues[1:]
    _rewrite(_shard(built), [bundle.SerializeToString() for bundle in bundles])
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    with pytest.raises(store_mod.StoreError, match=f'states {_FWD_DIGEST} for SQ'):
        store.by_symbol('FWD')


def test_a_shard_of_another_number_of_records_is_refused(built: testing.Reference) -> None:
    _rewrite(_shard(built), [bytes(raw) for raw in bagz.Reader(str(_shard(built)))][:1])
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    with pytest.raises(store_mod.StoreError, match='holds 1 records, not the 2 recorded'):
        store.by_symbol('FWD')


@pytest.mark.parametrize(
    ('block', 'refusal'),
    [
        pytest.param(b'ACGT' * 15, 'block 2 holds 60 bases, not the 64 of NC_000099.1', id='too few bases'),
        pytest.param(b'\xff' * 64, 'block 2 holds bytes that are not bases', id='bytes that are not bases'),
    ],
)
def test_a_block_that_is_not_the_bases_recorded_is_refused(
    small_blocks: pathlib.Path, block: bytes, refusal: str
) -> None:
    path = small_blocks / genome_mod.BLOCKS
    blocks = [bytes(raw) for raw in bagz.Reader(str(path))]
    _rewrite(path, [*blocks[:2], block, *blocks[3:]])
    with pytest.raises(genome_mod.GenomeError, match=refusal):
        genome_mod.Genome(str(small_blocks), files=_LocalFiles()).fetch(testing.CHROM, 100, 200)


def test_a_missing_key_table_is_an_error_and_not_an_absence(built: testing.Reference) -> None:
    path = pathlib.Path(built.store.root) / store_mod.KEYS
    _rewrite(path, [bytes(raw) for raw in bagz.Reader(str(path))][:3])
    provider = _provider(built, _LocalFiles())
    with pytest.raises(store_mod.StoreError, match='lacks the digest table'):
        provider.get_accession_for_refget(_FWD_DIGEST)


def test_two_key_tables_of_one_kind_are_refused(built: testing.Reference) -> None:
    path = pathlib.Path(built.store.root) / store_mod.KEYS
    tables = [bytes(raw) for raw in bagz.Reader(str(path))]
    _rewrite(path, [tables[0], *tables])
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    with pytest.raises(store_mod.StoreError, match='holds two symbol tables'):
        store.by_accession('NM_000001')


@pytest.mark.parametrize('field', ['records', 'record_offsets'])
def test_a_key_table_whose_arrays_are_cut_is_refused(built: testing.Reference, field: str) -> None:
    path = pathlib.Path(built.store.root) / store_mod.KEYS
    tables = [index_pb2.KeyTable.FromString(bytes(raw)) for raw in bagz.Reader(str(path))]
    setattr(tables[0], field, getattr(tables[0], field)[:-1])
    _rewrite(path, [table.SerializeToString() for table in tables])
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    with pytest.raises(store_mod.StoreError, match='the symbol table is not a key table'):
        store.by_symbol('FWD')


def _uint32s(*values: int) -> bytes:
    return struct.pack(f'<{len(values)}I', *values)


@pytest.mark.parametrize(
    ('damaged', 'refusal'),
    [
        # Written whole the table is b'NM_000001.1NM_000002.1', offsets 0, 11, 22, records 0, 1, offsets 0, 1, 2.
        pytest.param({'records': _uint32s(0)}, 'offsets from 0 to 2 over 1 values', id='a record number short'),
        pytest.param({'keys': b'NM_000001.1NM_000002.'}, 'offsets from 0 to 22 over 21 values', id='a letter short'),
        pytest.param({'key_offsets': _uint32s(1, 11, 22)}, 'offsets from 1 to 22', id='keys from the second letter'),
        pytest.param({'record_offsets': _uint32s(1, 1, 2)}, 'offsets from 1 to 2', id='records from the second'),
        pytest.param({'key_offsets': _uint32s(0, 99, 22)}, 'an offset does not ascend', id='key offsets out of order'),
        pytest.param({'record_offsets': _uint32s(0, 2, 2)}, 'an offset does not ascend', id='a key of no record'),
        pytest.param({'keys': b'NM_000003.1NM_000002.1'}, 'the keys do not ascend', id='keys out of order'),
        pytest.param({'keys': b'NM_000002.1NM_000002.1'}, 'the keys do not ascend', id='a key twice'),
        pytest.param({'records': _uint32s(0, 2)}, 'a record number is not below 2', id='a record the store lacks'),
    ],
)
def test_a_damaged_key_table_is_refused_and_never_answers(
    built: testing.Reference, damaged: dict[str, bytes], refusal: str
) -> None:
    path = pathlib.Path(built.store.root) / store_mod.KEYS
    tables = [index_pb2.KeyTable.FromString(bytes(raw)) for raw in bagz.Reader(str(path))]
    for field, content in damaged.items():
        setattr(tables[1], field, content)
    _rewrite(path, [table.SerializeToString() for table in tables])
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    for _ in range(2):  # a refused table is not kept
        with pytest.raises(store_mod.StoreError, match=f'the accession table is not a key table .*{refusal}'):
            store.holds_transcript('NM_000009.1')


@pytest.mark.parametrize(
    ('damaged', 'refusal'),
    [
        pytest.param({'end_inclusive': [211]}, 'the interval arrays are inconsistent', id='an end short'),
        pytest.param({'start': [101, 100]}, 'the starts of the intervals do not ascend', id='starts out of order'),
        pytest.param({'end_inclusive': [99, 5000]}, 'an interval ends before it starts', id='an end before its start'),
        pytest.param({'record': [0, 2]}, 'a record number is not below 2', id='a record the store lacks'),
    ],
)
def test_a_damaged_interval_table_is_refused_and_never_answers(
    built: testing.Reference, damaged: dict[str, list[int]], refusal: str
) -> None:
    path = pathlib.Path(built.store.root) / store_mod.INTERVALS
    (raw,) = bagz.Reader(str(path))
    table = index_pb2.ChromosomeIntervals.FromString(bytes(raw))
    for field, values in damaged.items():
        del getattr(table, field)[:]
        getattr(table, field).extend(values)
    _rewrite(path, [table.SerializeToString()])
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    for _ in range(2):  # a refused table is not kept
        with pytest.raises(store_mod.StoreError, match=refusal):
            store.overlapping(testing.CHROM, 0)


def test_two_interval_tables_of_one_chromosome_are_refused(built: testing.Reference) -> None:
    path = pathlib.Path(built.store.root) / store_mod.INTERVALS
    (raw,) = bagz.Reader(str(path))
    _rewrite(path, [bytes(raw), bytes(raw)])
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    with pytest.raises(store_mod.StoreError, match=r'holds two tables of NC_000099\.1'):
        store.overlapping(testing.CHROM, 105)


class _OverlappingReads(_LocalFiles):
    """Holds the first read of one file until a second read of the file begins, or half a second passes."""

    def __init__(self, name: str) -> None:
        super().__init__()
        self.first_read = threading.Event()
        self.overlapped = threading.Event()
        self._name = name

    def tail(self, path: str, length: int) -> tuple[bytes, int]:
        if pathlib.Path(path).name == self._name:
            if self.first_read.is_set():
                self.overlapped.set()
            else:
                self.first_read.set()
                self.overlapped.wait(timeout=0.5)
        return super().tail(path, length)


@pytest.mark.parametrize(
    ('name', 'ask'),
    [
        pytest.param('keys.bagz', lambda store: store.holds_transcript('NM_000001.1'), id='key tables'),
        pytest.param('intervals.bagz', lambda store: len(store.overlapping(testing.CHROM, 105)) == 1, id='intervals'),
    ],
)
def test_threads_that_need_a_table_together_read_it_once(
    built: testing.Reference, name: str, ask: Callable[[store_mod.BundleStore], bool]
) -> None:
    files = _OverlappingReads(name)
    store = store_mod.BundleStore(built.store.root, files=files)
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        first = pool.submit(ask, store)
        assert files.first_read.wait(timeout=10)
        second = pool.submit(ask, store)
        assert first.result()
        assert second.result()
    assert not files.overlapped.is_set()


@pytest.mark.parametrize(
    ('stored', 'refusal'),
    [
        pytest.param(
            zstandard.ZstdCompressor(write_content_size=False).compress(b'ACGT'), 'states no size', id='no size'
        ),
        # the header of a frame that states 2^40 bytes, and no block after it
        pytest.param(bytes.fromhex('28b52ffde0') + (1 << 40).to_bytes(8, 'little'), 'states no size', id='too large'),
        pytest.param(zstandard.ZstdCompressor().compress(b'ACGT') * 2, 'not one whole zstd frame', id='two frames'),
        # a frame of one raw block of four bytes, whose header states five
        pytest.param(bytes.fromhex('28b52ffd2005210000') + b'ACGT', 'not one whole zstd frame', id='a size misstated'),
    ],
)
def test_a_record_that_is_not_one_sized_frame_is_refused(tmp_path: pathlib.Path, stored: bytes, refusal: str) -> None:
    path = tmp_path / 'one.bagz'
    path.write_bytes(stored + len(stored).to_bytes(8, 'little'))
    with pytest.raises(ValueError, match=refusal):
        _files.read_record(str(path), _LocalFiles())


@pytest.mark.parametrize(
    'content',
    [
        pytest.param(b'abc', id='shorter than one offset'),
        pytest.param(b'x' * 16 + (99).to_bytes(8, 'little'), id='offsets past the end'),
        pytest.param(b'x' * 9 + (4).to_bytes(8, 'little'), id='a fraction of an offset'),
        pytest.param(b'x' * 10 + (12).to_bytes(8, 'little') + (10).to_bytes(8, 'little'), id='a record ending early'),
    ],
)
def test_a_file_that_is_not_bagz_is_refused(tmp_path: pathlib.Path, content: bytes) -> None:
    path = tmp_path / 'one.bagz'
    path.write_bytes(content)
    with pytest.raises(ValueError, match='not a bagz file'):
        _files.read_record(str(path), _LocalFiles())


def test_a_catalogue_stating_blocks_of_no_bases_is_refused(small_blocks: pathlib.Path) -> None:
    catalogue = genome_mod.read_catalogue(str(small_blocks))
    catalogue.block_size = 0
    _rewrite(small_blocks / genome_mod.CATALOGUE, [catalogue.SerializeToString()])
    with pytest.raises(genome_mod.GenomeError, match='states blocks of 0 bases'):
        genome_mod.Genome(str(small_blocks), files=_LocalFiles())


def test_a_record_number_past_the_shards_is_refused(built: testing.Reference) -> None:
    store = store_mod.BundleStore(built.store.root, files=_LocalFiles())
    with pytest.raises(store_mod.StoreError, match='record 2 asked of shards holding 2'):
        store.bundles([2])


# ---- digests ---------------------------------------------------------------------------------------


@pytest.mark.parametrize('name', ['keys.bagz', 'intervals.bagz', 'the shard'])
def test_a_digest_the_access_states_is_held_to_the_manifest(built: testing.Reference, name: str) -> None:
    files = _LocalFiles()
    files.crc32cs[_shard(built).name if name == 'the shard' else name] = '00000000'
    with pytest.raises(store_mod.StoreError, match='crc32c 00000000, the manifest records'):
        store_mod.BundleStore(built.store.root, files=files)


def test_a_digest_the_access_states_is_held_to_the_catalogue(built: testing.Reference) -> None:
    files = _LocalFiles()
    files.crc32cs[genome_mod.BLOCKS] = '00000000'
    with pytest.raises(genome_mod.GenomeError, match='crc32c 00000000, the catalogue records'):
        genome_mod.Genome(built.genome.root, files=files)


# ---- a cache several readers share -----------------------------------------------------------------


def test_a_shared_cache_keeps_the_records_read_last_within_its_bytes(
    built: testing.Reference, small_blocks: pathlib.Path
) -> None:
    files = _LocalFiles()
    shared = cache.RecordCache(max_bytes=192)  # three blocks of 64 bases, of either genome
    one, other = (genome_mod.Genome(str(small_blocks), files=files, cache=shared) for _ in range(2))
    one.fetch(testing.CHROM, 0, 192)  # blocks 0 to 2
    other.fetch(testing.CHROM, 0, 64)  # drops the first of them
    reads = len(files.reads)
    one.fetch(testing.CHROM, 64, 192)
    assert len(files.reads) == reads
    one.fetch(testing.CHROM, 0, 64)
    assert len(files.reads) == reads + 1


def test_readers_sharing_a_cache_are_not_given_each_others_records(built: testing.Reference) -> None:
    shared = cache.RecordCache(max_records=100)
    store = store_mod.BundleStore(built.store.root, cache=shared)
    genome = genome_mod.Genome(built.genome.root, cache=shared)
    assert [bundle.gene.symbol for bundle in store.bundles([0])] == ['FWD']
    assert genome.fetch(testing.CHROM, 0, 4) == 'ACGT'


@pytest.mark.parametrize(
    ('open_both', 'refusal'),
    [
        pytest.param(
            lambda built, shared: store_mod.BundleStore(built.store.root, cache=shared, cache_size=4096),
            'cache_size bounds a cache of the reader',
            id='store',
        ),
        pytest.param(
            lambda built, shared: genome_mod.Genome(built.genome.root, cache=shared, cache_blocks=256),
            'cache_blocks bounds a cache of the reader',
            id='genome',
        ),
    ],
)
def test_a_shared_cache_with_a_bound_of_the_readers_own_is_refused(
    built: testing.Reference, open_both: Callable[[testing.Reference, cache.RecordCache], object], refusal: str
) -> None:
    with pytest.raises(ValueError, match=refusal):
        open_both(built, cache.RecordCache(max_records=100))


@pytest.mark.parametrize(
    'open_none',
    [
        pytest.param(lambda built: store_mod.BundleStore(built.store.root, cache_size=0), id='store'),
        pytest.param(lambda built: genome_mod.Genome(built.genome.root, cache_blocks=0), id='genome'),
    ],
)
def test_a_cache_of_no_records_is_refused(
    built: testing.Reference, open_none: Callable[[testing.Reference], object]
) -> None:
    with pytest.raises(ValueError, match='must be at least 1'):
        open_none(built)


def test_a_cache_without_a_bound_is_refused() -> None:
    with pytest.raises(ValueError, match='bounded by'):
        cache.RecordCache()
