import random
import re
import stat
import warnings
import zipfile
from unittest import mock
from unittest.mock import MagicMock, Mock

import platformdirs
import pytest
import requests_mock

from rnalysis.exceptions import (
    CorruptSessionError,
    IDMappingJobFailedError,
    IDMappingTimeoutError,
    InternalError,
    InvalidTypeError,
)
from rnalysis.utils import io
from rnalysis.utils.io import *
from rnalysis.utils.io import _ensembl_lookup_post_request, _format_ids_iter
from tests import (
    is_ensembl_available,
    is_orthoinspector_available,
    is_pantherdb_available,
    is_phylomedb_available,
    is_uniprot_available,
)

ENSEMBL_AVAILABLE = is_ensembl_available()
UNIPROT_AVAILABLE = is_uniprot_available()
PHYLOMEDB_AVAILABLE = is_phylomedb_available()
PANTHERDB_AVAILABLE = is_pantherdb_available()
ORTHOINSPECTOR_AVAILABLE = is_orthoinspector_available()


class MockResponse(object):
    def __init__(
        self,
        status_code: int = 200,
        url: str = 'http://httpbin.org/get',
        headers: dict = 'default',
        text: str = '',
        json_output: dict = dict(),
        content: str = '',
    ):
        self.status_code = status_code
        self.url = url
        self.headers = {'default': 'default'} if headers == 'default' else headers
        self.text = text
        self.ok = self.status_code == 200
        self._json = json_output
        self.content = bytes(content, 'utf8')

    def raise_for_status(self):
        if not self.ok:
            raise ConnectionError('request not ok')

    def json(self):
        return self._json

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        return


class AsyncMockResponse(MockResponse):
    async def __aenter__(self):
        return self

    async def __aexit__(self, exc_type, exc_val, exc_tb):
        pass

    async def json(self):
        return self._json


def test_load_csv_bad_input():
    invalid_input = 2349
    with pytest.raises(InvalidTypeError):
        load_table(invalid_input)


class TestBatchLRUCache:
    @pytest.fixture
    def mock_network_func(self):
        """
        A fixture providing a mock function that simulates an API endpoint.
        It expects a list of IDs and returns a dictionary mapping ID -> mock_data.
        """
        mock = Mock()
        # Default behavior: return a dictionary where value is '{item_id}_data'
        mock.side_effect = lambda ids: {item_id: f'{item_id}_data' for item_id in ids}
        return mock

    def test_cache_miss_calls_underlying_function(self, mock_network_func):
        """Verify that when the cache is empty, the underlying function is called with all IDs."""
        cache_decorator = BatchLRUCache(max_size=10)
        decorated_func = cache_decorator(mock_network_func)

        ids = ('gene1', 'gene2')
        result = decorated_func(ids)

        # Assert correct data is returned
        assert result == {'gene1': 'gene1_data', 'gene2': 'gene2_data'}
        # Assert the network function was called exactly once with the missing IDs
        mock_network_func.assert_called_once_with(['gene1', 'gene2'])
        # Assert the cache stored them
        assert 'gene1' in cache_decorator.cache
        assert 'gene2' in cache_decorator.cache

    def test_cache_hit_skips_underlying_function(self, mock_network_func):
        """Verify that if IDs are fully cached, the underlying function is bypassed entirely."""
        cache_decorator = BatchLRUCache(max_size=10)
        # Manually prepopulate the cache
        cache_decorator.cache['gene1'] = 'cached_data1'

        decorated_func = cache_decorator(mock_network_func)
        result = decorated_func(('gene1',))

        assert result == {'gene1': 'cached_data1'}
        # The network function should never have been executed
        mock_network_func.assert_not_called()

    def test_partial_cache_hits(self, mock_network_func):
        """Verify that if some IDs are cached and some are missed, only the misses hit the network."""
        cache_decorator = BatchLRUCache(max_size=10)
        cache_decorator.cache['gene1'] = 'cached_data1'

        decorated_func = cache_decorator(mock_network_func)

        # 'gene1' is a hit, 'gene2' is a miss
        result = decorated_func(('gene1', 'gene2'))

        assert result == {'gene1': 'cached_data1', 'gene2': 'gene2_data'}
        # Network should only have been handed 'gene2'
        mock_network_func.assert_called_once_with(['gene2'])

    def test_lru_eviction(self, mock_network_func):
        """Verify that exceeding max_size drops the Least Recently Used item."""
        # Set max size strictly to 2 items
        cache_decorator = BatchLRUCache(max_size=2)
        decorated_func = cache_decorator(mock_network_func)

        # Fill the cache up to capacity (gene1, gene2)
        decorated_func(('gene1', 'gene2'))

        # Access 'gene1' again to make it the Most Recently Used (MRU) item
        # This shifts 'gene2' to become the Least Recently Used (LRU) target
        decorated_func(('gene1',))

        # Add a 3rd unique item to force an eviction event
        decorated_func(('gene3',))

        # 'gene1' (recently hit) and 'gene3' (recently added) should remain
        assert 'gene1' in cache_decorator.cache
        assert 'gene3' in cache_decorator.cache
        # 'gene2' should have been cleanly evicted
        assert 'gene2' not in cache_decorator.cache

    def test_dead_ids_cached_as_none(self):
        """Verify that IDs omitted by the API are explicitly cached as None to prevent future queries."""
        cache_decorator = BatchLRUCache(max_size=10)

        # Simulate an API that drops bad IDs (e.g., it receives two IDs but only returns one)
        mock_selective_api = Mock(return_value={'good_gene': 'good_data'})
        decorated_func = cache_decorator(mock_selective_api)

        result = decorated_func(('good_gene', 'bad_gene'))

        assert result == {'good_gene': 'good_data', 'bad_gene': None}
        # Verify the bad gene was logged into the cache dictionary as None
        assert cache_decorator.cache['bad_gene'] is None

        # Re-requesting the bad gene should now hit the cache instead of the network
        mock_selective_api.reset_mock()
        second_result = decorated_func(('bad_gene',))

        assert second_result == {'bad_gene': None}
        mock_selective_api.assert_not_called()

    @staticmethod
    def _fake_clock(cache_decorator, start: float = 1000.0):
        now = [start]
        cache_decorator._clock = lambda: now[0]
        return now

    def test_negative_ttl_default(self):
        assert BatchLRUCache().negative_ttl == 3600
        assert BatchLRUCache(negative_ttl=5).negative_ttl == 5

    def test_negative_entry_served_from_cache_before_ttl(self):
        cache_decorator = BatchLRUCache(max_size=10, negative_ttl=60)
        now = self._fake_clock(cache_decorator)
        api = Mock(return_value={})
        decorated_func = cache_decorator(api)

        assert decorated_func(('bad_gene',)) == {'bad_gene': None}
        api.reset_mock()
        now[0] += 59
        assert decorated_func(('bad_gene',)) == {'bad_gene': None}
        api.assert_not_called()

    def test_negative_entry_refetched_after_ttl(self):
        cache_decorator = BatchLRUCache(max_size=10, negative_ttl=60)
        now = self._fake_clock(cache_decorator)
        api = Mock(return_value={})
        decorated_func = cache_decorator(api)

        assert decorated_func(('gene1',)) == {'gene1': None}
        now[0] += 61
        api.reset_mock()
        api.return_value = {'gene1': 'gene1_data'}
        assert decorated_func(('gene1',)) == {'gene1': 'gene1_data'}
        api.assert_called_once_with(['gene1'])
        # the refreshed positive entry is cached and never expires
        api.reset_mock()
        now[0] += 10**9
        assert decorated_func(('gene1',)) == {'gene1': 'gene1_data'}
        api.assert_not_called()
        assert 'gene1' not in cache_decorator._negative_expiry

    def test_expired_negative_still_absent_is_recached(self):
        cache_decorator = BatchLRUCache(max_size=10, negative_ttl=60)
        now = self._fake_clock(cache_decorator)
        api = Mock(return_value={})
        decorated_func = cache_decorator(api)

        decorated_func(('gene1',))
        now[0] += 61
        assert decorated_func(('gene1',)) == {'gene1': None}
        assert api.call_count == 2
        # the new negative entry gets a fresh TTL
        now[0] += 59
        assert decorated_func(('gene1',)) == {'gene1': None}
        assert api.call_count == 2

    def test_positive_entries_never_expire(self, mock_network_func):
        cache_decorator = BatchLRUCache(max_size=10, negative_ttl=60)
        now = self._fake_clock(cache_decorator)
        decorated_func = cache_decorator(mock_network_func)

        decorated_func(('gene1',))
        mock_network_func.reset_mock()
        now[0] += 10**9
        assert decorated_func(('gene1',)) == {'gene1': 'gene1_data'}
        mock_network_func.assert_not_called()

    def test_mixed_batch_only_requeries_expired_and_uncached(self):
        cache_decorator = BatchLRUCache(max_size=10, negative_ttl=60)
        now = self._fake_clock(cache_decorator)
        api = Mock(side_effect=lambda ids: {i: f'{i}_data' for i in ids if i.startswith('pos')})
        decorated_func = cache_decorator(api)

        decorated_func(('pos1', 'neg_old'))  # t=1000
        now[0] += 30
        decorated_func(('neg_fresh',))  # t=1030
        now[0] += 40  # t=1070: neg_old is 70s old (expired), neg_fresh is 40s old (fresh)
        api.reset_mock()

        result = decorated_func(('pos1', 'neg_old', 'neg_fresh', 'pos_new'))
        assert result == {'pos1': 'pos1_data', 'neg_old': None, 'neg_fresh': None, 'pos_new': 'pos_new_data'}
        api.assert_called_once_with(['neg_old', 'pos_new'])

    def test_negative_entries_respect_max_size(self):
        cache_decorator = BatchLRUCache(max_size=2, negative_ttl=60)
        self._fake_clock(cache_decorator)
        api = Mock(return_value={})
        decorated_func = cache_decorator(api)

        assert decorated_func(('a', 'b', 'c', 'd')) == {'a': None, 'b': None, 'c': None, 'd': None}
        assert list(cache_decorator.cache) == ['c', 'd']
        # expiry bookkeeping is evicted together with the cache entries
        assert set(cache_decorator._negative_expiry) == {'c', 'd'}

    def test_mixed_entries_respect_max_size(self):
        cache_decorator = BatchLRUCache(max_size=3, negative_ttl=60)
        self._fake_clock(cache_decorator)
        api = Mock(side_effect=lambda ids: {i: 'data' for i in ids if i.startswith('pos')})
        decorated_func = cache_decorator(api)

        decorated_func(('pos1', 'neg1', 'pos2', 'neg2', 'pos3'))
        # positives are written first, then the omitted (negative) IDs
        assert list(cache_decorator.cache) == ['pos3', 'neg1', 'neg2']
        assert set(cache_decorator._negative_expiry) == {'neg1', 'neg2'}

    def test_explicit_none_values_expire(self):
        """Ensembl reports unknown IDs as explicit nulls rather than omitting them; those must expire too."""
        cache_decorator = BatchLRUCache(max_size=10, negative_ttl=60)
        now = self._fake_clock(cache_decorator)
        api = Mock(return_value={'bad': None})
        decorated_func = cache_decorator(api)

        assert decorated_func(('bad',)) == {'bad': None}
        now[0] += 59
        assert decorated_func(('bad',)) == {'bad': None}
        assert api.call_count == 1
        now[0] += 2
        assert decorated_func(('bad',)) == {'bad': None}
        assert api.call_count == 2

    def test_concurrent_access_smoke(self):
        import threading as _threading

        cache_decorator = BatchLRUCache(max_size=50, negative_ttl=0)
        decorated_func = cache_decorator(lambda ids: {i: i for i in ids if int(i) % 2})
        errors = []

        def worker(offset):
            try:
                for rep in range(200):
                    ids = tuple(str((offset + rep + j) % 120) for j in range(10))
                    res = decorated_func(ids)
                    assert set(res) == set(ids)
                    assert all(res[i] == (i if int(i) % 2 else None) for i in ids)
            except Exception as e:  # noqa: BLE001
                errors.append(e)

        threads = [_threading.Thread(target=worker, args=(k * 7,)) for k in range(8)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        assert errors == []
        assert len(cache_decorator.cache) <= 50
        assert set(cache_decorator._negative_expiry) <= set(cache_decorator.cache)

    def test_batch_larger_than_max_size_returns_all_results(self, mock_network_func):
        """Positive results evicted mid-batch must still be returned, not overwritten with None."""
        cache_decorator = BatchLRUCache(max_size=2)
        decorated_func = cache_decorator(mock_network_func)

        result = decorated_func(('g1', 'g2', 'g3', 'g4'))
        assert result == {f'g{i}': f'g{i}_data' for i in range(1, 5)}
        assert list(cache_decorator.cache) == ['g3', 'g4']
        assert cache_decorator._negative_expiry == {}


@pytest.mark.parametrize(
    'pth',
    (
        'tests/test_files/test_load_csv.csv',
        'tests/test_files/test_load_csv.tsv',
        'tests/test_files/test_load_csv_tabs.txt',
        'tests/test_files/test_load_csv_other_sep.txt',
    ),
)
def test_load_csv(pth):
    truth = pl.DataFrame({'idxcol': ['one', 'two', 'three'], 'othercol': [4, 5, 6]})
    loaded = load_table(pth)
    print(truth)
    print(loaded)
    assert loaded.equals(truth)


def test_load_csv_drop_columns():
    loaded = load_table('tests/test_files/counted.csv', drop_columns='cond1')
    print(loaded)
    assert list(loaded.columns) == ['', 'cond2', 'cond3', 'cond4']

    loaded = load_table('tests/test_files/counted.csv', drop_columns=['cond2', 'cond4'])
    assert list(loaded.columns) == ['', 'cond1', 'cond3']

    with pytest.raises(IndexError):
        load_table('tests/test_files/counted.csv', drop_columns=['cond1', 'cond6'])


def test_load_table_nrows_csv():
    full = load_table('tests/test_files/counted.csv')
    sample = load_table('tests/test_files/counted.csv', nrows=2)
    # same columns/order as a full read, just fewer rows
    assert list(sample.columns) == list(full.columns)
    assert sample.shape[0] == 2
    assert sample.equals(full.head(2))


def test_load_table_nrows_parquet(tmp_path):
    pth = tmp_path / 'sample.parquet'
    pl.DataFrame({'': ['a', 'b', 'c', 'd'], 'cond1': [1, 2, 3, 4], 'cond2': [5, 6, 7, 8]}).write_parquet(pth)
    full = load_table(pth)
    sample = load_table(pth, nrows=2)
    assert list(sample.columns) == list(full.columns)
    assert sample.shape[0] == 2
    assert sample.equals(full.head(2))


def test_load_csv_with_comment(tmp_path):
    pth = tmp_path / 'commented.csv'
    pth.write_text('# this is a comment line\nidxcol,othercol\none,4\ntwo,5\nthree,6\n')
    truth = pl.DataFrame({'idxcol': ['one', 'two', 'three'], 'othercol': [4, 5, 6]})
    loaded = load_table(pth, comment='#')
    assert loaded.equals(truth)


def test_format_annotations():
    # 'From' -> 'To' mappings, ranked by descending 'Annotation' score; the highest-scored mapping wins,
    # duplicates are collected in score order, and the score column is dropped from the output.
    results = ['From\tTo\tAnnotation', 'geneA\tPa\t3.0', 'geneA\tPb\t5.0', 'geneB\tPc\t2.0']
    output_dict, duplicates = GeneIDTranslator.format_annotations(GeneIDTranslator._parse_id_mapping_tsv(results))
    assert output_dict == {'geneB': 'Pc'}
    assert duplicates == {'geneA': ['Pb', 'Pa']}  # Pb (5.0) ranked above Pa (3.0)


def test_format_annotations_breaks_ties_deterministically():
    # When two targets share the same annotation score for one gene, the winner must not depend on
    # the order UniProt returned the rows (paginated vs. streamed) or on the non-stable polars sort:
    # the tie is broken by the target id, so the result is reproducible regardless of input order.
    forward = ['From\tTo\tAnnotation', 'geneA\tPb\t5.0', 'geneA\tPa\t5.0']
    reverse = ['From\tTo\tAnnotation', 'geneA\tPa\t5.0', 'geneA\tPb\t5.0']
    out_f, dup_f = GeneIDTranslator.format_annotations(GeneIDTranslator._parse_id_mapping_tsv(forward))
    out_r, dup_r = GeneIDTranslator.format_annotations(GeneIDTranslator._parse_id_mapping_tsv(reverse))
    assert out_f == out_r == {}
    assert dup_f == dup_r == {'geneA': ['Pa', 'Pb']}  # Pa wins the tie deterministically (id order)


def test_parse_id_mapping_tsv_typed_schema():
    # The delegated parser turns UniProt's idmapping TSV (fields=accession,annotation_score) into a
    # fixed-schema frame: 'From' preserved, the accession column ('Entry') becomes 'To', and
    # 'Annotation' becomes a Float64 'annotation_score' (scores can be fractional, e.g. 137.2).
    # It only parses/types -- no sorting or dedup, which stay in format_annotations.
    results = [
        'From\tEntry\tAnnotation',
        'WBGene00000003\tQ19151\t110',
        'WBGene00000004\tA0A0K3AVL7\t57',
        'WBGene00000004\tO17395\t137.2',
    ]
    lf = GeneIDTranslator._parse_id_mapping_tsv(results)
    assert isinstance(lf, pl.LazyFrame)
    df = lf.collect()
    assert dict(df.schema) == {'From': pl.Utf8, 'To': pl.Utf8, 'annotation_score': pl.Float64}
    assert df.to_dicts() == [
        {'From': 'WBGene00000003', 'To': 'Q19151', 'annotation_score': 110.0},
        {'From': 'WBGene00000004', 'To': 'A0A0K3AVL7', 'annotation_score': 57.0},
        {'From': 'WBGene00000004', 'To': 'O17395', 'annotation_score': 137.2},
    ]


def test_parse_id_mapping_tsv_without_annotation_column():
    # Some mapping directions return only From/target with no Annotation column. The parser must
    # still yield the fixed schema, with annotation_score all-null so downstream skips score-sorting
    # and preserves the input row order (matching format_annotations' current no-Annotation branch).
    results = ['From\tTo', 'id1\tWBID1', 'id2\tWBID2.2', 'id2\tWBID2.1']
    df = GeneIDTranslator._parse_id_mapping_tsv(results).collect()
    assert dict(df.schema) == {'From': pl.Utf8, 'To': pl.Utf8, 'annotation_score': pl.Float64}
    assert df.select('From', 'To').to_dicts() == [
        {'From': 'id1', 'To': 'WBID1'},
        {'From': 'id2', 'To': 'WBID2.2'},
        {'From': 'id2', 'To': 'WBID2.1'},
    ]
    assert df['annotation_score'].is_null().all()


# track the module's schema (single source of truth) so these tests can't drift from it
TRANSLATION_CACHE_SCHEMA = io.TRANSLATION_CACHE_SCHEMA


def _translation_rows(mapping):
    return pl.DataFrame(mapping, schema=TRANSLATION_CACHE_SCHEMA)


def test_translation_cache_write_read_roundtrip(tmp_path, monkeypatch):
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    rows = _translation_rows({'From': ['g1', 'g1', 'g2'], 'To': ['A', 'B', 'C'], 'annotation_score': [5.0, 3.0, 1.0]})
    io._write_translation_cache_fragment('WormBase', 'UniProtKB', rows)
    got = io._read_translation_cache('WormBase', 'UniProtKB').collect()
    assert dict(got.schema) == TRANSLATION_CACHE_SCHEMA
    assert sorted(got.iter_rows()) == sorted(rows.iter_rows())


def test_translation_cache_dedups_identical_fragments(tmp_path, monkeypatch):
    # Concurrent writers (<=5 GeneIDTranslator.run calls per run, plus other processes) can each write
    # a fragment holding the same freshly-fetched rows. The read must dedup so duplicated rows don't
    # inflate the store or skew resolution.
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    rows = _translation_rows({'From': ['g1', 'g2'], 'To': ['A', 'B'], 'annotation_score': [5.0, 1.0]})
    io._write_translation_cache_fragment('WormBase', 'UniProtKB', rows)
    io._write_translation_cache_fragment('WormBase', 'UniProtKB', rows)
    got = io._read_translation_cache('WormBase', 'UniProtKB').collect()
    assert sorted(got.iter_rows()) == sorted(rows.iter_rows())


def test_translation_cache_read_preserves_row_order(tmp_path, monkeypatch):
    # Resolution can be row-order-sensitive for mapping directions with no annotation score (the dup
    # winner is the first From occurrence), so a cache read must return rows in a stable, first-seen
    # order rather than the arbitrary order of an unordered unique() -- otherwise a subset/overlap
    # re-run could reproduce a different mapping.
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    rows = _translation_rows(
        {'From': ['g1', 'g2', 'g3', 'g4'], 'To': ['A', 'B', 'C', 'D'], 'annotation_score': [None, None, None, None]}
    )
    io._write_translation_cache_fragment('WormBase', 'X', rows)
    got = io._read_translation_cache('WormBase', 'X').collect()
    assert got.select('From', 'To').rows() == rows.select('From', 'To').rows()


def test_translation_cache_isolated_per_db_pair_and_empty_when_absent(tmp_path, monkeypatch):
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    io._write_translation_cache_fragment(
        'WormBase', 'UniProtKB', _translation_rows({'From': ['g1'], 'To': ['A'], 'annotation_score': [5.0]})
    )
    # a different (from_db, to_db) store -- and an entirely absent one -- both read back empty, with schema
    other = io._read_translation_cache('WormBase', 'Ensembl').collect()
    assert other.height == 0
    assert dict(other.schema) == TRANSLATION_CACHE_SCHEMA


def test_get_mapping_results_fetches_only_cache_misses(tmp_path, monkeypatch):
    # The per-gene cache means a subset/overlap re-run only sends the cache-miss ids to UniProt, and a
    # full cache hit does zero network I/O -- while the returned mapping stays identical to an all-fresh
    # fetch (bit-identical reuse).
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('WormBase', 'UniProtKB', verbose=False)

    fetched_batches = []

    def fake_fetch(self, to_db, from_db, ids, session):
        fetched_batches.append(tuple(ids))
        return _translation_rows(
            {'From': list(ids), 'To': [f'UP{i}' for i in ids], 'annotation_score': [5.0] * len(ids)}
        ).lazy()

    monkeypatch.setattr(GeneIDTranslator, '_fetch_mapping_results', fake_fetch)

    def mapping(lf):
        return {f: t for f, t in lf.collect().select('From', 'To').iter_rows()}

    # first call: every id is a miss
    first = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B'), session=Mock())
    assert fetched_batches == [('A', 'B')]
    assert mapping(first) == {'A': 'UPA', 'B': 'UPB'}

    # overlapping call: only the new id 'C' is fetched, but all three come back
    second = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B', 'C'), session=Mock())
    assert fetched_batches == [('A', 'B'), ('C',)]
    assert mapping(second) == {'A': 'UPA', 'B': 'UPB', 'C': 'UPC'}

    # full cache hit: no further fetch at all
    third = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B'), session=Mock())
    assert fetched_batches == [('A', 'B'), ('C',)]
    assert mapping(third) == {'A': 'UPA', 'B': 'UPB'}


def test_get_mapping_results_caches_negatives_and_does_not_requery(tmp_path, monkeypatch):
    # ids UniProt returns nothing for are recorded as negatives, so a later subset re-run neither
    # re-queries them nor loses the "nothing mapped" signal.
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('WormBase', 'UniProtKB', verbose=False)

    fetched_batches = []

    def fake_fetch(self, to_db, from_db, ids, session):
        fetched_batches.append(tuple(ids))
        mappable = [gene_id for gene_id in ids if gene_id == 'A']  # only 'A' maps; the rest are negatives
        if not mappable:
            return None
        return _translation_rows(
            {'From': mappable, 'To': [f'UP{i}' for i in mappable], 'annotation_score': [5.0] * len(mappable)}
        ).lazy()

    monkeypatch.setattr(GeneIDTranslator, '_fetch_mapping_results', fake_fetch)

    def mapping(lf):
        return {} if lf is None else {f: t for f, t in lf.collect().select('From', 'To').iter_rows()}

    first = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B'), session=Mock())
    assert mapping(first) == {'A': 'UPA'}
    assert fetched_batches == [('A', 'B')]

    # 'B' is now a known negative: re-running with B plus a new miss C fetches only C, not B
    second = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B', 'C'), session=Mock())
    assert fetched_batches == [('A', 'B'), ('C',)]
    assert mapping(second) == {'A': 'UPA'}

    # a request for only known-negatives does zero network I/O and returns None ("nothing mapped")
    third = translator.get_mapping_results('UniProtKB', 'WormBase', ('B', 'C'), session=Mock())
    assert fetched_batches == [('A', 'B'), ('C',)]
    assert third is None


def test_get_mapping_results_degrades_on_job_timeout_without_poisoning_cache(tmp_path, monkeypatch):
    # If a UniProt idmapping job never becomes ready (IDMappingTimeoutError from the poll loop), the
    # mapping must degrade gracefully: warn, return whatever is already cached (here nothing), and --
    # crucially -- NOT record the un-fetched miss ids as negatives. Caching them as negatives would
    # wrongly mark them permanently unmappable for the rest of the day, so a re-run must instead retry
    # them. This distinguishes "UniProt says these don't map" (cache negative) from "UniProt never
    # answered" (retry).
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('WormBase', 'UniProtKB', verbose=True)

    calls = []

    def flaky_fetch(self, to_db, from_db, ids, session):
        calls.append(tuple(ids))
        if len(calls) == 1:
            raise IDMappingTimeoutError('UniProt job wedged in RUNNING')
        return _translation_rows(
            {'From': list(ids), 'To': [f'UP{i}' for i in ids], 'annotation_score': [5.0] * len(ids)}
        ).lazy()

    monkeypatch.setattr(GeneIDTranslator, '_fetch_mapping_results', flaky_fetch)

    # first run: the job times out -> warn (naming UniProt), return nothing, cache nothing
    with pytest.warns(Warning, match='UniProt'):
        first = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B'), session=Mock())
    assert first is None
    assert calls == [('A', 'B')]

    # second run: the same ids are retried (they were NOT silently cached as negatives) and now succeed
    second = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B'), session=Mock())
    assert calls == [('A', 'B'), ('A', 'B')]
    assert {f: t for f, t in second.collect().select('From', 'To').iter_rows()} == {'A': 'UPA', 'B': 'UPB'}


def test_get_mapping_results_degrades_on_job_failure_without_poisoning_cache(tmp_path, monkeypatch):
    # A job that reaches a terminal FAILED status (IDMappingJobFailedError) must degrade exactly like
    # a timed-out job (see the test above): warn, don't cache the miss ids as negatives, so a re-run
    # retries them instead of treating a possibly-transient failure as a permanent "doesn't map".
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('WormBase', 'UniProtKB', verbose=True)

    def failing_fetch(self, to_db, from_db, ids, session):
        raise IDMappingJobFailedError("UniProt ID mapping job (id=123) finished with status 'FAILED'.")

    monkeypatch.setattr(GeneIDTranslator, '_fetch_mapping_results', failing_fetch)

    with pytest.warns(Warning, match='UniProt'):
        result = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B'), session=Mock())
    assert result is None


def test_get_mapping_results_warning_distinguishes_partial_from_no_results(tmp_path, monkeypatch):
    # The degradation warning must say "no results" when nothing at all was resolved this run, and
    # "partial results" when some of the requested ids were already resolved from a previous run's
    # cache -- saying "partial results" when the true result is empty would mislead the user into
    # thinking some ids mapped when none did.
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('WormBase', 'UniProtKB', verbose=True)
    monkeypatch.setattr(
        GeneIDTranslator,
        '_fetch_mapping_results',
        lambda self, to_db, from_db, ids, session: (_ for _ in ()).throw(
            IDMappingTimeoutError('UniProt job wedged in RUNNING')
        ),
    )

    # nothing was ever cached -> every id is unresolved this run -> "no results"
    with pytest.warns(Warning, match='no results'):
        result = translator.get_mapping_results('UniProtKB', 'WormBase', ('A',), session=Mock())
    assert result is None

    # seed the cache with an already-resolved id, then request it alongside a fresh miss -> some ids
    # ARE resolved (from cache) even though the fresh one times out -> "partial results"
    io._write_translation_cache_fragment(
        'WormBase', 'UniProtKB', _translation_rows({'From': ['Z'], 'To': ['UPZ'], 'annotation_score': [5.0]})
    )
    with pytest.warns(Warning, match='partial results'):
        result = translator.get_mapping_results('UniProtKB', 'WormBase', ('Z', 'B'), session=Mock())
    assert {f: t for f, t in result.collect().select('From', 'To').iter_rows()} == {'Z': 'UPZ'}


def _fake_up_fetch(self, to_db, from_db, ids, session):
    return _translation_rows(
        {'From': list(ids), 'To': [f'UP{i}' for i in ids], 'annotation_score': [5.0] * len(ids)}
    ).lazy()


@pytest.mark.parametrize('broken', ['_read_translation_cache', '_write_translation_cache_fragment'])
def test_get_mapping_results_degrades_when_cache_io_fails(tmp_path, monkeypatch, broken):
    # The cache is best-effort: a corrupt/unreadable store, or a failed write (disk full, permission),
    # must never break a translation -- it falls back to fetching and still returns the mapping.
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)

    def boom(*args, **kwargs):
        raise OSError('cache is broken')

    monkeypatch.setattr(io, broken, boom)
    monkeypatch.setattr(GeneIDTranslator, '_fetch_mapping_results', _fake_up_fetch)
    translator = GeneIDTranslator('WormBase', 'UniProtKB', verbose=False)

    res = translator.get_mapping_results('UniProtKB', 'WormBase', ('A', 'B'), session=Mock())
    assert {f: t for f, t in res.collect().select('From', 'To').iter_rows()} == {'A': 'UPA', 'B': 'UPB'}


def test_save_csv():
    try:
        df = pl.read_csv('tests/test_files/enrichment_hypergeometric_res.csv')
        save_table(df, 'tests/test_files/tmp_test_save_csv.csv')
        df_loaded = pl.read_csv('tests/test_files/tmp_test_save_csv.csv')
        assert df.equals(df_loaded)
        df = pl.read_csv('tests/test_files/enrichment_hypergeometric_res.csv')
        save_table(df, 'tests/test_files/tmp_test_save_csv.csv', '_2')
        df_loaded = pl.read_csv('tests/test_files/tmp_test_save_csv_2.csv')
        df = pl.read_csv('tests/test_files/enrichment_hypergeometric_res.csv')
        assert df.equals(df_loaded)

    except Exception as e:
        raise e
    finally:
        try:
            os.remove('tests/test_files/tmp_test_save_csv.csv')
            os.remove('tests/test_files/tmp_test_save_csv_2.csv')
        except:
            pass


def test_obo_basic_stream_connectivity():
    _ = get_obo_basic_stream()


def test_format_ids_iter():
    assert list(_format_ids_iter('one two three')) == ['one two three']
    assert list(_format_ids_iter(123)) == ['123']
    assert list(_format_ids_iter(['one', ' two', 'three; ', 'four'])) == ['one  two three;  four']
    assert list(_format_ids_iter(['1', 'two', '3', '4', 'five', '6', '7'], 3)) == ['1 two 3', '4 five 6', '7']


def test_gene_id_translator_api():
    _ = GeneIDDict({1: 2, 3: 4})
    _ = GeneIDDict()


def test_gene_id_translator_getitem():
    translator = GeneIDDict({1: 2, 3: 4})
    assert translator[1] == 2
    assert translator[3] == 4
    translator = GeneIDDict(None)
    for something in [2, 3, '1', False, True, {}, 3.141592]:
        assert translator[something] == something


def test_gene_id_translator_contains():
    translator = GeneIDDict({1: 2, 3: 4})
    assert 1 in translator and 3 in translator
    for invalid in [2, 4, '1', False]:
        assert invalid not in translator
    translator = GeneIDDict(None)
    for something in [2, 3, '1', False, True, {}, 3.141592]:
        assert something in translator


@pytest.mark.parametrize(
    'test_input,expected',
    [
        ('any', {'aspect a', 'aspect b', 'aspect c'}),
        ('Asp_B', {'aspect b'}),
        (['asp_b'], {'aspect b'}),
        (['a', 'z', 'c'], {'aspect a', 'aspect c', 'z'}),
        (['asp_b', 'c', 'A'], {'aspect a', 'aspect b', 'aspect c'}),
        (['aspect z'], {'aspect z'}),
    ],
)
def test_golr_annotation_iterator_parse_go_aspects(monkeypatch, test_input, expected):
    go_dict = {'a': 'aspect a', 'asp_b': 'aspect b', 'c': 'aspect c', '_a_': 'aspect a'}
    monkeypatch.setattr(GOlrAnnotationIterator, '_ASPECTS_DICT', go_dict)
    assert GOlrAnnotationIterator._parse_go_aspects(test_input) == expected


def test_golr_annotation_iterator_api(monkeypatch):
    def null_method(self):
        pass

    def parse_method(self, param):
        return set()

    monkeypatch.setattr(GOlrAnnotationIterator, '_generate_query', null_method)
    monkeypatch.setattr(GOlrAnnotationIterator, '_get_n_annotations', null_method)
    monkeypatch.setattr(GOlrAnnotationIterator, '_parse_go_aspects', parse_method)
    monkeypatch.setattr(GOlrAnnotationIterator, '_parse_evidence_types', parse_method)

    GOlrAnnotationIterator(1234)


@pytest.mark.parametrize(
    'test_input,expected',
    [
        ('any', {'eva', 'evb', 'evc', 'evd', 'eve'}),
        ('bc', {'evb', 'evc'}),
        ('c', {'evc'}),
        ({'a', 'bc', 'f'}, {'eva', 'evb', 'evc', 'f'}),
        ({'a', 'ab'}, {'eva', 'evb'}),
        ({'z', 'v'}, {'z', 'v'}),
        (None, set()),
    ],
)
def test_golr_annotation_iterator_parse_evidence_types(monkeypatch, test_input, expected):
    ev_dict = {'a': 'eva', 'b': 'evb', 'c': 'evc', 'ab': {'eva', 'evb'}, 'bc': {'evb', 'evc'}, 'de': {'evd', 'eve'}}
    monkeypatch.setattr(GOlrAnnotationIterator, '_EVIDENCE_TYPE_DICT', ev_dict)
    assert GOlrAnnotationIterator._parse_evidence_types(test_input) == expected


def test_golr_annotation_iterator_get_n_annotations(monkeypatch):
    num_found_truth = 126311

    def fake_request(self, params, cached_filename):
        assert isinstance(self, GOlrAnnotationIterator)
        assert isinstance(params, dict)
        assert cached_filename == 'test.json'
        with open('tests/test_files/golr_header.txt') as f:
            return f.readline()

    monkeypatch.setattr(GOlrAnnotationIterator, '_golr_request', fake_request)
    monkeypatch.setattr(GOlrAnnotationIterator, '_generate_cached_filename', lambda self, start: 'test.json')
    golr = GOlrAnnotationIterator.__new__(GOlrAnnotationIterator)
    golr.default_params = {}

    assert golr._get_n_annotations() == num_found_truth


def test_golr_annotation_iterator_generate_query():
    golr = GOlrAnnotationIterator.__new__(GOlrAnnotationIterator)
    golr.aspects = {'P', 'C'}
    golr.databases = {'DB1', 'DB2'}
    golr.evidence_types = {'IEA', 'IMP'}
    golr.excluded_databases = set()
    golr.excluded_evidence_types = {'EXP', 'IDA'}
    golr.excluded_qualifiers = {'not_a'}
    golr.qualifiers = set()
    golr.taxon_id = 6239

    aspects_iter = iter(golr.aspects)
    db_iter = iter(golr.databases)
    evidence_iter = iter(golr.evidence_types)

    query_truth = [
        'document_category:"annotation"',
        'taxon:"NCBITaxon:6239"',
        f'source:"{next(db_iter)}" OR source:"{next(db_iter)}"',
        f'evidence_type:"{next(evidence_iter)}" OR evidence_type:"{next(evidence_iter)}"',
        '-qualifier:"not_a"',
        '-evidence_type:"EXP"',
        '-evidence_type:"IDA"',
        f'aspect:"{next(aspects_iter)}" OR aspect:"{next(aspects_iter)}"',
    ]

    assert sorted(golr._generate_query()) == sorted(query_truth)


def test_golr_annotation_iterator_golr_request_connectivity(monkeypatch):
    fake_params = {'param': 'value', 'other_param': 'other_value'}
    session = get_session(GOlrAnnotationIterator.RETRIES)
    golr_it = GOlrAnnotationIterator.__new__(GOlrAnnotationIterator)
    golr_it.session = session
    assert isinstance(golr_it._golr_request(fake_params), str)


def remove_cached_test_file(cached_filename: str):
    try:
        os.remove(get_todays_cache_dir().joinpath(cached_filename))
    except FileNotFoundError:
        pass


def test_golr_annotation_iterator_golr_request(monkeypatch):
    cached_filename = 'test.json'
    remove_cached_test_file(cached_filename)

    correct_url = GOlrAnnotationIterator.URL
    correct_params = {'param': 'value', 'other_param': 'other_value'}

    def mock_get(self, url, params: dict):
        assert url == correct_url
        assert params == correct_params
        return MockResponse(text='the correct text')

    monkeypatch.setattr(requests.Session, 'get', mock_get)
    monkeypatch.setattr(GOlrAnnotationIterator, '_generate_cached_filename', lambda self, start: 'test.json')
    session = get_session(GOlrAnnotationIterator.RETRIES)
    golr_it = GOlrAnnotationIterator.__new__(GOlrAnnotationIterator)
    golr_it.session = session
    assert golr_it._golr_request(correct_params, cached_filename) == 'the correct text'

    def mock_get_uncached(self, url, params: dict):
        raise AssertionError('This function should not be called if a cached file was found!')

    monkeypatch.setattr(requests.Session, 'get', mock_get_uncached)
    try:
        assert golr_it._golr_request(correct_params, cached_filename) == 'the correct text'
    finally:
        remove_cached_test_file(cached_filename)

    def mock_get_failed(self, url, params: dict):
        assert url == correct_url
        assert params == correct_params
        return MockResponse(text='the correct text', status_code=404)

    monkeypatch.setattr(requests.Session, 'get', mock_get_failed)
    try:
        with pytest.raises(ConnectionError):
            _ = golr_it._golr_request(correct_params)
    finally:
        remove_cached_test_file(cached_filename)


def test_golr_annotation_iterator_parsing(monkeypatch):
    truth_params = {
        'q': '*:*',
        'wt': 'json',  # return format
        'rows': 5,  # how many rows to return
        # how many annotations to fetch (fetch 0 to find n_annotations, then fetch in iter_size increments
        'start': 0,  # from which annotation number to start fetching
        'fq': ['document_category:"annotation"', 'taxon:"NCBITaxon:6239"'],  # search query
        'fl': 'source,bioentity_internal_id,annotation_class',  # fields
        'omitHeader': 'true',
    }

    records_truth = [
        {'source': 'WB', 'bioentity_internal_id': 'WBGene00011482', 'annotation_class': 'GO:0003923'},
        {'source': 'WB', 'bioentity_internal_id': 'WBGene00011482', 'annotation_class': 'GO:0016255'},
        {'source': 'WB', 'bioentity_internal_id': 'WBGene00011481', 'annotation_class': 'GO:0004190'},
        {'source': 'WB', 'bioentity_internal_id': 'WBGene00011481', 'annotation_class': 'GO:0005783'},
        {'source': 'WB', 'bioentity_internal_id': 'WBGene00011481', 'annotation_class': 'GO:0005789'},
    ]

    def fake_request(self, params, cached_filename):
        assert isinstance(self, GOlrAnnotationIterator)
        assert params == truth_params
        assert cached_filename == 'test.json'
        with open('tests/test_files/golr_response.txt') as f:
            return f.readline()

    monkeypatch.setattr(GOlrAnnotationIterator, '_golr_request', fake_request)
    monkeypatch.setattr(GOlrAnnotationIterator, '_generate_cached_filename', lambda self, start: 'test.json')

    request_params = {
        'q': '*:*',
        'wt': 'json',  # return format
        'rows': 5,  # how many rows to return
        # how many annotations to fetch (fetch 0 to find n_annotations, then fetch in iter_size increments
        'fq': ['document_category:"annotation"', 'taxon:"NCBITaxon:6239"'],  # search query
        'fl': 'source,bioentity_internal_id,annotation_class',
    }  # fields

    golr = GOlrAnnotationIterator.__new__(GOlrAnnotationIterator)
    golr.default_params = request_params
    golr.iter_size = 5
    golr.n_annotations = 5
    records = [i for i in golr]
    assert len(records) == len(records_truth)
    for record, true_record in zip(records, records_truth):
        assert record == true_record


def test_map_taxon_id_connectivity():
    assert map_taxon_id(6239) == (6239, 'Caenorhabditis elegans')
    assert map_taxon_id('canis lupus familiaris') == (9615, 'Canis lupus familiaris')
    with pytest.raises(ValueError):
        map_taxon_id('Lorem ipsum dolor sit amet')


def test_map_taxon_id(monkeypatch):
    taxon_name = 'c elegans'

    def mock_requests_get(url, params):
        assert url == 'https://rest.uniprot.org/taxonomy/search?'
        assert params == {'format': 'tsv', 'query': taxon_name}
        return MockResponse(
            text='Taxon Id\tMnemonic\tScientific name\tCommon name\tSynonym\tOther Names\tReviewed\t'
            'Rank\tLineage\tParent\tVirus hosts\n6239\tCAEEL\tCaenorhabditis elegans\t\t\t'
            'Caenorhabditis elegans (Maupas, 1900); Rhabditis elegans; Rhabditis elegans Maupas, '
            '1900; roundworm\treviewed\tSpecies\tEukaryota; Metazoa; Ecdysozoa; Nematoda; '
            'Chromadorea; Rhabditida; Rhabditina; Rhabditomorpha; Rhabditoidea; Rhabditidae; '
            'Peloderinae; Caenorhabditis\t6237\t\n'
        )

    monkeypatch.setattr(requests, 'get', mock_requests_get)
    assert map_taxon_id(taxon_name) == (6239, 'Caenorhabditis elegans')


def test_map_taxon_id_no_results(monkeypatch):
    def mock_requests_get(url, params):
        return MockResponse(text='')

    monkeypatch.setattr(requests, 'get', mock_requests_get)
    map_taxon_id.cache_clear()
    with pytest.raises(ValueError):
        map_taxon_id('')


def test_map_taxon_id_multiple_results(monkeypatch):
    def mock_requests_get(url, params):
        return MockResponse(
            text='Taxon Id\tScientific name\n9615\tCanis lupus familiaris\n2509620\t'
            'Wlobachia endosymbiont of Canis lupus familiaris\n990119\tCanis lupus x Canis lupus familiaris'
        )

    monkeypatch.setattr(requests, 'get', mock_requests_get)
    assert map_taxon_id('') == (9615, 'Canis lupus familiaris')


def test_map_taxon_id_no_connection(monkeypatch):
    def mock_requests_get(url, params):
        return MockResponse(status_code=100)

    monkeypatch.setattr(requests, 'get', mock_requests_get)
    with pytest.raises(ConnectionError):
        map_taxon_id('name')


def test_ensmbl_lookup_post_request(monkeypatch):
    ids = ('id1', 'id2', 'id3')

    class AsyncMockResponse:
        def __init__(self, json_output):
            self.json_output = json_output
            self.status = 200
            self.headers = {}

        async def __aenter__(self):
            return self

        async def __aexit__(self, exc_type, exc_val, exc_tb):
            pass

        async def json(self):
            return self.json_output

    def mock_post_request(self, url, **kwargs):
        assert url == 'https://rest.ensembl.org/lookup/id'
        assert kwargs.get('headers') == {'Content-Type': 'application/json', 'Accept': 'application/json'}

        # The body must be handed to aiohttp as a JSON *object* via `json=`, never as a pre-serialized
        # string. aiohttp re-encodes whatever `json=` receives with json.dumps(), so passing a string
        # double-encodes it into a quoted JSON literal ("{\"ids\": [...]}") that Ensembl rejects with a
        # 400 Bad Request. Assert the raw payload is a dict (and nothing was sent via `data=`) so the
        # double-encoding regression can't come back.
        assert kwargs.get('data') is None, 'POST body must be sent via json=, not data='
        payload = kwargs.get('json')
        assert isinstance(payload, dict), f'POST body must be a dict passed via json=, got {type(payload).__name__}'
        assert payload == {'ids': list(ids)}

        return AsyncMockResponse(json_output={this_id: {} for this_id in ids})

    monkeypatch.setattr(aiohttp.ClientSession, 'post', mock_post_request)

    assert _ensembl_lookup_post_request(ids) == {'id1': {}, 'id2': {}, 'id3': {}}


@pytest.mark.parametrize(
    'gene_id_info,truth',
    [
        ({'id1': {'source': 'src1'}, 'id2': {'source': 'src1'}}, {'src1': {'id1', 'id2'}}),
        ({'id1': {'source': 'src1'}, 'id2': {'source': 'src1'}, 'id3': None}, {'src1': {'id1', 'id2'}}),
        (
            {'id1': {'source': 'src1'}, 'id2': {'source': 'src1'}, 'id3': {'source': 'src2'}},
            {'src1': {'id1', 'id2'}, 'src2': {'id3'}},
        ),
        ({'id1': None, 'id2': None}, {}),
        ({}, {}),
    ],
)
def test_infer_sources_from_gene_ids(monkeypatch, gene_id_info, truth):
    monkeypatch.setattr(io, '_ensembl_lookup_post_request', lambda x: gene_id_info)
    assert infer_sources_from_gene_ids([]) == truth


@pytest.mark.parametrize(
    'gene_id_info,truth',
    [
        ({'id1': {'species': 'c_elegans'}, 'id2': {'species': 'c_elegans'}, 'id3': None}, 'c elegans'),
        (
            {'id1': {'species': 'c_elegans'}, 'id2': {'species': 'm_musculus'}, 'id3': {'species': 'm_musculus'}},
            'm musculus',
        ),
    ],
)
def test_infer_taxon_from_gene_ids(monkeypatch, gene_id_info, truth):
    monkeypatch.setattr(io, 'map_taxon_id', lambda x: x)
    monkeypatch.setattr(io, '_ensembl_lookup_post_request', lambda x: gene_id_info)
    assert infer_taxon_from_gene_ids([])[0] == truth


def test_infer_taxon_from_gene_ids_no_species(monkeypatch):
    gene_id_info = {'id1': None, 'id2': None}
    monkeypatch.setattr(io, '_ensembl_lookup_post_request', lambda x: gene_id_info)
    with pytest.raises(ValueError):
        infer_taxon_from_gene_ids([])


def test_infer_taxon_from_gene_ids_breaks_ties_deterministically(monkeypatch):
    # A genuine majority-vote tie: two species with equal gene counts. The winner must be chosen
    # deterministically (alphabetically-first scientific name), regardless of the order in which the
    # species happen to be encountered - that order traces back to a set of gene IDs and therefore
    # varies per process under hash randomization (PYTHONHASHSEED).
    monkeypatch.setattr(io, 'map_taxon_id', lambda x: x)
    monkeypatch.setattr(
        io, 'find_best_gene_mapping', lambda *args, **kwargs: (Mock(mapping_dict={}), 'WormBase', 'Ensembl')
    )
    # 'apis_mellifera' sorts before 'zea_mays', so it must win the tie no matter the encounter order.
    tie_zea_first = {
        'id1': {'species': 'zea_mays'},
        'id2': {'species': 'zea_mays'},
        'id3': {'species': 'apis_mellifera'},
        'id4': {'species': 'apis_mellifera'},
    }
    tie_apis_first = {
        'id1': {'species': 'apis_mellifera'},
        'id2': {'species': 'apis_mellifera'},
        'id3': {'species': 'zea_mays'},
        'id4': {'species': 'zea_mays'},
    }
    for gene_id_info in (tie_zea_first, tie_apis_first):
        monkeypatch.setattr(io, '_ensembl_lookup_post_request', lambda x: gene_id_info)
        with pytest.warns(Warning):
            assert infer_taxon_from_gene_ids([])[0] == 'apis mellifera'


ids_uniprot = ['P34544', 'Q27395', 'P12844']
ids_wormbase = ['WBGene00019883', 'WBGene00023497', 'WBGene00003515']
entrez_to_wb_truth = {'176183': 'WBGene00019883', '173203': 'WBGene00012343'}
wb_to_entrez_truth = {val: key for key, val in zip(entrez_to_wb_truth.keys(), entrez_to_wb_truth.values())}
mapped_ids_truth = {uniprot: wb for uniprot, wb in zip(ids_uniprot, ids_wormbase)}
mapped_ids_truth_rev = {b: a for a, b in zip(mapped_ids_truth.keys(), mapped_ids_truth.values())}


@pytest.mark.parametrize(
    'ids,map_from,map_to,expected_dict',
    [
        (ids_uniprot, 'UniProtKB', 'WormBase', mapped_ids_truth),
        (ids_wormbase, 'WormBase', 'UniProtKB', mapped_ids_truth_rev),
    ],
)
@pytest.mark.skipif(not UNIPROT_AVAILABLE, reason='UniProt REST API is not available at the moment')
def test_map_gene_ids_connectivity(ids, map_from, map_to, expected_dict, tmp_path, monkeypatch):
    # isolate the per-gene translation cache so this stays a true connectivity test (fresh cache -> a
    # real UniProt fetch each run) and doesn't pollute the user's real cache dir
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
    mapped_ids = GeneIDTranslator(map_from, map_to).run(ids)
    for geneid in ids:
        assert geneid in mapped_ids
        assert mapped_ids[geneid] == expected_dict[geneid]
    assert mapped_ids.mapping_dict == expected_dict


@pytest.mark.parametrize('id_type', ['UniProtKB', 'Entrez', 'WormBase'])
def test_map_gene_ids_to_same_set(id_type):
    mapper = GeneIDTranslator(id_type, id_type).run(['it', 'doesnt', 'matter', 'what', 'is', 'in', 'here'])
    assert mapper.mapping_dict is None
    for i in ['it', 'not', False, 42, 3.14]:
        assert i in mapper
        assert mapper[i] == i


@pytest.mark.skipif(not UNIPROT_AVAILABLE, reason='UniProt REST API is not available at the moment')
@pytest.mark.parametrize(
    'ids,map_from,map_to,req_from,req_to,req_query,txt,truth',
    [
        (
            ['P34544', 'Q27395', 'P12844'],
            'UniProtKB',
            'WormBase',
            'ACC',
            'WORMBASE_ID',
            'P34544 Q27395 P12844',
            'From\tTo\nP34544\tWBGene00019883\nQ27395\tWBGene00023497\nP12844\tWBGene00003515\n',
            {'P34544': 'WBGene00019883', 'Q27395': 'WBGene00023497', 'P12844': 'WBGene00003515'},
        )
    ],
)
def test_map_gene_ids_request(monkeypatch, ids, map_from, map_to, req_from, req_to, req_query, txt, truth, tmp_path):
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)  # isolate the translation cache
    legal_types = get_legal_gene_id_types()

    def mock_get(url, params=None):
        if params is None:
            return
        assert url == 'https://www.uniprot.org/uploadlists/'
        assert params == {'from': req_from, 'to': req_to, 'format': 'tab', 'query': req_query, 'columns': 'id'}
        return MockResponse(text=txt)

    monkeypatch.setattr(requests, 'get', mock_get)
    monkeypatch.setattr(io, 'get_legal_gene_id_types', lambda: legal_types)
    res = GeneIDTranslator(map_from, map_to).run(ids)
    for gene_id in truth:
        assert res[gene_id] == truth[gene_id]


@pytest.mark.parametrize(
    'ids,map_from,map_to,txt,rev_txt,truth',
    [
        (
            ['WBGene00000003', 'WBGene00000004'],
            'WormBase',
            'UniProtKB',
            'From\tEntry\tAnnotation\nWBGene00000003\tQ19151\t110\nWBGene00000004\tA0A0K3AVL7\t57\nWBGene00000004\tO17395\t137.2\n',
            '',
            {'WBGene00000003': 'Q19151', 'WBGene00000004': 'O17395'},
        ),
        (
            ['id1', 'id2'],
            'UniProtKB',
            'WormBase',
            'From\tTo\nid1\tWBID1\nid2\tWBID2.2\nid2\tWBID2.1\n',
            'From\tEntry\tAnnotation\nWBID1\tid1\t112.5\nWBID2.1\tid2\t112.5\nWBID2.2\tid2\t235\n',
            {'id1': 'WBID1', 'id2': 'WBID2.2'},
        ),
    ],
)
def test_map_gene_ids_with_duplicates(monkeypatch, ids, map_from, map_to, txt, rev_txt, truth):
    def mock_abbrev_dict():
        d = {
            'WormBase': 'WormBase',
            'UniProtKB_to': 'UniProtKB',
            'UniProtKB_from': 'UniProtKB_AC-ID',
            'UniProtKB': 'UniProtKB',
        }
        return d, d

    def mock_get_mapping_results(self, to_db: str, from_db: str, ids: List[str], session):
        mock_abbrev_dict_to, mock_abbrev_dict_from = mock_abbrev_dict()
        if to_db == 'UniProtKB_to':
            return_txt = txt if map_to == 'UniProtKB' else rev_txt
        elif from_db == 'UniProtKB_from':
            return_txt = txt if map_from == 'UniProtKB' else rev_txt
        else:
            raise ValueError(self.map_to, self.map_from)
        # mirror the real get_mapping_results contract: a typed LazyFrame, or None when only a header
        # row / empty response came back.
        lines = [line for line in return_txt.split('\n') if line]
        if len(lines) <= 1:
            return None
        return GeneIDTranslator._parse_id_mapping_tsv(lines)

    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', mock_abbrev_dict)
    monkeypatch.setattr(GeneIDTranslator, 'get_mapping_results', mock_get_mapping_results)
    res = GeneIDTranslator(map_from, map_to).run(ids)
    for gene_id in truth:
        assert res[gene_id] == truth[gene_id]


def _mock_gene_id_abbrev_dict():
    d = {
        'WormBase': 'WormBase',
        'UniProtKB_to': 'UniProtKB',
        'UniProtKB_from': 'UniProtKB_AC-ID',
        'UniProtKB': 'UniProtKB',
        'Ensembl': 'Ensembl',
    }
    return d, d


def test_handle_duplicates_uniprotkb_to_branch_picks_first_candidate(monkeypatch):
    # when mapping *to* UniProtKB, handle_duplicates() should simply keep the first candidate
    # (results are already pre-sorted by annotation score by format_annotations()) and must not
    # attempt a reverse-mapping lookup at all
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('WormBase', 'UniProtKB', verbose=False)
    assert translator.map_to == GeneIDTranslator.UNIPROTKB_TO

    def fail_if_called(*args, **kwargs):
        raise AssertionError('get_mapping_results should not be called on the UniProtKB_to branch')

    monkeypatch.setattr(translator, 'get_mapping_results', fail_if_called)

    output_dict = {}
    duplicates = {'gene1': ['UniProtA', 'UniProtB', 'UniProtC']}
    translator.handle_duplicates(output_dict, duplicates, session=Mock())

    assert output_dict == {'gene1': 'UniProtA'}


def test_handle_duplicates_else_branch_picks_highest_annotation_score(monkeypatch):
    # when mapping to anything other than UniProtKB, ambiguous duplicates are resolved by
    # reverse-mapping the candidates back to UniProtKB and picking the one with the highest
    # Annotation score
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('UniProtKB', 'WormBase', verbose=False)
    assert translator.map_from == GeneIDTranslator.UNIPROTKB_FROM
    assert translator.map_to == 'WormBase'

    rev_results = ['From\tEntry\tAnnotation', 'WB_a\tid2\t50', 'WB_b\tid2\t999', 'WB_c\tid2\t700']
    calls = []

    def mock_get_mapping_results(self, map_to, map_from, ids, session):
        calls.append((map_to, map_from, tuple(ids)))
        assert map_to == GeneIDTranslator.UNIPROTKB_TO
        assert map_from == 'WormBase'
        assert set(ids) == {'WB_a', 'WB_b', 'WB_c'}
        return GeneIDTranslator._parse_id_mapping_tsv(rev_results)

    monkeypatch.setattr(GeneIDTranslator, 'get_mapping_results', mock_get_mapping_results)

    output_dict = {'id1': 'WB1'}
    duplicates = {'id2': ['WB_a', 'WB_b', 'WB_c']}
    translator.handle_duplicates(output_dict, duplicates, session=Mock())

    # 'WB_b' has the highest Annotation score (999) and wins; the lower-scoring candidates for
    # the same gene ('WB_c', 'WB_a') must not overwrite it
    assert output_dict == {'id1': 'WB1', 'id2': 'WB_b'}
    assert len(calls) == 1


def test_reformat_ids_strips_version_suffix_when_mapping_to_ensembl(monkeypatch):
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('UniProtKB', 'Ensembl', verbose=False)
    assert translator.map_to == 'Ensembl'

    output_dict = {'gene1': 'ENSG00000001.3', 'gene2': 'ENSG00000002'}
    translator.reformat_ids(output_dict)

    assert output_dict == {'gene1': 'ENSG00000001', 'gene2': 'ENSG00000002'}


def test_reformat_ids_leaves_ids_unchanged_when_not_mapping_to_ensembl(monkeypatch):
    monkeypatch.setattr(io, '_get_id_abbreviation_dicts', _mock_gene_id_abbrev_dict)
    translator = GeneIDTranslator('UniProtKB', 'WormBase', verbose=False)
    assert translator.map_to == 'WormBase'

    output_dict = {'gene1': 'WBGene00000001.3'}
    translator.reformat_ids(output_dict)

    assert output_dict == {'gene1': 'WBGene00000001.3'}


def test_find_best_gene_mapping_picks_best_result_and_swallows_http_error(monkeypatch):
    # find_best_gene_mapping() is lru_cache'd - clear it so this test's mocked GeneIDTranslator
    # isn't bypassed by (or doesn't leak into) another test's cached result
    io.find_best_gene_mapping.cache_clear()
    calls = []

    class MockGeneIDTranslator:
        def __init__(self, map_from, map_to, verbose=False):
            self.map_from = map_from
            self.map_to = map_to

        def run(self, ids):
            calls.append((self.map_from, self.map_to))
            mapping = {
                ('X', 'A'): {'gene1': 'a1'},
                ('X', 'B'): {'gene1': 'b1', 'gene2': 'b2'},
                ('Y', 'A'): {'gene1': 'a1', 'gene2': 'a2'},
            }
            key = (self.map_from, self.map_to)
            if key == ('Y', 'B'):
                raise requests.exceptions.HTTPError('simulated UniProt failure')
            return GeneIDDict(mapping.get(key, {}))

    monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)

    try:
        result_dict, best_from, best_to = io.find_best_gene_mapping(('gene1', 'gene2'), ('X', 'Y'), ('A', 'B'))
    finally:
        io.find_best_gene_mapping.cache_clear()

    # ('X', 'B') and ('Y', 'A') are tied at 2 successfully-mapped genes; the key function breaks
    # ties in favor of the map_from option that appears later in map_from_options ('Y' over 'X')
    assert (best_from, best_to) == ('Y', 'A')
    assert result_dict.mapping_dict == {'gene1': 'a1', 'gene2': 'a2'}
    # ('Y', 'B') raises an HTTPError - it must be swallowed (returning an empty mapping) rather
    # than propagating and crashing the whole best-mapping search
    assert ('Y', 'B') in calls


def test_get_todays_cache_dir():
    today = date.today()
    today_str = str(today.year) + '_' + str(today.month).zfill(2) + '_' + str(today.day).zfill(2)
    cache_dir_truth = os.path.join(platformdirs.user_cache_dir('RNAlysis'), today_str)
    assert cache_dir_truth == str(get_todays_cache_dir())


def test_get_data_dir_matches_legacy_appdirs_path(monkeypatch):
    """Pin get_data_dir() to the exact directory appdirs 1.4.4 resolved
    (appdirs.user_data_dir('RNAlysis', roaming=True)), so existing users' settings are found."""
    if sys.platform == 'win32':
        # appdirs: os.path.join(normpath(CSIDL_APPDATA), appauthor, appname) with appauthor
        # defaulting to appname
        expected = Path(os.path.normpath(os.environ['APPDATA']), 'RNAlysis', 'RNAlysis')
    elif sys.platform == 'darwin':
        # appdirs always ignored the XDG env vars on macOS; remove them so the new implementation
        # is compared against the appdirs-era default location
        monkeypatch.delenv('XDG_DATA_HOME', raising=False)
        expected = Path('~/Library/Application Support/RNAlysis').expanduser()
    else:
        # appdirs: os.getenv('XDG_DATA_HOME', '~/.local/share') + '/RNAlysis'
        xdg_data_home = os.environ.get('XDG_DATA_HOME', '').strip()
        expected = Path(xdg_data_home if xdg_data_home else os.path.expanduser('~/.local/share'), 'RNAlysis')
    assert io.get_data_dir() == expected


def test_cache_dir_matches_legacy_appdirs_path(monkeypatch):
    """Pin the base cache dir to the exact directory appdirs 1.4.4 resolved
    (appdirs.user_cache_dir('RNAlysis')), so existing users' caches keep working."""
    if sys.platform == 'win32':
        # appdirs: os.path.join(normpath(CSIDL_LOCAL_APPDATA), appauthor, appname, 'Cache')
        expected = Path(os.path.normpath(os.environ['LOCALAPPDATA']), 'RNAlysis', 'RNAlysis', 'Cache')
    elif sys.platform == 'darwin':
        monkeypatch.delenv('XDG_CACHE_HOME', raising=False)
        expected = Path('~/Library/Caches/RNAlysis').expanduser()
    else:
        xdg_cache_home = os.environ.get('XDG_CACHE_HOME', '').strip()
        expected = Path(xdg_cache_home if xdg_cache_home else os.path.expanduser('~/.cache'), 'RNAlysis')
    assert io.get_gui_cache_dir().parent == expected


def test_get_data_dir_uses_platformdirs(monkeypatch, tmp_path):
    resolved = tmp_path.joinpath('resolved_data_dir')
    monkeypatch.setattr(
        io.platformdirs, 'user_data_dir', lambda appname, *args, **kwargs: str(resolved.joinpath(appname))
    )
    # neutralize the macOS legacy-dir migration so this test never touches a real data dir
    monkeypatch.setattr(io, '_get_legacy_macos_data_dir', lambda: tmp_path.joinpath('nonexistent'))
    assert io.get_data_dir() == resolved.joinpath('RNAlysis')


def test_get_data_dir_macos_migrates_legacy_dir(monkeypatch, tmp_path):
    """On macOS, platformdirs honors $XDG_DATA_HOME (appdirs never did). When that moves the
    resolved dir, the legacy appdirs-era dir (which holds the user's settings) must be migrated."""
    new_dir = tmp_path.joinpath('xdg_data', 'RNAlysis')
    legacy_dir = tmp_path.joinpath('Application Support', 'RNAlysis')
    legacy_dir.mkdir(parents=True)
    legacy_dir.joinpath('settings.yaml').write_text('key: value')
    monkeypatch.setattr(io.sys, 'platform', 'darwin')
    monkeypatch.setattr(io.platformdirs, 'user_data_dir', lambda *args, **kwargs: str(new_dir))
    monkeypatch.setattr(io, '_get_legacy_macos_data_dir', lambda: legacy_dir)

    assert io.get_data_dir() == new_dir
    assert new_dir.joinpath('settings.yaml').read_text() == 'key: value'
    assert not legacy_dir.exists()


def test_get_data_dir_macos_no_migration_when_new_dir_exists(monkeypatch, tmp_path):
    new_dir = tmp_path.joinpath('xdg_data', 'RNAlysis')
    new_dir.mkdir(parents=True)
    new_dir.joinpath('settings.yaml').write_text('new')
    legacy_dir = tmp_path.joinpath('Application Support', 'RNAlysis')
    legacy_dir.mkdir(parents=True)
    legacy_dir.joinpath('settings.yaml').write_text('legacy')
    monkeypatch.setattr(io.sys, 'platform', 'darwin')
    monkeypatch.setattr(io.platformdirs, 'user_data_dir', lambda *args, **kwargs: str(new_dir))
    monkeypatch.setattr(io, '_get_legacy_macos_data_dir', lambda: legacy_dir)

    assert io.get_data_dir() == new_dir
    assert new_dir.joinpath('settings.yaml').read_text() == 'new'
    assert legacy_dir.joinpath('settings.yaml').read_text() == 'legacy'


def test_get_data_dir_no_migration_outside_macos(monkeypatch, tmp_path):
    new_dir = tmp_path.joinpath('xdg_data', 'RNAlysis')
    legacy_dir = tmp_path.joinpath('Application Support', 'RNAlysis')
    legacy_dir.mkdir(parents=True)
    monkeypatch.setattr(io.sys, 'platform', 'linux')
    monkeypatch.setattr(io.platformdirs, 'user_data_dir', lambda *args, **kwargs: str(new_dir))
    monkeypatch.setattr(io, '_get_legacy_macos_data_dir', lambda: legacy_dir)

    assert io.get_data_dir() == new_dir
    assert legacy_dir.exists()
    assert not new_dir.exists()


def test_get_data_dir_macos_migration_failure_falls_back_to_legacy(monkeypatch, tmp_path):
    def raise_oserror(*args, **kwargs):
        raise OSError('migration failed')

    new_dir = tmp_path.joinpath('xdg_data', 'RNAlysis')
    legacy_dir = tmp_path.joinpath('Application Support', 'RNAlysis')
    legacy_dir.mkdir(parents=True)
    legacy_dir.joinpath('settings.yaml').write_text('legacy')
    monkeypatch.setattr(io.sys, 'platform', 'darwin')
    monkeypatch.setattr(io.platformdirs, 'user_data_dir', lambda *args, **kwargs: str(new_dir))
    monkeypatch.setattr(io, '_get_legacy_macos_data_dir', lambda: legacy_dir)
    monkeypatch.setattr(io.shutil, 'move', raise_oserror)

    assert io.get_data_dir() == legacy_dir
    assert legacy_dir.joinpath('settings.yaml').read_text() == 'legacy'


def test_load_cached_file():
    cached_filename = 'test.txt'
    remove_cached_test_file(cached_filename)

    cache_content_truth = 'testing\n123'
    cache_dir = get_todays_cache_dir()
    path = os.path.join(cache_dir, cached_filename)

    assert load_cached_file(cached_filename) is None

    with open(path, 'x') as f:
        f.write(cache_content_truth)

    try:
        assert load_cached_file(cached_filename) == cache_content_truth
    finally:
        remove_cached_test_file(cached_filename)


def test_cache_file():
    cached_filename = 'test.txt'
    remove_cached_test_file(cached_filename)

    cache_content_truth = 'testing\n123'
    cache_dir = get_todays_cache_dir()
    path = os.path.join(cache_dir, cached_filename)

    cache_file(cache_content_truth, cached_filename)
    try:
        with open(path, 'r') as f:
            assert f.read() == cache_content_truth
    finally:
        remove_cached_test_file(cached_filename)


@pytest.mark.parametrize(
    'gene_set,expected_split',
    [({1, 2, 3}, ['1', '2', '3']), ({'geneA', 'geneB', 'geneC', 'geneD'}, ['geneA', 'geneB', 'geneC', 'geneD'])],
)
def test_save_gene_set(gene_set, expected_split):
    pth = 'tests/test_files/tmp_saved_gene_set.txt'
    try:
        save_gene_set(gene_set, pth)
        with open(pth) as f:
            split = f.read().split('\n')
        assert sorted(split) == sorted(expected_split)
    finally:
        try:
            os.unlink(pth)
        except FileNotFoundError:
            pass


@pytest.mark.parametrize('args', [(6239,), (6239, 'all'), (6239, ['id1', 'id2'])])
def test_kegg_annotation_iterator_api(args):
    _ = KEGGAnnotationIterator(*args)


@pytest.mark.parametrize(
    'arguments,url_truth',
    [
        ('argument', 'https://rest.kegg.jp/operation/argument'),
        (['arg1', 'arg2', 'arg3'], 'https://rest.kegg.jp/operation/arg1/arg2/arg3'),
        (['argument'], 'https://rest.kegg.jp/operation/argument'),
    ],
)
def test_kegg_annotation_iterator_kegg_request(monkeypatch, arguments, url_truth):
    truth = '{"sample": "json", "lorem": "ipsum"}'
    cached = []

    def mock_get_cached_file(filename):
        return None

    def mock_cache_file(content, filename):
        assert filename == 'cached_filename.csv'
        assert content == truth
        cached.append(True)

    def mock_get(self, url):
        assert url == url_truth
        return MockResponse(text=truth)

    monkeypatch.setattr(io, 'load_cached_file', mock_get_cached_file)
    monkeypatch.setattr(requests.Session, 'get', mock_get)
    monkeypatch.setattr(io, 'cache_file', mock_cache_file)
    session = get_session(KEGGAnnotationIterator.RETRIES)
    assert KEGGAnnotationIterator._kegg_request(session, 'operation', arguments, 'cached_filename.csv') == (
        truth,
        False,
    )
    assert cached == [True]


def test_kegg_annotation_iterator_kegg_request_cached(monkeypatch):
    truth = {'sample': 'json', 'lorem': 'ipsum'}

    def mock_get_cached_file(filename):
        return truth

    monkeypatch.setattr(io, 'load_cached_file', mock_get_cached_file)
    session = get_session(KEGGAnnotationIterator.RETRIES)
    assert KEGGAnnotationIterator._kegg_request(session, 'operation', 'argument', 'cached_filename.csv') == (
        truth,
        True,
    )


PATHWAY_NAMES_TRUTH = {
    'cel00010': 'Glycolysis / Gluconeogenesis - Caenorhabditis elegans (nematode)',
    'cel00020': 'Citrate cycle (TCA cycle) - Caenorhabditis elegans (nematode)',
    'cel00030': 'Pentose phosphate pathway - Caenorhabditis elegans (nematode)',
    'cel00040': 'Pentose and glucuronate interconversions - Caenorhabditis elegans (nematode)',
    'cel00051': 'Fructose and mannose metabolism - Caenorhabditis elegans (nematode)',
    'cel00052': 'Galactose metabolism - Caenorhabditis elegans (nematode)',
}


def test_kegg_annotation_iterator_get_pathways(monkeypatch):
    truth = (PATHWAY_NAMES_TRUTH, 6)
    organism_code = 'cel'

    def mock_kegg_request(self, session, operation, arguments, cached_filename=None):
        assert operation == 'list'
        assert arguments == ['pathway', organism_code]
        # the pathway-list cache filename must be organism-specific
        assert cached_filename == 'kegg_pathway_list_cel.txt'

        with open('tests/test_files/kegg_pathways.txt') as f:
            return f.read(), True

    monkeypatch.setattr(KEGGAnnotationIterator, '_kegg_request', mock_kegg_request)

    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.organism_code = organism_code
    kegg.session = get_session(kegg.RETRIES)
    assert kegg.get_pathways() == truth


def test_kegg_annotation_iterator_get_pathways_cache_is_per_organism(monkeypatch, tmp_path):
    # Regression for the cross-organism cache collision: two organisms analyzed the same day must
    # not share a pathway-list cache file (otherwise the second loads the first's pathway list).
    # We exercise the real _kegg_request caching against a temp cache dir, mocking only the network.
    monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)

    def make_iter(organism_code, listing):
        kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
        kegg.organism_code = organism_code
        session = MagicMock()
        response = MagicMock()
        response.ok = True
        response.text = listing
        session.get.return_value = response
        kegg.session = session
        return kegg

    worm = make_iter('cel', 'cel00010\tGlycolysis - worm\n')
    names_worm, _ = worm.get_pathways()
    assert names_worm == {'cel00010': 'Glycolysis - worm'}

    human = make_iter('hsa', 'hsa00010\tGlycolysis - human\n')
    names_human, _ = human.get_pathways()
    # if the cache filename weren't organism-specific, this would return the worm listing cached above
    assert names_human == {'hsa00010': 'Glycolysis - human'}


def test_kegg_annotation_iterator_get_compounds(monkeypatch):
    reqs_made = []
    truth = {
        'C00001': 'H2O',
        'C00002': 'ATP',
        'C00003': 'NAD+',
        'C00004': 'NADH',
        'C00005': 'NADPH',
        'C00006': 'NADP+',
        'C00007': 'Oxygen',
        'C00008': 'ADP',
        'C00009': 'Orthophosphate',
        'C00010': 'CoA',
        'C00011': 'CO2',
        'C00012': 'Peptide',
    }

    def mock_kegg_request(session, operation, arguments, cached_filename=None):
        assert operation == 'list'
        assert len(arguments) == 1
        if arguments[0] == 'compound':
            assert cached_filename == KEGGAnnotationIterator.COMPOUND_LIST_CACHED_FILENAME
        else:
            assert cached_filename == KEGGAnnotationIterator.GLYCAN_LIST_CACHED_FILENAME
        reqs_made.append(arguments[0])
        with open('tests/test_files/kegg_compounds.txt') as f:
            return f.read(), True

    monkeypatch.setattr(KEGGAnnotationIterator, '_kegg_request', mock_kegg_request)

    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.session = get_session(kegg.RETRIES)
    res = kegg.get_compounds()
    assert res == truth
    assert sorted(reqs_made) == ['compound', 'glycan']


def are_xml_elements_equal(e1, e2):
    if e1.tag != e2.tag:
        return False
    if e1.text != e2.text:
        return False
    if e1.tail != e2.tail:
        return False
    if e1.attrib != e2.attrib:
        return False
    if len(e1) != len(e2):
        return False
    return all(are_xml_elements_equal(c1, c2) for c1, c2 in zip(e1, e2))


@pytest.mark.parametrize('pathway_id,expected_fname', [('hsa:00001', 'kgml_hsa:00001.xml')])
def test_kegg_annotation_iterator_get_pathway_kgml(monkeypatch, pathway_id, expected_fname):
    pth = 'tests/test_files/test_kgml.xml'
    with open(pth) as f:
        truth = ElementTree.parse(f)

    def mock_kegg_request(session, operation, arguments, cached_filename=None):
        assert operation == 'get'
        assert arguments == [pathway_id, 'kgml']
        assert cached_filename == expected_fname
        with open(pth) as f:
            return f.read(), True

    monkeypatch.setattr(KEGGAnnotationIterator, '_kegg_request', mock_kegg_request)

    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.session = get_session(kegg.RETRIES)
    assert are_xml_elements_equal(kegg.get_pathway_kgml(pathway_id).getroot(), truth.getroot())


def test_kegg_annotation_iterator_get_custom_pathways(monkeypatch):
    truth = {'path:cel00010': None, 'path:cel00030': None, 'path:cel00051': None}

    def mock_kegg_request(self, operation, arguments):
        return 'cel', False

    monkeypatch.setattr(KEGGAnnotationIterator, '_kegg_request', mock_kegg_request)

    kegg = KEGGAnnotationIterator(6239, [i for i in truth.keys()])
    assert kegg.pathway_names == truth


def test_kegg_annotation_iterator_get_pathway_annotations(monkeypatch):
    truth = {
        'cel00010': [
            'Glycolysis / Gluconeogenesis - Caenorhabditis elegans (nematode)',
            {'cel:CELE_F14B4.2', 'cel:CELE_Y87G2A.8', 'cel:CELE_C50F4.2', 'cel:CELE_Y71H10A.1'},
        ],
        'cel00020': [
            'Citrate cycle (TCA cycle) - Caenorhabditis elegans (nematode)',
            {'cel:CELE_T20G5.2', 'cel:CELE_B0365.1', 'cel:CELE_D1005.1'},
        ],
        'cel00030': [
            'Pentose phosphate pathway - Caenorhabditis elegans (nematode)',
            {'cel:CELE_Y87G2A.8', 'cel:CELE_B0035.5'},
        ],
        'cel00040': [
            'Pentose and glucuronate interconversions - Caenorhabditis elegans (nematode)',
            {'cel:CELE_Y105E8B.9', 'cel:CELE_B0310.5', 'cel:CELE_T04H1.7', 'cel:CELE_T04H1.8'},
        ],
        'cel00051': [
            'Fructose and mannose metabolism - Caenorhabditis elegans (nematode)',
            {'cel:CELE_C05C8.7', 'cel:CELE_ZK632.4'},
        ],
        'cel00052': ['Galactose metabolism - Caenorhabditis elegans (nematode)', {'cel:CELE_C01B4.6'}],
    }

    # Annotations are now fetched with a single 'link/<org>/pathway' request instead of a full
    # flat-file 'get' per pathway-chunk. The mock returns the compact 2-column TSV that endpoint
    # produces, and the parsed pathway->gene mapping must match the truth above.
    def mock_kegg_request(self, session, operation, arguments, cached_filename=None):
        assert operation == 'link'
        assert arguments == ['cel', 'pathway']
        with open('tests/test_files/kegg_pathway_gene_links.txt') as f:
            return f.read(), False

    monkeypatch.setattr(KEGGAnnotationIterator, '_kegg_request', mock_kegg_request)
    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.pathway_annotations = None
    kegg.taxon_id = 6239
    kegg.organism_code = 'cel'
    kegg.session = get_session(kegg.RETRIES)
    kegg.pathway_names = PATHWAY_NAMES_TRUTH
    assert {key: [name, ann] for key, name, ann in kegg.get_pathway_annotations()} == truth


@pytest.mark.parametrize(
    'pathway_id,expected',
    [
        ('cel00010', False),
        ('cel00511', False),
        ('hsa04010', False),
        ('cel05010', False),
        ('cel01100', True),
        ('cel01200', True),
        ('cel01210', True),
        ('hsa01240', True),
        ('path:cel01100', True),
        ('path:cel00010', False),
        ('cel01099', False),
        ('cel01300', False),  # just outside the 01100-01299 range
        ('ab101100', True),
        ('ab100010', False),
    ],
)  # organism code ending in a digit must not leak
def test_kegg_annotation_iterator_is_global_or_overview_map(pathway_id, expected):
    assert KEGGAnnotationIterator._is_global_or_overview_map(pathway_id) is expected


def test_kegg_annotation_iterator_get_pathway_annotations_degrades_on_bad_input(monkeypatch):
    # The link response is parsed defensively: blank/short/malformed lines are skipped, and a
    # pathway listed in pathway_names but absent from the links is skipped (not crashed on).
    body = (
        '\n'  # blank line
        'path:cel00010\tcel:CELE_A\n'
        'path:cel00010\tcel:CELE_B\n'
        'just_one_column\n'  # malformed
        'path:cel00052\tcel:CELE_C\n'
    )

    def mock_kegg_request(self, session, operation, arguments, cached_filename=None):
        return body, False

    monkeypatch.setattr(KEGGAnnotationIterator, '_kegg_request', mock_kegg_request)
    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.pathway_annotations = None
    kegg.organism_code = 'cel'
    kegg.session = get_session(kegg.RETRIES)
    # cel00030 is in pathway_names but has no link -> must be skipped, not crash
    kegg.pathway_names = {'cel00010': 'A', 'cel00052': 'B', 'cel00030': 'C'}
    result = {key: ann for key, name, ann in kegg.get_pathway_annotations()}
    assert result == {'cel00010': {'cel:CELE_A', 'cel:CELE_B'}, 'cel00052': {'cel:CELE_C'}}


def test_kegg_annotation_iterator_get_pathway_annotations_empty_response(monkeypatch):
    # An empty body must yield no annotations rather than raising.
    monkeypatch.setattr(
        KEGGAnnotationIterator,
        '_kegg_request',
        lambda self, session, operation, arguments, cached_filename=None: ('', False),
    )
    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.pathway_annotations = None
    kegg.organism_code = 'cel'
    kegg.session = get_session(kegg.RETRIES)
    kegg.pathway_names = {'cel00010': 'A'}
    assert list(kegg.get_pathway_annotations()) == []


def test_kegg_annotation_iterator_get_pathways_excludes_global_overview_maps(monkeypatch):
    # get_pathways must drop KEGG's global/overview maps (01100-01299) -- a ~thousand-gene
    # "Metabolic pathways" term is not a specific enrichment result and only inflates FDR.
    listing = (
        'cel00010\tGlycolysis / Gluconeogenesis\n'
        'cel01100\tMetabolic pathways\n'
        'cel00052\tGalactose metabolism\n'
        'cel01200\tCarbon metabolism\n'
    )

    def mock_kegg_request(self, session, operation, arguments, cached_filename=None):
        assert operation == 'list'
        assert arguments == ['pathway', 'cel']
        return listing, True

    monkeypatch.setattr(KEGGAnnotationIterator, '_kegg_request', mock_kegg_request)
    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.organism_code = 'cel'
    kegg.session = get_session(kegg.RETRIES)
    pathway_names, n_annotations = kegg.get_pathways()
    assert pathway_names == {'cel00010': 'Glycolysis / Gluconeogenesis', 'cel00052': 'Galactose metabolism'}
    assert n_annotations == 2


def test_kegg_annotation_iterator_get_pathway_annotations_cached():
    annotation = {'a': 1, 'b': 2, 'c': 3}
    names = {'a': 'namea', 'b': 'nameb', 'c': 'namec'}
    truth = {'a': ['namea', 1], 'b': ['nameb', 2], 'c': ['namec', 3]}
    kegg = KEGGAnnotationIterator.__new__(KEGGAnnotationIterator)
    kegg.pathway_annotations = annotation
    kegg.pathway_names = names
    assert {key: [name, ann] for key, name, ann in kegg.get_pathway_annotations()} == truth


@pytest.mark.parametrize('taxon_id,truth', [(6239, 'cel'), (270351, 'maqu'), (9606, 'hsa'), (6238, 'cbr')])
def test_kegg_annotation_iterator_get_kegg_organism_code(taxon_id, truth):
    session = get_session(KEGGAnnotationIterator.RETRIES)
    assert KEGGAnnotationIterator.get_kegg_organism_code(taxon_id, session) == truth


class MockProcess:
    def __init__(self, returncode: int):
        self.stdout = [b'things', b'to', b'print']
        self.stderr = [b'more', b'things']
        self.returncode = returncode

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        return

    def wait(self):
        return


@pytest.mark.parametrize('stdout', [True, False])
@pytest.mark.parametrize('stderr', [True, False])
def test_run_subprocess(stdout, stderr):
    run_subprocess(['python3', '--version'], stdout, stderr)


@pytest.mark.parametrize(
    'this_version,response,expected',
    [
        ('3.0.0', MockResponse(status_code=503), False),
        ('3.0.0', MockResponse(text='{"info":{"author":"Guy Teichman","version":"3.1.0"}}'), True),
        ('3.1.1', MockResponse(text='{"info":{"author":"Guy Teichman","version":"3.1.0"}}'), False),
        ('3.1.1', MockResponse(text='{"info":{"author":"Guy Teichman","version":"3.1.1"}}'), False),
    ],
)
def test_is_rnalysis_outdated(monkeypatch, this_version, response, expected):
    monkeypatch.setattr(requests, 'get', lambda *args, **kwargs: response)
    monkeypatch.setattr(io, '__version__', this_version)
    assert is_rnalysis_outdated() == expected


def test_is_rnalysis_outdated_passes_timeout(monkeypatch):
    calls = []

    def mock_get(*args, **kwargs):
        calls.append(kwargs)
        return MockResponse(text='{"info":{"version":"3.1.0"}}')

    monkeypatch.setattr(requests, 'get', mock_get)
    monkeypatch.setattr(io, '__version__', '3.0.0')
    assert is_rnalysis_outdated() is True
    assert len(calls) == 1
    assert calls[0].get('timeout') is not None


@pytest.mark.parametrize(
    'exc',
    [
        requests.exceptions.Timeout,
        requests.exceptions.ConnectTimeout,
        requests.exceptions.ReadTimeout,
        requests.exceptions.ConnectionError,
        requests.exceptions.HTTPError,
        requests.exceptions.TooManyRedirects,
        requests.exceptions.SSLError,
        ConnectionError,
    ],
)
def test_is_rnalysis_outdated_network_error(monkeypatch, exc):
    def mock_get(*args, **kwargs):
        raise exc('simulated network failure')

    monkeypatch.setattr(requests, 'get', mock_get)
    monkeypatch.setattr(io, '__version__', '3.0.0')
    assert is_rnalysis_outdated() is False


@pytest.mark.parametrize(
    'text',
    [
        '<html><body>Please log in to the hotel Wi-Fi</body></html>',  # captive portal
        '',
        '{"info":{"author":"Guy Teichman"}}',  # missing version key
        '{"releases":{}}',  # missing info key
        '[]',  # wrong JSON type
        'null',
        '{"info":null}',
        '{"info":{"version":null}}',
        '{"info":{"version":42}}',
        '{"info":{"version":"4.0.0rc1"}}',  # non-numeric version string
        '{"info":{"version":"not a version"}}',
    ],
)
def test_is_rnalysis_outdated_malformed_response(monkeypatch, text):
    monkeypatch.setattr(requests, 'get', lambda *args, **kwargs: MockResponse(text=text))
    monkeypatch.setattr(io, '__version__', '3.0.0')
    assert is_rnalysis_outdated() is False


@pytest.mark.parametrize(
    'path,expected',
    [
        ('tests/test_files/test_fastqs/outdir/paired_1_trimmed_truth.fastq.gz', 95),
        ('tests/test_files/test_fastqs/outdir/test_fastq_trimmed_truth.fastq.gz', 7396),
    ],
)
def test_get_gunzip_size(path, expected):
    res = get_gunzip_size(path)
    assert res == expected


@pytest.mark.parametrize(
    'item, filename',
    [
        (pl.DataFrame({'A': [1, 2], 'B': [3, 4]}), 'test1.csv'),
        ({'gene1', 'gene2', 'gene3'}, 'test2.txt'),
        ('this is a test', 'test3.txt'),
        (plt.figure(), 'test4.png'),
    ],
)
def test_cache_gui_file(item, filename):
    try:
        cache_gui_file(item, filename)
        # Check if the file is created
        assert Path(get_gui_cache_dir(), filename).exists()
    finally:
        # Clean up after the test
        if Path(get_gui_cache_dir(), filename).exists():
            Path(get_gui_cache_dir(), filename).unlink()


@pytest.mark.parametrize(
    'item, filename, load_as_obj, expected_output',
    [
        (
            pl.DataFrame({'': ['h', 'i', 'j'], 'a': [1, 2, 3], 'b': [4, 5, 6]}),
            'test.csv',
            True,
            pl.DataFrame({'': ['h', 'i', 'j'], 'a': [1, 2, 3], 'b': [4, 5, 6]}),
        ),
        ({'apple', 'banana', 'cherry'}, 'test.txt', True, {'apple', 'banana', 'cherry'}),
        ('test', 'test.txt', True, {'test'}),
        ('test123', 'test.txt', False, b'test123'),
        (pl.DataFrame({'a': [1, 2, 3], 'b': [4, 5, 6]}), 'test.csv', False, b'a,b\n1,4\n2,5\n3,6\n'),
        (
            {'apple', 'banana', 'cherry'},
            'test.txt',
            False,
            bytes('\n'.join({'apple', 'banana', 'cherry'}), encoding='utf-8'),
        ),
        ('test', 'test.txt', False, b'test'),
    ],
)
def test_load_cached_gui_file(item, filename, load_as_obj, expected_output):
    directory = get_gui_cache_dir()
    if not directory.exists():
        directory.mkdir(parents=True)
    path = directory.joinpath(filename)

    try:
        cache_gui_file(item, filename)
        res = load_cached_gui_file(filename, load_as_obj)
        if isinstance(res, pl.DataFrame):
            assert res.equals(item)
        elif isinstance(res, bytes):
            assert res.replace(b'\r', b'') == expected_output
        else:
            assert res == expected_output
    finally:
        if os.path.exists(path):
            os.remove(path)


@pytest.fixture
def gui_cache_writer():
    """Register a fresh single-worker GUI cache-write queue for a test, then tear it down.

    Mirrors how MainWindow owns the queue for the GUI's lifetime. Without a registered queue,
    ``cache_gui_file`` writes synchronously instead (see the no-writer test below).
    """
    writer = io.GuiCacheWriteQueue()
    io.set_active_gui_cache_writer(writer)
    try:
        yield writer
    finally:
        io.set_active_gui_cache_writer(None)
        writer.shutdown(wait=True)


def test_cache_gui_file_parquet_roundtrip_after_flush(gui_cache_writer):
    filename = 'test_async_roundtrip.parquet'
    df = pl.DataFrame({'a': [1, 2, 3], 'b': [4, 5, 6]})
    path = Path(get_gui_cache_dir(), filename)
    try:
        cache_gui_file(df, filename)
        flush_gui_cache_writes()
        assert path.exists()
        assert load_table(path).equals(df)
        # the read path flushes on its own, so it must see the fully-written frame
        assert load_cached_gui_file(filename).equals(df)
    finally:
        if path.exists():
            path.unlink()


def test_cache_gui_file_routes_to_registered_writer(gui_cache_writer):
    filename = 'test_async_tracked.parquet'
    df = pl.DataFrame({'a': [1, 2, 3]})
    path = Path(get_gui_cache_dir(), filename)
    try:
        cache_gui_file(df, filename)
        # a real handle is retained on the registered queue (not fire-and-forget), so it can be awaited
        assert path in gui_cache_writer._futures
        flush_gui_cache_writes()
        assert path not in gui_cache_writer._futures
    finally:
        if path.exists():
            path.unlink()


def test_cache_gui_file_writes_synchronously_without_writer():
    io.set_active_gui_cache_writer(None)  # no GUI running -> writes happen synchronously, no thread
    filename = 'test_sync_write.parquet'
    df = pl.DataFrame({'a': [1, 2, 3]})
    path = Path(get_gui_cache_dir(), filename)
    try:
        cache_gui_file(df, filename)
        assert path.exists()  # fully written before cache_gui_file returns; no flush needed
        assert load_table(path).equals(df)
        flush_gui_cache_writes()  # harmless no-op when no queue is registered
    finally:
        if path.exists():
            path.unlink()


def test_cache_gui_file_parquet_last_write_wins(gui_cache_writer):
    filename = 'test_async_order.parquet'
    path = Path(get_gui_cache_dir(), filename)
    first = pl.DataFrame({'a': [1]})
    second = pl.DataFrame({'a': [999]})
    try:
        cache_gui_file(first, filename)
        cache_gui_file(second, filename)
        flush_gui_cache_writes()
        assert load_table(path).equals(second)
    finally:
        if path.exists():
            path.unlink()


def test_flush_gui_cache_writes_reraises_write_errors(gui_cache_writer):
    df = pl.DataFrame({'a': [1, 2, 3]})
    # parent directory does not exist -> the background sink raises, which must not be swallowed
    bad_path = Path(get_gui_cache_dir(), 'no_such_subdir', 'x.parquet')
    gui_cache_writer.submit(df, bad_path)
    with pytest.raises(Exception):
        flush_gui_cache_writes()


def test_flush_surfaces_error_from_superseded_write(gui_cache_writer, monkeypatch):
    # an earlier failed write to a path must still surface at the barrier even when a later write to
    # the same path was queued before the flush (guards against dropping the superseded future).
    path = Path(get_gui_cache_dir(), 'superseded.parquet')
    calls = {'n': 0}

    def flaky(item, file_path):
        calls['n'] += 1
        if calls['n'] == 1:
            raise ValueError('first write failed')

    monkeypatch.setattr(io, '_perform_cache_write', flaky)
    gui_cache_writer.submit(pl.DataFrame({'a': [1]}), path)  # fails
    gui_cache_writer.submit(pl.DataFrame({'a': [2]}), path)  # succeeds, same path
    with pytest.raises(ValueError, match='first write failed'):
        flush_gui_cache_writes()


def test_clear_gui_cache_flushes_pending_writes(monkeypatch):
    calls = []
    monkeypatch.setattr(io, 'flush_gui_cache_writes', lambda *a, **k: calls.append((a, k)))
    clear_gui_cache()
    assert calls, 'clear_gui_cache must flush pending writes before deleting the cache dir'


def test_load_cached_gui_file_flushes_pending_writes(monkeypatch):
    calls = []
    monkeypatch.setattr(io, 'flush_gui_cache_writes', lambda *a, **k: calls.append((a, k)))
    load_cached_gui_file('some_missing_file.parquet')
    assert calls, 'load_cached_gui_file must flush the pending write for the file before reading it'


def test_save_session_flushes_before_moving_files(monkeypatch, tmp_path):
    order = []
    monkeypatch.setattr(io, 'flush_gui_cache_writes', lambda *a, **k: order.append('flush'))
    mgr = GUISessionManager(tmp_path.joinpath('sess.rnal'))
    monkeypatch.setattr(mgr, '_prepare_session_folder', lambda: None)
    monkeypatch.setattr(mgr, '_save_report_files_to_session', lambda *a, **k: order.append('save_report_files'))
    monkeypatch.setattr(mgr, '_create_session_data', lambda *a, **k: {})
    monkeypatch.setattr(mgr, '_save_files_to_session', lambda *a, **k: order.append('save_files'))
    monkeypatch.setattr(mgr, '_save_pipelines_to_session', lambda *a, **k: None)
    monkeypatch.setattr(mgr, '_write_session_data_to_file', lambda *a, **k: None)
    monkeypatch.setattr(mgr, '_archive_session_folder', lambda: None)
    mgr.save_session([], [], {}, {})
    assert order and order[0] == 'flush', 'save_session must flush before moving/copying cache files'
    assert 'save_files' in order


# --- session save/load robustness ---------------------------------------------------------------
# A session file is the record of a scientist's multi-hour analysis: overwriting one must never
# destroy the previous file before its replacement exists, loading one must never modify the
# user's file, and a broken session file is user-facing breakage - not an internal-bug report.


def _write_broken_session(path: Path, session_data: dict, extra_files: dict = None):
    """Build a .rnal archive whose session_data.yaml references files that are not in it."""
    with zipfile.ZipFile(path, 'w') as archive:
        archive.writestr('session_data.yaml', yaml.safe_dump(session_data))
        for name, content in (extra_files or {}).items():
            archive.writestr(name, content)


def _broken_session_data(version: str = '3.2.2') -> dict:
    return {
        'files': {'missing_table.parquet': ('my table', 'CountFilter', {}, 1)},
        'pipelines': {},
        'metadata': {
            'creation_time': '2022/12/01, 16:47:40',
            'name': 'broken',
            'n_tabs': 1,
            'n_pipelines': 0,
            'tab_order': ['missing_table.parquet'],
            'rnalysis_version': version,
        },
        'session_report_data': {'report': None, 'item_paths': {}},
    }


@pytest.mark.unit
def test_save_session_replaces_existing_file_and_leaves_no_temp_files(tmp_path):
    target = tmp_path.joinpath('sess.rnal')
    target.write_bytes(b'previous session contents')

    GUISessionManager(target).save_session([], [], None, {})

    assert zipfile.is_zipfile(target)
    assert [pth.name for pth in tmp_path.iterdir()] == ['sess.rnal']

    file_data, pipeline_data, report = GUISessionManager(target).load_session()
    assert file_data == []
    assert pipeline_data == []
    assert report is None


@pytest.mark.unit
def test_save_and_load_session_round_trip(tmp_path):
    target = tmp_path.joinpath('roundtrip.rnal')
    table = pl.DataFrame({'genes': ['WBGene00000001', 'WBGene00000002'], 'cond1': [1, 2]})
    cache_gui_file(table, 'roundtrip_table.parquet')
    report_file = Path('roundtrip_report_item.txt')
    get_gui_cache_dir().joinpath(report_file).write_text('report item contents')

    file_data = [
        FileData(
            filename='roundtrip_table.parquet',
            item_name='my table',
            item_type='CountFilter',
            item_property={},
            item_id=3,
        )
    ]
    pipeline_data = [PipelineData(name='My Pipeline', content='filter_type: countfilter\nfunctions: []\nparams: []\n')]

    try:
        GUISessionManager(target).save_session(file_data, pipeline_data, {'nodes': {}}, {'3': report_file})
        loaded_files, loaded_pipelines, report = GUISessionManager(target).load_session()

        assert [file.filename for file in loaded_files] == ['roundtrip_table.parquet']
        assert loaded_files[0].item_name == 'my table'
        assert loaded_files[0].item_type == 'CountFilter'
        assert loaded_files[0].item_id == 3
        assert loaded_files[0].obj.equals(table)
        assert loaded_pipelines == pipeline_data
        assert report == {'nodes': {}}
        assert get_gui_cache_dir().joinpath(report_file).read_text() == 'report item contents'
        assert [pth.name for pth in tmp_path.iterdir()] == ['roundtrip.rnal']
    finally:
        get_gui_cache_dir().joinpath(report_file).unlink(missing_ok=True)
        get_gui_cache_dir().joinpath('roundtrip_table.parquet').unlink(missing_ok=True)


@pytest.mark.unit
def test_save_session_over_a_stale_session_directory(tmp_path):
    # a crash under a pre-4.3.0 RNAlysis left a half-built <name>.rnal *directory* behind;
    # saving over one must still work, since os.replace cannot overwrite a directory
    target = tmp_path.joinpath('sess.rnal')
    target.mkdir()
    target.joinpath('leftover.parquet').write_text('leftover from a crashed save')

    GUISessionManager(target).save_session([], [], None, {})

    assert target.is_file()
    assert zipfile.is_zipfile(target)
    assert [pth.name for pth in tmp_path.iterdir()] == ['sess.rnal']


@pytest.mark.unit
def test_save_session_flushes_the_archive_to_disk_before_replacing(monkeypatch, tmp_path):
    # os.replace only makes the directory-entry swap atomic - the replacement's contents must
    # already be on disk, or a power loss can leave a session file that was never written
    order = []
    real_fsync = os.fsync
    real_replace = os.replace

    monkeypatch.setattr(os, 'fsync', lambda fd: (order.append('fsync'), real_fsync(fd))[1])
    monkeypatch.setattr(os, 'replace', lambda src, dst: (order.append('replace'), real_replace(src, dst))[1])

    GUISessionManager(tmp_path.joinpath('sess.rnal')).save_session([], [], None, {})

    assert order == ['fsync', 'replace']


@pytest.mark.unit
def test_save_and_load_session_with_a_relative_path(monkeypatch, tmp_path):
    # shutil.make_archive temporarily changes the working directory, so the staging paths must not
    # depend on it
    monkeypatch.chdir(tmp_path)

    GUISessionManager('relative_sess.rnal').save_session([], [], None, {})

    assert zipfile.is_zipfile(tmp_path.joinpath('relative_sess.rnal'))
    assert [pth.name for pth in tmp_path.iterdir()] == ['relative_sess.rnal']
    assert GUISessionManager('relative_sess.rnal').load_session() == ([], [], None)


@pytest.mark.unit
def test_save_session_failure_leaves_the_existing_session_file_intact(monkeypatch, tmp_path):
    target = tmp_path.joinpath('sess.rnal')
    target.write_bytes(b'previous session contents')

    def failing_make_archive(*args, **kwargs):
        raise OSError('No space left on device')

    monkeypatch.setattr(shutil, 'make_archive', failing_make_archive)

    with pytest.raises(OSError):
        GUISessionManager(target).save_session([], [], None, {})

    assert target.read_bytes() == b'previous session contents'
    assert [pth.name for pth in tmp_path.iterdir()] == ['sess.rnal'], 'save must clean up its temporary files'


@pytest.mark.unit
def test_save_session_failure_before_archiving_leaves_the_existing_session_file_intact(monkeypatch, tmp_path):
    target = tmp_path.joinpath('sess.rnal')
    target.write_bytes(b'previous session contents')

    mgr = GUISessionManager(target)
    monkeypatch.setattr(mgr, '_write_session_data_to_file', Mock(side_effect=PermissionError('access denied')))

    with pytest.raises(PermissionError):
        mgr.save_session([], [], None, {})

    assert target.read_bytes() == b'previous session contents'
    assert [pth.name for pth in tmp_path.iterdir()] == ['sess.rnal'], 'save must clean up its temporary files'


@pytest.mark.unit
def test_load_session_does_not_rename_the_session_file(monkeypatch, tmp_path):
    target = tmp_path.joinpath('sess.rnal')
    GUISessionManager(target).save_session([], [], None, {})

    def no_renames(*args, **kwargs):
        raise AssertionError("loading a session must not rename the user's session file")

    monkeypatch.setattr(Path, 'rename', no_renames)
    monkeypatch.setattr(os, 'rename', no_renames)

    file_data, pipeline_data, report = GUISessionManager(target).load_session()
    assert file_data == []
    assert pipeline_data == []


@pytest.mark.unit
def test_load_session_from_a_read_only_file(tmp_path):
    target = tmp_path.joinpath('sess.rnal')
    GUISessionManager(target).save_session([], [], None, {})
    contents_before = target.read_bytes()
    os.chmod(target, stat.S_IREAD)

    try:
        file_data, pipeline_data, report = GUISessionManager(target).load_session()
    finally:
        os.chmod(target, stat.S_IREAD | stat.S_IWRITE)

    assert file_data == []
    assert pipeline_data == []
    assert target.read_bytes() == contents_before


@pytest.mark.unit
def test_load_session_missing_file_raises_file_not_found(tmp_path):
    with pytest.raises(FileNotFoundError) as err:
        GUISessionManager(tmp_path.joinpath('no_such_session.rnal')).load_session()
    assert 'no_such_session.rnal' in str(err.value)


@pytest.mark.unit
def test_load_session_not_an_archive_reports_corrupt_session(tmp_path):
    target = tmp_path.joinpath('corrupt.rnal')
    target.write_bytes(b'this is not a zip archive at all')

    with pytest.raises(CorruptSessionError) as err:
        GUISessionManager(target).load_session()
    assert 'corrupt or incomplete' in str(err.value)
    assert not isinstance(err.value, InternalError)


@pytest.mark.unit
def test_load_session_truncated_archive_reports_corrupt_session(tmp_path):
    target = tmp_path.joinpath('truncated.rnal')
    GUISessionManager(target).save_session([], [], None, {})
    contents = target.read_bytes()
    target.write_bytes(contents[: len(contents) // 2])

    with pytest.raises(CorruptSessionError) as err:
        GUISessionManager(target).load_session()
    assert 'corrupt or incomplete' in str(err.value)


@pytest.mark.unit
def test_load_session_without_session_data_reports_corrupt_session(tmp_path):
    target = tmp_path.joinpath('no_session_data.rnal')
    with zipfile.ZipFile(target, 'w') as archive:
        archive.writestr('some_table.parquet', 'not really a table')

    with pytest.raises(CorruptSessionError) as err:
        GUISessionManager(target).load_session()
    assert 'corrupt or incomplete' in str(err.value)


@pytest.mark.unit
def test_load_session_missing_data_file_reports_corrupt_session_with_version(tmp_path):
    target = tmp_path.joinpath('broken.rnal')
    _write_broken_session(target, _broken_session_data('3.2.2'))

    with pytest.raises(CorruptSessionError) as err:
        GUISessionManager(target).load_session()
    message = str(err.value)
    assert 'corrupt or incomplete' in message
    assert 'missing_table.parquet' in message
    assert '3.2.2' in message
    assert not isinstance(err.value, InternalError)


@pytest.mark.unit
def test_load_session_missing_pipeline_file_reports_corrupt_session_with_version(tmp_path):
    target = tmp_path.joinpath('broken_pipeline.rnal')
    session_data = _broken_session_data('4.0.0')
    session_data['files'] = {}
    session_data['metadata']['tab_order'] = []
    session_data['pipelines'] = {'pipeline_0.yaml': 'My Pipeline'}
    _write_broken_session(target, session_data)

    with pytest.raises(CorruptSessionError) as err:
        GUISessionManager(target).load_session()
    message = str(err.value)
    assert 'corrupt or incomplete' in message
    assert 'pipeline_0.yaml' in message
    assert '4.0.0' in message


@pytest.mark.unit
def test_load_session_leaves_no_extracted_leftovers_on_failure(tmp_path):
    target = tmp_path.joinpath('broken_cleanup.rnal')
    _write_broken_session(target, _broken_session_data())

    with pytest.raises(CorruptSessionError):
        GUISessionManager(target).load_session()
    assert not get_gui_cache_dir().joinpath(target.stem).exists()


def test_get_next_link():
    headers = {'Link': '<https://www.rest.uniprot.org/next-batch>; rel="next"'}
    result = GeneIDTranslator.get_next_link(headers)
    assert result == 'https://www.rest.uniprot.org/next-batch'


def test_combine_batches_json():
    all_results = {'results': [], 'failedIds': []}
    batch_results = {'results': [{'accession': 'P29307', 'identifier': '7157'}], 'failedIds': []}
    file_format = 'json'
    assert GeneIDTranslator.combine_batches(all_results, batch_results, file_format) == {
        'results': [{'accession': 'P29307', 'identifier': '7157'}],
        'failedIds': [],
    }


def test_combine_batches_tsv():
    all_results = ['accession\tannotation_score', 'P12345\t1.0']
    batch_results = ['accession\tannotation_score', 'Q67890\t0.8', 'P12355\t1.0']
    file_format = 'tsv'
    combined_results = GeneIDTranslator.combine_batches(all_results, batch_results, file_format)
    assert combined_results == ['accession\tannotation_score', 'P12345\t1.0', 'Q67890\t0.8', 'P12355\t1.0']


def test_combine_batches_other():
    all_results = 'some text'
    batch_results = 'more text'
    file_format = 'unknown'
    combined_results = GeneIDTranslator.combine_batches(all_results, batch_results, file_format)
    assert combined_results == 'some textmore text'


def test_decode_results_json():
    response_mock = MagicMock(spec=requests.Response)
    response_mock.text = '{"id": 1, "name": "John"}'
    response_mock.json.return_value = {'id': 1, 'name': 'John'}

    result = GeneIDTranslator.decode_results(response_mock, 'json')
    assert result == {'id': 1, 'name': 'John'}


def test_decode_results_tsv():
    response_mock = MagicMock(spec=requests.Response)
    response_mock.text = 'id\tname\n1\tJohn\n2\tJane\n'

    result = GeneIDTranslator.decode_results(response_mock, 'tsv')
    assert result == ['id\tname', '1\tJohn', '2\tJane']


def test_decode_results_with_invalid_file_format():
    response_mock = MagicMock(spec=requests.Response)
    response_mock.text = 'Invalid format'

    result = GeneIDTranslator.decode_results(response_mock, 'csv')
    assert result == 'Invalid format'


def test_check_id_mapping_results_ready_with_results():
    with requests_mock.Mocker() as m:
        # Mock the response from the server
        m.get('https://rest.uniprot.org/idmapping/status/123', json={'results': ['content']})
        # Call the function
        session = requests.Session()
        ready = GeneIDTranslator.check_id_mapping_results_ready(session, '123', 0.1)
        # Check the result
        assert ready


def test_check_id_mapping_results_ready_with_failed_ids():
    with requests_mock.Mocker() as m:
        # Mock the response from the server
        m.get('https://rest.uniprot.org/idmapping/status/123', json={'failedIds': ['content']})
        # Call the function
        session = requests.Session()
        ready = GeneIDTranslator.check_id_mapping_results_ready(session, '123', 0.1)
        # Check the result
        assert ready


def test_check_id_mapping_results_ready_running():
    with requests_mock.Mocker() as m:
        # Mock the response from the server
        count = 0

        def request_callback(request, context):
            nonlocal count
            count += 1
            if count < 5:
                return {'jobStatus': 'RUNNING'}
            else:
                return {'results': ['data'], 'status_code': 200}

        m.get('https://rest.uniprot.org/idmapping/status/123', json=request_callback)

        # Call the function
        session = requests.Session()
        ready = GeneIDTranslator.check_id_mapping_results_ready(session, '123', 0.1)
        # Check the result
        assert ready
        assert count == 5


def test_check_id_mapping_results_ready_error():
    with requests_mock.Mocker() as m:
        # A 200 response whose jobStatus is a terminal non-success status (ERROR) must raise the
        # typed IDMappingJobFailedError -- not a bare Exception -- so callers (get_mapping_results)
        # can catch it specifically and degrade gracefully instead of crashing (note
        # check_id_mapping_results_ready's signature is (session, job_id, polling_interval)).
        m.get('https://rest.uniprot.org/idmapping/status/123', json={'jobStatus': 'ERROR'})

        session = requests.Session()

        with pytest.raises(IDMappingJobFailedError, match='ERROR'):
            GeneIDTranslator.check_id_mapping_results_ready(session, '123', 0.1)


def test_check_id_mapping_results_ready_retries_transient_400(monkeypatch):
    # UniProt's idmapping status endpoint intermittently returns a transient HTTP 400 when the
    # job is polled before it is fully registered, or when the service is under load (e.g. many
    # parallel CI jobs hitting it at once). Such 400s clear on a retry, so the poll must not
    # hard-fail on the first one.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)  # don't actually wait
    with requests_mock.Mocker() as m:
        adapter = m.get(
            'https://rest.uniprot.org/idmapping/status/123',
            [{'status_code': 400}, {'status_code': 400}, {'json': {'results': ['content']}}],
        )
        session = requests.Session()
        ready = GeneIDTranslator.check_id_mapping_results_ready(session, '123', 0.1)
        assert ready
        assert adapter.call_count == 3  # two 400s were retried, then the success was used


def test_check_id_mapping_results_ready_retries_up_to_the_bound_then_succeeds(monkeypatch):
    # A success on the very last allowed attempt must still be honoured (pins the retry bound from
    # below: STATUS_POLL_MAX_RETRIES retries -> STATUS_POLL_MAX_RETRIES + 1 total attempts, the last
    # one here being the success).
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    responses = [{'status_code': 400}] * GeneIDTranslator.STATUS_POLL_MAX_RETRIES + [{'json': {'results': ['x']}}]
    with requests_mock.Mocker() as m:
        adapter = m.get('https://rest.uniprot.org/idmapping/status/123', responses)
        session = requests.Session()
        ready = GeneIDTranslator.check_id_mapping_results_ready(session, '123', 0.1)
        assert ready
        assert adapter.call_count == GeneIDTranslator.STATUS_POLL_MAX_RETRIES + 1


def test_check_id_mapping_results_ready_persistent_400_raises(monkeypatch):
    # A 400 that never clears is a genuine error and must still surface after a *bounded* number of
    # retries (pins the bound from above: exactly MAX_RETRIES+1 attempts, no infinite loop).
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        adapter = m.get('https://rest.uniprot.org/idmapping/status/123', status_code=400)
        session = requests.Session()
        with pytest.raises(requests.exceptions.HTTPError):
            GeneIDTranslator.check_id_mapping_results_ready(session, '123', 0.1)
        assert adapter.call_count == GeneIDTranslator.STATUS_POLL_MAX_RETRIES + 1


def test_check_id_mapping_results_ready_uses_adaptive_backoff(monkeypatch):
    # A UniProt idmapping job is usually ready within a fraction of a second (measured sub-second),
    # so a flat multi-second poll interval spends most of its time asleep on a finished job. While
    # the job is still RUNNING the wait must grow adaptively from a small initial interval, doubling
    # up to the caller's interval as a cap, instead of sleeping the full interval on every poll.
    sleeps = []
    monkeypatch.setattr(io.time, 'sleep', lambda seconds: sleeps.append(seconds))
    with requests_mock.Mocker() as m:
        count = 0

        def request_callback(request, context):
            nonlocal count
            count += 1
            # four RUNNING polls, then results -> four adaptive sleeps
            return {'jobStatus': 'RUNNING'} if count < 5 else {'results': ['data']}

        m.get('https://rest.uniprot.org/idmapping/status/123', json=request_callback)
        ready = GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), '123', 3.0)

    assert ready
    assert sleeps == [0.25, 0.5, 1.0, 2.0]


def test_check_id_mapping_results_ready_waiting_message_is_not_misleading(monkeypatch, capsys):
    # While a UniProt idmapping job is still RUNNING the poll loop prints a status line every poll. It
    # must read as "we are waiting on UniProt", not "Retrying in Ns" -- the latter reads like a failed
    # request being retried and has made users think the mapping is erroring when it is only slow on
    # UniProt's side (idmapping job latency is server-side and can reach minutes). The line must still
    # name UniProt and disclose when the next check happens.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)  # don't actually wait
    with requests_mock.Mocker() as m:
        count = 0

        def request_callback(request, context):
            nonlocal count
            count += 1
            return {'jobStatus': 'RUNNING'} if count < 4 else {'results': ['data']}

        m.get('https://rest.uniprot.org/idmapping/status/123', json=request_callback)
        ready = GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), '123', 3.0, verbose=True)

    out = capsys.readouterr().out
    assert ready
    assert 'Retrying' not in out  # the misleading wording is gone
    assert 'UniProt' in out  # it's clear who we're waiting on
    assert '0.25' in out  # the next-check interval (first backoff step) is still disclosed


def test_check_id_mapping_results_ready_silent_when_not_verbose(monkeypatch, capsys):
    # verbose=False must suppress the per-poll waiting line entirely.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        count = 0

        def request_callback(request, context):
            nonlocal count
            count += 1
            return {'jobStatus': 'RUNNING'} if count < 4 else {'results': ['data']}

        m.get('https://rest.uniprot.org/idmapping/status/123', json=request_callback)
        GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), '123', 3.0, verbose=False)

    assert capsys.readouterr().out == ''


def _fake_monotonic_clock(monkeypatch):
    """Patch io.time.sleep/monotonic with a fake clock: sleep(x) advances the clock by x instead of
    actually blocking, and monotonic() reads it back. Keeps timeout-loop tests fast, deterministic,
    and accurate to production (which measures elapsed time via time.monotonic(), not accumulated
    sleep args -- see check_id_mapping_results_ready)."""
    now = [0.0]
    monkeypatch.setattr(io.time, 'monotonic', lambda: now[0])
    monkeypatch.setattr(io.time, 'sleep', lambda seconds: now.__setitem__(0, now[0] + seconds))
    return now


def test_check_id_mapping_results_ready_times_out_when_job_never_ready(monkeypatch):
    # A UniProt job stuck in RUNNING must not hang the analysis forever: after JOB_READY_TIMEOUT worth
    # of elapsed (wall-clock) time, the loop raises IDMappingTimeoutError instead of looping without
    # end. The fake clock advances exactly as far as the loop's own sleep calls, so this stays fast.
    _fake_monotonic_clock(monkeypatch)
    monkeypatch.setattr(GeneIDTranslator, 'JOB_READY_TIMEOUT', 5.0)
    with requests_mock.Mocker() as m:
        adapter = m.get('https://rest.uniprot.org/idmapping/status/123', json={'jobStatus': 'RUNNING'})
        with pytest.raises(IDMappingTimeoutError):
            GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), '123', 3.0, verbose=False)
    # it polled a few times then gave up -- bounded, not infinite
    assert 2 <= adapter.call_count < 20


def test_check_id_mapping_results_ready_does_not_time_out_a_job_that_finishes_in_time(monkeypatch):
    # A job that is slow but finishes before the bound must still succeed -- the timeout is a hang-guard
    # and must never pre-empt a legitimately-completing job.
    _fake_monotonic_clock(monkeypatch)
    monkeypatch.setattr(GeneIDTranslator, 'JOB_READY_TIMEOUT', 1000.0)  # generous
    with requests_mock.Mocker() as m:
        count = 0

        def request_callback(request, context):
            nonlocal count
            count += 1
            return {'jobStatus': 'RUNNING'} if count < 8 else {'results': ['data']}

        m.get('https://rest.uniprot.org/idmapping/status/123', json=request_callback)
        ready = GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), '123', 3.0, verbose=False)
    assert ready


@pytest.mark.unit
def test_get_id_mapping_results_link_retries_transient_400(monkeypatch):
    # The /idmapping/details/ endpoint shares the same transient-400 failure mode as /status/
    # (a valid jobId briefly 400s under load / before registration completes), so it must retry
    # instead of hard-failing on the first 400 -- otherwise the whole mapping fails on a blip that
    # lands on details/ instead of status/.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    redirect = 'https://rest.uniprot.org/idmapping/uniprotkb/results/123'
    with requests_mock.Mocker() as m:
        adapter = m.get(
            'https://rest.uniprot.org/idmapping/details/123',
            [{'status_code': 400}, {'status_code': 400}, {'json': {'redirectURL': redirect}}],
        )
        link = GeneIDTranslator.get_id_mapping_results_link(requests.Session(), '123')
        assert link == redirect
        assert adapter.call_count == 3  # two 400s retried, then the success used


@pytest.mark.unit
def test_get_id_mapping_results_link_persistent_400_raises_bounded(monkeypatch):
    # a details/ 400 that never clears must still surface after exactly the bounded number of
    # attempts (no infinite loop), same contract as the status/ poll
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        adapter = m.get('https://rest.uniprot.org/idmapping/details/123', status_code=400)
        with pytest.raises(requests.exceptions.HTTPError):
            GeneIDTranslator.get_id_mapping_results_link(requests.Session(), '123')
        assert adapter.call_count == GeneIDTranslator.STATUS_POLL_MAX_RETRIES + 1


@pytest.mark.unit
def test_idmapping_400_backoff_is_capped(monkeypatch):
    # with the widened retry bound, an unclamped exponential backoff would schedule very long
    # single sleeps (e.g. 16s, 32s) on a long 400 streak; every backoff must be capped so the
    # total retry window stays bounded.
    sleeps = []
    monkeypatch.setattr(io.time, 'sleep', lambda seconds: sleeps.append(seconds))
    with requests_mock.Mocker() as m:
        m.get('https://rest.uniprot.org/idmapping/status/123', status_code=400)
        with pytest.raises(requests.exceptions.HTTPError):
            GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), '123', 0.1)
    assert sleeps  # retries actually happened
    assert all(s <= GeneIDTranslator.STATUS_POLL_MAX_BACKOFF for s in sleeps)


# --- persistent HTTP 400 on /idmapping/status: the job is in UniProt's ERROR state -------------------
# Evidence (see PR description): UniProt's server (ebi-uniprot/uniprot-rest-api, IdMappingJobController)
# answers /idmapping/status with HTTP 400 *only* for a job in its terminal ERROR state that carries an
# error list -- the body is a JobStatusResponse like the fixture below. An unknown/expired jobId is a
# 404 ("Resource not found", captured live), never a 400. ERROR is terminal: re-polling the same jobId
# never clears it. But /idmapping/run re-runs a job whose cached status is ERROR (jobIds are a
# deterministic hash of the request, so resubmitting the same ids returns the same jobId and resets it).
def _uniprot_fixture(name: str) -> str:
    """Read a captured UniProt response body from tests/test_files (resolved relative to this file and
    read lazily, so neither the working directory nor a missing file can break module collection)."""
    return (Path(__file__).parent / 'test_files' / name).read_text()


def _job_error_400() -> dict:
    return {'status_code': 400, 'text': _uniprot_fixture('uniprot_idmapping_status_job_error_400.json')}


_IDMAPPING_RUN_URL = 'https://rest.uniprot.org/idmapping/run'
_IDMAPPING_STATUS_URL = 'https://rest.uniprot.org/idmapping/status/JOB'
_IDMAPPING_DETAILS_URL = 'https://rest.uniprot.org/idmapping/details/JOB'
_IDMAPPING_RESULTS_LINK = 'https://rest.uniprot.org/idmapping/uniprotkb/results/JOB'
_IDMAPPING_STREAM_URL = 'https://rest.uniprot.org/idmapping/uniprotkb/results/stream/JOB'
_JOB_READY = {'json': {'results': ['x']}}


def _mock_idmapping_job(m, status_responses):
    """Mock a full UniProt idmapping round-trip for jobId 'JOB' (run -> status -> details -> stream)
    and return the (run, status) adapters so tests can count submissions and polls."""
    run = m.post(_IDMAPPING_RUN_URL, json={'jobId': 'JOB'})
    status = m.get(_IDMAPPING_STATUS_URL, status_responses)
    m.get(_IDMAPPING_DETAILS_URL, json={'redirectURL': _IDMAPPING_RESULTS_LINK})
    m.get(_IDMAPPING_STREAM_URL, text='From\tEntry\tAnnotation\nWBGene1\tQ1\t5\n')
    return run, status


def _bare_translator():
    tr = object.__new__(GeneIDTranslator)
    tr.verbose = False
    return tr


@pytest.mark.unit
def test_check_id_mapping_results_ready_job_error_400_is_not_repolled(monkeypatch):
    # A 400 whose body reports jobStatus ERROR is UniProt's terminal error state, not a transient
    # blip: re-polling the same jobId cannot clear it, so don't burn the ~30s retry window on it.
    # Raise the typed job-failed error at once, carrying UniProt's own error message.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        status = m.get(_IDMAPPING_STATUS_URL, **_job_error_400())
        with pytest.raises(IDMappingJobFailedError, match='Internal server error'):
            GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), 'JOB', 0.1, verbose=False)
    assert status.call_count == 1


@pytest.mark.unit
def test_check_id_mapping_results_ready_persistent_400_error_includes_body(monkeypatch):
    # When an (opaque) 400 never clears, the raised HTTPError must say *why*: requests' default
    # message ("400 Client Error:  for url: ...") is empty for UniProt, which left past CI failures
    # undiagnosable. Include UniProt's response body, truncated.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    long_body = '{"messages":["something specific"]}' + 'x' * 5000
    with requests_mock.Mocker() as m:
        m.get(_IDMAPPING_STATUS_URL, status_code=400, text=long_body)
        with pytest.raises(requests.exceptions.HTTPError) as excinfo:
            GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), 'JOB', 0.1, verbose=False)
    message = str(excinfo.value)
    assert 'something specific' in message
    assert len(message) < 1500  # truncated, not the whole 5 kB body
    assert excinfo.value.response.status_code == 400  # still a proper HTTPError with its response


@pytest.mark.unit
def test_fetch_mapping_results_resubmits_job_in_error_state(monkeypatch):
    # The persistent-400 CI failures: the job is in UniProt's ERROR state. Resubmitting the same
    # request makes UniProt re-run it (same jobId), after which it finishes normally.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [_job_error_400(), _JOB_READY])
        result = _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == 2  # submitted once, resubmitted once
    assert result is not None
    assert result.collect()['From'].to_list() == ['WBGene1']


@pytest.mark.unit
def test_fetch_mapping_results_resubmits_after_persistent_opaque_400(monkeypatch):
    # A 400 without a recognisable ERROR body that survives the whole same-jobId retry window is
    # also recovered by resubmitting (harmless if the job is not in ERROR: UniProt then just returns
    # the same jobId and refreshes its expiry).
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    persistent = [{'status_code': 400}] * (GeneIDTranslator.STATUS_POLL_MAX_RETRIES + 1)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, persistent + [_JOB_READY])
        result = _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == 2
    # the full same-jobId retry window was spent before resubmitting, then one successful poll
    assert status.call_count == GeneIDTranslator.STATUS_POLL_MAX_RETRIES + 2
    assert result is not None


@pytest.mark.unit
def test_fetch_mapping_results_resubmits_terminal_status_reported_with_200(monkeypatch):
    # Any terminal non-success status (here a 200 {"jobStatus": "ERROR"}) is also resubmitted: UniProt
    # re-runs any job whose cached status is ERROR, and the resubmission budget keeps it bounded.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [{'json': {'jobStatus': 'ERROR'}}, _JOB_READY])
        result = _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == 2
    assert result is not None


@pytest.mark.unit
def test_fetch_mapping_results_error_on_resubmission_propagates(monkeypatch):
    # If the resubmission itself is rejected (/idmapping/run errors), that error surfaces unchanged.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        _mock_idmapping_job(m, [_job_error_400()])
        run = m.post(_IDMAPPING_RUN_URL, [{'json': {'jobId': 'JOB'}}, {'status_code': 503}])
        with pytest.raises(requests.exceptions.HTTPError) as excinfo:
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert excinfo.value.response.status_code == 503
    assert run.call_count == 2


@pytest.mark.unit
def test_fetch_mapping_results_resubmission_budget_exhausted_raises_with_body(monkeypatch):
    # Resubmission is bounded. Once the budget is spent, raise the typed job-failed error (which
    # get_mapping_results degrades gracefully on -- the ids are retried next run, not cached as
    # unmappable), with UniProt's error message in it so the failure is diagnosable.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [_job_error_400()])
        with pytest.raises(IDMappingJobFailedError, match='Internal server error'):
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == GeneIDTranslator.JOB_RESUBMIT_MAX_RETRIES + 1


@pytest.mark.unit
def test_fetch_mapping_results_opaque_400_budget_exhausted_raises_with_body(monkeypatch):
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [{'status_code': 400, 'text': '{"messages":["mystery"]}'}])
        with pytest.raises(IDMappingJobFailedError, match='mystery'):
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == GeneIDTranslator.JOB_RESUBMIT_MAX_RETRIES + 1


@pytest.mark.unit
def test_fetch_mapping_results_transient_400_does_not_resubmit(monkeypatch):
    # A 400 that clears within the same-jobId retry window is handled exactly as before.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [{'status_code': 400}, {'status_code': 400}, _JOB_READY])
        result = _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == 1
    assert status.call_count == 3
    assert result is not None


@pytest.mark.unit
def test_fetch_mapping_results_non_400_error_is_unchanged(monkeypatch):
    # A non-400 error (here UniProt's real 404 for an unknown/expired jobId) is neither retried nor
    # resubmitted: it propagates as the same HTTPError as before.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(
            m, [{'status_code': 404, 'text': _uniprot_fixture('uniprot_idmapping_status_unknown_job_404.json')}]
        )
        with pytest.raises(requests.exceptions.HTTPError) as excinfo:
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert excinfo.value.response.status_code == 404
    assert run.call_count == 1
    assert status.call_count == 1


@pytest.mark.unit
def test_fetch_mapping_results_wedged_job_times_out_without_resubmitting(monkeypatch):
    # The wedged-job bound (JOB_READY_TIMEOUT) is unchanged: a job stuck RUNNING times out once and is
    # not resubmitted (resubmitting a RUNNING job returns the same, still-running job).
    _fake_monotonic_clock(monkeypatch)
    monkeypatch.setattr(GeneIDTranslator, 'JOB_READY_TIMEOUT', 5.0)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [{'json': {'jobStatus': 'RUNNING'}}])
        with pytest.raises(IDMappingTimeoutError):
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == 1


@pytest.mark.unit
def test_fetch_mapping_results_resubmission_waits_are_bounded(monkeypatch):
    # Waits between resubmissions must be capped so the total extra time stays bounded.
    sleeps = []
    monkeypatch.setattr(io.time, 'sleep', lambda seconds: sleeps.append(seconds))
    with requests_mock.Mocker() as m:
        _mock_idmapping_job(m, [_job_error_400()])
        with pytest.raises(IDMappingJobFailedError):
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert len(sleeps) == GeneIDTranslator.JOB_RESUBMIT_MAX_RETRIES  # one wait before each resubmission
    assert all(0 < s <= GeneIDTranslator.JOB_RESUBMIT_MAX_BACKOFF for s in sleeps)


# Slack over JOB_READY_TIMEOUT for the overall-deadline tests: one same-jobId 400 retry window (which
# does not itself check the deadline) plus one capped poll interval.
_DEADLINE_SLACK = 40


@pytest.mark.unit
def test_fetch_mapping_results_resubmissions_share_one_overall_deadline(monkeypatch):
    # JOB_READY_TIMEOUT bounds the *whole* fetch, across resubmissions -- not each attempt separately
    # (which would let 3 attempts take ~3x the bound and break PR #298's "about 10 minutes at most").
    # Scenario: the job runs almost the whole budget, errors, and the re-run job then never finishes.
    now = _fake_monotonic_clock(monkeypatch)
    monkeypatch.setattr(GeneIDTranslator, 'JOB_READY_TIMEOUT', 100.0)
    errored = [False]

    def status_callback(request, context):
        if now[0] >= 90 and not errored[0]:
            errored[0] = True
            context.status_code = 400
            return _uniprot_fixture('uniprot_idmapping_status_job_error_400.json')
        return '{"jobStatus": "RUNNING"}'

    with requests_mock.Mocker() as m:
        _mock_idmapping_job(m, [{'text': status_callback}])
        with pytest.raises((IDMappingTimeoutError, IDMappingJobFailedError)):
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert errored[0]  # the scenario actually reached the ERROR + resubmission path
    assert now[0] <= GeneIDTranslator.JOB_READY_TIMEOUT + _DEADLINE_SLACK


@pytest.mark.unit
def test_fetch_mapping_results_does_not_resubmit_once_the_deadline_is_spent(monkeypatch):
    # If the job errors after the overall budget is already spent, give up instead of resubmitting.
    now = _fake_monotonic_clock(monkeypatch)
    monkeypatch.setattr(GeneIDTranslator, 'JOB_READY_TIMEOUT', 100.0)

    def status_callback(request, context):
        if now[0] >= 99:
            context.status_code = 400
            return _uniprot_fixture('uniprot_idmapping_status_job_error_400.json')
        return '{"jobStatus": "RUNNING"}'

    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [{'text': status_callback}])
        with pytest.raises(IDMappingJobFailedError, match='Internal server error'):
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == 1
    assert now[0] <= GeneIDTranslator.JOB_READY_TIMEOUT + _DEADLINE_SLACK


@pytest.mark.unit
def test_check_id_mapping_results_ready_accepts_a_custom_timeout(monkeypatch):
    # The per-call wait bound is an optional argument defaulting to JOB_READY_TIMEOUT.
    now = _fake_monotonic_clock(monkeypatch)
    with requests_mock.Mocker() as m:
        m.get(_IDMAPPING_STATUS_URL, json={'jobStatus': 'RUNNING'})
        with pytest.raises(IDMappingTimeoutError):
            GeneIDTranslator.check_id_mapping_results_ready(requests.Session(), 'JOB', 3.0, verbose=False, timeout=10)
    assert now[0] < 20


@pytest.mark.unit
def test_fetch_mapping_results_resubmits_after_status_retry_error(monkeypatch):
    # An ERROR job with no error list makes UniProt answer status with HTTP 500. The session's urllib3
    # Retry (500 is in RETRIES' status_forcelist) then gives up with requests' RetryError, which used
    # to escape get_mapping_results and crash the analysis. Treat it as a failed job: resubmit.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(
            m, [{'exc': requests.exceptions.RetryError('too many 500 error responses')}, _JOB_READY]
        )
        result = _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == 2
    assert result is not None


@pytest.mark.unit
def test_fetch_mapping_results_persistent_5xx_degrades_to_job_failed(monkeypatch):
    # A persistent 5xx (as a RetryError, or a plain 5xx HTTPError when the adapter doesn't retry) on the
    # status poll ends as IDMappingJobFailedError -- which get_mapping_results degrades gracefully on --
    # once the resubmission budget is spent, never as an uncaught crash.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    with requests_mock.Mocker() as m:
        run, status = _mock_idmapping_job(m, [{'status_code': 500, 'text': '{"jobStatus":"ERROR"}'}])
        with pytest.raises(IDMappingJobFailedError, match='500'):
            _bare_translator()._fetch_mapping_results('UniProtKB', 'WormBase', ('WBGene1',), requests.Session())
    assert run.call_count == GeneIDTranslator.JOB_RESUBMIT_MAX_RETRIES + 1


@pytest.mark.unit
def test_get_mapping_results_degrades_on_status_retry_error(tmp_path, monkeypatch):
    # End to end: a status RetryError that never clears degrades to "no results" with a warning.
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    monkeypatch.setattr(
        io, '_read_translation_cache', lambda *a, **k: pl.DataFrame(schema=TRANSLATION_CACHE_SCHEMA).lazy()
    )
    written = []
    monkeypatch.setattr(io, '_write_translation_cache_fragment', lambda *a, **k: written.append(a))
    tr = _bare_translator()
    tr.verbose = True
    tr.id_dicts = ({'UniProtKB': 'UniProtKB'}, {'WormBase': 'WormBase'})
    with requests_mock.Mocker() as m:
        _mock_idmapping_job(m, [{'exc': requests.exceptions.RetryError('too many 500 error responses')}])
        with pytest.warns(UserWarning, match='retried next time'):
            result = tr.get_mapping_results('UniProtKB', 'WormBase', ['WBGene1'], requests.Session())
    assert result is None
    assert written == []  # nothing recorded as unmappable


@pytest.mark.unit
def test_error_body_snippet_collapses_whitespace():
    # An HTML (or pretty-printed) error body must not spread a GUI warning over dozens of lines.
    response = requests.Response()
    response._content = b'<html>\n  <body>\n\n    <h1>Bad   Request</h1>\n  </body>\n</html>\n'
    assert GeneIDTranslator._error_body_snippet(response) == '<html> <body> <h1>Bad Request</h1> </body> </html>'


def test_get_id_mapping_results_search_streams_uniprotkb_target():
    # A ->UniProtKB mapping redirects to /idmapping/uniprotkb/results/{job}, which exposes a
    # /results/stream/ endpoint that returns every row in one request. Use it instead of walking
    # rel="next" pages serially; the parsed rows must be identical to the paginated result.
    tr = object.__new__(GeneIDTranslator)
    tr.verbose = False
    link = 'https://rest.uniprot.org/idmapping/uniprotkb/results/JOB'
    tsv = 'From\tEntry\tAnnotation\nWBGene1\tQ1\t5\n'
    with requests_mock.Mocker() as m:
        stream = m.get('https://rest.uniprot.org/idmapping/uniprotkb/results/stream/JOB', text=tsv)
        paged = m.get(
            'https://rest.uniprot.org/idmapping/uniprotkb/results/JOB', text=tsv, headers={'x-total-results': '1'}
        )
        results = tr.get_id_mapping_results_search(requests.Session(), link)
    assert stream.called
    assert not paged.called
    assert results == ['From\tEntry\tAnnotation', 'WBGene1\tQ1\t5']


def test_get_id_mapping_results_search_paginates_plain_target():
    # The plain /idmapping/results/{job} path (non-UniProtKB targets) has no stream endpoint
    # (its /results/stream/ variant 404s), so it must keep the cursor-paginated fetch.
    tr = object.__new__(GeneIDTranslator)
    tr.verbose = False
    link = 'https://rest.uniprot.org/idmapping/results/JOB'
    tsv = 'From\tTo\nP1\tWB1\n'
    with requests_mock.Mocker() as m:
        stream = m.get('https://rest.uniprot.org/idmapping/results/stream/JOB', status_code=404)
        paged = m.get('https://rest.uniprot.org/idmapping/results/JOB', text=tsv, headers={'x-total-results': '1'})
        results = tr.get_id_mapping_results_search(requests.Session(), link)
    assert paged.called
    assert not stream.called
    assert results == ['From\tTo', 'P1\tWB1']


# Test cases for the OrthologDict class
class TestOrthologDict:
    # Test the initialization of OrthologDict
    def test_init(self):
        ortholog_dict = OrthologDict()
        assert len(ortholog_dict) == 0  # Check that it's empty when initialized without mapping_dict

        mapping_dict = {'gene1': 'ortho1', 'gene2': 'ortho2'}
        ortholog_dict = OrthologDict(mapping_dict)
        assert len(ortholog_dict) == len(mapping_dict)  # Check that it contains the correct number of items
        assert 'gene1' in ortholog_dict  # Check that a key is present in the mapping

    # Test getting an item from OrthologDict
    def test_getitem(self):
        mapping_dict = {'gene1': 'ortho1', 'gene2': 'ortho2'}
        ortholog_dict = OrthologDict(mapping_dict)
        assert ortholog_dict['gene1'] == 'ortho1'  # Check that we can get an item

        with pytest.raises(KeyError):
            _ = ortholog_dict['gene3']  # Check that getting a non-existent item raises a KeyError

    # Test checking for item existence in OrthologDict
    def test_contains(self):
        mapping_dict = {'gene1': 'ortho1', 'gene2': 'ortho2'}
        ortholog_dict = OrthologDict(mapping_dict)
        assert 'gene1' in ortholog_dict  # Check that an existing key is in the OrthologDict
        assert 'gene3' not in ortholog_dict  # Check that a non-existent key is not in the OrthologDict


@pytest.mark.parametrize(
    'translated_ids, mapping_one2one, mapping_one2many, expected_one2one, expected_one2many',
    [
        # Both mappings are empty
        (['trans1', 'trans2'], {}, {}, {}, {}),
        # One-to-one mapping contains keys, one-to-many mapping is empty
        (
            ['trans1', 'trans2'],
            {'trans1': 'ortho1', 'trans2': 'ortho2'},
            {},
            {'gene1': 'ortho1', 'gene2': 'ortho2'},
            {},
        ),
        # One-to-many mapping contains keys, one-to-one mapping is empty
        (
            ['trans1', 'trans2'],
            {},
            {'trans1': ['ortho1', 'ortho3'], 'trans2': ['ortho2']},
            {},
            {'gene1': ['ortho1', 'ortho3'], 'gene2': ['ortho2']},
        ),
        # Both mappings contain the same keys
        (
            ['trans1', 'trans2'],
            {'trans1': 'ortho1', 'trans2': 'ortho2'},
            {'trans1': ['ortho1', 'ortho3'], 'trans2': ['ortho2']},
            {'gene1': 'ortho1', 'gene2': 'ortho2'},
            {'gene1': ['ortho1', 'ortho3'], 'gene2': ['ortho2']},
        ),
        # One-to-one mapping has extra keys
        (
            ['trans1', 'trans2'],
            {'trans1': 'ortho1', 'trans2': 'ortho2', 'trans3': 'ortho3'},
            {'trans1': ['ortho1', 'ortho3'], 'trans2': ['ortho2']},
            {'gene1': 'ortho1', 'gene2': 'ortho2'},
            {'gene1': ['ortho1', 'ortho3'], 'gene2': ['ortho2']},
        ),
        # One-to-many mapping has extra keys
        (
            ['trans1', 'trans2'],
            {'trans1': 'ortho1', 'trans2': 'ortho2'},
            {'trans1': ['ortho1', 'ortho3'], 'trans2': ['ortho2'], 'trans3': ['ortho4']},
            {'gene1': 'ortho1', 'gene2': 'ortho2'},
            {'gene1': ['ortho1', 'ortho3'], 'gene2': ['ortho2']},
        ),
        # Both mappings have extra keys
        (
            ['trans1', 'trans2'],
            {'trans1': 'ortho1', 'trans2': 'ortho2', 'trans3': 'ortho3'},
            {'trans1': ['ortho1', 'ortho3'], 'trans2': ['ortho2'], 'trans4': ['ortho4']},
            {'gene1': 'ortho1', 'gene2': 'ortho2'},
            {'gene1': ['ortho1', 'ortho3'], 'gene2': ['ortho2']},
        ),
        # Both mappings are empty, translated_ids contain unmapped IDs
        (['trans1', 'trans3'], {}, {}, {}, {}),
        # One-to-one mapping contains keys, translated_ids contain unmapped IDs
        (['trans1', 'trans3'], {'trans1': 'ortho1', 'trans2': 'ortho2'}, {}, {'gene1': 'ortho1'}, {}),
        # One-to-many mapping contains keys, translated_ids contain unmapped IDs
        (
            ['trans1', 'trans3'],
            {},
            {'trans1': ['ortho1', 'ortho3'], 'trans2': ['ortho2']},
            {},
            {'gene1': ['ortho1', 'ortho3']},
        ),
        # Both mappings contain the same keys, translated_ids contain unmapped IDs
        (
            ['trans1', 'trans3'],
            {'trans1': 'ortho1', 'trans2': 'ortho2'},
            {'trans1': ['ortho1', 'ortho3'], 'trans2': ['ortho2']},
            {'gene1': 'ortho1'},
            {'gene1': ['ortho1', 'ortho3']},
        ),
    ],
)
def test_translate_mappings(translated_ids, mapping_one2one, mapping_one2many, expected_one2one, expected_one2many):
    ids = ['gene1', 'gene2']
    result_one2one, result_one2many = translate_mappings(ids, translated_ids, mapping_one2one, mapping_one2many)
    assert result_one2one == expected_one2one
    assert result_one2many == expected_one2many


class TestOrthologDict:
    def test_empty_dict(self):
        ortholog_dict = OrthologDict()
        assert len(ortholog_dict) == 0
        assert 'gene1' not in ortholog_dict
        with pytest.raises(KeyError):
            ortholog_dict['gene1']

    def test_non_empty_dict(self):
        mapping_dict = {'gene1': 'ortholog1', 'gene2': 'ortholog2'}
        ortholog_dict = OrthologDict(mapping_dict)
        assert len(ortholog_dict) == 2
        assert 'gene1' in ortholog_dict
        assert ortholog_dict['gene1'] == 'ortholog1'
        assert 'gene2' in ortholog_dict
        assert ortholog_dict['gene2'] == 'ortholog2'

    def test_non_existing_key(self):
        ortholog_dict = OrthologDict({'gene1': 'ortholog1'})
        assert 'gene2' not in ortholog_dict
        with pytest.raises(KeyError):
            ortholog_dict['gene2']

    def test_none_mapping_dict(self):
        ortholog_dict = OrthologDict(None)
        assert len(ortholog_dict) == 0
        assert 'gene1' not in ortholog_dict
        with pytest.raises(KeyError):
            ortholog_dict['gene1']


@pytest.mark.skipif(
    not PHYLOMEDB_AVAILABLE,
    reason='No internet connection or FTP server is down. Skipping PhylomeDBOrthologMapper tests.',
)
class TestPhylomeDBOrthologMapper:
    # Define a fixture to create an instance of PhylomeDBOrthologMapper for testing
    @pytest.fixture
    def ortholog_mapper(self):
        # Supply legal species
        legal_species = PhylomeDBOrthologMapper.get_legal_species()
        map_to_organism = legal_species[0, 0]  # Use the first legal species
        map_from_organism = legal_species[1, 0]  # Use the second legal species
        return PhylomeDBOrthologMapper(
            map_to_organism=map_to_organism, map_from_organism=map_from_organism, gene_id_type='gene_type'
        )

    @staticmethod
    def mock_translate_ids(self, ids):
        return ['gene1', 'gene2'], ['trans_gene1', 'trans_gene2']

    # Test the constructor of PhylomeDBOrthologMapper
    def test_constructor(self, ortholog_mapper):
        assert ortholog_mapper.map_to_organism in PhylomeDBOrthologMapper.get_legal_species()['taxid']
        assert ortholog_mapper.map_from_organism in PhylomeDBOrthologMapper.get_legal_species()['taxid']
        assert ortholog_mapper.gene_id_type == 'gene_type'

    # Test the _connect method
    def test_connect(self):
        ftp = PhylomeDBOrthologMapper._connect()
        ftp.quit()

    # Test the translate_ids method
    def test_translate_ids(self, ortholog_mapper, monkeypatch):
        ids = ('gene1', 'gene2')

        # Monkeypatch GeneIDTranslator to return the same translation
        class MockGeneIDTranslator:
            def __init__(self, gene_id_type, target_gene_id_type):
                assert gene_id_type == 'gene_type'
                assert target_gene_id_type == 'UniProtKB AC/ID'

            def run(self, ids):
                assert ids == ('gene1', 'gene2')
                return GeneIDDict({'gene1': 'trans_gene1', 'gene2': 'trans_gene2'})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)

        translated_ids = ortholog_mapper.translate_ids(ids)
        assert isinstance(translated_ids, tuple)
        assert isinstance(translated_ids[0], list)
        assert isinstance(translated_ids[1], list)
        assert translated_ids == (['gene1', 'gene2'], ['trans_gene1', 'trans_gene2'])

    # Test the _get_taxon_map method
    @pytest.mark.parametrize('taxon_ind', [0, -1])
    def test_get_taxon_file(self, ortholog_mapper, taxon_ind):
        legal_species = PhylomeDBOrthologMapper.get_legal_species()
        taxon_id = legal_species[taxon_ind, 0]
        target_id = legal_species[taxon_ind + 1, 0]
        taxon_map = ortholog_mapper._get_taxon_map(taxon_id, target_id)
        cached_df = ortholog_mapper._get_taxon_map(taxon_id, target_id)
        assert taxon_map == cached_df

        assert isinstance(taxon_map, dict) and len(taxon_map) > 0
        sample = taxon_map.popitem()
        assert isinstance(sample, tuple)
        assert isinstance(sample[0], str)
        assert isinstance(sample[1], tuple)
        assert isinstance(sample[1][0], str)
        assert isinstance(sample[1][1], float)

    # Test the get_legal_species method
    def test_get_legal_species(self, ortholog_mapper):
        species = ortholog_mapper.get_legal_species()
        assert species[species.columns[0]].dtype == pl.UInt32
        assert 6239 in species[species.columns[0]]

        species_cached = ortholog_mapper.get_legal_species()
        assert species.equals(species_cached)

    # Live schema/contract check for the id_conversion table. get_orthologs no longer materializes
    # this whole (~22M-row) table into Python dicts -- it loads the table once and builds only the
    # ID slices it needs -- so this test just confirms the real download/parse still yields the
    # expected columns, that the table gets cached (so subsequent calls skip the download), and that
    # the production map builders round-trip a sample of real IDs. It deliberately does NOT build the
    # whole-table maps (that used to make it one of the slowest tests in the suite); the exhaustive
    # map-building logic is covered offline in TestPhylomeDBOrthologMapperOffline, and the real
    # end-to-end path is covered by test_get_orthologs below.
    def test_id_conversion_table_schema_and_sample(self, ortholog_mapper):
        cache_file = get_todays_cache_dir().joinpath('phylomedb_id_conversion.parquet')

        df = ortholog_mapper._load_id_conversion_table()
        assert set(df.columns) == {'#extid', 'protid'} and df.height > 0
        assert cache_file.exists()  # cached -> a subsequent load reads this parquet instead of the FTP

        # Round-trip a sample of real rows through the production map builders (on a small slice, to
        # avoid a full-table pass -- this checks the builders handle the real data's shape/types).
        sample = df.head(5000)
        extids = set(sample['#extid'].to_list()[:200])
        protids = set(sample['protid'].to_list()[:200])
        map_fwd = ortholog_mapper._build_forward_map(sample, extids)
        map_rev = ortholog_mapper._build_reverse_map(sample, protids)
        assert set(map_fwd.keys()) == extids  # every sampled extid exists in the slice
        assert set(map_rev.keys()) <= protids
        assert all(isinstance(k, str) and isinstance(v, str) for k, v in map_fwd.items())
        assert all(isinstance(k, str) and isinstance(v, str) for k, v in map_rev.items())

    # NOTE ON DB-VERSION-DRIFT ROBUSTNESS: this test used to assert a frozen exact key order and
    # exact 'first'-mode UniProt accessions. PhylomeDB (METAPHORS) periodically rebuilds its
    # underlying id-conversion and ortholog tables, which can reorder/relabel which accession is
    # picked as "best"/"first"/"last" even though the mapper's own logic hasn't changed. We check
    # structural invariants instead, tolerant of that churn (same treatment as
    # TestEnsemblOrthologMapper, which hit this same class of brittleness).
    @pytest.mark.parametrize(
        'filter_consistency_score,non_unique_mode', [(False, 'first'), (True, 'last'), (True, 'random')]
    )
    def test_get_orthologs(self, filter_consistency_score, non_unique_mode):
        ortholog_mapper = PhylomeDBOrthologMapper(
            map_to_organism=9606, map_from_organism=6239, gene_id_type='UniProtKB AC/ID'
        )
        ids = ('G5EDF7', 'P34544')
        consistency_score_threshold = 0.5
        ortholog_one2one, ortholog_one2many = ortholog_mapper.get_orthologs(
            ids, non_unique_mode, consistency_score_threshold, filter_consistency_score
        )

        assert isinstance(ortholog_one2one, OrthologDict)
        assert isinstance(ortholog_one2many, OrthologDict)

        # keys must never be invented -- whichever subset of the query gets mapped, it can only
        # be drawn from the IDs we asked about.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ids)
        assert set(ortholog_one2many.mapping_dict.keys()) <= set(ids)
        # one2one is a collapsed view of one2many -- it can never contain a gene that one2many
        # doesn't also know about.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ortholog_one2many.mapping_dict.keys())

        # both genes are well-conserved and known to have a human ortholog in PhylomeDB -- this
        # still catches a mapper that regresses to returning nothing, without hard-coding which
        # exact accession PhylomeDB currently reports.
        assert len(ortholog_one2one) > 0

        id_pattern = re.compile(r'^[A-Z][A-Z0-9]{5,9}$')  # plausible UniProt-style accession
        for gene, target in ortholog_one2one.mapping_dict.items():
            # whichever non_unique_mode/filter was requested, the chosen value must always be
            # one of the raw candidates reported for that gene.
            assert target in ortholog_one2many[gene]
            assert id_pattern.match(target), f'unexpected ortholog ID format: {target}'


@pytest.mark.unit
class TestPhylomeDBOrthologMapperOffline:
    """Fast, network-free tests for PhylomeDBOrthologMapper's map-building and orchestration.

    ``get_orthologs`` loads the (~22M-row) ``id_conversion`` table once and builds only the ID
    slices it needs via ``_build_forward_map`` / ``_build_reverse_map``, and reads orthologs from a
    taxon map filtered to the source protids it will actually look up. These tests exercise that
    logic directly on small in-memory / cached synthetic tables (no FTP). The behavioural contract
    they pin down is that a *filtered* map equals the *full* map restricted to the requested keys --
    including the reverse map's tie-breaking -- verified against an independent reference
    implementation of the original (pre-optimization) whole-table construction.
    """

    # Adversarial rows exercising both many-to-one directions:
    #   * P3 has two external IDs (U3, U4) -> the reverse map keeps the last one (U4).
    #   * U5 maps to two protids (P5 then P6) -> the forward map keeps the last (P6), so P5 is
    #     shadowed and must NOT appear in the reverse map.
    ID_ROWS = [('U1', 'P1'), ('U2', 'P2'), ('U3', 'P3'), ('U4', 'P3'), ('U5', 'P5'), ('U5', 'P6')]

    @staticmethod
    def _reference_maps(rows):
        """Independent oracle: the original whole-table construction get_orthologs used to do.

        The map builders must reproduce these two dicts exactly (restricted to the requested keys).
        Kept here now that the production code no longer contains this (slow) whole-table form.
        """
        df = pl.DataFrame({'#extid': [r[0] for r in rows], 'protid': [r[1] for r in rows]})
        ref_fwd = dict(df.select('#extid', 'protid').iter_rows())  # last protid per extid
        ref_rev = {v: k for k, v in ref_fwd.items()}  # last extid per protid (insertion order)
        return df, ref_fwd, ref_rev

    # ---- forward / reverse map builders (operate on an in-memory DataFrame, no cache) -----------

    def test_forward_map_full(self):
        df, ref_fwd, _ = self._reference_maps(self.ID_ROWS)
        assert PhylomeDBOrthologMapper._build_forward_map(df, None) == ref_fwd

    def test_reverse_map_full(self):
        df, _, ref_rev = self._reference_maps(self.ID_ROWS)
        assert PhylomeDBOrthologMapper._build_reverse_map(df, None) == ref_rev

    def test_forward_map_filtered_matches_reference_subset(self):
        df, ref_fwd, _ = self._reference_maps(self.ID_ROWS)
        needed = {'U1', 'U5', 'absent'}
        assert PhylomeDBOrthologMapper._build_forward_map(df, needed) == {k: ref_fwd[k] for k in needed if k in ref_fwd}

    def test_reverse_map_filtered_matches_reference_subset(self):
        df, _, ref_rev = self._reference_maps(self.ID_ROWS)
        needed = {'P3', 'P5', 'P6', 'absent'}
        rev = PhylomeDBOrthologMapper._build_reverse_map(df, needed)
        assert rev == {k: ref_rev[k] for k in needed if k in ref_rev}
        assert 'P5' not in rev  # shadowed by U5 -> P6

    def test_map_builders_empty_filter_short_circuit(self):
        df, _, _ = self._reference_maps(self.ID_ROWS)
        assert PhylomeDBOrthologMapper._build_forward_map(df, set()) == {}
        assert PhylomeDBOrthologMapper._build_reverse_map(df, set()) == {}

    def test_map_builders_equivalence_property(self):
        # Randomized: the filtered builders equal the reference whole-table maps restricted to the
        # requested keys, over adversarial data with heavy collisions in both directions (an extid
        # mapping to several protids, and a protid with several extids).
        alphabet = [f'U{i}' for i in range(7)]
        prot_alphabet = [f'P{i}' for i in range(7)]
        for seed in range(200):
            rng = random.Random(seed)
            rows = [(rng.choice(alphabet), rng.choice(prot_alphabet)) for _ in range(rng.randint(1, 40))]
            df, ref_fwd, ref_rev = self._reference_maps(rows)
            ne = set(rng.sample(alphabet, rng.randint(0, len(alphabet))))
            npr = set(rng.sample(prot_alphabet, rng.randint(0, len(prot_alphabet))))
            assert PhylomeDBOrthologMapper._build_forward_map(df, ne) == {k: ref_fwd[k] for k in ne if k in ref_fwd}, (
                seed,
                rows,
                ne,
            )
            assert PhylomeDBOrthologMapper._build_reverse_map(df, npr) == {
                k: ref_rev[k] for k in npr if k in ref_rev
            }, (seed, rows, npr)

    def test_restrict_to_needed(self):
        df = pl.DataFrame({'c': ['a', 'b', 'c']})
        assert PhylomeDBOrthologMapper._restrict_to_needed(df, 'c', None) is df  # None -> unchanged
        assert PhylomeDBOrthologMapper._restrict_to_needed(df, 'c', set()) is None  # empty -> short-circuit
        out = PhylomeDBOrthologMapper._restrict_to_needed(df, 'c', {'a', 'c'})
        assert set(out['c'].to_list()) == {'a', 'c'}

    # ---- taxon map + id_conversion loading (read the daily cache) -------------------------------

    @pytest.fixture
    def cache_dir(self, tmp_path, monkeypatch):
        monkeypatch.setattr(io, 'get_todays_cache_dir', lambda: tmp_path)
        return tmp_path

    @staticmethod
    def _write_id_conversion(cache_dir, rows):
        pl.DataFrame({'#extid': [r[0] for r in rows], 'protid': [r[1] for r in rows]}).write_parquet(
            cache_dir.joinpath('phylomedb_id_conversion.parquet')
        )

    @staticmethod
    def _write_taxon_map(cache_dir, rows, taxon_id=1, target_id=2):
        pl.DataFrame(
            {'protid1': [r[0] for r in rows], 'protid2': [r[1] for r in rows], 'CS': [r[2] for r in rows]}
        ).write_parquet(cache_dir.joinpath(f'phylomedb_{taxon_id}to{target_id}.parquet'))

    def test_load_id_conversion_table_reads_cache(self, cache_dir):
        self._write_id_conversion(cache_dir, self.ID_ROWS)
        df = PhylomeDBOrthologMapper._load_id_conversion_table()
        assert df.columns == ['#extid', 'protid'] and df.height == len(self.ID_ROWS)

    def test_load_id_conversion_table_parses_fresh_download(self, cache_dir, monkeypatch):
        # Offline: fake the FTP download of PhylomeDB's gzipped, multi-column id_conversion table. Only
        # columns 0 and 2 are kept. Under Polars 2, `new_columns` on a column subset raised a SchemaError.
        import gzip as _gzip

        content = (
            '#extid\tdb\tprotid\ttaxid\n'
            'WBGene00000001\tWormBase\tPhy0001\t6239\n'
            'WBGene00000002\tWormBase\tPhy0002\t6239\n'
        ).encode()

        class FakeFTP:
            def retrbinary(self, cmd, callback):
                callback(_gzip.compress(content))

            def quit(self):
                pass

        monkeypatch.setattr(PhylomeDBOrthologMapper, '_connect', staticmethod(lambda: FakeFTP()))
        df = PhylomeDBOrthologMapper._load_id_conversion_table()
        assert df.equals(
            pl.DataFrame({'#extid': ['WBGene00000001', 'WBGene00000002'], 'protid': ['Phy0001', 'Phy0002']})
        )
        assert cache_dir.joinpath('phylomedb_id_conversion.parquet').exists()

    def test_taxon_map_full_last_wins(self, cache_dir):
        # duplicate protid1 (Pf2) collapses last-wins to (Pt3, 0.8).
        self._write_taxon_map(cache_dir, [('Pf1', 'Pt1', 0.9), ('Pf2', 'Pt2', 0.3), ('Pf2', 'Pt3', 0.8)])
        assert PhylomeDBOrthologMapper._get_taxon_map(1, 2) == {'Pf1': ('Pt1', 0.9), 'Pf2': ('Pt3', 0.8)}

    def test_taxon_map_filtered_matches_full_subset(self, cache_dir):
        self._write_taxon_map(
            cache_dir, [('Pf1', 'Pt1', 0.9), ('Pf2', 'Pt2', 0.3), ('Pf2', 'Pt3', 0.8), ('Pf4', 'Pt4', 0.7)]
        )
        full = PhylomeDBOrthologMapper._get_taxon_map(1, 2)
        needed = {'Pf1', 'Pf2'}
        assert PhylomeDBOrthologMapper._get_taxon_map(1, 2, needed_source_ids=needed) == {
            k: full[k] for k in needed if k in full
        }

    def test_taxon_map_empty_filter_short_circuits(self, cache_dir):
        self._write_taxon_map(cache_dir, [('Pf1', 'Pt1', 0.9)])
        assert PhylomeDBOrthologMapper._get_taxon_map(1, 2, needed_source_ids=set()) == {}

    # ---- get_orthologs orchestration (cached tables + mocked external services) -----------------

    def _offline_mapper(self, monkeypatch):
        # Keep the species-list lookup (__init__) off the network; translate_ids is patched per test.
        monkeypatch.setattr(
            PhylomeDBOrthologMapper,
            'get_legal_species',
            staticmethod(lambda: pl.DataFrame({'taxid': [1, 2], 'name': ['a', 'b']})),
        )
        return PhylomeDBOrthologMapper(map_to_organism=2, map_from_organism=1, gene_id_type='UniProtKB AC/ID')

    def test_get_orthologs_maps_and_filters_by_score(self, cache_dir, monkeypatch):
        # from-genes (Ufrom*) and the target orthologs (Uto*) share one id_conversion table.
        self._write_id_conversion(cache_dir, [('Ufrom1', 'Pf1'), ('Ufrom2', 'Pf2'), ('Uto1', 'Pt1'), ('Uto2', 'Pt2')])
        self._write_taxon_map(cache_dir, [('Pf1', 'Pt1', 0.9), ('Pf2', 'Pt2', 0.3)])
        mapper = self._offline_mapper(monkeypatch)
        monkeypatch.setattr(mapper, 'translate_ids', lambda ids: (['geneA', 'geneB'], ['Ufrom1', 'Ufrom2']))

        with pytest.warns(UserWarning, match='only 1 out of 2'):
            one2one, one2many = mapper.get_orthologs(
                ('geneA', 'geneB'),
                non_unique_mode='first',
                consistency_score_threshold=0.5,
                filter_consistency_score=True,
            )

        # geneA survives (CS 0.9 >= 0.5); geneB is dropped (CS 0.3 < 0.5). Results are keyed by the
        # original (pre-translation) gene IDs.
        assert one2one.mapping_dict == {'geneA': 'Uto1'}
        assert one2many.mapping_dict == {'geneA': ['Uto1']}

    def test_get_orthologs_skips_unmappable_genes(self, cache_dir, monkeypatch):
        # Exercises every "continue" path in the mapping loop:
        #   gA: Ufrom1 -> Pf1 -> (taxon) Pt1 -> Uto1                 : maps
        #   gB: Ufrom2 has no id_conversion row (not in map_fwd)     : skipped
        #   gC: Ufrom3 -> Pf3, but Pf3 is not in the taxon map       : skipped
        #   gD: Ufrom4 -> Pf4 -> (taxon) Ptx, Ptx has no reverse ID  : skipped
        self._write_id_conversion(cache_dir, [('Ufrom1', 'Pf1'), ('Ufrom3', 'Pf3'), ('Ufrom4', 'Pf4'), ('Uto1', 'Pt1')])
        self._write_taxon_map(cache_dir, [('Pf1', 'Pt1', 0.9), ('Pf4', 'Ptx', 0.9)])
        mapper = self._offline_mapper(monkeypatch)
        monkeypatch.setattr(
            mapper, 'translate_ids', lambda ids: (['gA', 'gB', 'gC', 'gD'], ['Ufrom1', 'Ufrom2', 'Ufrom3', 'Ufrom4'])
        )

        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            one2one, one2many = mapper.get_orthologs(
                ('gA', 'gB', 'gC', 'gD'),
                non_unique_mode='first',
                consistency_score_threshold=0.0,
                filter_consistency_score=True,
            )

        assert one2one.mapping_dict == {'gA': 'Uto1'}
        assert set(one2many.mapping_dict.keys()) == {'gA'}

    def test_get_orthologs_no_warning_when_all_mapped(self, cache_dir, monkeypatch):
        self._write_id_conversion(cache_dir, [('Ufrom1', 'Pf1'), ('Uto1', 'Pt1')])
        self._write_taxon_map(cache_dir, [('Pf1', 'Pt1', 0.9)])
        mapper = self._offline_mapper(monkeypatch)
        monkeypatch.setattr(mapper, 'translate_ids', lambda ids: (['geneA'], ['Ufrom1']))

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            one2one, _ = mapper.get_orthologs(
                ('geneA',), non_unique_mode='first', consistency_score_threshold=0.5, filter_consistency_score=True
            )

        assert one2one.mapping_dict == {'geneA': 'Uto1'}
        assert not [w for w in caught if 'Ortholog mapping found for only' in str(w.message)]


class TestOrthoInspectorOrthologMapper:
    # Define a fixture to create an instance of OrthoInspectorOrthologMapper for testing
    @pytest.fixture
    def ortholog_mapper(self):
        # Supply legal species and a valid database for testing
        return OrthoInspectorOrthologMapper(
            map_to_organism='organism1', map_from_organism='organism2', gene_id_type='gene_type'
        )

    # Test the constructor of OrthoInspectorOrthologMapper
    def test_constructor(self, ortholog_mapper):
        assert ortholog_mapper.map_to_organism == 'organism1'
        assert ortholog_mapper.map_from_organism == 'organism2'
        assert ortholog_mapper.gene_id_type == 'gene_type'

    # Test the translate_ids method
    def test_translate_ids(self, ortholog_mapper, monkeypatch):
        ids = ('gene1', 'gene2')

        # Monkeypatch GeneIDTranslator to return the same translation
        class MockGeneIDTranslator:
            def __init__(self, gene_id_type, target_gene_id_type, session=None):
                assert gene_id_type == 'gene_type'
                assert target_gene_id_type == 'UniProtKB AC/ID'
                assert session is None or isinstance(session, requests.Session)

            def run(self, run_ids):
                assert run_ids == ('gene1', 'gene2')
                return GeneIDDict({'gene1': 'trans_gene1', 'gene2': 'trans_gene2'})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)

        translated_ids = ortholog_mapper.translate_ids(ids)
        assert isinstance(translated_ids, tuple)
        assert isinstance(translated_ids[0], list)
        assert isinstance(translated_ids[1], list)
        assert translated_ids == (['gene1', 'gene2'], ['trans_gene1', 'trans_gene2'])

    # Test the get_cache_filename method
    def test_get_cache_filename(self, ortholog_mapper):
        filename = ortholog_mapper.get_cache_filename()
        assert isinstance(filename, str)
        assert filename == 'orthoinspector_organism2_organism1.json'

    # Test the get_databases method
    @pytest.mark.skipif(not ORTHOINSPECTOR_AVAILABLE, reason='OrthoInspector API is not available at the moment')
    def test_get_databases(self, ortholog_mapper):
        databases = ortholog_mapper.get_databases()
        assert isinstance(databases, frozenset)
        assert len(databases) >= 4  # the current number of OrthoInspector databases

    # Test the get_database_organisms method
    @pytest.mark.skipif(not ORTHOINSPECTOR_AVAILABLE, reason='OrthoInspector API is not available at the moment')
    def test_get_database_organisms(self, ortholog_mapper):
        db_organisms = ortholog_mapper.get_database_organisms()
        assert isinstance(db_organisms, dict)
        assert len(db_organisms) >= 11  # the current number of OrthoInspector databases
        assert (
            abs(len(list(db_organisms.values())) - len(set(db_organisms.values()))) <= 2
        )  # check that all databases are unique, with 2 allowed exceptions due to the newly-added databases

    # NOTE ON DB-VERSION-DRIFT ROBUSTNESS: this test used to assert a frozen exact key order and
    # exact 'first'-mode accessions (the same brittle pattern that broke
    # TestEnsemblOrthologMapper). OrthoInspector rebuilds its databases periodically, which can
    # change which accession is picked as "first"/"last"/"random" even though the mapper's own
    # logic hasn't changed, so we check structural invariants instead.
    @pytest.mark.skipif(not ORTHOINSPECTOR_AVAILABLE, reason='OrthoInspector API is not available at the moment')
    @pytest.mark.parametrize(
        'database,non_unique_mode', [('auto', 'first'), ('Eukaryota2016', 'last'), ('Eukaryota2016', 'random')]
    )
    def test_get_orthologs(self, database, non_unique_mode):
        mapper = OrthoInspectorOrthologMapper(
            map_to_organism=6238, map_from_organism=6239, gene_id_type='UniProtKB AC/ID'
        )
        ids = ('G5EDF7', 'P34544')
        ortholog_one2one, ortholog_one2many = mapper.get_orthologs(ids, non_unique_mode, database)

        assert isinstance(ortholog_one2one, OrthologDict)
        assert isinstance(ortholog_one2many, OrthologDict)

        # keys must never be invented -- whichever subset of the query gets mapped, it can only
        # be drawn from the IDs we asked about.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ids)
        assert set(ortholog_one2many.mapping_dict.keys()) <= set(ids)
        # one2one is a collapsed view of one2many -- it can never contain a gene that one2many
        # doesn't also know about.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ortholog_one2many.mapping_dict.keys())

        # both genes are well-conserved and known to have a C. briggsae ortholog in OrthoInspector
        # -- this still catches a mapper that regresses to returning nothing, without hard-coding
        # which exact accession OrthoInspector currently reports.
        assert len(ortholog_one2one) > 0

        id_pattern = re.compile(r'^[A-Z][A-Z0-9]{5,9}$')  # plausible UniProt-style accession
        for gene, target in ortholog_one2one.mapping_dict.items():
            # whichever non_unique_mode/database was requested, the chosen value must always be
            # one of the raw candidates reported for that gene.
            assert target in ortholog_one2many[gene]
            assert id_pattern.match(target), f'unexpected ortholog ID format: {target}'

    def test_retry_policy_does_not_retry_read_timeouts(self):
        # Locks in the second half of the fix: a stalled read must fail fast (so get_orthologs can
        # fall back to another database) instead of being retried against the same dead endpoint.
        assert OrthoInspectorOrthologMapper.RETRIES.read == 0

    def test_api_url_is_not_the_deprecated_redirecting_host(self):
        # We point directly at the canonical host; the old lbgi.fr host only 301-redirects here.
        assert 'lbgi.fr' not in OrthoInspectorOrthologMapper.API_URL

    def test_get_databases_sets_request_timeout(self):
        # Regression guard: a stalled OrthoInspector server must never hang RNAlysis indefinitely,
        # so every request must be issued with a timeout.
        session = MagicMock()
        response = MagicMock()
        response.json.return_value = {'data': ['DB1', 'DB2', 'DB3', 'DB4']}
        response.raise_for_status.return_value = None
        session.get.return_value = response

        OrthoInspectorOrthologMapper.get_databases(session=session)

        assert session.get.called
        _, kwargs = session.get.call_args
        assert kwargs.get('timeout') == OrthoInspectorOrthologMapper.REQUEST_TIMEOUT

    # A stalled database surfaces as a ReadTimeout (no retries) or, once wrapped by requests through
    # the retry machinery, a ConnectionError; both subclass RequestException. Test the fallback for
    # each so the guard matches whatever the real stack raises.
    @pytest.mark.parametrize(
        'stall_exception',
        [
            requests.exceptions.ReadTimeout('stalled'),
            requests.exceptions.ConnectionError('Max retries exceeded (Caused by ReadTimeoutError)'),
        ],
    )
    def test_get_orthologs_times_out_and_falls_back_to_next_database(self, monkeypatch, stall_exception):
        # 'auto' tries the largest database first; if that database stalls (a real-world OrthoInspector
        # failure mode), the request must time out so the existing fallback can move on to the next
        # database. Without a timeout the request hangs forever.
        mapper = OrthoInspectorOrthologMapper(map_to_organism=2, map_from_organism=1, gene_id_type='UniProtKB AC/ID')
        monkeypatch.setattr(
            OrthoInspectorOrthologMapper,
            'get_database_organisms',
            staticmethod(lambda session=None: {'BigDB': {1, 2, 3, 4, 5}, 'SmallDB': {1, 2}}),
        )
        monkeypatch.setattr(mapper, 'translate_ids', lambda ids, session=None: (['g1'], ['g1']))
        monkeypatch.setattr(io, 'load_cached_file', lambda *a, **k: None)
        monkeypatch.setattr(io, 'cache_file', lambda *a, **k: None)
        monkeypatch.setattr(io, 'translate_mappings', lambda ids, translated, m1, m2: (m1, m2))

        calls = []

        def fake_get(url, **kwargs):
            calls.append((url, kwargs))
            if 'BigDB' in url:
                raise stall_exception
            resp = MagicMock()
            resp.raise_for_status.return_value = None
            resp.json.return_value = {
                'data': [{'type': 'One-to-One', 'species': 2, 'inparalogs': ['g1'], 'orthologs': ['o1']}]
            }
            return resp

        fake_session = MagicMock()
        fake_session.get.side_effect = fake_get
        monkeypatch.setattr(io, 'get_session', lambda retries: fake_session)

        one2one, one2many = mapper.get_orthologs(('g1',), 'first', 'auto')

        # every request carried a timeout (otherwise BigDB would hang instead of raising an error)
        assert calls, 'no requests were made'
        assert all(kwargs.get('timeout') == OrthoInspectorOrthologMapper.REQUEST_TIMEOUT for _, kwargs in calls), (
            'OrthoInspector ortholog requests must set a timeout'
        )
        # the largest DB stalled, so we fell back to the next one and still got a result
        assert any('BigDB' in url for url, _ in calls)
        assert any('SmallDB' in url for url, _ in calls)
        assert one2one.mapping_dict == {'g1': 'o1'}

    def test_known_stalling_databases_contains_eukaryota2023(self):
        # Eukaryota2023's /species endpoint works but its /orthologs endpoint never responds
        # (verified to hang past a 90s read timeout, server-side). Because 'auto' tries the largest
        # database first, it hangs on Eukaryota2023 for the full read timeout before falling back.
        # We skip it in auto-selection; this locks the constant so the reason is documented in code.
        assert 'Eukaryota2023' in OrthoInspectorOrthologMapper.KNOWN_STALLING_DATABASES

    def test_auto_selection_skips_known_stalling_databases(self, monkeypatch):
        # In 'auto' mode the largest valid database is tried first. If that database is a known
        # staller, we must skip it entirely (never issue the request) and use the next database --
        # otherwise every 'auto' mapping wastes a full read timeout on a dead endpoint. This is
        # result-preserving because the stalling database never returns anything anyway.
        mapper = OrthoInspectorOrthologMapper(map_to_organism=2, map_from_organism=1, gene_id_type='UniProtKB AC/ID')
        # Eukaryota2023 is the LARGEST valid database and contains both organisms -- current code
        # would try it first.
        monkeypatch.setattr(
            OrthoInspectorOrthologMapper,
            'get_database_organisms',
            staticmethod(lambda session=None: {'Eukaryota2023': {1, 2, 3, 4, 5, 6}, 'GoodDB': {1, 2}}),
        )
        monkeypatch.setattr(mapper, 'translate_ids', lambda ids, session=None: (['g1'], ['g1']))
        monkeypatch.setattr(io, 'load_cached_file', lambda *a, **k: None)
        monkeypatch.setattr(io, 'cache_file', lambda *a, **k: None)
        monkeypatch.setattr(io, 'translate_mappings', lambda ids, translated, m1, m2: (m1, m2))

        calls = []

        def fake_get(url, **kwargs):
            calls.append(url)
            resp = MagicMock()
            resp.raise_for_status.return_value = None
            resp.json.return_value = {
                'data': [{'type': 'One-to-One', 'species': 2, 'inparalogs': ['g1'], 'orthologs': ['o1']}]
            }
            return resp

        fake_session = MagicMock()
        fake_session.get.side_effect = fake_get
        monkeypatch.setattr(io, 'get_session', lambda retries: fake_session)

        one2one, one2many = mapper.get_orthologs(('g1',), 'first', 'auto')

        assert calls, 'no ortholog requests were made'
        assert not any('Eukaryota2023' in url for url in calls), (
            'the known-stalling database must never be requested in auto mode'
        )
        assert any('GoodDB' in url for url in calls)
        assert one2one.mapping_dict == {'g1': 'o1'}

    def test_get_database_organisms_returns_all_databases(self):
        # Locks the (now concurrent) /species fan-out: every listed database must appear in the
        # result mapped to the exact frozenset of organism ids its /species endpoint reports.
        api = OrthoInspectorOrthologMapper.API_URL
        with requests_mock.Mocker() as m:
            m.get(f'{api}/databases', json={'data': ['DBone', 'DBtwo', 'DBthree']})
            m.get(
                f'{api}/DBone/species', json={'meta': {'status': 'success'}, 'data': [{'id': 1}, {'id': 2}, {'id': 3}]}
            )
            m.get(f'{api}/DBtwo/species', json={'meta': {'status': 'success'}, 'data': [{'id': 2}, {'id': 4}]})
            m.get(f'{api}/DBthree/species', json={'meta': {'status': 'success'}, 'data': [{'id': 5}]})
            result = OrthoInspectorOrthologMapper.get_database_organisms()

        assert result == {'DBone': frozenset({1, 2, 3}), 'DBtwo': frozenset({2, 4}), 'DBthree': frozenset({5})}

    def test_get_database_organisms_degrades_when_one_database_reports_failure(self):
        # A degraded OrthoInspector database (meta.status != 'success') must not crash the whole
        # lookup, and must not tell the scientist to file an RNAlysis bug -- it is an external
        # service problem. Warn and skip it, like the neighbouring stall/timeout paths do.
        api = OrthoInspectorOrthologMapper.API_URL
        with requests_mock.Mocker() as m:
            m.get(f'{api}/databases', json={'data': ['GoodDB', 'DegradedDB']})
            m.get(f'{api}/GoodDB/species', json={'meta': {'status': 'success'}, 'data': [{'id': 1}, {'id': 2}]})
            m.get(f'{api}/DegradedDB/species', json={'meta': {'status': 'error'}, 'data': []})
            with pytest.warns(UserWarning, match='DegradedDB'):
                result = OrthoInspectorOrthologMapper.get_database_organisms()

        # the healthy database is still usable; the degraded one contributes no organisms
        assert result['GoodDB'] == frozenset({1, 2})
        assert result.get('DegradedDB', frozenset()) == frozenset()

    def test_get_database_organisms_degraded_warning_does_not_blame_rnalysis(self):
        api = OrthoInspectorOrthologMapper.API_URL
        with requests_mock.Mocker() as m:
            m.get(f'{api}/databases', json={'data': ['DegradedDB']})
            m.get(f'{api}/DegradedDB/species', json={'meta': {'status': 'maintenance'}, 'data': []})
            with pytest.warns(UserWarning) as record:
                OrthoInspectorOrthologMapper.get_database_organisms()

        text = ' '.join(str(w.message) for w in record)
        assert 'bug in RNAlysis' not in text
        assert 'OrthoInspector' in text
        assert 'maintenance' in text  # the reported status is surfaced for diagnosis

    def test_get_database_organisms_empty_database_list(self):
        # If OrthoInspector lists no databases, the concurrent fan-out must return {} rather than
        # crash (ThreadPoolExecutor(max_workers=0) raises ValueError) -- the 'if databases' guard.
        with requests_mock.Mocker() as m:
            m.get(f'{OrthoInspectorOrthologMapper.API_URL}/databases', json={'data': []})
            assert OrthoInspectorOrthologMapper.get_database_organisms() == {}

    def test_explicitly_requested_stalling_database_is_not_skipped(self, monkeypatch):
        # The skip applies to 'auto' selection only. If a user explicitly asks for a database that
        # happens to be on the stall-list, we still honor the request (and let it fail on its own).
        mapper = OrthoInspectorOrthologMapper(map_to_organism=2, map_from_organism=1, gene_id_type='UniProtKB AC/ID')
        stalling_db = next(iter(OrthoInspectorOrthologMapper.KNOWN_STALLING_DATABASES))
        monkeypatch.setattr(
            OrthoInspectorOrthologMapper,
            'get_databases',
            staticmethod(lambda session=None: frozenset({stalling_db, 'GoodDB'})),
        )
        monkeypatch.setattr(mapper, 'translate_ids', lambda ids, session=None: (['g1'], ['g1']))
        monkeypatch.setattr(io, 'load_cached_file', lambda *a, **k: None)
        monkeypatch.setattr(io, 'cache_file', lambda *a, **k: None)
        monkeypatch.setattr(io, 'translate_mappings', lambda ids, translated, m1, m2: (m1, m2))

        calls = []

        def fake_get(url, **kwargs):
            calls.append(url)
            resp = MagicMock()
            resp.raise_for_status.return_value = None
            resp.json.return_value = {
                'data': [{'type': 'One-to-One', 'species': 2, 'inparalogs': ['g1'], 'orthologs': ['o1']}]
            }
            return resp

        fake_session = MagicMock()
        fake_session.get.side_effect = fake_get
        monkeypatch.setattr(io, 'get_session', lambda retries: fake_session)

        mapper.get_orthologs(('g1',), 'first', stalling_db)

        assert any(stalling_db in url and '/orthologs/' in url for url in calls), (
            "an explicitly-requested database must still be queried even if it's on the stall-list"
        )


@pytest.mark.skipif(not PANTHERDB_AVAILABLE, reason='PantherDB not available')
class TestPantherOrthologMapper:
    # Define a fixture to create an instance of PantherOrthologMapper for testing
    @pytest.fixture
    def ortholog_mapper(self):
        # Supply valid parameters for the class constructor
        return PantherOrthologMapper(
            map_to_organism='organism1', map_from_organism='organism2', gene_id_type='gene_type'
        )

    # Test the constructor of PantherOrthologMapper
    def test_constructor(self, ortholog_mapper):
        assert ortholog_mapper.map_to_organism == 'organism1'
        assert ortholog_mapper.map_from_organism == 'organism2'
        assert ortholog_mapper.gene_id_type == 'gene_type'

    # Test the translate_ids method
    def test_translate_ids(self, ortholog_mapper, monkeypatch):
        ids = ('gene1', 'gene2')

        # Monkeypatch GeneIDTranslator to return the same translation
        class MockGeneIDTranslator:
            def __init__(self, gene_id_type, target_gene_id_type, session=None):
                assert gene_id_type == 'gene_type'
                assert target_gene_id_type == 'UniProtKB AC/ID'
                assert session is None or isinstance(session, requests.Session)

            def run(self, ids):
                assert ids == ('gene1', 'gene2')
                return GeneIDDict({'gene1': 'trans_gene1', 'gene2': 'trans_gene2'})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)

        translated_ids = ortholog_mapper.translate_ids(ids)
        assert isinstance(translated_ids, tuple)
        assert isinstance(translated_ids[0], list)
        assert isinstance(translated_ids[1], list)
        assert translated_ids == (['gene1', 'gene2'], ['trans_gene1', 'trans_gene2'])

    # NOTE ON DB-VERSION-DRIFT ROBUSTNESS: this test used to assert a frozen exact key order and
    # exact 'first'-mode UniProt accessions (same brittle pattern that broke
    # TestEnsemblOrthologMapper). PantherDB reruns its ortholog classification periodically,
    # which can change which accession is picked as "least diverged"/"first"/"last" even though
    # the mapper's own logic hasn't changed, so we check structural invariants instead. Could not
    # be re-verified against a live PantherDB response in this environment (PantherDB's HTTP
    # endpoint currently 404s / is unreachable here, so PANTHERDB_AVAILABLE is False and this
    # class is skipped) -- this hardening is therefore based on the code + test structure alone,
    # matching the same treatment already applied and verified live for Ensembl and PhylomeDB.
    @pytest.mark.parametrize(
        'filter_least_diverged,non_unique_mode', [(True, 'first'), (False, 'last'), (True, 'random')]
    )
    def test_get_orthologs(self, filter_least_diverged, non_unique_mode):
        ids = ('G5EDF7', 'P34544')
        ortholog_mapper = PantherOrthologMapper(
            map_to_organism=9606, map_from_organism=6239, gene_id_type='UniProtKB AC/ID'
        )

        ortholog_one2one, ortholog_one2many = ortholog_mapper.get_orthologs(ids, non_unique_mode, filter_least_diverged)

        assert isinstance(ortholog_one2one, OrthologDict)
        assert isinstance(ortholog_one2many, OrthologDict)

        # keys must never be invented -- whichever subset of the query gets mapped, it can only
        # be drawn from the IDs we asked about.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ids)
        assert set(ortholog_one2many.mapping_dict.keys()) <= set(ids)
        # one2one is a collapsed view of one2many -- it can never contain a gene that one2many
        # doesn't also know about.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ortholog_one2many.mapping_dict.keys())

        # both genes are well-conserved and known to have a human ortholog in PantherDB -- this
        # still catches a mapper that regresses to returning nothing, without hard-coding which
        # exact accession PantherDB currently reports.
        assert len(ortholog_one2one) > 0

        id_pattern = re.compile(r'^[A-Z][A-Z0-9]{5,9}$')  # plausible UniProt-style accession
        for gene, target in ortholog_one2one.mapping_dict.items():
            # whichever non_unique_mode/filter was requested, the chosen value must always be
            # one of the raw candidates reported for that gene.
            assert target in ortholog_one2many[gene]
            assert id_pattern.match(target), f'unexpected ortholog ID format: {target}'

    # Same drift-robustness treatment as test_get_orthologs above -- PantherDB's paralog
    # classification for these genes can change over time even though the mapper works fine.
    def test_get_paralogs(self):
        ids = ('G5EDF7', 'P34707')
        ortholog_mapper = PantherOrthologMapper(
            map_to_organism=6239, map_from_organism=6239, gene_id_type='UniProtKB AC/ID'
        )

        paralogs = ortholog_mapper.get_paralogs(ids)

        assert isinstance(paralogs, OrthologDict)
        assert set(paralogs.mapping_dict.keys()) <= set(ids)
        # both genes are well-known to have paralogs within C. elegans -- a mapper regression
        # that stopped finding paralogs entirely would show up as an empty dict here.
        assert len(paralogs) > 0

        id_pattern = re.compile(r'^[A-Z0-9]{6,10}$')  # plausible UniProt-style accession
        for key, values in paralogs.mapping_dict.items():
            assert len(values) > 0
            assert all(id_pattern.match(v) for v in values), f'unexpected paralog ID format(s): {values}'


class _PantherIdentityTranslator:
    """Stand-in for GeneIDTranslator so PantherOrthologMapper.translate_ids() needs no network."""

    def __init__(self, *args, **kwargs):
        pass

    def run(self, ids):
        return GeneIDDict({this_id: this_id for this_id in ids})


def _panther_fake_session(json_side_effect):
    """A session whose every .post() returns a 200 response with the given .json() side effect."""
    resp = MagicMock()
    resp.raise_for_status.return_value = None
    resp.json.side_effect = json_side_effect
    session = MagicMock()
    session.post.return_value = resp
    return session


def _empty_body_error():
    # what requests raises when the body of a 200 response is empty / not valid JSON
    raise requests.exceptions.JSONDecodeError('Expecting value', '', 0)


@pytest.mark.unit
def test_panther_get_orthologs_degrades_gracefully_on_empty_response(monkeypatch):
    # PantherDB intermittently answers with an empty HTTP 200 body (its urllib3 Retry only covers
    # 5xx/connection errors, not a 200), so req.json() raises JSONDecodeError. The mapper must not
    # crash the whole run -- it should retry and, if the body stays empty, degrade to an empty
    # result (the same graceful skip it already does for a JSON response missing the mapping keys).
    monkeypatch.setattr(io, 'GeneIDTranslator', _PantherIdentityTranslator)
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    fake_session = _panther_fake_session(_empty_body_error)
    monkeypatch.setattr(io, 'get_session', lambda retries: fake_session)

    mapper = PantherOrthologMapper(map_to_organism=9606, map_from_organism=6239, gene_id_type='UniProtKB AC/ID')
    one2one, one2many = mapper.get_orthologs(('G5EDF7', 'P34544'), 'first', True)

    assert isinstance(one2one, OrthologDict) and isinstance(one2many, OrthologDict)
    assert one2one.mapping_dict == {}
    assert one2many.mapping_dict == {}
    # each of the 2 genes was retried the configured number of times before giving up
    assert fake_session.post.call_count == 2 * mapper.EMPTY_RESPONSE_RETRIES


@pytest.mark.unit
def test_panther_get_orthologs_retries_empty_response_then_succeeds(monkeypatch):
    # a transient empty 200 on the first attempt should be retried, and the recovered response
    # used -- so a momentary PantherDB hiccup doesn't silently drop a gene's orthologs.
    monkeypatch.setattr(io, 'GeneIDTranslator', _PantherIdentityTranslator)
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)

    good_payload = {
        'search': {'mapping': {'mapped': [{'id': 'x', 'target_gene': 'HUMAN|UniProtKB=P12345', 'ortholog': 'LDO'}]}}
    }
    calls = {'n': 0}

    def empty_then_good():
        calls['n'] += 1
        if calls['n'] == 1:
            raise requests.exceptions.JSONDecodeError('Expecting value', '', 0)
        return good_payload

    fake_session = _panther_fake_session(empty_then_good)
    monkeypatch.setattr(io, 'get_session', lambda retries: fake_session)

    mapper = PantherOrthologMapper(map_to_organism=9606, map_from_organism=6239, gene_id_type='UniProtKB AC/ID')
    one2one, one2many = mapper.get_orthologs(('P34544',), 'first', True)

    assert one2one.mapping_dict == {'P34544': 'P12345'}
    assert one2many.mapping_dict == {'P34544': ['P12345']}
    assert calls['n'] == 2  # failed once, retried once, then succeeded


@pytest.mark.unit
def test_panther_get_paralogs_degrades_gracefully_on_empty_response(monkeypatch):
    # same resilience requirement as get_orthologs, for the paralog endpoint
    monkeypatch.setattr(io, 'GeneIDTranslator', _PantherIdentityTranslator)
    monkeypatch.setattr(io.time, 'sleep', lambda *args, **kwargs: None)
    fake_session = _panther_fake_session(_empty_body_error)
    monkeypatch.setattr(io, 'get_session', lambda retries: fake_session)

    mapper = PantherOrthologMapper(map_to_organism=6239, map_from_organism=6239, gene_id_type='UniProtKB AC/ID')
    paralogs = mapper.get_paralogs(('G5EDF7', 'P34707'))

    assert isinstance(paralogs, OrthologDict)
    assert paralogs.mapping_dict == {}
    assert fake_session.post.call_count == 2 * mapper.EMPTY_RESPONSE_RETRIES


def _ensembl_http_error(status: int, headers=None):
    request_info = MagicMock()
    request_info.real_url = 'https://rest.ensembl.org/homology/id/Caenorhabditis_elegans/WBGene00004804'
    return io.aiohttp.ClientResponseError(
        request_info=request_info, history=(), status=status, message=f'HTTP {status}', headers=headers or {}
    )


class _FakeEnsemblResponse:
    def __init__(self, payload):
        self.payload = payload

    async def json(self):
        return self.payload


class _FakeEnsemblRequest:
    """Async context manager standing in for ``aiohttp.ClientSession.get(...)``."""

    def __init__(self, outcome):
        self.outcome = outcome

    async def __aenter__(self):
        if isinstance(self.outcome, BaseException):
            raise self.outcome
        return _FakeEnsemblResponse(self.outcome)

    async def __aexit__(self, *exc_info):
        return False


class _FakeEnsemblSession:
    """Replays a scripted sequence of outcomes (an exception to raise, or a JSON payload to return).

    Once the script runs out, the last outcome repeats (so ``[error]`` means "always fail").
    """

    def __init__(self, outcomes):
        self.outcomes = list(outcomes)
        self.calls = 0

    def get(self, url, headers=None, **kwargs):
        outcome = self.outcomes[min(self.calls, len(self.outcomes) - 1)]
        self.calls += 1
        return _FakeEnsemblRequest(outcome)

    post = get


@pytest.fixture
def ensembl_retry_sleeps(monkeypatch):
    """Record (instead of actually sleeping) every wait EnsemblRestClient makes between retries."""
    sleeps = []

    async def fake_sleep(seconds):
        sleeps.append(seconds)

    monkeypatch.setattr(io.EnsemblRestClient.perform_api_action.retry, 'sleep', fake_sleep)
    # the Retry-After pause for HTTP 429 calls asyncio.sleep directly
    monkeypatch.setattr(io.asyncio, 'sleep', fake_sleep)
    return sleeps


def _ensembl_client_with(outcomes):
    client = io.EnsemblRestClient()
    client.session = _FakeEnsemblSession(outcomes)
    return client


@pytest.mark.unit
@pytest.mark.parametrize('status', [500, 502, 503, 504])
def test_ensembl_client_recovers_from_transient_5xx(ensembl_retry_sleeps, status):
    # CI run 34836949911: Ensembl answered a cold homology query with a transient HTTP 500, and the
    # whole retry budget (5 attempts, ~3s of backoff) ran out before the server recovered. A run of
    # 5xx responses followed by success must now be absorbed by the retry policy.
    payload = {'data': [{'id': 'WBGene00004804', 'homologies': []}]}
    client = _ensembl_client_with([_ensembl_http_error(status)] * 5 + [payload])

    result = io.asyncio.run(client.perform_api_action('get', 'homology/id/x'))

    assert result == payload
    assert client.session.calls == 6
    assert len(ensembl_retry_sleeps) == 5


@pytest.mark.unit
def test_ensembl_client_5xx_backoff_budget(ensembl_retry_sleeps):
    # A server that keeps failing gets roughly 30-60s of growing, jittered backoff in total (long
    # enough to outlast a hiccup, short enough not to hang a GUI operation), then gives up with the
    # same tenacity.RetryError as before, so callers' existing error handling still applies.
    client = _ensembl_client_with([_ensembl_http_error(500)])

    with pytest.raises(io.tenacity.RetryError):
        io.asyncio.run(client.perform_api_action('get', 'homology/id/x'))

    assert client.session.calls == io.EnsemblRestClient.RETRY_MAX_ATTEMPTS
    assert len(ensembl_retry_sleeps) == io.EnsemblRestClient.RETRY_MAX_ATTEMPTS - 1
    assert 30 <= sum(ensembl_retry_sleeps) <= 60
    # exponential growth, capped per wait (cap + jitter)
    assert ensembl_retry_sleeps[0] < ensembl_retry_sleeps[-1]
    assert max(ensembl_retry_sleeps) <= io.EnsemblRestClient.RETRY_MAX_BACKOFF + io.EnsemblRestClient.RETRY_JITTER


@pytest.mark.unit
def test_ensembl_client_backoff_is_jittered(ensembl_retry_sleeps):
    # concurrent requests that fail together must not all retry in lockstep -- including the later,
    # capped waits (a cap applied after the jitter would clamp them all to the same value)
    for _ in range(2):
        client = _ensembl_client_with([_ensembl_http_error(503)])
        with pytest.raises(io.tenacity.RetryError):
            io.asyncio.run(client.perform_api_action('get', 'homology/id/x'))
    n_waits = io.EnsemblRestClient.RETRY_MAX_ATTEMPTS - 1
    first_run, second_run = ensembl_retry_sleeps[:n_waits], ensembl_retry_sleeps[n_waits:]
    assert first_run[-1] != second_run[-1]
    assert first_run[-2] != second_run[-2]


class _FakeMonotonicClock:
    """Stands in for the ``time`` module tenacity uses to measure how long it has been retrying."""

    def __init__(self):
        self.now = 0.0

    def monotonic(self):
        return self.now


@pytest.mark.unit
def test_ensembl_client_queued_request_still_gets_all_retries(ensembl_retry_sleeps, monkeypatch):
    # run() starts every queued request at once (asyncio.gather), so a request for gene #5000 can sit
    # behind the semaphore/rate limiter for many minutes before its first attempt. That queueing time
    # must not eat into its retry budget: a single transient 500 on a late request must still be
    # retried, not abort the whole mapping.
    clock = _FakeMonotonicClock()
    monkeypatch.setattr(io.tenacity, 'time', clock)
    payload = {'data': []}

    class LateStartSession(_FakeEnsemblSession):
        def get(self, url, headers=None, **kwargs):
            if self.calls == 0:
                clock.now += 1000  # waited ~17 minutes in the queue before the first attempt ran
            return super().get(url, headers, **kwargs)

    client = io.EnsemblRestClient()
    client.session = LateStartSession([_ensembl_http_error(500), _ensembl_http_error(500), payload])

    assert io.asyncio.run(client.perform_api_action('get', 'homology/id/x')) == payload
    assert client.session.calls == 3


class _FakeClientSessionFactory:
    """Replaces aiohttp.ClientSession to capture the arguments EnsemblRestClient._run() opens it with."""

    def __init__(self, payload):
        self.payload = payload
        self.kwargs = None

    def __call__(self, *args, **kwargs):
        self.kwargs = kwargs
        factory = self

        class _Ctx:
            async def __aenter__(self):
                return _FakeEnsemblSession([factory.payload])

            async def __aexit__(self, *exc_info):
                return False

        return _Ctx()


@pytest.mark.unit
def test_ensembl_client_bounds_each_attempt_with_a_timeout(monkeypatch):
    # tenacity can't interrupt an attempt that is already running, so each attempt needs its own
    # timeout -- otherwise aiohttp's default (5 minutes) lets a single stalled request hang the GUI.
    factory = _FakeClientSessionFactory({'data': []})
    monkeypatch.setattr(io.aiohttp, 'ClientSession', factory)

    client = io.EnsemblRestClient()
    client.queue_action('get', 'info/species')
    assert client.run() == [{'data': []}]

    timeout = factory.kwargs['timeout']
    assert timeout.total == io.EnsemblRestClient.ATTEMPT_TIMEOUT
    assert io.EnsemblRestClient.ATTEMPT_TIMEOUT <= 60


@pytest.mark.unit
def test_ensembl_client_gives_bulk_post_requests_a_longer_timeout(ensembl_retry_sleeps):
    # A 1000-ID 'lookup/id' POST (the chunk size _ensembl_lookup_post_request uses) was measured
    # taking 28-70s against the live server, so the 60s per-attempt GET timeout would cut off
    # requests that would have succeeded. POSTs get their own, longer per-attempt timeout.
    class RecordingSession(_FakeEnsemblSession):
        def __init__(self, outcomes):
            super().__init__(outcomes)
            self.kwargs = []

        def get(self, url, headers=None, **kwargs):
            self.kwargs.append(kwargs)
            return super().get(url, headers, **kwargs)

        post = get

    client = io.EnsemblRestClient()
    client.session = RecordingSession([{}])
    io.asyncio.run(client.perform_api_action('post', 'lookup/id', params={'ids': ['a']}))
    io.asyncio.run(client.perform_api_action('get', 'info/species'))

    post_kwargs, get_kwargs = client.session.kwargs
    assert post_kwargs['timeout'].total == io.EnsemblRestClient.POST_ATTEMPT_TIMEOUT
    assert io.EnsemblRestClient.POST_ATTEMPT_TIMEOUT >= 2 * 70
    assert 'timeout' not in get_kwargs  # GETs use the session-wide ATTEMPT_TIMEOUT


@pytest.mark.unit
@pytest.mark.parametrize('status', [400, 403, 404])
def test_ensembl_client_does_not_retry_client_errors(ensembl_retry_sleeps, status):
    # a 4xx (other than 429) means the request itself is wrong -- retrying can't help, so fail fast
    # with the original error instead of burning the (now much longer) 5xx backoff budget.
    client = _ensembl_client_with([_ensembl_http_error(status), {'data': []}])

    with pytest.raises(io.aiohttp.ClientResponseError) as excinfo:
        io.asyncio.run(client.perform_api_action('get', 'homology/id/x'))

    assert excinfo.value.status == status
    assert client.session.calls == 1
    assert ensembl_retry_sleeps == []


@pytest.mark.unit
def test_ensembl_client_retries_rate_limit_honouring_retry_after(ensembl_retry_sleeps):
    # HTTP 429 is transient: honour Ensembl's Retry-After header, then retry
    payload = {'data': []}
    client = _ensembl_client_with([_ensembl_http_error(429, {'Retry-After': '2.5'}), payload])

    assert io.asyncio.run(client.perform_api_action('get', 'homology/id/x')) == payload
    assert client.session.calls == 2
    assert 2.5 in ensembl_retry_sleeps


@pytest.mark.unit
@pytest.mark.parametrize('retry_after', ['3600', 'Wed, 21 Oct 2026 07:28:00 GMT', 'garbage'])
def test_ensembl_client_caps_retry_after(ensembl_retry_sleeps, retry_after):
    # the Retry-After pause holds a semaphore slot and isn't covered by the per-attempt timeout, so
    # a huge value must be capped, and a non-numeric one (an HTTP date) must not crash the request
    payload = {'data': []}
    client = _ensembl_client_with([_ensembl_http_error(429, {'Retry-After': retry_after}), payload])

    assert io.asyncio.run(client.perform_api_action('get', 'homology/id/x')) == payload
    assert client.session.calls == 2
    assert max(ensembl_retry_sleeps) <= io.EnsemblRestClient.RETRY_MAX_BACKOFF + io.EnsemblRestClient.RETRY_JITTER
    assert io.EnsemblRestClient.RETRY_MAX_BACKOFF in ensembl_retry_sleeps


@pytest.mark.unit
@pytest.mark.parametrize(
    'make_exc',
    [
        lambda: io.asyncio.TimeoutError(),
        lambda: io.aiohttp.ServerDisconnectedError(),
        lambda: io.aiohttp.ClientConnectorError(MagicMock(), OSError('connection refused')),
        lambda: io.aiohttp.ClientPayloadError('Response payload is not completed'),
    ],
)
def test_ensembl_client_retries_connection_level_errors(ensembl_retry_sleeps, make_exc):
    payload = {'data': []}
    client = _ensembl_client_with([make_exc(), payload])

    assert io.asyncio.run(client.perform_api_action('get', 'homology/id/x')) == payload
    assert client.session.calls == 2


class TestEnsemblOrthologMapper:
    # Define a fixture to create an instance of EnsemblOrthologMapper for testing
    @pytest.fixture
    def ortholog_mapper(self):
        # Supply valid parameters for the class constructor
        return EnsemblOrthologMapper(
            map_to_organism='organism1', map_from_organism='organism2', gene_id_type='gene_type'
        )

    # Test the constructor of EnsemblOrthologMapper
    def test_constructor(self, ortholog_mapper):
        assert ortholog_mapper.map_to_organism == 'organism1'  # Replace with a valid organism
        assert ortholog_mapper.map_from_organism == 'organism2'  # Replace with a valid organism
        assert ortholog_mapper.gene_id_type == 'gene_type'  # Replace with a valid gene ID type

    # Test the translate_ids method
    def test_translate_ids(self, ortholog_mapper, monkeypatch):
        ids = ('gene1', 'gene2')

        # Monkeypatch GeneIDTranslator to return the same translation
        class MockGeneIDTranslator:
            def __init__(self, gene_id_type, target_gene_id_type, session=None):
                assert gene_id_type == 'gene_type'
                assert target_gene_id_type == 'Ensembl Genomes'
                assert session is None or isinstance(session, requests.Session)

            def run(self, ids):
                assert ids == ('gene1', 'gene2')
                return GeneIDDict({'gene1': 'trans_gene1', 'gene2': 'trans_gene2'})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)

        translated_ids = ortholog_mapper.translate_ids(ids)
        assert isinstance(translated_ids, tuple)
        assert isinstance(translated_ids[0], list)
        assert isinstance(translated_ids[1], list)
        assert translated_ids == (['gene1', 'gene2'], ['trans_gene1', 'trans_gene2'])

    # NOTE ON DB-VERSION-DRIFT ROBUSTNESS (see also test_get_orthologs below):
    # These tests used to assert an exact, frozen set of WBGene paralog IDs. Ensembl periodically
    # reruns its all-vs-all Compara pipeline, which reshuffles exactly which paralog is considered
    # "best" and which secondary hits show up -- the previous frozen-list assertions broke as soon
    # as that happened, even though the mapper itself was working correctly. We now check
    # structural/consistency invariants that hold regardless of which specific IDs Ensembl reports.
    @pytest.mark.skipif(not ENSEMBL_AVAILABLE, reason='Ensembl API is not available at the moment')
    def test_get_paralogs(self):
        ids = ('G5EDF7', 'P34707')
        ortholog_mapper = EnsemblOrthologMapper(
            map_to_organism=6239, map_from_organism=6239, gene_id_type='UniProtKB AC/ID'
        )

        best_match = ortholog_mapper.get_paralogs(ids, filter_percent_identity=True)
        all_matches = ortholog_mapper.get_paralogs(ids, filter_percent_identity=False)

        assert isinstance(best_match, OrthologDict)
        assert isinstance(all_matches, OrthologDict)

        # both genes are well-known to have paralogs within C. elegans -- a mapper regression
        # that stopped finding paralogs entirely would show up as an empty dict here, regardless
        # of which exact IDs the current Ensembl release reports.
        assert len(best_match) > 0
        assert len(all_matches) > 0
        # keys must never be invented -- whatever subset gets mapped must be drawn from the query
        assert set(best_match.mapping_dict.keys()) <= set(ids)
        assert set(all_matches.mapping_dict.keys()) <= set(ids)

        # C. elegans gene IDs (source and target here, since we're mapping the organism to
        # itself) are WormBase Gene IDs, a stable ID format that isn't expected to change.
        id_pattern = re.compile(r'^WBGene\d+$')
        for key, value in best_match.mapping_dict.items():
            # the "best" (highest percent-identity) paralog must itself be a member of the
            # full candidate list -- a structural relationship that holds no matter which
            # paralog Ensembl currently considers closest.
            assert key in all_matches
            assert value in all_matches[key]
            assert id_pattern.match(value), f'unexpected paralog ID format: {value}'

        for key, values in all_matches.mapping_dict.items():
            assert len(values) > 0
            assert all(id_pattern.match(v) for v in values)

    @pytest.mark.skipif(not ENSEMBL_AVAILABLE, reason='Ensembl API is not available at the moment')
    @pytest.mark.parametrize('non_unique_mode', ['first', 'last', 'random'])
    def test_get_orthologs(self, non_unique_mode):
        ids = ('G5EDF7', 'P34544')

        # Root cause of the original CI failure: mapping a C. elegans gene (Ensembl Metazoa
        # collection) to a *human* gene (Ensembl vertebrates collection) via
        # target_taxon=9606 now returns zero homologies from Ensembl's REST API -- confirmed
        # independently of these two IDs, using several extremely conserved C. elegans genes
        # (actin, myosin, FOXO, insulin receptor, ras, caspase) in both directions. This looks
        # like a structural change in how Ensembl computes/serves comparative genomics data
        # (cross-division homology no longer seems to be exposed), not merely "the IDs changed".
        # Mapping within the same collection (elegans -> fly) is still fully functional, so we
        # target that pair to keep this a genuine, currently-working integration test of the
        # mapper's logic, while still tolerating ordinary ID-level churn via the invariants below.
        ortholog_mapper = EnsemblOrthologMapper(
            map_to_organism=7227, map_from_organism=6239, gene_id_type='UniProtKB AC/ID'
        )

        ortholog_one2one, ortholog_one2many = ortholog_mapper.get_orthologs(ids, non_unique_mode)

        assert isinstance(ortholog_one2one, OrthologDict)
        assert isinstance(ortholog_one2many, OrthologDict)

        # keys must never be invented -- whichever subset of the query Ensembl currently maps,
        # it can only be drawn from the IDs we asked about.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ids)
        assert set(ortholog_one2many.mapping_dict.keys()) <= set(ids)
        # one2one is a collapsed view of one2many -- it can never contain a gene that one2many
        # doesn't also know about, regardless of how Ensembl's homology calls change over time.
        assert set(ortholog_one2one.mapping_dict.keys()) <= set(ortholog_one2many.mapping_dict.keys())

        # both genes currently have a well-supported fly ortholog; requiring *some* content
        # (rather than a frozen ID) still catches a mapper that regresses to returning nothing,
        # without breaking every time Ensembl's gene models/IDs are rebuilt.
        assert len(ortholog_one2one) > 0

        for gene, target in ortholog_one2one.mapping_dict.items():
            # whichever non_unique_mode was requested, the value it settles on must always be
            # one of the raw candidates reported for that gene -- this is the actual selection
            # contract of the mapper, and holds no matter how many/which candidates Ensembl
            # reports in the future (see test_get_orthologs_non_unique_mode_selects_among_tied_
            # candidates below for a network-free test that pins down 'first' vs 'last' vs
            # 'random' precisely, using synthetic tied candidates).
            assert target in ortholog_one2many[gene]
            assert isinstance(target, str) and len(target) > 0

    def test_get_orthologs_non_unique_mode_selects_among_tied_candidates(self, monkeypatch):
        # Pure unit test (no network, no skipif needed) that pins down the actual selection
        # LOGIC behind non_unique_mode, independent of whatever Ensembl happens to return on a
        # given day. Three candidate orthologs are given a tied (highest) percent identity so
        # that 'first' and 'last' are forced to disagree, proving the mapper's tie-break is
        # deterministic and 'random' still only ever picks among the legitimate candidates.
        class MockGeneIDTranslator:
            def __init__(self, gene_id_type, target_gene_id_type, session=None):
                pass

            def run(self, ids):
                return GeneIDDict({'gene1': 'SRC1'})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)

        fake_response = [
            {
                'data': [
                    {
                        'id': 'SRC1',
                        'homologies': [
                            {'target': {'id': 'TARGET_A'}, 'source': {'perc_id': 90.0}},
                            {'target': {'id': 'TARGET_B'}, 'source': {'perc_id': 90.0}},
                            {'target': {'id': 'TARGET_C'}, 'source': {'perc_id': 90.0}},
                        ],
                    }
                ]
            }
        ]
        monkeypatch.setattr(io.EnsemblRestClient, 'run', lambda self: fake_response)
        # get_orthologs() calls get_species_name() -> map_taxon_id(), which is a live UniProt
        # request. Stub it so this stays a genuinely offline unit test (the real species name is
        # irrelevant here: EnsemblRestClient.run is already mocked to return fake_response).
        monkeypatch.setattr(io.EnsemblOrthologMapper, 'get_species_name', lambda self: 'caenorhabditis_elegans')

        mapper = EnsemblOrthologMapper(map_to_organism=9606, map_from_organism=6239, gene_id_type='UniProtKB AC/ID')

        one2one_first, one2many = mapper.get_orthologs(('gene1',), 'first')
        one2one_last, _ = mapper.get_orthologs(('gene1',), 'last')
        one2one_random, _ = mapper.get_orthologs(('gene1',), 'random')

        assert one2one_first['gene1'] == 'TARGET_A'
        assert one2one_last['gene1'] == 'TARGET_C'
        assert one2one_random['gene1'] in ('TARGET_A', 'TARGET_B', 'TARGET_C')
        assert set(one2many['gene1']) == {'TARGET_A', 'TARGET_B', 'TARGET_C'}

    def test_get_orthologs_caches_homologies_per_gene(self, monkeypatch):
        # Regression/perf: the ortholog & paralog mappers issue one Ensembl homology GET per gene and
        # previously never cached the responses, so repeating the same query (e.g. the parametrized
        # non_unique_mode variants above, or simply re-running an analysis) re-hit Ensembl every time --
        # a driver of the flaky HTTP 400/429s under load. Homology responses are now stored in the daily
        # disk cache keyed by (species, gene, target taxon, type), so an identical follow-up query is
        # served from cache and never touches the network again.
        cache = {}
        monkeypatch.setattr(io, 'load_cached_file', lambda fname: cache.get(fname))
        monkeypatch.setattr(io, 'cache_file', lambda content, fname: cache.__setitem__(fname, content))

        class MockGeneIDTranslator:
            def __init__(self, *args, **kwargs):
                pass

            def run(self, ids):
                return GeneIDDict({this_id: this_id for this_id in ids})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)
        monkeypatch.setattr(io.EnsemblOrthologMapper, 'get_species_name', lambda self: 'caenorhabditis_elegans')

        run_calls = []
        fake_response = [
            {'data': [{'id': 'gene1', 'homologies': [{'target': {'id': 'TARGET_A'}, 'source': {'perc_id': 90.0}}]}]}
        ]

        def counting_run(self):
            run_calls.append(1)
            return fake_response

        monkeypatch.setattr(io.EnsemblRestClient, 'run', counting_run)

        mapper = EnsemblOrthologMapper(map_to_organism=7227, map_from_organism=6239, gene_id_type='UniProtKB AC/ID')

        first_one2one, _ = mapper.get_orthologs(('gene1',), 'first')
        second_one2one, _ = mapper.get_orthologs(('gene1',), 'first')

        # the network layer was invoked exactly once; the second identical query came from the cache
        assert len(run_calls) == 1
        assert first_one2one['gene1'] == second_one2one['gene1'] == 'TARGET_A'
        assert len(cache) == 1  # the gene's homologies were written to the cache

    def test_get_orthologs_cache_keyed_by_requested_id_not_echoed_id(self, monkeypatch):
        # The homology response's 'id' field echoes back whatever Ensembl considers canonical, which is
        # not guaranteed to be byte-identical to the ID we requested (e.g. Ensembl may append/normalize a
        # version suffix). The cache-MISS path must key results by the *requested* gene ID -- the same key
        # the cache-HIT path and translate_mappings() use -- otherwise (a) the mapped gene is silently
        # dropped from the result, and (b) a repeat query never finds the cache entry and re-hits Ensembl,
        # so a first run and a cached re-run of the same query could disagree. Two genes also pin down that
        # responses are paired with requests by order, not by the echoed ID.
        cache = {}
        monkeypatch.setattr(io, 'load_cached_file', lambda fname: cache.get(fname))
        monkeypatch.setattr(io, 'cache_file', lambda content, fname: cache.__setitem__(fname, content))

        class MockGeneIDTranslator:
            def __init__(self, *args, **kwargs):
                pass

            def run(self, ids):
                return GeneIDDict({this_id: this_id for this_id in ids})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)
        monkeypatch.setattr(io.EnsemblOrthologMapper, 'get_species_name', lambda self: 'caenorhabditis_elegans')

        run_calls = []
        # Ensembl echoes a version-suffixed ID ('REQ1.1') that differs from the requested 'REQ1'. Response
        # order matches the queued request order (asyncio.gather preserves order).
        fake_response = [
            {'data': [{'id': 'REQ1.1', 'homologies': [{'target': {'id': 'ORTH1'}, 'source': {'perc_id': 90.0}}]}]},
            {'data': [{'id': 'REQ2.1', 'homologies': [{'target': {'id': 'ORTH2'}, 'source': {'perc_id': 88.0}}]}]},
        ]

        def counting_run(self):
            run_calls.append(1)
            return fake_response

        monkeypatch.setattr(io.EnsemblRestClient, 'run', counting_run)

        mapper = EnsemblOrthologMapper(map_to_organism=7227, map_from_organism=6239, gene_id_type='UniProtKB AC/ID')

        first_one2one, _ = mapper.get_orthologs(('REQ1', 'REQ2'), 'first')
        second_one2one, _ = mapper.get_orthologs(('REQ1', 'REQ2'), 'first')

        # genes are keyed by the requested IDs, so neither is dropped
        assert first_one2one.mapping_dict == {'REQ1': 'ORTH1', 'REQ2': 'ORTH2'}
        # the cached re-run reproduces the first run exactly and does not re-hit the network
        assert second_one2one.mapping_dict == first_one2one.mapping_dict
        assert len(run_calls) == 1

    @staticmethod
    def _offline_mapper(monkeypatch, fake_response):
        # Fully offline: no cache, identity ID translation, stubbed species name and Ensembl responses.
        monkeypatch.setattr(io, 'load_cached_file', lambda fname: None)
        monkeypatch.setattr(io, 'cache_file', lambda content, fname: None)

        class MockGeneIDTranslator:
            def __init__(self, *args, **kwargs):
                pass

            def run(self, ids):
                return GeneIDDict({this_id: this_id for this_id in ids})

        monkeypatch.setattr(io, 'GeneIDTranslator', MockGeneIDTranslator)
        monkeypatch.setattr(io.EnsemblOrthologMapper, 'get_species_name', lambda self: 'caenorhabditis_elegans')
        monkeypatch.setattr(io.EnsemblRestClient, 'run', lambda self: fake_response)
        return EnsemblOrthologMapper(map_to_organism=9606, map_from_organism=6239, gene_id_type='UniProtKB AC/ID')

    def test_get_orthologs_warns_about_cross_division_when_nothing_maps(self, monkeypatch):
        # Issue #82: Ensembl REST does not serve orthologs across Ensembl divisions (e.g. C. elegans in
        # Ensembl Metazoa -> human in Ensembl vertebrates), so such a query silently returns zero
        # homologies for every gene. The user must get an actionable explanation, not just "0 out of N".
        fake_response = [{'data': [{'id': 'gene1', 'homologies': []}]}, {'data': [{'id': 'gene2', 'homologies': []}]}]
        mapper = self._offline_mapper(monkeypatch, fake_response)

        with pytest.warns(UserWarning) as record:
            one2one, one2many = mapper.get_orthologs(('gene1', 'gene2'), 'first')

        assert len(one2one) == 0
        assert len(one2many) == 0
        messages = [str(w.message) for w in record]
        division_msgs = [msg for msg in messages if 'Ensembl division' in msg]
        assert len(division_msgs) == 1
        msg = division_msgs[0]
        assert 'PantherDB' in msg
        assert 'PhylomeDB' in msg
        assert 'OrthoInspector' in msg

    def test_get_orthologs_no_cross_division_warning_when_some_genes_map(self, monkeypatch):
        fake_response = [
            {'data': [{'id': 'gene1', 'homologies': [{'target': {'id': 'ORTH1'}, 'source': {'perc_id': 90.0}}]}]},
            {'data': [{'id': 'gene2', 'homologies': []}]},
        ]
        mapper = self._offline_mapper(monkeypatch, fake_response)

        with warnings.catch_warnings(record=True) as record:
            warnings.simplefilter('always')
            one2one, _ = mapper.get_orthologs(('gene1', 'gene2'), 'first')

        assert one2one.mapping_dict == {'gene1': 'ORTH1'}
        messages = [str(w.message) for w in record]
        assert not any('Ensembl division' in msg for msg in messages)
        # the generic partial-mapping warning is still emitted
        assert any('1 out of 2' in msg for msg in messages)


class TestRunRScript:
    @mock.patch('rnalysis.utils.io.run_subprocess')
    def test_non_zero_return_code(self, mock_run_subprocess):
        # Set up the mock to return a non-zero return code
        def conditional_return(*args, **kwargs):
            if args[0][1] == '--help':
                return 0, ''
            else:
                return 1, ['warning1', 'warning2', 'Error: Something went wrong', 'traceback']

        # Set the side_effect to the conditional function
        mock_run_subprocess.side_effect = conditional_return

        # Define the script path and R installation folder
        script_path = 'tests/test_files/test_r_script.R'
        r_installation_folder = 'auto'

        # Execute the function with the mock in place
        with pytest.raises(ChildProcessError) as context:
            run_r_script(script_path, r_installation_folder)

        # Check if the expected error message is in the exception message
        expected_error_message = (
            "R script failed to execute: 'Error: Something went wrongtraceback'. See full error report below."
        )
        assert expected_error_message in str(context.value)

    @pytest.mark.parametrize(
        'r_path,expected',
        [
            ('auto', ['Rscript', 'tests/test_files/test_r_script.R']),
            ('D:/Program Files/R', ['D:/Program Files/R/bin/Rscript', 'tests/test_files/test_r_script.R']),
        ],
    )
    def test_run_r_script(self, monkeypatch, r_path, expected):
        script_path = 'tests/test_files/test_r_script.R'

        ran = []

        def mock_popen(process, stdout, stderr, shell=False):
            if ran:
                assert process == expected
                ran.append(2)
            else:
                assert process == [expected[0], '--help']
                ran.append(1)
            return MockProcess(0)

        monkeypatch.setattr(subprocess, 'Popen', mock_popen)

        run_r_script(script_path, r_path)
        assert ran == [1, 2]

    def test_run_r_script_not_installed(self, monkeypatch):
        def mock_popen(process, stdout, stderr, shell=False):
            return MockProcess(1)

        monkeypatch.setattr(subprocess, 'Popen', mock_popen)
        with pytest.raises(FileNotFoundError):
            run_r_script('tests/test_files/test_r_script.R')


@pytest.mark.parametrize(
    'genome_node,expected',
    [
        # PantherDB normally returns a list of genome dicts...
        (
            [{'long_name': 'Homo sapiens'}, {'long_name': 'Caenorhabditis elegans'}],
            ('Caenorhabditis elegans', 'Homo sapiens'),
        ),
        # ...but returns a single dict (not a list) when only one genome is present.
        ({'long_name': 'Homo sapiens'}, ('Homo sapiens',)),
        # entries without a long_name are skipped rather than raising.
        ([{'long_name': 'Homo sapiens'}, {'name': 'no_long_name'}], ('Homo sapiens',)),
    ],
)
def test_get_legal_panther_taxons_handles_list_and_single(monkeypatch, genome_node, expected):
    payload = {'search': {'output': {'genomes': {'genome': genome_node}}}}

    class _FakeResp:
        def raise_for_status(self):
            pass

        def json(self):
            return payload

    monkeypatch.setattr(io.requests, 'post', lambda *a, **kw: _FakeResp())
    io.get_legal_panther_taxons.cache_clear()
    try:
        assert io.get_legal_panther_taxons() == expected
    finally:
        io.get_legal_panther_taxons.cache_clear()


# get_legal_phylomedb_taxons used to iterate the species DataFrame itself, which yields whole
# Series rather than names, so its per-name filter tested `<first name>.isupper()` -- False for any
# real binomial -- and the function returned an empty tuple on every machine, live (issue #263). That
# emptied the PhylomeDB organism dropdown silently. These tests pin the per-value filtering, and that
# a well-formed species table can never again produce nothing.
@pytest.mark.unit  # fully mocked; opt out of the module's default integration_net tier
@pytest.mark.parametrize(
    'names,expected',
    [
        # sorted, one entry per species name
        (['Homo sapiens', 'Caenorhabditis elegans'], ('Caenorhabditis elegans', 'Homo sapiens')),
        # lowercase-initial entries (PhylomeDB lists e.g. unclassified/environmental samples) are dropped
        (['Homo sapiens', 'uncultured bacterium', 'candidate division TM6'], ('Homo sapiens',)),
        # duplicate names collapse to one
        (['Homo sapiens', 'Homo sapiens', 'Mus musculus'], ('Homo sapiens', 'Mus musculus')),
    ],
)
def test_get_legal_phylomedb_taxons_filters_per_name(monkeypatch, names, expected):
    species = pl.DataFrame({'taxid': list(range(len(names))), 'name': names})
    monkeypatch.setattr(io.PhylomeDBOrthologMapper, 'get_legal_species', staticmethod(lambda: species))
    io.get_legal_phylomedb_taxons.cache_clear()
    try:
        taxons = io.get_legal_phylomedb_taxons()
        assert taxons == expected
        assert all(isinstance(taxon, str) for taxon in taxons)  # not polars Series (the #263 bug)
    finally:
        io.get_legal_phylomedb_taxons.cache_clear()


@pytest.mark.unit  # fully mocked; opt out of the module's default integration_net tier
def test_get_legal_phylomedb_taxons_is_not_empty_for_a_realistic_species_table(monkeypatch):
    names = [f'Genus{i} species{i}' for i in range(500)] + ['unclassified organism']
    species = pl.DataFrame({'taxid': list(range(len(names))), 'name': names})
    monkeypatch.setattr(io.PhylomeDBOrthologMapper, 'get_legal_species', staticmethod(lambda: species))
    io.get_legal_phylomedb_taxons.cache_clear()
    try:
        taxons = io.get_legal_phylomedb_taxons()
        assert len(taxons) == 500
        assert 'unclassified organism' not in taxons
    finally:
        io.get_legal_phylomedb_taxons.cache_clear()


@pytest.mark.skipif(
    not PHYLOMEDB_AVAILABLE, reason='No internet connection or FTP server is down. Skipping PhylomeDB tests.'
)
def test_get_legal_phylomedb_taxons_live_is_populated():
    # The live counterpart of the tests above: catches a future change to PhylomeDB's species table
    # (or to its parsing) that empties the vocabulary again.
    taxons = io.get_legal_phylomedb_taxons()
    assert len(taxons) > 1000
    assert all(isinstance(taxon, str) and taxon[:1].isupper() for taxon in taxons)


@pytest.mark.unit  # fully mocked; opt out of the module's default integration_net tier
def test_get_legal_panther_taxons_passes_request_timeout(monkeypatch):
    # A bare requests.post with no timeout can hang forever; this runs at import time, so a hang
    # freezes app startup. Ensure a request timeout is always passed.
    captured = {}

    class _FakeResp:
        def raise_for_status(self):
            pass

        def json(self):
            return {'search': {'output': {'genomes': {'genome': [{'long_name': 'Homo sapiens'}]}}}}

    def _fake_post(*args, **kwargs):
        captured['timeout'] = kwargs.get('timeout')
        return _FakeResp()

    monkeypatch.setattr(io.requests, 'post', _fake_post)
    io.get_legal_panther_taxons.cache_clear()
    try:
        io.get_legal_panther_taxons()
    finally:
        io.get_legal_panther_taxons.cache_clear()
    assert captured['timeout'] == io.LEGAL_VALUES_REQUEST_TIMEOUT


@pytest.mark.unit  # fully mocked; opt out of the module's default integration_net tier
def test_get_legal_gene_id_types_passes_request_timeout(monkeypatch):
    captured = {}
    payload_text = (
        '{"groups": [{"groupName": "UniProt", "items": '
        '[{"displayName": "UniProtKB AC/ID", "name": "UniProtKB_AC-ID", '
        '"from": true, "to": false}]}]}'
    )

    class _FakeResp:
        text = payload_text

        def raise_for_status(self):
            pass

    def _fake_get(*args, **kwargs):
        captured['timeout'] = kwargs.get('timeout')
        return _FakeResp()

    monkeypatch.setattr(io.requests, 'get', _fake_get)
    io.get_legal_gene_id_types.cache_clear()
    try:
        io.get_legal_gene_id_types()
    finally:
        io.get_legal_gene_id_types.cache_clear()
    assert captured['timeout'] == io.LEGAL_VALUES_REQUEST_TIMEOUT
