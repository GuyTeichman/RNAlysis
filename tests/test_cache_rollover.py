import warnings
from datetime import date, timedelta

import pytest

from rnalysis.utils import io


def test_annotation_cache_stays_on_the_first_day(monkeypatch, tmp_path):
    first_day = date(2026, 1, 2)
    monkeypatch.setattr(io, '_ANNOTATION_CACHE_DAY', first_day)
    today = first_day

    class Clock:
        @staticmethod
        def today():
            return today

    monkeypatch.setattr(io, 'date', Clock)
    monkeypatch.setattr(io.platformdirs, 'user_cache_dir', lambda appname: str(tmp_path))
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter('always')
        io.cache_file('initial snapshot', 'provider-a')
        assert io.load_cached_file('provider-a') == 'initial snapshot'
    assert not recorded

    today += timedelta(days=1)
    with pytest.warns(UserWarning, match='annotation cache still uses'):
        assert io.load_cached_file('provider-a') == 'initial snapshot'
        io.cache_file('new response', 'provider-b')

    assert (tmp_path / first_day.strftime('%Y_%m_%d') / 'provider-b').read_text() == 'new response'
    assert not (tmp_path / today.strftime('%Y_%m_%d')).exists()
