import pytest

from common.synonyms import join_synonyms, split_synonyms


@pytest.mark.parametrize('value,expected', [
    ('a,b', ['a', 'b']),
    ('a|b', ['a', 'b']),
    (',,a, b ,-', ['a', 'b']),
    ('-536 A>G', ['-536 A>G']),
    ('-', []), (',', []), ('', []), (None, []),
])
def test_split_synonyms(value, expected):
    assert split_synonyms(value) == expected


def test_join_synonyms_dedupes_in_order():
    assert join_synonyms(['b', 'a'], ['a', 'c', '-', '']) == 'b,a,c'


def test_join_synonyms_splits_terms_that_hold_a_delimiter():
    assert join_synonyms(['a,b', 'c|d']) == 'a,b,c,d'


def test_join_synonyms_empty():
    assert join_synonyms([], ['-']) == '-'
