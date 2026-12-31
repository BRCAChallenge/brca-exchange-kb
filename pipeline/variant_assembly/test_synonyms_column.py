"""The two tasks that extend variant.Synonyms must keep what is already there and
give the same set of synonyms whichever runs first."""
from unittest.mock import MagicMock

import pytest

from common.synonyms import split_synonyms
from variant_assembly import pseudonym_generator as pg
from variant_assembly import query_clingen_allele_registry as clingen

DIGEST = 'ga4gh:VA.x'
SOURCE = '5382insC,NM_007294.3:c.1A>G'
CLINGEN_DATA = {'transcriptAlleles': [
    {'MANE': {}, 'hgvs': ['NM_007294.4:c.1A>G']},
    {'hgvs': ['NM_007300.4:c.1A>G'], 'proteinEffect': {'hgvs': 'NP_009231.2:p.Met1Val'}},
    {'hgvs': ['ENST00000471181.7:c.1A>G']},
]}
CLINGEN_TERMS = ['NM_007300.4:c.1A>G', 'NP_009231.2:p.Met1Val', 'ENST00000471181.7:c.1A>G']


class FakeDb:
    """Holds the Synonyms of one variant, for both writers."""

    def __init__(self, synonyms):
        self.synonyms = synonyms
        self.locked = False

    def cursor(self):
        cur = MagicMock(rowcount=1)
        cur.__enter__.return_value = cur
        cur.execute.side_effect = self._execute
        cur.executemany.side_effect = lambda sql, rows: [self._execute(sql, r) for r in rows]
        cur.fetchall.side_effect = lambda: [(DIGEST, self.synonyms)]
        return cur

    def commit(self):
        self.locked = False

    def _execute(self, sql, params=None):
        sql = ' '.join(sql.split())
        if 'FOR UPDATE' in sql:
            self.locked = True
        elif 'UPDATE' in sql and '"Synonyms" = %s' in sql:
            assert self.locked, 'Synonyms must be re-read under lock before updating'
            before = sql[:sql.index('"Synonyms" = %s')].count('%s')
            self.synonyms = params[before]


def _load(db):
    return {'VRS_Digest': DIGEST, pg.SYNONYMS_COL: db.synonyms, pg.LOADED_SYNONYMS_COL: db.synonyms}


def _write_pseudonyms(db, row):
    row[pg.SYNONYMS_COL] = pg._filter_and_extend_synonyms(
        row[pg.SYNONYMS_COL], CLINGEN_TERMS + ['community title'])
    pg._write_rows_to_db(db, 'pipeline', [row], MagicMock(), MagicMock())
    db.commit()


def _write_clingen(db):
    update = ('CA1', None, None, None, None, None, clingen._synonyms(CLINGEN_DATA), None, 'BRCA1', DIGEST)
    clingen._write_variant_updates(db.cursor(), [update])
    db.commit()


def test_filter_and_extend_keeps_existing_synonyms():
    assert pg._filter_and_extend_synonyms(SOURCE, ['NP_1.1:p.X']) == '5382insC,NP_1.1:p.X'


@pytest.mark.parametrize('existing', ['-', '', None])
def test_filter_and_extend_without_existing(existing):
    assert pg._filter_and_extend_synonyms(existing, ['a', 'b']) == 'a,b'
    assert pg._filter_and_extend_synonyms(existing, []) == '-'


def test_merge_and_clean_splits_existing_into_terms():
    row = {pg.SYNONYMS_COL: '5382insC,g38', pg.PYHGVS_GENOMIC_COORDINATE_37_COL: None,
           pg.PYHGVS_GENOMIC_COORDINATE_38_COL: 'g38', pg.PYHGVS_CDNA_COL: 'c',
           pg.PYHGVS_PROTEIN_COL: 'p', pg.HGVS_CDNA_COL: 'c'}
    assert pg._merge_and_clean_synonyms(row, ['new', 'c', 'None']) == '5382insC,new'


def test_clingen_synonyms_exclude_mane():
    assert clingen._synonyms(CLINGEN_DATA) == CLINGEN_TERMS


def test_clingen_keeps_existing_when_it_has_none():
    db = FakeDb(SOURCE)
    clingen._write_variant_updates(db.cursor(), [('CA1',) + (None,) * 5 + ([], None, 'BRCA1', DIGEST)])
    assert db.synonyms == SOURCE


@pytest.mark.parametrize('order', ['clingen first', 'pseudonyms first', 'overlapping'])
def test_both_writers_combine(order):
    db = FakeDb('5382insC')
    if order == 'clingen first':
        _write_clingen(db)
        _write_pseudonyms(db, _load(db))
    elif order == 'pseudonyms first':
        _write_pseudonyms(db, _load(db))
        _write_clingen(db)
    else:  # ClinGen commits between the pseudonym generator's load and write
        row = _load(db)
        _write_clingen(db)
        _write_pseudonyms(db, row)
    assert '|' not in db.synonyms
    terms = split_synonyms(db.synonyms)
    assert sorted(terms) == sorted(['5382insC', 'community title'] + CLINGEN_TERMS)
