"""Both writers of GRCh37 variant_genomic_coordinates rows must store the same
VCF-style coordinates, whichever of them runs first."""
from unittest.mock import MagicMock, patch

import pytest

from common.liftover_utils import MISSING_COORDS, VCFCoords
from variant_assembly import pseudonym_generator, query_clingen_allele_registry

# chr13 GRCh38 32314852 CA>C, 3'-shifted to g.32888999del in GRCh37 HGVS
HGVS37 = 'NC_000013.10:g.32888999del'
COORDS = VCFCoords('32888989', '32888990', 'CA', 'C')


def _clingen_rows(coords):
    data = {'genomicAlleles': [
        {'referenceGenome': 'GRCh38', 'chromosome': '13', 'hgvs': ['NC_000013.11:g.32314862del']},
        {'referenceGenome': 'GRCh37', 'chromosome': '13',
         'hgvs': ['CM000675.1:g.32888999del', HGVS37],
         'coordinates': [{'start': 32888998, 'end': 32888999, 'referenceAllele': 'A', 'allele': ''}]},
    ]}
    return query_clingen_allele_registry._grch37_coords(data, 'ga4gh:VA.x', coords)


def _pseudonym_insert(coords):
    """Return (sql, params) of the GRCh37 upsert issued for one variant."""
    row = {'VRS_Digest': 'ga4gh:VA.x', 'Chr': '13', 'Pos': '32314852', 'Ref': 'CA', 'Alt': 'C',
           'Genomic_HGVS_37': HGVS37, 'pyhgvs_Hg37_Start': 32888999, 'pyhgvs_Hg37_End': 32888999}
    conn = MagicMock()
    cur = conn.cursor.return_value.__enter__.return_value
    cur.rowcount = 1
    with patch.object(pseudonym_generator, 'grch38_to_grch37_coords', return_value=coords):
        pseudonym_generator._write_rows_to_db(conn, 'pipeline', [row], MagicMock(), MagicMock())
    return cur.execute.call_args_list[-1].args


@pytest.mark.parametrize('lifted,stored', [(COORDS, COORDS), (None, MISSING_COORDS)])
def test_writers_agree(lifted, stored):
    clingen, = _clingen_rows(lifted or MISSING_COORDS)
    _, params = _pseudonym_insert(lifted)
    expected = ['ga4gh:VA.x', HGVS37, '13', *stored[:2], *stored[2:]]
    assert params == expected
    assert [clingen[k] for k in ('VRS_Digest', 'hgvs', 'chr', 'pos', 'end_pos', 'ref', 'alt')] == expected


def test_pseudonym_generator_corrects_existing_rows():
    sql, _ = _pseudonym_insert(COORDS)
    update = sql.split('DO UPDATE')[1]
    for column in ('hgvs', 'chr', 'pos', 'end_pos', 'ref', 'alt'):
        assert f'{column} = EXCLUDED.{column}' in update
