import os

import pytest

from common.liftover_utils import VCFCoords, grch38_to_grch37_coords

OFFSETS = {'chr13': 574137, 'chr17': -1847983}


class FakeLiftOver:
    """0-based hg38 -> hg19 with a constant offset per chromosome."""
    def __init__(self, result=None):
        self.result = result

    def convert_coordinate(self, chrom, pos):
        if self.result is not None:
            return self.result
        return [(chrom, pos + OFFSETS[chrom], '+', 1)]


class FakeSeqFetcher:
    """GRCh37 sequence known only at the given {(chrom, pos): bases}."""
    def __init__(self, known):
        self.known = known

    def get_seq(self, chrom, start, end):
        return self.known.get((chrom, start), '')[:end - start]


# (chrom, GRCh38 pos, ref, alt, GRCh37 pos, GRCh37 end)
VARIANTS = [
    pytest.param('13', 32314514, 'C', 'T', '32888651', '32888651', id='snv'),
    # HGVS is g.32888999del: 3'-shifted along a poly-A run
    pytest.param('13', 32314852, 'CA', 'C', '32888989', '32888990', id='deletion'),
    # HGVS is g.32390803_32390804insA: the interval spans two bases, ref only one
    pytest.param('13', 31816666, 'T', 'TA', '32390803', '32390803', id='insertion'),
    # ClinGen reports the last base (32889792) as its end coordinate
    pytest.param('13', 32315652, 'TGCA', 'CTCCGCG', '32889789', '32889792', id='delins'),
    pytest.param('17', 43100678, 'AAT', 'A', '41252695', '41252697', id='chr17-deletion'),
]


@pytest.mark.parametrize('chrom,pos,ref,alt,pos37,end37', VARIANTS)
@pytest.mark.parametrize('prefix', ['', 'chr'])
def test_keeps_vcf_representation(prefix, chrom, pos, ref, alt, pos37, end37):
    seq = FakeSeqFetcher({(chrom, int(pos37)): ref})
    assert grch38_to_grch37_coords(prefix + chrom, str(pos), ref, alt, FakeLiftOver(), seq) == \
        VCFCoords(pos37, end37, ref, alt)


def test_ref_mismatch_returns_none():
    seq = FakeSeqFetcher({('13', 32888651): 'G'})
    assert grch38_to_grch37_coords('13', 32314514, 'C', 'T', FakeLiftOver(), seq) is None


@pytest.mark.parametrize('lifted', [
    [],
    [('chr2', 32888650, '+', 1)],
    [('chr13', 32888650, '-', 1)],
], ids=['unmapped', 'other chromosome', 'reverse strand'])
def test_unusable_liftover_returns_none(lifted):
    seq = FakeSeqFetcher({('13', 32888651): 'C', ('2', 32888651): 'C'})
    assert grch38_to_grch37_coords('13', 32314514, 'C', 'T', FakeLiftOver(lifted), seq) is None


@pytest.mark.skipif(not os.environ.get('HGVS_SEQREPO_DIR'), reason='needs a local SeqRepo')
@pytest.mark.parametrize('chrom,pos,ref,alt,pos37,end37', VARIANTS)
def test_against_real_reference(chrom, pos, ref, alt, pos37, end37):
    from pyliftover import LiftOver
    from common.seq_utils import SeqRepoWrapper
    seq = SeqRepoWrapper(assembly_name=SeqRepoWrapper.ASSEMBLY_NAME_hg37)
    assert grch38_to_grch37_coords(chrom, pos, ref, alt, LiftOver('hg38', 'hg19'), seq) == \
        VCFCoords(pos37, end37, ref, alt)
