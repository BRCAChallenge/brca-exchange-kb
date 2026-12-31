"""Lift GRCh38 VCF-style coordinates to GRCh37."""

import logging
from typing import NamedTuple, Optional


class VCFCoords(NamedTuple):
    """1-based, inclusive VCF-style coordinates, as strings to match the
    variant_genomic_coordinates columns."""
    pos: str
    end_pos: str
    ref: str
    alt: str


# Stored when a variant has no valid position on the assembly
MISSING_COORDS = VCFCoords('-', '-', '-', '-')


def grch38_to_grch37_coords(chrom, pos, ref, alt, lo, seq_fetcher37) -> Optional[VCFCoords]:
    """Return the GRCh37 equivalent of a GRCh38 VCF-style variant, or None.

    Only the position moves between builds: the alleles carry over unchanged,
    so the result has the same anchoring and alignment as the GRCh38 row. Do not
    derive the position from a genomic HGVS string or from ClinGen coordinates
    instead. Those shift indels 3' and drop the anchor base, so they do not
    match VCF alleles.

    Args:
        chrom: chromosome name, with or without a 'chr' prefix.
        pos: 1-based GRCh38 position of the first base of ref.
        ref, alt: GRCh38 VCF alleles.
        lo: pyliftover LiftOver instance configured for hg38 -> hg19.
        seq_fetcher37: SeqRepoWrapper for GRCh37, used to verify ref.

    Returns:
        VCFCoords, or None if the position does not lift to the forward strand
        of the same chromosome or GRCh37 does not have ref at that position.
    """
    chrom = str(chrom).removeprefix('chr')
    label = f'{chrom}:{pos}:{ref[:20]}>{alt[:20]}'

    # pyliftover is 0-based and uses UCSC chromosome names
    lifted = lo.convert_coordinate(f'chr{chrom}', int(pos) - 1)
    if not lifted:
        logging.warning('No GRCh37 liftover for %s', label)
        return None

    lifted_chrom, lifted_pos, strand, _ = lifted[0]
    if lifted_chrom != f'chr{chrom}' or strand != '+':
        logging.warning('GRCh37 liftover of %s landed on %s (%s)', label, lifted_chrom, strand)
        return None

    pos37 = lifted_pos + 1
    if seq_fetcher37.get_seq(chrom, pos37, pos37 + len(ref)) != ref:
        logging.warning('GRCh37 reference does not match ref of %s at %d', label, pos37)
        return None

    return VCFCoords(str(pos37), str(pos37 + len(ref) - 1), ref, alt)
