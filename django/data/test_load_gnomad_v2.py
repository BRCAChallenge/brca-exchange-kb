"""gnomAD v2 exome and genome frequencies must be stored, and served, separately."""
import tempfile
from unittest.mock import MagicMock, patch

from django.test import SimpleTestCase

from data.column_mapping import _build_gnomad_columns
from data.management.commands import load_vcf

FIELDS = ['variantId', 'flags', 'VRS_Allele_IDs'] + [
    f'{dataset}_{field}' for dataset in ('exome', 'genome')
    for field in ('ac', 'an', 'af', 'popmax', 'popmax_population', 'NFE_ac', 'NFE_an', 'NFE_af',
                  'NFE_ac_hom', 'FEMALE_ac')]
EXOME = {'exome_ac': '5', 'exome_an': '100', 'exome_af': '0.05', 'exome_popmax': '0.04',
         'exome_popmax_population': 'NFE', 'exome_NFE_ac': '3', 'exome_NFE_af': '0.03'}
GENOME = {'genome_ac': '7', 'genome_an': '200', 'genome_af': '0.035', 'genome_popmax': '0.02',
          'genome_popmax_population': 'AFR', 'genome_NFE_ac': '4', 'genome_NFE_af': '0.01'}


def _load(*records):
    """Run the v2 loader on a VCF of these records; return {(digest, data_type): values}."""
    lines = ['##fileformat=VCFv4.2', '##contig=<ID=13>']
    lines += [f'##INFO=<ID={name},Number=.,Type=String,Description="">' for name in FIELDS]
    lines.append('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO']))
    for n, values in enumerate(records):
        info = {**dict.fromkeys(FIELDS, '-'), 'variantId': f'v{n}',
                'VRS_Allele_IDs': f'ga4gh:VA.ref{n},ga4gh:VA.alt{n}', **values}
        lines.append('\t'.join(['13', str(100 + n), '.', 'C', 'A', '.', '.',
                                ';'.join(f'{k}={v}' for k, v in info.items())]))
    command = load_vcf.Command()
    command._upsert_variant = MagicMock(side_effect=lambda digest, *args, **kwargs: digest)
    command._upsert_coords = MagicMock()
    with tempfile.NamedTemporaryFile('w', suffix='.vcf') as vcf, \
            patch.object(load_vcf, 'Variant_in_GnomAD') as variants, \
            patch.object(load_vcf, 'Report_in_GnomAD') as reports:
        vcf.write('\n'.join(lines) + '\n')
        vcf.flush()
        variants.objects.using.return_value.get_or_create.side_effect = (
            lambda VRS_Digest, defaults: (VRS_Digest, True))
        count = command._load_gnomad_v2(vcf.name, {})
        calls = [c.kwargs for c in reports.objects.using.return_value.get_or_create.call_args_list]
    assert count == len(calls)
    assert all(c['version'] == 'v2' for c in calls)
    return {(c['VRS_Digest'], c['data_type']): c['defaults'] for c in calls}


class LoadGnomadV2Test(SimpleTestCase):

    def test_each_data_type_gets_its_own_frequencies(self):
        rows = _load({**EXOME, **GENOME})
        self.assertEqual(sorted(data_type for _, data_type in rows), ['exome', 'genome'])
        for (_, data_type), row in rows.items():
            source = EXOME if data_type == 'exome' else GENOME
            self.assertEqual(row['Allele_count'], source[f'{data_type}_ac'])
            self.assertEqual(row['Allele_number'], source[f'{data_type}_an'])
            self.assertEqual(row['Allele_frequency'], source[f'{data_type}_af'])
            self.assertEqual(row['faf95_popmax'], source[f'{data_type}_popmax'])
            self.assertEqual(row['faf95_popmax_population'], source[f'{data_type}_popmax_population'])
            self.assertEqual(list(row['populations']), ['nfe'])
            self.assertEqual(row['populations']['nfe']['af'], source[f'{data_type}_NFE_af'])

    def test_no_row_for_a_data_type_without_data(self):
        rows = _load(EXOME, GENOME)
        self.assertEqual([data_type for _, data_type in sorted(rows)], ['exome', 'genome'])

    def test_api_columns_use_matching_data_type(self):
        for name, (_, build) in _build_gnomad_columns().items():
            if name.endswith('_GnomAD'):
                where = str(build('pk').query.where)
                wanted, other = ('exome', 'genome') if '_exome_' in name else ('genome', 'exome')
                self.assertIn(f"'{wanted}'", where, name)
                self.assertNotIn(f"'{other}'", where, name)
