from django.db import models
from django.db.models import JSONField
from django.contrib.postgres.fields import ArrayField


class LegacyJSONField(JSONField):
    """
    Referenced by migrations 0009_variantdiff.py and 0027_reportdiff.py, whose
    VariantDiff/ReportDiff models were dropped from the schema without a
    corresponding migration. Kept only so the migration graph still loads;
    not used by any current model.
    """
    def from_db_value(self, value, expression, connection):
        # psycopg3 already deserializes JSONB to Python objects, so handle both
        # str and already-deserialized values.
        if value is None:
            return value
        if isinstance(value, str):
            return super().from_db_value(value, expression, connection)
        return value


# ------------------------------------------------------------------------
# --- Base models
# ------------------------------------------------------------------------

# Field conventions used throughout this file:
#   - '-' is the missing-value sentinel for text loaded from source VCFs; NULL
#     generally means the step that fills the column has not supplied a value.
#   - Numbers and dates from external sources are kept as text, as the source
#     wrote them, so cast before comparing or sorting numerically.
#   - VRS_Digest is the join key everywhere. On child models the Django attribute
#     is a relation, so the raw string is VRS_Digest_id.
#   - Variant_in_* tables hold per-variant source data; Report_in_* tables hold
#     the individual records beneath them and point at the Variant_in_* row.
class DataRelease(models.Model):
    schema = models.TextField()
    archive = models.TextField()
    date = models.DateTimeField()
    notes = models.TextField()
    sources = models.TextField()
    md5sum = models.TextField()
    created = models.DateTimeField(auto_now_add=True, null=True)
    name = models.PositiveIntegerField(
        db_comment="Release number, not a text label")

    class Meta:
        db_table = "data_release"
        ordering = ['date']




# ------------------------------------------------------------------------
# --- Variant model
# ------------------------------------------------------------------------

class VariantManager(models.Manager):
    def create_variant(self, row):
        return self.create(**row)


class Variant(models.Model):
    VRS_Digest = models.TextField(primary_key=True,
        db_comment=(
            "GA4GH VRS allele identifier of the alt allele, from the VRS-annotated VCFs. "
            "Built against the GRCh38 reference genome."))

    # Variant nomenclature
    Gene_Symbol = models.TextField(db_index=True)
    Reference_Sequence = models.TextField(
        db_comment=(
            "RefSeq transcript accession that HGVS_cDNA is expressed against. In most "
            "cases, this is the MANE transcript."))
    HGVS_cDNA = models.TextField(db_index=True,
        db_comment=(
            "Change string portion of the RefSeq HGVS cDNA identifier, against the MANE "
            "Select reference sequence (e.g. c.68_69delAG). The full HGVS_cDNA identifier"
            ' is Reference_Sequence + ":" + HGVS_cDNA.'))
    BIC_Nomenclature = models.TextField(
        db_comment=(
            "Legacy BIC nomenclature, e.g. 5382insC. Comma-delimited if there are "
            "several. Not used for any analysis; kept for historical reference and for "
            "the frontend to display."))
    HGVS_Protein = models.TextField(
        db_comment="RefSeq protein HGVS, including the RefSeq protein accession")
    Protein_Change = models.TextField(
        db_comment="The concise representation of the variant protein change, e.g. L1086*")
    CA_ID = models.TextField(null=True, db_index=True,
        db_comment='ClinGen Allele Registry ID ("CA123456")')
    VRS = models.JSONField(null=True, blank=True,
        db_comment="Full VRS allele object behind VRS_Digest, based on the GRCh38 genome")

    # Read and written with pipeline/common/synonyms.py
    Synonyms = models.TextField(
        db_comment="Comma-delimited list of alternate names")
    title = models.TextField(default='-',
        db_comment="ClinGen communityStandardTitle")
    ensembl_cdna = models.TextField(default='-',
        db_comment="MANE Select Ensembl equivalent of HGVS_cDNA")
    ensembl_protein = models.TextField(default='-',
        db_comment="MANE Select Ensembl equivalent of HGVS_Protein")

    objects = VariantManager()

    class Meta:
        db_table = 'variant'
        db_table_comment = (
            "One row per variant, identified by its GRCh38 VRS digest. Throughout this "
            "schema, '-' marks a missing value in text columns, and numbers and dates "
            "from external sources are kept as text, as the source wrote them.")


class Genomic_Coordinates(models.Model):
    VRS_Digest = models.ForeignKey(Variant, on_delete=models.CASCADE, related_name='genomic_coordinates', db_column='VRS_Digest',
        db_comment=(
            "GA4GH VRS allele identifier; joins to variant. Based on the GRCh38 reference"
            " assembly, whichever assembly this row is for."))
    assembly = models.TextField(
        db_comment="Name of the assembly, e.g. 'GRCh38' or 'GRCh37'")
    hgvs = models.TextField(
        db_comment="Genomic HGVS on the NC_ accession for this assembly")
    chr = models.TextField(
        db_comment="Chromosome name, e.g. '13'")
    pos = models.TextField(
        db_comment=(
            "1-based start position. Stored as text because '-' marks a variant with no "
            "valid coordinate on this assembly."))
    end_pos = models.TextField(
        db_comment=(
            "1-based, inclusive end position: pos + len(ref) - 1. '-' marks a variant "
            "with no valid coordinate on this assembly."))
    ref = models.TextField()
    alt = models.TextField()

    class Meta:
        db_table = 'variant_genomic_coordinates'
        db_table_comment = "Genomic coordinates of each variant: one row per variant per assembly."
        unique_together = (('VRS_Digest', 'assembly'),)


# ------------------------------------------------------------------------
# --- Variant source sub-models
# ------------------------------------------------------------------------

class Variant_in_ClinVar(models.Model):
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='clinvar_data', db_column='VRS_Digest')

    Source_URL = models.TextField()

    # VCV-level aggregate, chosen by clinvar_aggregate_rank in load_vcf.py
    Variation_ID = models.TextField(default='-')
    VCV_Accession = models.TextField(default='-')
    VCV_Version = models.TextField(default='-')
    Clinical_Significance = models.TextField(default='-')
    Review_Status = models.TextField(default='-')
    Date_Last_Evaluated = models.TextField(default='-')
    Number_Of_Submissions = models.TextField(default='-')
    Number_Of_Submitters = models.TextField(default='-')
    Most_Recent_Submission = models.TextField(default='-')
    Explanation = models.TextField(default='-')
    Conditions = models.TextField(default='-')
    Condition_DB_IDs = models.TextField(default='-')
    Date_Last_Updated = models.TextField(default='-')

    class Meta:
        db_table = 'variant_clinvar'
        db_table_comment = (
            "ClinVar data for a variant: the VCV-level aggregate germline classification."
            " If several VCVs resolve to the same VRS digest, the one with the most "
            "review stars wins, then the most recently evaluated. Per-submitter (SCV) "
            "data is in report_clinvar.")


class Variant_in_LOVD(models.Model):
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='lovd_data', db_column='VRS_Digest')

    Source_URL = models.TextField(
        db_comment="Built from the DBID of the first LOVD record loaded for the variant")
    Variant_haplotype = models.TextField()

    class Meta:
        db_table = 'variant_lovd'
        db_table_comment = "LOVD (Leiden Open Variation Database) data for a variant."


class Variant_in_ExLOVD(models.Model):
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='exlovd_data', db_column='VRS_Digest')

    Source_URL = models.TextField(null=True)
    Exon = models.TextField(null=True)
    DNA_Change = models.TextField(null=True)
    BIC_DNA_Change = models.TextField(null=True)
    Protein_Change = models.TextField(null=True)
    DBID = models.TextField(null=True)
    Posterior_P = models.TextField(default='-', null=True,
        db_comment=(
            "Posterior probability of pathogenicity: the result of the multifactorial "
            "likelihood analysis"))
    IARC_Class = models.TextField(default='-', null=True,
        db_comment=(
            'Classification of the variant based on Posterior_P, e.g. "Class 5 - '
            'Pathogenic"'))
    Missense_Analysis_Prior_P = models.TextField(default='-', null=True,
        db_comment=(
            "Prior probability based on protein impact only; Combined_Prior_P also "
            "considers splicing"))
    Combined_Prior_P = models.TextField(default='-', null=True,
        db_comment="Prior probability of pathogenicity given splicing and missense analysis")
    Segregation_LR = models.TextField(default='-', null=True,
        db_comment="Cosegregation likelihood ratio, based on family segregation data")
    Splicing_Prior_P = models.TextField(null=True,
        db_comment=(
            "Splicing prior probability, based on in silico analysis of the variant's "
            "effect on splicing"))
    Pathology_LR = models.TextField(null=True,
        db_comment="Pathology likelihood ratio, based on tumor pathology data")
    Co_Occurrence_LR = models.TextField(default='-', null=True,
        db_comment=(
            "Co-occurrence likelihood ratio, based on the variant's co-occurrence with "
            "known pathogenic variants"))
    Case_Control_LR = models.TextField(null=True,
        db_comment="Case-control likelihood ratio, based on case-control data")
    Product_Of_LRs = models.TextField(null=True,
        db_comment=(
            "Multifactorial likelihood analysis: product of the individual likelihood "
            "ratios"))
    Comments = models.TextField(default='-', null=True,
        db_comment="Literature reference (exLOVD key_observational_reference), not free text")

    class Meta:
        db_table = 'variant_exlovd'
        db_table_comment = (
            "exLOVD expert-curated BRCA1/2 data for a variant, including multifactorial "
            "likelihood analysis: Combined_Prior_P and the *_LR likelihood ratios are its"
            " inputs, Posterior_P the result.")


class Variant_in_GnomAD(models.Model):
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='gnomad_data', db_column='VRS_Digest')

    Source_URL = models.TextField(default='-', null=True)

    class Meta:
        db_table = 'variant_gnomad'
        db_table_comment = (
            "Per-variant gnomAD anchor row (one per variant across all versions). "
            "Frequencies are in report_gnomad.")


class Report_in_GnomAD(models.Model):
    VRS_Digest = models.ForeignKey(Variant_in_GnomAD, on_delete=models.CASCADE, related_name='gnomad_reports', db_column='VRS_Digest',
        db_comment="GA4GH VRS allele identifier (GRCh38); joins to variant_gnomad and variant")

    version = models.TextField(null=True,
        db_comment="gnomAD version: 'v2', 'v3', or 'v4.1'")
    data_type = models.TextField(default='-',
        db_comment="gnomAD data type: 'joint', 'genome', or 'exome'")
    Variant_id = models.TextField(default='-', null=True, db_index=True,
        db_comment="The gnomAD variant ID, e.g. '1-123456-A-G'")
    Flags = models.TextField(default='-', null=True,
        db_comment="Filter flags from the gnomAD VCF. '-' means no filter flags.")
    coverage = models.TextField(default='-',
        db_comment=(
            "Coverage metrics from the gnomAD VCF, or computed natively for gnomAD joint "
            "data"))
    Allele_count = models.TextField(default='-', null=True,
        db_comment="Overall allele count from the gnomAD VCF. '-' means no data.")
    Allele_number = models.TextField(default='-', null=True,
        db_comment="Overall allele number from the gnomAD VCF. '-' means no data.")
    Allele_frequency = models.TextField(default='-', null=True,
        db_comment="Overall allele frequency from the gnomAD VCF. '-' means no data.")
    faf95_popmax = models.TextField(default='-', null=True,
        db_comment=(
            "Filtering allele frequency (FAF95): lower bound of the 95 percent confidence "
            "interval of the allele frequency, for the population where that bound is "
            "highest"))
    faf95_popmax_population = models.TextField(default='-', null=True,
        db_comment="Population with the highest allele frequency, e.g. 'NFE'. '-' means no data.")
    populations = models.JSONField(null=True, blank=True,
        db_comment="{population: {ac, an, af, ac_hom}}, keyed by lowercase gnomAD population code")

    class Meta:
        db_table = 'report_gnomad'
        db_table_comment = (
            "gnomAD frequency data: one row per variant per gnomAD version and data type.")
        unique_together = ('VRS_Digest', 'version', 'data_type')


class Variant_in_Other(models.Model):
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='other_data', db_column='VRS_Digest')

    data_type = models.TextField(null=True,
        db_comment="Type of data, indicating its source, e.g. 'functional_assay_results'")
    # column_mapping.py maps these keys to the frontend's column names
    variant_data = models.JSONField(null=True, blank=True,
        db_comment="Assay results keyed by source VCF INFO field name")

    class Meta:
        db_table = 'variant_other'
        db_table_comment = "Data from other sources (functional assays, multifactorial, etc.)."



class Variant_in_ENIGMA(models.Model):
    # ForeignKey, but one row per variant in practice
    VRS_Digest = models.ForeignKey(Variant, on_delete=models.CASCADE, related_name='enigma_reports', db_column='VRS_Digest')
    Condition_ID_type = models.TextField()
    Condition_ID_value = models.TextField()
    Condition_category = models.TextField()
    Clinical_significance = models.TextField()
    Date_last_evaluated = models.TextField()
    Assertion_method = models.TextField()
    Assertion_method_citation = models.TextField()
    Clinical_significance_citations = models.TextField()
    Comment_on_clinical_significance = models.TextField()
    Collection_method = models.TextField()
    Allele_origin = models.TextField()
    ClinVarAccession = models.TextField()
    Pathogenicity = models.TextField(
        db_comment=(
            "Same value as Clinical_significance; served to the frontend as "
            "Pathogenicity_expert"))

    class Meta:
        db_table = 'variant_enigma'
        db_table_comment = "ENIGMA-specific report data. One row per variant in practice."


class Report_in_ClinVar(models.Model):
    VRS_Digest = models.ForeignKey(Variant_in_ClinVar, on_delete=models.CASCADE, related_name='clinvar_reports', db_column='VRS_Digest')

    Clinical_Significance = models.TextField()
    Date_Last_Updated = models.TextField()
    DateSignificanceLastEvaluated = models.TextField(default='-')
    Submitter = models.TextField()
    SCV = models.TextField(db_index=True)
    SCV_Version = models.TextField(default='-')
    Allele_Origin = models.TextField()
    Method = models.TextField()
    Description = models.TextField(default="-")
    Summary_Evidence = models.TextField(default="-")
    Review_Status = models.TextField(default="-")
    Condition_Type = models.TextField(default="-")
    Condition_Value = models.TextField(default="-")
    Condition_DB_ID = models.TextField(default="-")

    class Meta:
        db_table = 'report_clinvar'
        db_table_comment = "ClinVar-specific report data: one row per submission (SCV)."


class Report_in_LOVD(models.Model):
    VRS_Digest = models.ForeignKey(Variant_in_LOVD, on_delete=models.CASCADE, related_name='lovd_reports', db_column='VRS_Digest')

    Variant_frequency = models.TextField()
    Individuals = models.TextField()
    Variant_effect = models.TextField(
        db_comment="LOVD reported/concluded notation, e.g. '+/.'")
    Genetic_origin = models.TextField(
        db_comment="LOVD record type, e.g. 'Germline' or 'SUMMARY record'")
    Submitters = models.TextField()
    Functional_analysis_technique = models.TextField(default='-')
    Functional_analysis_result = models.TextField(default='-')
    Created_date = models.TextField(default="-")
    Edited_date = models.TextField(default="-")
    DBID = models.TextField(default="-",
        db_comment="Variant-level LOVD ID, shared by all submissions of the same variant")
    Remarks = models.TextField(null=True)
    Classification = models.TextField(null=True)
    Submission_ID = models.TextField(default='-', db_index=True)

    class Meta:
        db_table = 'report_lovd'
        db_table_comment = "LOVD-specific report data."


# ------------------------------------------------------------------------
# --- Other models
# ------------------------------------------------------------------------

class Paper(models.Model):
    PMID = models.TextField(db_index=True)
    Title = models.TextField()
    Author = models.TextField()
    # views.py shows '0000' as Unknown
    Year = models.TextField(
        db_comment="Publication year. '0000' means the crawl could not find a year.")
    Journal = models.TextField()
    DOI = models.TextField()

    class Meta:
        db_table = "data_paper"


class Variant_in_Paper(models.Model):
    VRS_Digest = models.ForeignKey(Variant, on_delete=models.CASCADE, db_column='VRS_Digest')
    Paper = models.ForeignKey(Paper, on_delete=models.CASCADE)
    mentions = ArrayField(models.TextField(),
        db_comment="Text snippets from the paper that mention the variant")
    variant_mentioned_as = ArrayField(models.TextField(),
        db_comment="The variant names as written in the paper")

    class Meta:
        db_table = "data_variantpaper"
        unique_together = ('VRS_Digest', 'Paper')



# VEP consequence_terms that indicate a variant introduces a premature termination codon.
# Splice-altering terms are deliberately excluded: VEP's consequence call for those doesn't
# predict the resulting spliced transcript, so there's no reliable basis for a PTC call here.
# Duplicated in pipeline/variant_analysis/run_vep_analysis.py; keep the two in sync.
PTC_CONSEQUENCE_TERMS = {'stop_gained', 'frameshift_variant'}


class AnalysisVEPQuerySet(models.QuerySet):
    def introduces_ptc(self):
        # consequences is comma-separated, so match whole terms only. Database-side
        # counterpart of AnalysisVEP.introduces_ptc.
        q = models.Q()
        for term in PTC_CONSEQUENCE_TERMS:
            q |= models.Q(consequences__regex=rf'(^|,){term}(,|$)')
        return self.filter(q)


class AnalysisVEP(models.Model):
    objects       = AnalysisVEPQuerySet.as_manager()
    VRS_Digest    = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                         related_name='vep_analysis', db_column='VRS_Digest')
    variant_class = models.TextField(null=True,
        db_comment="VEP's own variant_class")
    # run_priors_analysis.py uses this to select substitutions
    variant_type  = models.TextField(null=True,
        db_comment=(
            "Derived from ref/alt, not from VEP: substitution, insertion, deletion, "
            "delins or other"))
    consequences  = models.TextField(null=True,
        db_comment=(
            "VEP consequence_terms for the variant.Reference_Sequence RefSeq transcript, "
            "comma-separated"))
    hgvsp         = models.TextField(null=True,
        db_comment=(
            "VEP HGVSp notation for the variant.Reference_Sequence RefSeq transcript, "
            'e.g. "NP_009225.1:p.Gln356GlufsTer9"'))
    # Set only when consequences intersects PTC_CONSEQUENCE_TERMS
    ptc_genomic_pos = models.IntegerField(null=True,
        db_comment=(
            "GRCh38 1-based genomic position of the first base of the premature stop "
            "codon described by hgvsp. Only set when consequences includes stop_gained or"
            " frameshift_variant and the position could be resolved. Chromosome is "
            "implied by Gene_Symbol (BRCA1 -> chr17, BRCA2 -> chr13)."))
    VA_Spec       = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_vep'
        db_table_comment = "VEP annotation results for a variant."

    @property
    def introduces_ptc(self):
        terms = set((self.consequences or '').split(','))
        return bool(terms & PTC_CONSEQUENCE_TERMS)


class AnalysisBayesDel(models.Model):
    VRS_Digest               = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                                     related_name='bayesdel_analysis', db_column='VRS_Digest')
    BayesDel_nsfp33a_noAF   = models.TextField(null=True)
    VA_Spec                 = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_bayesdel'
        db_table_comment = "BayesDel scores for a variant."


class AnalysisSpliceAI(models.Model):
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                      related_name='spliceai_analysis', db_column='VRS_Digest')
    DS_AG  = models.TextField(null=True,
        db_comment="Delta score (0-1) for acceptor gain")
    DS_AL  = models.TextField(null=True,
        db_comment="Delta score (0-1) for acceptor loss")
    DS_DG  = models.TextField(null=True,
        db_comment="Delta score (0-1) for donor gain")
    DS_DL  = models.TextField(null=True,
        db_comment="Delta score (0-1) for donor loss")
    DP_AG  = models.TextField(null=True,
        db_comment="Position of the acceptor gain relative to the variant")
    DP_AL  = models.TextField(null=True,
        db_comment="Position of the acceptor loss relative to the variant")
    DP_DG  = models.TextField(null=True,
        db_comment="Position of the donor gain relative to the variant")
    DP_DL  = models.TextField(null=True,
        db_comment="Position of the donor loss relative to the variant")
    result = models.TextField(null=True,
        db_comment="Maximum of the four delta scores")
    VA_Spec = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_spliceai'
        db_table_comment = "SpliceAI scores for a variant."


class AnalysisProvisionalEvidenceCodes(models.Model):
    VRS_Digest          = models.ForeignKey(Variant, on_delete=models.CASCADE,
                                             related_name='provisional_evidence_codes', db_column='VRS_Digest')
    popfreq_code        = models.TextField(null=True,
        db_comment="BA1/BS1/BS1_Supporting/PM2_Supporting outcome, or the reason no code was met")
    popfreq_description = models.TextField(null=True)
    # column_mapping.py selects which one the UI displays
    method_name         = models.TextField(
        db_comment="Method version, e.g. 'popfreq_1.2'")
    gnomad_version      = models.TextField(null=True,
        db_comment=(
            "gnomAD release that supplied both coverage and frequency; NULL if none had "
            "sufficient coverage. Named after the coverage dataset, so 'v3.1' here "
            "corresponds to version 'v3' in report_gnomad."))
    gnomad_data_type    = models.TextField(null=True,
        db_comment=(
            "gnomAD data type that supplied both coverage and frequency; NULL if none had"
            " sufficient coverage"))
    VA_Spec             = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_provisional_evidence_codes'
        db_table_comment = (
            "Provisional evidence codes for a variant. Multiple rows per variant, one per"
            " method_name.")
        unique_together = (('VRS_Digest', 'method_name'),)


class AnalysisPriors(models.Model):
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                      related_name='priors_analysis', db_column='VRS_Digest')

    # Computed by run_priors_analysis.py
    varLoc                        = models.TextField(null=True,
        db_comment="Location category, e.g. 'CI_domain_variant'")
    applicablePrior               = models.TextField(null=True,
        db_comment="Final prior; the other *Prior columns are its protein and splicing components")

    proteinPrior                  = models.TextField(null=True,
        db_comment="Protein component of applicablePrior")

    # Effect on the reference splice donor
    refDonorPrior                 = models.TextField(null=True,
        db_comment="Splicing component of applicablePrior: effect on the reference splice donor")
    refRefDonorMES                = models.TextField(null=True)
    refRefDonorZ                  = models.TextField(null=True)
    altRefDonorMES                = models.TextField(null=True)
    altRefDonorZ                  = models.TextField(null=True)
    refRefDonorSeq                = models.TextField(null=True)
    altRefDonorSeq                = models.TextField(null=True)

    # Potential new splice donor, and the closest reference donor it is compared to
    deNovoDonorPrior              = models.TextField(null=True,
        db_comment=(
            "Splicing component of applicablePrior: potential new splice donor, compared "
            "to the closest reference donor"))
    refDeNovoDonorMES             = models.TextField(null=True)
    refDeNovoDonorZ               = models.TextField(null=True)
    altDeNovoDonorMES             = models.TextField(null=True)
    altDeNovoDonorZ               = models.TextField(null=True)
    refDeNovoDonorSeq             = models.TextField(null=True)
    altDeNovoDonorSeq             = models.TextField(null=True)
    deNovoDonorGenomicSplicePos   = models.TextField(null=True,
        db_comment='Genomic position of the potential new splice donor, as "g.N"')
    deNovoDonorTranscriptSplicePos = models.TextField(null=True,
        db_comment='Transcript position of the potential new splice donor, as "c.N"')
    closestDonorGenomicSplicePos  = models.TextField(null=True,
        db_comment='Genomic position of the closest reference donor, as "g.N"')
    closestDonorTranscriptSplicePos = models.TextField(null=True,
        db_comment='Transcript position of the closest reference donor, as "c.N"')
    closestDonorRefMES            = models.TextField(null=True)
    closestDonorRefZ              = models.TextField(null=True)
    closestDonorRefSeq            = models.TextField(null=True)
    closestDonorAltMES            = models.TextField(null=True)
    closestDonorAltZ              = models.TextField(null=True)
    closestDonorAltSeq            = models.TextField(null=True)

    # Effect on the reference splice acceptor
    refAccPrior                   = models.TextField(null=True,
        db_comment=(
            "Splicing component of applicablePrior: effect on the reference splice "
            "acceptor"))
    refRefAccMES                  = models.TextField(null=True)
    refRefAccZ                    = models.TextField(null=True)
    altRefAccMES                  = models.TextField(null=True)
    altRefAccZ                    = models.TextField(null=True)
    refRefAccSeq                  = models.TextField(null=True)
    altRefAccSeq                  = models.TextField(null=True)

    VA_Spec                       = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_priors'
        db_table_comment = (
            "In silico prior probabilities, computed for substitutions only. Column name "
            "parts: MES = MaxEntScan score, Z = its z-score, Seq = the sequence scored. "
            "In e.g. refRefDonorMES / altRefDonorMES the leading ref/alt is the allele "
            "and the rest is the site.")


class EnigmaDomain(models.Model):
    # Reloaded in full by load_enigma_domains.py, which mirrors
    # website/js/SplicingData.js
    gene     = models.TextField()
    name     = models.TextField()
    chrom    = models.TextField(
        db_comment="Bare chromosome number, no 'chr' prefix")
    assembly = models.TextField(default='GRCh38')
    start    = models.IntegerField()
    end      = models.IntegerField()

    class Meta:
        db_table = 'data_enigma_domain'
        db_table_comment = "ENIGMA Consortium functional domains of potential clinical importance."
