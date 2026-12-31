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
    # Release number, not a text label
    name = models.PositiveIntegerField()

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
    # GA4GH VRS allele identifier of the alt allele, from the VRS-annotated VCFs
    # Built against the GRCh38 reference genome.
    VRS_Digest = models.TextField(primary_key=True)

    # Variant nomenclature
    Gene_Symbol = models.TextField(db_index=True)
    # RefSeq transcript accession that HGVS_cDNA is expressed against.  In most cases, 
    # this is the MANE transcript.
    Reference_Sequence = models.TextField()
    # HGVS_cDNA is the change string portion of the RefSeq HGVS cDNA identifier,
    # against the MANE Select reference sequence (e.g. c.68_69delAG).  
    # The full HGVS_cDNA identifier is Reference_Sequence + ":" + HGVS_cDNA.
    HGVS_cDNA = models.TextField(db_index=True)
    # Legacy BIC nomenclature, e.g. 5382insC. Not used for any analysis; kept for
    # historical reference and for the frontend to display.
    BIC_Nomenclature = models.TextField()
    # RefSeq protein HGVS, including the RefSeq protein accession
    HGVS_Protein = models.TextField()
    # The concise representation of the variant protein change, e.g. L1086*
    Protein_Change = models.TextField()
    # ClinGen Allele Registry ID ("CA123456"). 
    CA_ID = models.TextField(null=True, db_index=True)
    # Full VRS allele object behind VRS_Digest, based on the GRCh38 genome
    VRS = models.JSONField(null=True, blank=True)

    # Comma-delimited list of alternate names (see pipeline/common/synonyms.py)
    Synonyms = models.TextField()
    # ClinGen communityStandardTitle
    title = models.TextField(default='-')
    # MANE Select Ensembl equivalents of HGVS_cDNA / HGVS_Protein
    ensembl_cdna = models.TextField(default='-')
    ensembl_protein = models.TextField(default='-')

    objects = VariantManager()

    class Meta:
        db_table = 'variant'


class Genomic_Coordinates(models.Model):
    # This table contains one row per variant per assembly.  The VRS digest is the 
    # primary key of the Variant table, and is used to join to the Variant table, and is based on the GRCh38
    # reference assembly.
    VRS_Digest = models.ForeignKey(Variant, on_delete=models.CASCADE, related_name='genomic_coordinates', db_column='VRS_Digest')
    # Name of the assembly: e.g.'GRCh38' or 'GRCh37' 
    assembly = models.TextField()
    # Genomic HGVS on the NC_ accession for this assembly
    hgvs = models.TextField()
    # Chromosome name, e.g. '13'.  
    chr = models.TextField()
    # 1-based, inclusive; end_pos = pos + len(ref) - 1. Stored as text because
    # '-' marks a variant with no valid coordinate on this assembly.
    pos = models.TextField()
    end_pos = models.TextField()
    ref = models.TextField()
    alt = models.TextField()

    class Meta:
        db_table = 'variant_genomic_coordinates'
        unique_together = (('VRS_Digest', 'assembly'),)


# ------------------------------------------------------------------------
# --- Variant source sub-models
# ------------------------------------------------------------------------

class Variant_in_ClinVar(models.Model):
    """ClinVar data for a variant."""
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='clinvar_data', db_column='VRS_Digest')

    Source_URL = models.TextField()

    # VCV-level aggregate germline classification
    # If several VCVs resolve to the same VRS digest, the one with the most review
    # stars wins, then the most recently evaluated (clinvar_aggregate_rank in
    # load_vcf.py). Per-submitter (SCV) data is in Report_in_ClinVar.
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


class Variant_in_LOVD(models.Model):
    """LOVD (Leiden Open Variation Database) data for a variant."""
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='lovd_data', db_column='VRS_Digest')

    # Built from the DBID of the first LOVD record loaded for the variant
    Source_URL = models.TextField()
    Variant_haplotype = models.TextField()

    class Meta:
        db_table = 'variant_lovd'


class Variant_in_ExLOVD(models.Model):
    """exLOVD expert-curated BRCA1/2 data for a variant."""
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='exlovd_data', db_column='VRS_Digest')

    Source_URL = models.TextField(null=True)
    Exon = models.TextField(null=True)
    DNA_Change = models.TextField(null=True)
    BIC_DNA_Change = models.TextField(null=True)
    Protein_Change = models.TextField(null=True)
    DBID = models.TextField(null=True)
    # Multifactorial likelihood analysis: Combined_Prior_P and the *_LR likelihood
    # ratios are its inputs, Posterior_P the result
    Posterior_P = models.TextField(default='-', null=True)
    # Classification of the variant based on Posterior_P, e.g. "Class 5 - Pathogenic"
    IARC_Class = models.TextField(default='-', null=True)
    # Protein impact only; Combined_Prior_P also considers splicing
    Missense_Analysis_Prior_P = models.TextField(default='-', null=True)
    # Prior probability of pathogenicity given splicing and missense analysis.
    Combined_Prior_P = models.TextField(default='-', null=True)
    # Cosegregation likelihood ratio, based on family segregation data
    Segregation_LR = models.TextField(default='-', null=True)
    # Splicing prior probability, based on in silico analysis of the variant's effect on splicing
    Splicing_Prior_P = models.TextField(null=True)
    # Pathology likelihood ratio, based on tumor pathology data
    Pathology_LR = models.TextField(null=True)
    # Co-occurrence likelihood ratio, based on the variant's co-occurrence with known pathogenic variants
    Co_Occurrence_LR = models.TextField(default='-', null=True)
    # Case-control likelihood ratio, based on case-control data
    Case_Control_LR = models.TextField(null=True)
    # Multifactorial likelihood analysis: product of the individual likelihood ratios
    Product_Of_LRs = models.TextField(null=True)
    # Literature reference (exLOVD key_observational_reference), not free text
    Comments = models.TextField(default='-', null=True)

    class Meta:
        db_table = 'variant_exlovd'


class Variant_in_GnomAD(models.Model):
    """Per-variant gnomAD anchor row (one per variant across all versions)."""
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='gnomad_data', db_column='VRS_Digest')

    Source_URL = models.TextField(default='-', null=True)

    class Meta:
        db_table = 'variant_gnomad'


class Report_in_GnomAD(models.Model):
    """GnomAD frequency data — one row per variant per version and data type."""
    # This table contains one row per variant per gnomAD version and data type.  The VRS digest is the
    # primary key of the Variant table, and is used to join to the Variant table, and is based on the GRCh38
    # reference assembly.
    VRS_Digest = models.ForeignKey(Variant_in_GnomAD, on_delete=models.CASCADE, related_name='gnomad_reports', db_column='VRS_Digest')

    # gnomAD version: 'v2', 'v3', or 'v4.1'
    version = models.TextField(null=True)
    # gnomAD data type: 'joint', 'genome', or 'exome'
    data_type = models.TextField(default='-')    # 'joint', 'genome', or 'exome'
    # The gnomAD variant ID, e.g. '1-123456-A-G'.  
    Variant_id = models.TextField(default='-', null=True, db_index=True)
    # Filter flags from the gnomAD VCF. '-' means no filter flags
    Flags = models.TextField(default='-', null=True)
    # Coverage metrics from the gnomAD VCF, or computed natively for gnomAD joint data.
    coverage = models.TextField(default='-')
    # Overall allele counts, numbers, and frequencies from the gnomAD VCF. '-' means no data.
    Allele_count = models.TextField(default='-', null=True)
    Allele_number = models.TextField(default='-', null=True)
    Allele_frequency = models.TextField(default='-', null=True)
    # Filtering allele frequency (FAF95): lower bound of the 95% confidence interval of
    # the allele frequency, for the population where that bound is highest
    faf95_popmax = models.TextField(default='-', null=True)
    # Population with the highest allele frequency, e.g. 'NFE'. '-' means no data.
    faf95_popmax_population = models.TextField(default='-', null=True)
    # {population: {ac, an, af, ac_hom}}, keyed by lowercase gnomAD population code
    populations = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'report_gnomad'
        unique_together = ('VRS_Digest', 'version', 'data_type')


class Variant_in_Other(models.Model):
    """Data from other sources (functional assays, multifactorial, etc.)."""
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE, related_name='other_data', db_column='VRS_Digest')

    # Type of data, indicating its source.  E.g. 'functional_assay_results'.
    data_type = models.TextField(null=True)
    # Assay results keyed by source VCF INFO field name; column_mapping.py maps
    # these keys to the frontend's column names
    variant_data = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'variant_other'



class Variant_in_ENIGMA(models.Model):
    """ENIGMA-specific report data."""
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
    # Same value as Clinical_significance; served to the frontend as
    # Pathogenicity_expert
    Pathogenicity = models.TextField()

    class Meta:
        db_table = 'variant_enigma'


class Report_in_ClinVar(models.Model):
    """ClinVar-specific report data."""
    # One row per submission (SCV)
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


class Report_in_LOVD(models.Model):
    """LOVD-specific report data."""
    VRS_Digest = models.ForeignKey(Variant_in_LOVD, on_delete=models.CASCADE, related_name='lovd_reports', db_column='VRS_Digest')

    Variant_frequency = models.TextField()
    Individuals = models.TextField()
    # LOVD reported/concluded notation, e.g. '+/.'
    Variant_effect = models.TextField()
    # LOVD record type, e.g. 'Germline' or 'SUMMARY record'
    Genetic_origin = models.TextField()
    Submitters = models.TextField()
    Functional_analysis_technique = models.TextField(default='-')
    Functional_analysis_result = models.TextField(default='-')
    Created_date = models.TextField(default="-")
    Edited_date = models.TextField(default="-")
    # Variant-level LOVD ID, shared by all submissions of the same variant
    DBID = models.TextField(default="-")
    Remarks = models.TextField(null=True)
    Classification = models.TextField(null=True)
    Submission_ID = models.TextField(default='-', db_index=True)

    class Meta:
        db_table = 'report_lovd'


# ------------------------------------------------------------------------
# --- Other models
# ------------------------------------------------------------------------

class Paper(models.Model):
    PMID = models.TextField(db_index=True)
    Title = models.TextField()
    Author = models.TextField()
    # '0000' means the crawl could not find a year; views.py shows it as Unknown
    Year = models.TextField()
    Journal = models.TextField()
    DOI = models.TextField()

    class Meta:
        db_table = "data_paper"


class Variant_in_Paper(models.Model):
    VRS_Digest = models.ForeignKey(Variant, on_delete=models.CASCADE, db_column='VRS_Digest')
    Paper = models.ForeignKey(Paper, on_delete=models.CASCADE)
    # Text snippets from the paper that mention the variant
    mentions = ArrayField(models.TextField())
    # The variant names as written in the paper
    variant_mentioned_as = ArrayField(models.TextField())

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
    """VEP annotation results for a variant."""
    objects       = AnalysisVEPQuerySet.as_manager()
    VRS_Digest    = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                         related_name='vep_analysis', db_column='VRS_Digest')
    # VEP's own variant_class
    variant_class = models.TextField(null=True)
    # Derived from ref/alt, not from VEP: substitution, insertion, deletion, delins
    # or other. run_priors_analysis.py uses it to select substitutions.
    variant_type  = models.TextField(null=True)
    # VEP consequence_terms for the Variant.Reference_Sequence RefSeq transcript, comma-separated
    consequences  = models.TextField(null=True)
    # VEP HGVSp notation for the Variant.Reference_Sequence RefSeq transcript, e.g.
    # "NP_009225.1:p.Gln356GlufsTer9"
    hgvsp         = models.TextField(null=True)
    # GRCh38 1-based genomic position of the first base of the premature stop codon
    # described by hgvsp; only set when consequences intersects PTC_CONSEQUENCE_TERMS
    # and the position could be resolved. Chromosome is implied by Gene_Symbol
    # (BRCA1 -> chr17, BRCA2 -> chr13).
    ptc_genomic_pos = models.IntegerField(null=True)
    VA_Spec       = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_vep'

    @property
    def introduces_ptc(self):
        terms = set((self.consequences or '').split(','))
        return bool(terms & PTC_CONSEQUENCE_TERMS)


class AnalysisBayesDel(models.Model):
    """BayesDel scores for a variant."""
    VRS_Digest               = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                                     related_name='bayesdel_analysis', db_column='VRS_Digest')
    BayesDel_nsfp33a_noAF   = models.TextField(null=True)
    VA_Spec                 = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_bayesdel'


class AnalysisSpliceAI(models.Model):
    """SpliceAI scores for a variant."""
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                      related_name='spliceai_analysis', db_column='VRS_Digest')
    # DS_* = delta scores (0-1), DP_* = position of the effect relative to the
    # variant. AG/AL = acceptor gain/loss, DG/DL = donor gain/loss.
    DS_AG  = models.TextField(null=True)
    DS_AL  = models.TextField(null=True)
    DS_DG  = models.TextField(null=True)
    DS_DL  = models.TextField(null=True)
    DP_AG  = models.TextField(null=True)
    DP_AL  = models.TextField(null=True)
    DP_DG  = models.TextField(null=True)
    DP_DL  = models.TextField(null=True)
    # Maximum of the four delta scores
    result = models.TextField(null=True)
    VA_Spec = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_spliceai'


class AnalysisProvisionalEvidenceCodes(models.Model):
    """Provisional evidence codes for a variant. Multiple rows per variant,
    one per method_name."""
    VRS_Digest          = models.ForeignKey(Variant, on_delete=models.CASCADE,
                                             related_name='provisional_evidence_codes', db_column='VRS_Digest')
    # BA1/BS1/BS1_Supporting/PM2_Supporting outcome, or the reason no code was met
    popfreq_code        = models.TextField(null=True)
    popfreq_description = models.TextField(null=True)
    # Method version, e.g. 'popfreq_1.2'. column_mapping.py selects which one the
    # UI displays.
    method_name         = models.TextField()
    # gnomAD release that supplied both coverage and frequency; NULL if none had
    # sufficient coverage. Named after the coverage dataset, so 'v3.1' here
    # corresponds to version 'v3' in report_gnomad.
    gnomad_version      = models.TextField(null=True)
    gnomad_data_type    = models.TextField(null=True)
    VA_Spec             = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_provisional_evidence_codes'
        unique_together = (('VRS_Digest', 'method_name'),)


class AnalysisPriors(models.Model):
    """In silico prior probability fields shown in the UI."""
    VRS_Digest = models.OneToOneField(Variant, primary_key=True, on_delete=models.CASCADE,
                                      related_name='priors_analysis', db_column='VRS_Digest')

    # Computed for substitutions only (run_priors_analysis.py).
    # Name parts: MES = MaxEntScan score, Z = its z-score, Seq = the sequence
    # scored. In e.g. refRefDonorMES / altRefDonorMES the leading ref/alt is the
    # allele and the rest is the site.
    #
    # varLoc is the location category, e.g. 'CI_domain_variant'
    varLoc                        = models.TextField(null=True)
    # Final prior; the other *Prior columns are its protein and splicing components
    applicablePrior               = models.TextField(null=True)

    proteinPrior                  = models.TextField(null=True)

    # Effect on the reference splice donor
    refDonorPrior                 = models.TextField(null=True)
    refRefDonorMES                = models.TextField(null=True)
    refRefDonorZ                  = models.TextField(null=True)
    altRefDonorMES                = models.TextField(null=True)
    altRefDonorZ                  = models.TextField(null=True)
    refRefDonorSeq                = models.TextField(null=True)
    altRefDonorSeq                = models.TextField(null=True)

    # Potential new splice donor, and the closest reference donor it is compared to.
    # *GenomicSplicePos is "g.N", *TranscriptSplicePos is "c.N".
    deNovoDonorPrior              = models.TextField(null=True)
    refDeNovoDonorMES             = models.TextField(null=True)
    refDeNovoDonorZ               = models.TextField(null=True)
    altDeNovoDonorMES             = models.TextField(null=True)
    altDeNovoDonorZ               = models.TextField(null=True)
    refDeNovoDonorSeq             = models.TextField(null=True)
    altDeNovoDonorSeq             = models.TextField(null=True)
    deNovoDonorGenomicSplicePos   = models.TextField(null=True)
    deNovoDonorTranscriptSplicePos = models.TextField(null=True)
    closestDonorGenomicSplicePos  = models.TextField(null=True)
    closestDonorTranscriptSplicePos = models.TextField(null=True)
    closestDonorRefMES            = models.TextField(null=True)
    closestDonorRefZ              = models.TextField(null=True)
    closestDonorRefSeq            = models.TextField(null=True)
    closestDonorAltMES            = models.TextField(null=True)
    closestDonorAltZ              = models.TextField(null=True)
    closestDonorAltSeq            = models.TextField(null=True)

    # Effect on the reference splice acceptor
    refAccPrior                   = models.TextField(null=True)
    refRefAccMES                  = models.TextField(null=True)
    refRefAccZ                    = models.TextField(null=True)
    altRefAccMES                  = models.TextField(null=True)
    altRefAccZ                    = models.TextField(null=True)
    refRefAccSeq                  = models.TextField(null=True)
    altRefAccSeq                  = models.TextField(null=True)

    VA_Spec                       = models.JSONField(null=True, blank=True)

    class Meta:
        db_table = 'analysis_priors'


class EnigmaDomain(models.Model):
    """ENIGMA Consortium functional domains of potential clinical importance."""
    # Reloaded in full by load_enigma_domains.py, which mirrors
    # website/js/SplicingData.js
    gene     = models.TextField()
    name     = models.TextField()
    # Bare chromosome number, no 'chr' prefix
    chrom    = models.TextField()
    assembly = models.TextField(default='GRCh38')
    start    = models.IntegerField()
    end      = models.IntegerField()

    class Meta:
        db_table = 'data_enigma_domain'
