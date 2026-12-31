"""Top-level Luigi entry points for a data release.

BuildRelease runs variant assembly (workflow.variant_assembly.VCFAssembly)
followed by variant analysis (workflow.variant_analysis.VariantAnalysis).

GenerateReleaseArchive then dumps the finished DB schema into release/sql/
and packages the output dir's vcf/ and release/ directories into
release-mm-dd-yy.tar.gz (make release-tarball).

@requires inherits every parameter of the required tasks (vep_server_url,
genome_fa, previous_spliceai_vcf, gene_config, ...), so the same root-level
CLI flags work against either root task.
"""
import hashlib
import os
import shutil
import sys
import tarfile
from pathlib import Path

import luigi
from luigi.util import requires

luigi.auto_namespace(scope=__name__)

from workflow.variant_assembly import VCFAssembly, VCFAssemblyTask
from workflow.variant_analysis import VariantAnalysis

_pipeline_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Output-dir subdirectories packaged into the release tarball.
TARBALL_DIRS = ('vcf', 'release')

# Files whose names start with any of these are left out of the release tarball.
TARBALL_EXCLUDE_PREFIXES = ('FAILED_', 'gnomADv4.sorted.hg38.')


@requires(VCFAssembly, VariantAnalysis)
class BuildRelease(VCFAssemblyTask):
    """Runs variant assembly and variant analysis, then writes a sentinel."""

    def output(self):
        return luigi.LocalTarget(os.path.join(self.vcf_dir, 'build_release.done'))

    def run(self):
        with open(self.output().path, 'w') as f:
            f.write('done\n')


@requires(BuildRelease)
class DumpReleaseSQL(VCFAssemblyTask):
    """Writes release/sql/: schema.sql plus one TSV per table in the release
    schema. Requires BuildRelease, so every table build has concluded first.

    Dumps into a sibling temp dir and renames it into place, so a partial
    dump never satisfies output().exists()."""

    def output(self):
        return luigi.LocalTarget(os.path.join(self.cfg.output_dir, 'release', 'sql'))

    def run(self):
        final_dir = self.output().path
        tmp_dir = final_dir + '.tmp'
        shutil.rmtree(tmp_dir, ignore_errors=True)
        script = os.path.join(_pipeline_dir, 'utilities', 'dump_release_sql.py')
        self._run_process_with_pipeline_path(
            [sys.executable, script, '--schema', self.cfg.db_schema, '--output-dir', tmp_dir])
        os.rename(tmp_dir, final_dir)


@requires(DumpReleaseSQL)
class GenerateReleaseArchive(VCFAssemblyTask):
    """Packages the output dir's vcf/ and release/ directories, plus an
    md5sums.txt covering every packaged file, into
    <output_dir>/release-mm-dd-yy.tar.gz under a top-level output/ directory
    (same layout as the old CompileVCFFiles archive)."""

    def output(self):
        archive_name = f'release-{self.cfg.date.strftime("%m-%d-%y")}.tar.gz'
        return luigi.LocalTarget(os.path.join(self.cfg.output_dir, archive_name))

    def run(self):
        output_dir = Path(self.cfg.output_dir)
        files = sorted(
            p for d in TARBALL_DIRS for p in (output_dir / d).rglob('*')
            if p.is_file() and not p.name.startswith(TARBALL_EXCLUDE_PREFIXES))

        md5sums_path = output_dir / 'md5sums.txt'
        with open(md5sums_path, 'w') as f:
            for p in files:
                h = hashlib.md5()
                with open(p, 'rb') as fh:
                    for chunk in iter(lambda: fh.read(1 << 20), b''):
                        h.update(chunk)
                # two spaces: compatible with `md5sum -c`
                f.write(f'{h.hexdigest()}  {p.relative_to(output_dir)}\n')

        with self.output().temporary_path() as tmp_path:
            with tarfile.open(tmp_path, 'w:gz') as tar:
                for p in files + [md5sums_path]:
                    tar.add(p, arcname=Path('output') / p.relative_to(output_dir))
