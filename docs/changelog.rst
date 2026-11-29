*********
Changelog
*********

Explanations of major changes to ``pixy`` are listed below. For up-to-date
info on minor versions and bugfixes, see the release notes on GitHub:
https://github.com/ksamuk/pixy/releases

pixy 2.2.6
==========

The 2.2.5 tag was released with its version string left at ``2.2.4``, so
builds from that tag report ``pixy 2.2.4`` from ``pixy --version`` and in
output headers. 2.2.6 includes all of the 2.2.5 fixes below, with the
correct version string.

Bug fixes (from 2.2.5)
----------------------

- **gVCF: symbolic ALT alleles are no longer counted as alleles.**
  ``<NON_REF>`` and ``<*>`` are discounted when counting alleles, so
  single-site blocks and SNPs with a trailing ``<NON_REF>`` are no longer
  dropped. Genotype calls to a symbolic allele are treated as missing.
- **Hudson F**\ :sub:`ST` **reports negative estimates instead of NA.** A
  window is now NA only when the denominator is not positive. Sites with a
  single observed allele are dropped from the denominator as well as the
  numerator. Aggregated Weir & Cockerham and Hudson F\ :sub:`ST` are NA
  under the same condition as the single-pass estimate.
- **Tajima's D with** ``--wisp_bed``: invariant-site allele counts are now
  merged along with the site count, so the denominator is defined after
  window aggregation.
- **The last site of an interval is no longer dropped** when the interval
  is exactly one site longer than a window, or ends on a window start. This
  includes the final site of every ``--window_size 1`` run.
- **π and d**\ :sub:`xy`: sites carrying only the second or later ALT
  allele are now counted in ``no_sites``. ``avg_pi`` and ``avg_dxy`` are
  unchanged.

Documentation
-------------

- **Post-hoc aggregation no longer mixes π and d**\ :sub:`xy` **counts
  (issue #231).** The ``pi`` and ``dxy`` files share column names such as
  ``count_diffs`` and ``count_comparisons``, so the ``pixy_to_long()``
  helper in :doc:`plotting` merged them, and filtering on a population then
  summed π and d\ :sub:`xy` counts together. ``pixy_to_long()`` now prefixes
  shared columns with their file type (e.g. ``pi_count_diffs``,
  ``dxy_count_diffs``), handles output prefixes that contain underscores,
  skips non-pixy files, and keeps the ``--tajima_components`` columns as
  ``tajima_d_nsum`` and ``tajima_d_mut``.
- **The Tajima's D post-hoc aggregation guide is updated for the current**
  ``tajima_d_components`` **format** (``nsum=<int>,mut=<int>``, introduced
  in 2.2.2). The guide and its R helper previously described the older
  ``tajima_d_s_counts`` column. The ``--tajima_components`` entry in
  :doc:`arguments` and ``pixy --help`` are corrected in the same way.

pixy 2.2.4
==========

Bug fixes
---------

- **Packaging: numpy 2 with an old dask no longer breaks pixy at startup
  (issue #225).** numpy 2.0 removed ``numpy.compat``, which dask
  releases before 2024.5.1 still import; scikit-allel loads its optional
  dask integration whenever dask is installed, so in such environments
  ``pixy`` failed at startup with dask's misleading "Dask array requirements
  are not installed" error. The conda recipe now requires
  ``dask-core >= 2024.5.1``, and ``pixy`` detects this specific failure and
  reports an actionable message (upgrade dask or downgrade numpy) instead.
  No change in results.

pixy 2.2.3
==========

This release contains the same analytical changes as the 2.2.2 tag, which
was released with its internal version strings left at ``2.2.1``: builds
from that tag report ``pixy 2.2.1`` from ``pixy --version`` and in output
headers. 2.2.3 corrects the version strings only; if you are on 2.2.2,
there is no change in results, but ``--version`` will now agree with the
release you installed.

New features
------------

- **wisp companion-tool input (``--wisp_bed``).** Pass a wisp-format
  quantized callable-sites BED alongside a variants-only VCF; the
  per-window callable-site denominator for π, d\ :sub:`xy`, Watterson's
  θ, and Tajima's *D* is then sourced from the wisp mask rather than
  from invariant sites in the VCF, while F\ :sub:`ST` continues to use
  only variant sites. This avoids the disk cost of an all-sites VCF for
  datasets where the callable-site pattern is already compact (see the
  companion tool at https://github.com/samuk-lab/wisp). Incompatible
  with ``--gvcf``.

Bug fixes
---------

- **Tajima's D no longer collapses toward 0 with missing data
  (reinstates the fix for issue #160).** The denominator of *D* is again
  evaluated **once**, at the mean number of observed alleles per site, as
  contributed by akihirao's ``ThetaRecov`` and originally released in
  2.0.0.beta10. That fix was inadvertently reverted in 2.1.0 while adding
  windowed Tajima's D aggregation, which needed a denominator that could be
  summed across window pieces and so rebuilt it as a per-observed-allele-count
  -class sum. Summing the square root of each class computes
  ``sum(sqrt(v))`` where the correct form is ``sqrt(sum(v))``; since
  ``sum(sqrt(v)) >= sqrt(sum(v))``, the denominator was inflated as soon as
  missing data made the per-site observed-allele count ragged, shrinking
  \|*D*\| toward 0 and narrowing its distribution. Measured on a simulated
  growth model (true *D* ≈ −1.84): 2.2.1 reported −1.38 at 20% missing
  genotypes and −1.18 at 60%, versus −1.82 and −1.65 now. **Data with no
  missing genotypes is unaffected** — every site then has the same observed
  allele count, and the two forms coincide exactly. Aggregation is preserved
  and is now exact rather than approximate: the two denominator components are
  additive across window pieces, and the rounding to an integer mean happens
  once, on the pooled totals.

- **The** ``--tajima_components`` **output column has changed** as a
  consequence. It is renamed ``tajima_d_s_counts`` → ``tajima_d_components``
  and now holds ``nsum=<int>,mut=<int>`` (the summed observed allele count and
  the total mutation count) rather than ``n:s`` observed-allele-count classes,
  which are not sufficient to reconstruct the corrected denominator. Sum both
  fields, and ``no_sites``, across the rows of a window to recompute
  ``tajima_d_stdev`` exactly.

- **Sites fixed for the alternate allele are no longer counted as
  segregating.** A site at which every sample is homozygous for the
  alternate allele has a single observed allele and so is not
  polymorphic, but ``pixy`` up to 2.2.1 tallied one segregating site for
  every site with a non-zero alternate count, including these. This
  inflated Watterson's θ and depressed Tajima's *D*. **This affects the
  default biallelic code path**, not only ``--include_multiallelic_snps``:
  θ\ :sub:`W` and Tajima's *D* will change for any dataset containing
  alternate-fixed sites, which are common whenever the reference is
  diverged from the sampled population, or a population is fixed for a
  derived allele. π, d\ :sub:`xy`, and F\ :sub:`ST` are unaffected. On
  biallelic input ``pixy`` now agrees with ``scikit-allel``'s
  ``watterson_theta`` and ``tajima_d``, which it did not before.
  Relatedly, a site with a single observed haploid genotype now
  contributes 0 rather than producing an infinite θ\ :sub:`W`.

- **Watterson's θ and Tajima's D now count mutations rather than
  segregating sites at multiallelic sites.** Applies to
  ``--include_multiallelic_snps`` only. A site with *k* observed alleles
  now contributes *k* − 1 mutations — Tajima's ``s*``, the minimum
  (parsimony) mutation count per site (Tajima 1996) — where it previously
  contributed 1 regardless of *k*. Watterson's estimator targets the
  number of mutations on the genealogy; counting sites is a shorthand
  that is exact only under strict infinite sites, and a multiallelic site
  is by definition where that shorthand breaks. The previous mismatch —
  multiallelic-aware π counting allelic differences while θ\ :sub:`W`
  counted sites — biased Tajima's *D* upward, and the bias grew with the
  number of sampled lineages (ploidy × sample size). On biallelic data
  every *k* − 1 is 1, so the estimator is unchanged there. Multiallelic
  θ\ :sub:`W` and Tajima's *D* now depart by design from implementations
  that count sites (``scikit-allel``, ``vcftools``); this is worth stating
  in a methods section. Note that under recurrent mutation ``s*`` is a
  parsimony minimum, so θ\ :sub:`W` retains a small (~4%) downward bias
  that no model-free estimator can remove.

pixy 2.2.0
==========

New features
------------

- **Direct GVCF input.** Pass ``--gvcf`` to feed a joint-called GVCF
  (one in which runs of consecutive invariant positions are stored as
  block records with ``ALT=<NON_REF>`` and ``INFO/END``) directly to
  ``pixy``. Invariant blocks are expanded into per-site rows at read
  time, producing identical results to a fully-decompressed all-sites
  VCF without the intermediate file. See :doc:`arguments` for the new
  ``--gvcf`` and ``--gvcf_max_block_size`` flags, and the GATK section
  of :doc:`generating_invar/generating_invar` for how this lets you
  skip the ``GenotypeGVCFs --all-sites`` step. Incompatible with
  ``--wisp_bed``; a clear error is raised if both are supplied or if
  ``--gvcf`` is set against a non-GVCF input.

pixy 2.0.0
==========

``pixy 2.0`` is a major release that adds two new estimators, broadens
the range of organisms ``pixy`` can be used on, and introduces support
for multiallelic sites. The core π / d\ :sub:`xy` / F\ :sub:`ST`
behaviour is preserved and remains backward-compatible with 1.x for
biallelic, diploid input.

If you use the new Watterson's θ or Tajima's *D* estimators, please
cite the companion paper:

    Bailey, N., Stevison, L., & Samuk, K. (2025). Correcting for bias
    in estimates of θ\ :sub:`W` and Tajima's *D* from missing data in
    next-generation sequencing. *Molecular Ecology Resources*, e14104.
    https://doi.org/10.1111/1755-0998.14104

New features
------------

- **Unbiased estimators of Watterson's θ and Tajima's *D*.** Pass
  ``--stats watterson_theta`` and/or ``--stats tajima_d`` to compute
  them. Both correct for missing data the same way ``pixy`` corrects
  π and d\ :sub:`xy`. See :doc:`output` for the output column
  reference.
- **Multiallelic site support.** Pass
  ``--include_multiallelic_snps`` to include sites with more than two
  alleles. Disabled by default (biallelic mode is slightly faster).
- **Arbitrary and variable ploidy.** ``pixy`` now handles organisms of
  any ploidy, and ploidy may vary across chromosomes/contigs
  (so diploid autosomes alongside haploid sex chromosomes or
  organellar contigs work without splitting the VCF). Per-contig
  ploidy is inferred from the first record of each contig at startup.
  Note that the Weir & Cockerham (1984) F\ :sub:`ST` estimator is only
  defined for diploid data; on non-diploid contigs ``pixy`` will skip
  WC F\ :sub:`ST` and emit a warning. Use ``--fst_type hudson`` to
  compute F\ :sub:`ST` on non-diploid contigs.
- **CSI index support.** Both ``.tbi`` (tabix) and ``.csi``
  (``bcftools index``) VCF indexes are accepted.
- **Hudson's F**\ :sub:`ST`. Pass ``--fst_type hudson`` to use the
  Hudson (1992) / Bhatia *et al.* (2013) estimator instead of the
  default Weir & Cockerham (1984) estimator.

Bug fixes
---------

- ``--bed_file`` coordinates are now interpreted as standard BED
  (0-based, half-open) rather than 1-based inclusive. Previously the
  raw ``chromStart`` was treated as a 1-based inclusive start, which
  shifted the left edge of every window one base earlier than the
  user intended and inflated each window's length by one site. Users
  reusing existing BED files that were authored against the old
  behaviour should subtract 1 from each ``chromStart``.
- Multiallelic-site handling has been corrected. Previously, sites
  with more than two alleles could be counted incorrectly in F\ :sub:`ST`
  computations.
- Fixed the standard-deviation calculation used for Tajima's *D*.
- Fixed d\ :sub:`xy` and F\ :sub:`ST` for haploid input.
- Fixed Watterson's θ for haploid input.
- The check for invariant sites is now more permissive about VCF
  formatting and no longer false-positives on valid all-sites VCFs
  (#185).
- Suppress noisy warnings from ``scikit-allel`` (#183).
- Tabix index ``mtime`` is refreshed when needed to avoid
  ``index older than data`` warnings on some filesystems.

Project / packaging
-------------------

- Build system migrated to Poetry.
- Strict static type-checking with mypy.
- ``ruff`` for linting and formatting.
- Continuous integration runs the full test suite on every PR.
- Python 3.10 through 3.14 are supported.

pixy 1.0.0
==========

To coincide with the publication of the `pixy manuscript
<https://onlinelibrary.wiley.com/doi/10.1111/1755-0998.13326>`_, we're
very happy to announce the release of ``pixy`` version 1.0.0.

This was a major update to ``pixy`` and included a number of major
performance increases, new features, simplifications, and many minor
fixes. Note that this version contains breaking changes, and old
pipelines will need to be updated. We have also validated that the
estimates of π, d\ :sub:`xy` and F\ :sub:`ST` produced by 1.0.0 are
identical to those of 0.95.02 (the version used in the manuscript).

Summary of major changes
------------------------

- All calculations are now much faster and natively parallelizable.
- Memory usage vastly reduced.
- BED and sites file support allows huge flexibility in windows /
  targeting sites of different classes of genomic elements.
- Genotype filtration has been removed.
- No change in the core summary statistics (π, d\ :sub:`xy`,
  F\ :sub:`ST`) produced by ``pixy``.
- ``htslib`` is now a hard dependency, and must be installed
  separately.
- VCFs must be compressed with ``bgzip`` and indexed with ``tabix``
  (from htslib) before being used with ``pixy``.

The performance increase and stability of numerical results are shown
in the following plots:

.. image:: images/performance_barplot.png
   :width: 300
   :align: center

.. raw:: html

    <div align="l" style="margin: 0 auto;width:600px;text-align: left;"><i> <b>Figure 1</b> Comparison of performance between pixy 0.95.02 (red) and 1.0.0.beta1 (blue). Times are based on computing pi, dxy, and fst for a 24Mb chromosome from the Ag1000 dataset. Single-core performance has been increased by ~3x, with multicore mode offering further increases. </i></div>

.. image:: images/corr_plot.png
   :width: 600
   :align: center

.. raw:: html

    <div align="center" style="margin: 0 auto;width:600px;text-align: left;"><i><b> Figure 2</b> Comparison of numerical results between pixy 0.95.02 and 1.0.0.beta1. Data points are 10kb windows of pi, dxy, and fst for a 24Mb chromosome from the Ag1000 dataset. All results for core summary statistics are identical. </i></div></br>

Detailed changelog
------------------

Major changes
~~~~~~~~~~~~~

- ``pixy`` calculations can now be fully parallelized by specifying
  ``--n_cores [number of cores]`` at the command line.

  - Implemented using the ``multiprocessing`` module, which is now a
    hard dependency.
  - Supported under both Linux and macOS (using fork and spawn modes
    respectively).

- Many of the core computations have been vectorized with NumPy,
  resulting in significant performance gains.
- Memory usage is now much lower, more intelligently handled, and
  configurable by the user via the ``--chunk_size`` argument.

  - Large windows (e.g. whole chromosomes) are dynamically split into
    chunks and reassembled after summarization.
  - Small windows are grouped into larger chunks to prevent I/O
    bottlenecks associated with frequently re-reading the source VCF.

New features
~~~~~~~~~~~~

- Support for BED files specifying windows over which to calculate
  π / d\ :sub:`xy` / F\ :sub:`ST`. These windows can be heterogeneous
  in size, enabling precise matching of ``pixy`` output with the
  output of other programs.
- Support for a tab-separated 'sites file' specifying sites
  (CHROM, POS) where summary statistics should be exclusively
  calculated. This also enables, for example, estimates of π using
  only 4-fold degenerate sites or for a particular class of genes.
- Basic support for site-level statistics (1 bp scale, though much
  slower than windowed statistics).

Removed features
~~~~~~~~~~~~~~~~

- ``pixy`` no longer makes use of a Zarr database for storing on-disk
  intermediate genotype information. We instead now perform random
  access of the VCF via tabix from htslib as implemented in
  ``scikit-allel``. As such, htslib is now a hard dependency. We think
  tabix is a much more flexible system for many datasets, and the
  performance differences are negligible (and offset by the new
  performance features in v1.0). VCFs will need to be compressed with
  ``bgzip`` and indexed with ``tabix`` before using ``pixy``.
- Other than requiring all variants to be biallelic SNPs, ``pixy`` no
  longer performs filtration of any kind. We decided that filtration
  was outside the scope of the functionality we wanted ``pixy`` to
  have. There are already many excellent tools that perform
  filtration, and pre-filtering creates a filtered VCF that can be
  used for other analyses. We now strongly recommend that users
  pre-filter their invariant sites VCFs using VCFtools and/or
  BCFtools. We provide an example shell script with this
  functionality (retaining invariant sites as required) as a template
  for users to edit for their needs.

Minor updates
~~~~~~~~~~~~~

- The pre-calculation checks performed by ``pixy`` are now more
  extensive and systematic.
- The method for calculating the number of valid sites has been
  slightly adjusted to be more accurate (this was calculated
  independently of the π / d\ :sub:`xy` / F\ :sub:`ST` statistics).
- We've refactored and restructured much of the code, with a focus on
  increased functionalization. This should make community
  contributions and future updates much easier.
- To reduce confusion, output prefix and output folder are now
  separate arguments.
- The documentation for ``pixy`` has been extensively updated to
  reflect the new changes in version 1.0.0.

Other bugfixes
~~~~~~~~~~~~~~

- Total computation time is now properly displayed.
- For F\ :sub:`ST`: regions with no variant sites will now have
  ``NA`` in the output file, instead of not being represented.
