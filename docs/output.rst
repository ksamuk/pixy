*************************
Understanding pixy output
*************************

Output file contents
====================

``pixy`` writes one output file per summary statistic that you request.
Each file is a tab-separated table, named
``[output_prefix]_[stat].txt`` (e.g. ``pixy_pi.txt``,
``pixy_watterson_theta.txt``). The columns in each file are documented
below.

Within-population nucleotide diversity (pi)
-------------------------------------------

File: ``[prefix]_pi.txt``

``pop``
    The ID of the population from the populations file.

``chromosome``
    The chromosome or contig.

``window_pos_1``
    First position of the genomic window.

``window_pos_2``
    Last position of the genomic window.

``avg_pi``
    Average per-site nucleotide diversity for the window. ``pixy``
    computes the *weighted average nucleotide diversity per site* over
    all sites in the window, where weights are determined by the number
    of genotyped samples at each site.

``no_sites``
    Total number of sites in the window with at least one valid
    genotype. This is included for the user and is not directly used in
    any calculation.

``count_diffs``
    Raw number of pairwise differences between all genotypes in the
    window. This is the numerator of ``avg_pi``.

``count_comparisons``
    Raw number of non-missing pairwise comparisons between all genotypes
    in the window. This is the denominator of ``avg_pi``.

``count_missing``
    Raw number of missing pairwise comparisons in the window.

Between-population nucleotide divergence (dxy)
----------------------------------------------

File: ``[prefix]_dxy.txt``

``pop1``, ``pop2``
    The IDs of the two populations being compared.

``chromosome``, ``window_pos_1``, ``window_pos_2``
    The chromosome and window coordinates (as for ``pi``).

``avg_dxy``
    Average per-site nucleotide divergence for the window.

``no_sites``
    Number of sites in the window with at least one valid genotype in
    *both* populations.

``count_diffs``, ``count_comparisons``, ``count_missing``
    Raw numerator, denominator and missing-comparison counts, defined
    analogously to the ``pi`` file but across the two populations.

F\ :sub:`ST` (fst)
------------------

File: ``[prefix]_fst.txt``

``pop1``, ``pop2``
    The IDs of the two populations being compared.

``chromosome``, ``window_pos_1``, ``window_pos_2``
    Window coordinates.

``avg_wc_fst`` *or* ``avg_hudson_fst``
    The window-averaged F\ :sub:`ST`, per SNP (not per site). Which
    column name you see depends on ``--fst_type``: ``wc`` (Weir &
    Cockerham 1984, the default) produces ``avg_wc_fst``; ``hudson``
    (Hudson 1992 / Bhatia *et al.* 2013) produces ``avg_hudson_fst``.

``no_snps``
    Number of sites in the window used for the F\ :sub:`ST` estimate. A
    site is used when it is polymorphic among the samples in the VCF
    (singletons count; the FILTER column is ignored). For ``--fst_type
    wc``, or ``--fst_type hudson`` with ``--fst_biallelic``, only sites
    with exactly two observed alleles are used; for ``--fst_type hudson``
    with ``--include_multiallelic_snps``, sites with more than two
    observed alleles are used as well.

``wc_fst_a``, ``wc_fst_b``, ``wc_fst_c``
    Present when ``--fst_components`` and ``--fst_type wc`` are used.
    These are the summed Weir & Cockerham variance components for all
    SNPs in the window.

``hudson_fst_num``, ``hudson_fst_den``
    Present when ``--fst_components`` and ``--fst_type hudson`` are used.
    These are the summed numerator and denominator terms for all SNPs in
    the window.

Watterson's θ (watterson_theta)
-------------------------------

File: ``[prefix]_watterson_theta.txt``

Watterson's θ is an estimator of the population mutation rate computed
from the number of mutations observed in a window. The unbiased estimator
implemented in ``pixy`` corrects for missing data and arbitrary ploidy.
See Bailey, Stevison & Samuk (2025) for the derivation.

``pixy`` counts a site with *k* observed alleles as *k* − 1 mutations
(Tajima's ``s*``), which on biallelic data is identical to counting
segregating sites. See :doc:`interpreting_tajima_d` for what this means
for multiallelic data and for comparison with other tools.

``pop``
    The ID of the population.

``chromosome``, ``window_pos_1``, ``window_pos_2``
    Window coordinates.

``avg_watterson_theta``
    Per-site Watterson's θ for the window.

``no_sites``
    Total number of sites in the window with at least one valid
    genotype in the focal population.

``raw_watterson_theta``
    Sum of per-site θ contributions over the window, used as the
    numerator of ``avg_watterson_theta``.

``no_var_sites``
    Number of variant sites in the window, i.e. sites with a non-zero
    alternate allele count. Note this is not the same as the number of
    *segregating* sites: a site at which every sample is homozygous for
    the alternate allele is a variant site but is not polymorphic, so it
    is counted here while contributing nothing to θ.

``weighted_no_sites``
    Auxiliary effective-site count that downweights sites by the fraction
    of observed alleles. This column is provided as a missingness
    diagnostic and is not used as the denominator of
    ``avg_watterson_theta``.

.. _tajima-d-output:

Tajima's *D* (tajima_d)
-----------------------

File: ``[prefix]_tajima_d.txt``

Tajima's *D* contrasts two estimators of θ — π (based on pairwise
differences) and Watterson's θ (based on the number of mutations) — to
detect departures from neutrality. ``pixy`` reports the unbiased
estimator described in Bailey, Stevison & Samuk (2025), which handles
missing data correctly.

.. note::

   *D* is a **relative** measure. Under neutrality its expectation is not
   0 and its standard deviation is not 1, so an absolute value is not a
   test of neutrality and ``|D| > 2`` is not a significance threshold.
   This is true of every implementation, not just ``pixy``. See
   :doc:`interpreting_tajima_d` before drawing conclusions from these
   numbers.

``pop``
    The ID of the population.

``chromosome``, ``window_pos_1``, ``window_pos_2``
    Window coordinates.

``tajima_d``
    Tajima's *D* for the window.

``no_sites``
    Total number of sites in the window with at least one valid
    genotype.

``raw_pi``, ``raw_watterson_theta``
    The raw, unscaled π and Watterson's θ component sums used to compute
    *D* (the numerator is ``raw_pi - raw_watterson_theta``).

``tajima_d_stdev``
    Standard deviation of the *D* statistic over the window (the
    denominator).

``tajima_d_components``
    Optional column emitted only with ``--tajima_components``, formatted
    ``nsum=<int>,mut=<int>``. ``nsum`` is the summed observed allele count
    over sites with at least one observed genotype; ``mut`` is the window's
    total mutation count (the sum of *k* − 1 over variant sites, which on
    biallelic data equals the number of segregating sites). To recompute
    ``tajima_d_stdev`` exactly when aggregating windows post hoc, sum
    ``nsum``, ``mut``, and ``no_sites`` across the rows of the target window;
    the mean observed allele count is ``nsum / no_sites``, rounded to an
    integer once at the end.

Working with pixy output data
=============================

For plotting workflows (long-format conversion, multi-statistic
panels, genome-wide plots) see :doc:`plotting`.

.. _post-hoc-aggregating:

Post-hoc aggregating
--------------------

If you want to combine information across windows after the fact
(e.g. by averaging), **do not** simply average the per-window summary
statistics. Instead, sum the raw counts or components and recompute the
statistic.

.. warning::

    Several output files use the same column names for different
    quantities. ``count_diffs``, ``count_comparisons`` and ``count_missing``
    are in both the ``pi`` and ``dxy`` files, ``no_sites`` is in the ``pi``,
    ``dxy``, ``watterson_theta`` and ``tajima_d`` files, and
    ``raw_watterson_theta`` is in both the ``watterson_theta`` and
    ``tajima_d`` files. For example, ``count_diffs`` counts differences
    within a population in the ``pi`` file, but between two populations in
    the ``dxy`` file, so the two must never be summed together.

    The ``pixy_to_long()`` helper in :doc:`plotting` keeps them apart by
    prefixing shared columns with their file type (e.g. ``pi_count_diffs``,
    ``dxy_count_diffs``), so you can aggregate all statistics from one
    combined data frame. If you combine the files some other way, note
    that filtering by population alone does not separate them:
    ``pop1 == "A"`` also matches the ``dxy`` rows for A vs. B.

Pi (pi)
^^^^^^^

For π, sum ``count_diffs`` and ``count_comparisons`` across windows, then
divide:

.. parsed-literal::

    sum(count_diffs) / sum(count_comparisons)

Dxy (dxy)
^^^^^^^^^

For d\ :sub:`xy`, use the same ratio as π:

.. parsed-literal::

    sum(count_diffs) / sum(count_comparisons)

FST (fst)
^^^^^^^^^

For F\ :sub:`ST`, run with ``--fst_components`` and recompute from the
summed estimator components. For Weir & Cockerham F\ :sub:`ST`:

.. parsed-literal::

    sum(wc_fst_a) / (sum(wc_fst_a) + sum(wc_fst_b) + sum(wc_fst_c))

For Hudson F\ :sub:`ST`:

.. parsed-literal::

    sum(hudson_fst_num) / sum(hudson_fst_den)

Watterson's θ (watterson_theta)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Watterson's θ can also be aggregated across windows. Sum
``raw_watterson_theta`` across windows and divide by the sum of
``no_sites``:

.. parsed-literal::

    sum(raw_watterson_theta) / sum(no_sites)

For Watterson's θ, ``no_var_sites`` and ``weighted_no_sites`` can also be
summed across windows as descriptive columns, but neither is the
denominator of ``avg_watterson_theta``.

Tajima's D (tajima_d)
^^^^^^^^^^^^^^^^^^^^^

Tajima's *D* cannot be exactly aggregated post hoc from the default output
columns because ``tajima_d_stdev`` is not additive. Do not average
``tajima_d`` values across windows. To enable exact post-hoc aggregation,
run with ``--tajima_components``. This adds a ``tajima_d_components``
column, formatted ``nsum=<int>,mut=<int>`` (see :ref:`the column
description <tajima-d-output>`). Both fields are additive across windows.

To combine a set of windows, sum ``raw_pi``, ``raw_watterson_theta``,
``no_sites``, ``nsum`` and ``mut`` across them, then recompute the
denominator once from the totals. The denominator is Tajima's (1989)
standard deviation, evaluated at the mean observed allele count
*n* = round(``nsum`` / ``no_sites``) and the total mutation count
*s* = ``mut``:

.. parsed-literal::

    tajima_d_stdev = sqrt(e1 * s + e2 * s * (s - 1))
    tajima_d = (sum(raw_pi) - sum(raw_watterson_theta)) / tajima_d_stdev

where ``e1`` and ``e2`` are Tajima's constants for *n* (computed in the
helper below). For example, if two windows report ``no_sites`` of 1000 and
1000 and ``tajima_d_components`` of ``nsum=8000,mut=15`` and
``nsum=10200,mut=20``, the combined window has ``no_sites`` = 2000,
``nsum`` = 18200 and ``mut`` = 35, so *n* = round(18200 / 2000) = 9 and
*s* = 35. Do not compute a separate *n* for each window and sum the
resulting standard deviations; the mean observed allele count must be
taken over the pooled totals.

If ``tajima_d_stdev`` is undefined (no sites, no mutations, or *n* < 2),
the aggregated Tajima's *D* is undefined and should be reported as ``NA``.

These R helpers mirror the calculation used by ``pixy``.
``calc_tajima_d_stdev()`` recomputes the denominator from summed
components. ``aggregate_tajima_d()`` takes a ``tajima_d.txt`` file as read
by ``read_delim()`` and combines all windows within each group (or all
windows, if the data frame is not grouped):

.. code:: r

    calc_tajima_d_stdev <- function(nsum, no_sites, mut) {
      # Like pixy, R's round() rounds halves to the even number
      n <- round(nsum / no_sites)

      vapply(seq_along(n), function(j) {
        n <- n[j]
        s <- mut[j]
        if (!is.finite(n) || n < 2 || s <= 0) {
          return(NA_real_)
        }

        i <- seq_len(n - 1)
        a1 <- sum(1 / i)
        a2 <- sum(1 / (i^2))
        b1 <- (n + 1) / (3 * (n - 1))
        b2 <- 2 * (n^2 + n + 3) / (9 * n * (n - 1))
        c1 <- b1 - (1 / a1)
        c2 <- b2 - ((n + 2) / (a1 * n)) + (a2 / (a1^2))
        e1 <- c1 / a1
        e2 <- c2 / (a1^2 + a2)

        sqrt((e1 * s) + (e2 * s * (s - 1)))
      }, numeric(1))
    }

    aggregate_tajima_d <- function(tajima_df) {
      components <- tajima_df$tajima_d_components
      if (any(!is.na(components) &
              !grepl("^nsum=\\d+,mut=\\d+$", components))) {
        stop("Unrecognized tajima_d_components value. Files from ",
             "pixy <= 2.2.1 use an older format that cannot be ",
             "aggregated exactly. Re-run pixy with --tajima_components.")
      }

      tajima_df %>%
        extract(tajima_d_components, c("nsum", "mut"),
                "^nsum=(\\d+),mut=(\\d+)$", convert = TRUE) %>%
        summarise(across(c(no_sites, raw_pi, raw_watterson_theta, nsum, mut),
                         ~ sum(.x, na.rm = TRUE)),
                  .groups = "drop") %>%
        mutate(tajima_d_stdev = calc_tajima_d_stdev(nsum, no_sites, mut),
               tajima_d = (raw_pi - raw_watterson_theta) / tajima_d_stdev)
    }

For example, to compute Tajima's *D* for each population and chromosome:

.. code:: r

    read_delim("output/pixy_tajima_d.txt", delim = "\t") %>%
      group_by(pop, chromosome) %>%
      aggregate_tajima_d()

If you are working from ``pixy_to_long()`` output (see :doc:`plotting`),
the same components are available as ``raw_pi``,
``tajima_d_raw_watterson_theta``, ``tajima_d_no_sites``,
``tajima_d_nsum`` and ``tajima_d_mut``, and can be passed to
``calc_tajima_d_stdev()`` directly:

.. code:: r

    pixy_df %>%
      filter(statistic %in% c("raw_pi", "tajima_d_raw_watterson_theta",
                              "tajima_d_no_sites", "tajima_d_nsum",
                              "tajima_d_mut")) %>%
      group_by(pop1, chromosome, statistic) %>%
      summarise(value = sum(value, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(names_from = statistic, values_from = value) %>%
      mutate(tajima_d_stdev = calc_tajima_d_stdev(tajima_d_nsum,
                                                  tajima_d_no_sites,
                                                  tajima_d_mut),
             tajima_d = (raw_pi - tajima_d_raw_watterson_theta) /
               tajima_d_stdev)

When ``pixy`` internally chunks a large requested window, it uses the same
summed components to recompute ``tajima_d_stdev`` for the requested output
window.
