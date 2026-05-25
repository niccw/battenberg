# Changelog

## [Unreleased]

### Added — Tuneable zero-copy filter thresholds for WGD tumours

**Problem**

The `calculate_solution_fast` function (used by `runASCAT_enhanced`) applied a hard-coded
zero-copy filter to reject candidate (psi, rho) solutions:

```r
if (!(percentzero > 0.01 || perczeroAbb > 0.1)) {
  return(NULL)
}
```

This filter was designed to disambiguate degenerate ploidy solutions by exploiting the
biological assumption that real tumours almost always harbour some homozygous deletions
(CN = 0). For standard diploid tumours this works well. However, it incorrectly rejects
biologically valid solutions in whole-genome duplication (WGD) tumours.

**Why WGD tumours fail**

After WGD every locus carries a minimum of 4 copies. Reaching CN = 0 requires
independently losing all four — an event that is rare and often clonally lethal. The
practical consequence is that CN = 0 is genuinely absent in many WGD samples, even those
with high-confidence, well-fitting solutions. The zero-copy filter therefore silently
discards the correct solution for these samples.

The problem is compounded when three conditions coincide:

| Condition | Effect |
|---|---|
| WGD (ploidy > ~3.5) | CN floor rises to 1; CN = 0 rare/absent |
| High purity (> 60 %) | Distance surface is already unambiguous; filter adds no value |
| Narrow ploidy constraint | Solution already anchored; filter adds no value |

**Fix**

The hard-coded thresholds `0.01` and `0.1` have been replaced with tuneable parameters
that default to the original values, preserving backward compatibility for all existing
diploid runs:

| Parameter | Default | Description |
|---|---|---|
| `min_percentzero` | `0.01` | Minimum fraction of genome called at CN = 0 across all segments |
| `min_perczeroAbb` | `0.1` | Minimum fraction of aberrant-BAF segments called at CN = 0 |
| `verbose_zerocopy` | `FALSE` | Print per-candidate diagnostic lines to aid debugging |

A diagnostic print mode (`verbose_zerocopy = TRUE`) was added to confirm whether the
zero-copy filter is the failure mode before relaxing thresholds in production:

```
[zero-copy check] psi=5.100 rho=0.710 | goodness=78.3 | percentzero=0.0000 perczeroAbb=0.0000 | REJECT
```

**Fix (follow-up):** Added `min_percentzero`, `min_perczeroAbb`, and `verbose_zerocopy`
to the top-level `battenberg()` function signature and passed them through to the
`fit.copy.number()` call. Previously these parameters were only available in
`fit.copy.number()` directly; callers using the `battenberg()` wrapper (including the
Nextflow pipeline) had these values silently dropped.

**Files changed**

- `R/grid_search.R` — `calculate_solution_fast`: added `min_percentzero`, `min_perczeroAbb`,
  `verbose_zerocopy` parameters; replaced hard-coded thresholds; added diagnostic print block.
- `R/grid_search.R` — `runASCAT_enhanced`: added the three new parameters and passed them
  through to both internal `calculate_solution_fast` calls.
- `R/fitcopynumber.R` — `fit.copy.number`: added `min_percentzero`, `min_perczeroAbb`,
  `verbose_zerocopy` parameters and passed them through to `runASCAT_enhanced`.
- `R/battenberg.R` — `battenberg`: added `min_percentzero`, `min_perczeroAbb`,
  `verbose_zerocopy` parameters and passed them through to `fit.copy.number()`.

**Usage**

For WGD / high-ploidy / constrained runs, set both thresholds to `0` to disable the filter:

```r
fit.copy.number(
  ...,
  enhanced_grid_search = TRUE,
  min.ploidy = 4.5,
  max.ploidy = 5.5,
  min.rho    = 0.65,
  max.rho    = 0.80,
  min.goodness     = 0,
  min_percentzero  = 0.0,   # disable zero-copy floor
  min_perczeroAbb  = 0.0,   # disable zero-copy floor
  verbose_zerocopy = TRUE   # print diagnostics
)
```

For standard diploid runs, leave all three parameters at their defaults — behaviour is
identical to the previous version.

**Cohort note**

Flag all samples with ploidy > 3.5 as WGD candidates. These samples may have been
silently rejected by the zero-copy filter in prior runs if constrained ploidy/rho ranges
were used.
