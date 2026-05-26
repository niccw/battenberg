# Changelog

## [3.0.0] - Unreleased

### Added

- **`use_preset_rho_psi` parameter in `battenberg()`** — allows skipping the grid search entirely and supplying known purity (`preset_rho`) and ploidy (`preset_psi`) values directly. Useful for samples where the correct solution is known in advance (e.g. from a prior run or orthogonal estimate) and the grid search is unstable or crashes.

  | Parameter | Type | Default | Description |
  |---|---|---|---|
  | `use_preset_rho_psi` | logical | `FALSE` | If `TRUE`, skip grid search and use the supplied rho/psi values |
  | `preset_rho` | numeric | `NA` | Tumour purity (rho), between 0 and 1 |
  | `preset_psi` | numeric | `NA` | Tumour ploidy (psi), typically between 1.5 and 5 |

  **Example — preset rho/psi for a known sample:**
  ```r
  battenberg(
    tumourname          = "NPC209_tumour",
    normalname          = "NPC209_normal",
    tumour_data_file    = "NPC209_tumour.bam",
    normal_data_file    = "NPC209_normal.bam",
    imputeinfofile      = "/path/to/impute_info.txt",
    g1000prefix         = "/path/to/1000G_loci_hg19",
    problemloci         = "/path/to/probloci.txt",
    ismale              = FALSE,
    data_type           = "wgs",
    # --- preset solution ---
    use_preset_rho_psi  = TRUE,
    preset_rho          = 0.85,   # known purity
    preset_psi          = 3.2     # known ploidy
  )
  ```

  When `use_preset_rho_psi = TRUE`, the "Optimised Battenberg with smart ordering" grid search step is skipped and the supplied values are used directly to fit copy numbers.

### Fixed

- **NA crash in `get_new_bounds()`** — when the grid search finds no solution (returning `NA` for rho or psi), the function now returns the initial bounds unchanged instead of throwing `"missing value where TRUE/FALSE needed"`. This prevents a hard crash on difficult samples and allows downstream fallback logic to handle the failure gracefully.
