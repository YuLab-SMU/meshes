# meshes 1.41.0.004

+ `computeIC()` zero-initializes direct counts before adding offspring counts so internal MeSH ancestors without direct gene annotations no longer propagate `NA + count == NA`, includes depth-1 MeSH tree-root descriptors (`meshtbl$parent`) in the IC universe while preserving `NA` for unannotated 0-count terms, uses `%in%` instead of `==` for multi-category vectors (also in `meshdata()`), and aggregates ancestor counts via `rowsum()` (2026-12-29, Tue)
+ `geneSim()` computes the unique-term `GOSemSim::termSim()` matrix once per call instead of calling `meshSim()` inside nested `O(N * M)` R loops, and filters `gene2MeSHIndex()` to requested genes while preserving per-gene multiplicity and 1x1 scalar return semantics (2026-12-29, Tue)
+ `meshSim()` and internal helpers initialize `.meshesEnv` safely via `get_mesh_env()` when called via `meshes::` without attaching the package, and handle partial-`NA`, all-`NA` and empty term vectors cleanly (2026-12-29, Tue)

# meshes 1.41.0.003

+ `enrichMeSH()` and `gseMeSH()` accept `MeSHDb = NULL` and then fetch the organism-specific MeSHDb from AnnotationHub through `meshdbVersion`/`get_meshdb()`; the `meshdbVersion` argument of `enrichMeSH()` was dead since the move to enrichit/gson and now selects the database release, and `gseMeSH()` gains the same argument (2026-12-15, Tue)
+ new exported `mesh_tree()` returns the MeSH tree relation table; GOSemSim's Wang method now reads it through this accessor instead of reaching into the internal `.meshesEnv` object in the global environment (2026-12-15, Tue)
+ centralise the valid category letters in one internal constant with a shared validation helper: `meshdata()` now validates `category` too, and `get_MeSH_data()` checks it before querying the database (2026-12-15, Tue)
+ rename `R/DOSE.R` to `R/reexports.R` to match its content (2026-12-15, Tue)
+ fix the annotation-table cache in `get_MeSH_data()` (used by `enrichMeSH()` and `gseMeSH()`): the cache key was the bare name `meshtable`, so a second call with another `database` (or another MeSHDb object) silently returned the first one's annotation. The key now covers the MeSHDb file and the SOURCEDB, and an unsupported `database` is rejected up front like `meshdata()` already did (2026-12-15, Tue)
+ `.initial()` loads `meshtbl` straight into the package environment instead of `data()`-ing it into the user's global environment and deleting it again; a user variable named `meshtbl` is no longer overwritten and removed. `.meshesEnv` keeps an empty parent environment (2026-12-15, Tue)
+ `get_mesh_term_names()` falls back to the ID when a MeSHDb with a `MESHTERM` column does not know every requested ID, matching the bundled-map branch (2026-12-15, Tue)
+ remove the unused `getOffsprings()`/`get_mesh_children()` helpers, the all-comment `R/enrichplot.R`, an `@importFrom yulab.utils get_fun_from_pkg` no longer used, and a stale local in `computeIC()`; fix the supported-database error message (the list was concatenated once per entry instead of joined) (2026-12-15, Tue)
+ new `tests/test-meshtbl.R` pins the structural contract of the bundled `meshtbl` (columns, closure shape, no self loops/duplicates, valid categories, acyclicity) and `hsamd` (named IC vector, finite IC for annotated terms inside the IC universe) (2026-12-15, Tue)
+ rebuild `meshtbl` from the NLM desc2026 release via the new `data-raw/build_meshtbl.R`. The old table (built from MeSH.PCR.db in 2016) was ten years stale: 18 annotated category-A terms were missing outright and the tree-root descriptors (D009420, D004064, D004703) had drifted out of the term set. The new build reproduces the historical full-ancestor (transitive closure) shape and the parent-only convention for tree-root descriptors (2026-12-15, Tue)
+ `getAncestors()` reads the ancestor relation in one lookup instead of walking the table hop by hop, and returns an empty vector (never `NULL`) for terms without ancestors. The `NULL` used to crash the compiled IC code in GOSemSim ("Expecting a string vector") whenever a tree-root descriptor or a deleted term appeared in a `geneSim()` input; combined with the closure-shaped table this also makes `geneSim()` on hsamd roughly 10x faster on repeated IC-measure calls (2026-12-15, Tue)
+ `computeIC()` propagates each annotated term's gene count to its ancestors instead of walking the offspring list of every term in the category; identical IC values, less work (2026-12-15, Tue)
+ `meshdata()` filters the annotation query by `SOURCEDB` inside SQLite instead of pulling the whole table and filtering in R (2026-12-15, Tue)
+ `hsamd` IC recomputed against the updated `meshtbl` (1,758 -> 1,945 category-A terms); terms without annotation keep their `NA` IC (2026-12-15, Tue)

# meshes 1.40.0

+ Bioconductor RELEASE_3_24 (2026-11-25, Wed)

# meshes 1.39.2

+ `gseMeSH()` now exposes an `eps` argument and forwards it to `enrichit::gsea_gson()`, matching the other GSEA wrappers in the family (2026-09-22, Tue)
+ expose an explicit `seed` argument on `gseMeSH()` and forward it to
  `enrichit::gsea_gson()` (2026-08-15, Fri)
  - set it to a number (or TRUE for a fixed default seed) to get identical GSEA
    results across runs, FALSE (default) draws a fresh seed on each run;
    `set.seed()` before the call still works
  - `pvalueCutoff` is applied to both `pvalue` and `p.adjust` inside
    `enrichit::gsea_gson()` (requires enrichit >= 0.2.2), matching the historical
    clusterProfiler/DOSE double-filtering behavior

# meshes 1.39.1

+ use Quarto for the package vignette and keep examples in the online book (2026-06-30, Tue)
+ update package description to better summarize supported data and analyses (2026-06-30, Tue)
+ improve performance of gene-to-MeSH lookup and MeSH ancestor/offspring traversal (2026-06-30, Tue)
+ validate MeSHDb resources before querying to report clearer errors for incompatible AnnotationHub results (2026-06-30, Tue)

# meshes 1.38.0

+ Bioconductor RELEASE_3_23 (2026-04-29, Wed)

# meshes 1.37.1

+ use 'enrichit' as engine for enrichment analysis (2025-12-07, Sun)

# meshes 1.36.0

+ Bioconductor RELEASE_3_22 (2025-11-01, Sat)

# meshes 1.34.0

+ Bioconductor RELEASE_3_21 (2025-04-17, Thu)

# meshes 1.32.0

+ Bioconductor RELEASE_3_20 (2024-10-30, Wed)

# meshes 1.31.1

+ use `yulab.utils::yulab_msg()` for startup message (2024-07-26, Fri)

# meshes 1.30.0

+ Bioconductor RELEASE_3_19 (2024-05-15, Wed)

# meshes 1.28.0

+ Bioconductor RELEASE_3_18 (2023-10-25, Wed)

# meshes 1.24.0

+ Bioconductor RELEASE_3_16 (2022-11-02, Wed)

# meshes 1.19.3

+ cache mesh db and table (2021-09-01, Wed)

# meshes 1.19.2

+ import yulab.utils (2021-8-19, Thu)

# meshes 1.19.1

+ remove MeSH.db package and use AnnotationHub to get MeSHDb databases (2021-8-13, Fri)

# meshes 1.18.0

+ Bioconductor 3.13 release

# meshes 1.16.0

+ Bioconductor 3.12 release (2020-10-28, Wed)

# meshes 1.14.0

+ Bioconductor 3.11 release

# meshes 1.12.0

+ Bioconductor 3.10 release
