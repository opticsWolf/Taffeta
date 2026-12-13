# Collect code: materials

Task `task_8a94a60785a8`, first message 2026-12-10. Exported from the Orca inbox.

## worker_done: materials collected: 18 files verified, MANIFEST.md written

2026-12-10T21:17:28Z · from `term_80b3227c-76fd-4ba6-a05c-b37588e0c895` to `run:run_50cc0fa66d3a`

Collected 18 upstream Rust files for AREA = materials into collect/materials/ (verbatim copies with exactly one "// Collected from ... Not yet adapted." line prepended) plus collect/materials/MANIFEST.md, and touched nothing outside collect/materials. Best sources are tpt-optics for the model (Dispersion/IndexAt traits, complex index, tabulated cubic+linear, Schott thermo, units) and OpticsLab for the formula variety (Sellmeier 2-5, Herzberger, Conrady, Handbook 1-2, Extended 1-2, Edlen at T/P, AGF formula codes, Fraunhofer lines, lamp tables, GRIN), while refractiveindex.info loading, the nine-formula arity, relative-to-air conditioning and model glasses exist only in Optiland and must be translated. Nothing is integrated, nothing is committed, and OpticsLab's 646-glass optical_glasses.json was deliberately not copied because its licence is only an ASSETS.md claim of "public factual data", not a grant - the CC0 refractiveindex.info tree under Optiland/optiland/database is the data Taffeta should ship.

COLLECTED FILES (upstream line counts)
opticslab/crates/optics-spectral/src/dispersion.rs        400
opticslab/crates/optics-spectral/src/sellmeier.rs         121
opticslab/crates/optics-spectral/src/abbe.rs               54
opticslab/crates/optics-spectral/src/thermal.rs           220
opticslab/crates/optics-spectral/src/sources.rs           391
opticslab/crates/optics-spectral/src/lib.rs               243
opticslab/crates/optics-glass/src/material.rs             613
opticslab/crates/optics-glass/src/catalog.rs              324
opticslab/crates/optics-glass/src/agf.rs                  254
opticslab/crates/optics-glass/src/yaml_loader.rs          165
opticslab/crates/optics-glass/src/lib.rs                  201
opticslab/crates/optics-core/src/surface/grin.rs          297
tpt-optics/crates/tpt-optics-core/src/dispersion.rs       653
tpt-optics/crates/tpt-optics-core/src/material.rs         699
tpt-optics/crates/tpt-optics-core/src/index.rs            176
tpt-optics/crates/tpt-optics-core/src/complex.rs          304
tpt-optics/crates/tpt-optics-core/src/units.rs            549
tpt-optics/crates/tpt-optics-io/src/glass.rs              435
total 6099 upstream lines, 6117 lines as copied (header line included).

VERIFICATION (each copy equals its source apart from the added first line)
tail -n +2 <copy> | diff - <repo>/<origin>/<path>                        -> 18/18 identical
tail -c +$(( $(head -1 <copy> | wc -c) + 1 )) <copy> | cmp - <source>    -> 18/18 byte-identical
git status: only "?? collect/" - no tracked file modified, no commit made.

MANIFEST SUMMARY (collect/materials/MANIFEST.md, 363 lines)
- Table of source file | origin | target crate::module | keep/adapt/rewrite | what must change, per file: nalgebra vs tpt Vec3, OpticsError vs thiserror, libm/no_std vs std, Box<dyn Dispersion> and serde, silent unwrap_or(nd) fallbacks, duplicate Sellmeier-1 implementations, Vec3/Ray imports.
- Best-of rationale per feature: tpt-optics for the abstraction/index/units/tabulated; OpticsLab for formulas, lines, T/P Edlen, AGF codes, GRIN; neither ships usable catalog data.
- Cross-file dependencies: collected->collected map, plus files owned by other areas named but not copied (optics-core error.rs, geometry.rs RefractiveIndex, types.rs Vec3/Ray, prescription.rs MaterialResolver).
- 10 gaps with the Optiland modules to translate: dispersion.py 75 (nine formulas, variable arity), rii.py 44, material_file.py + _catalog_parsing.py + spectral.py + registry.py (YAML/CSV loader), material_file.py:195-283 + at_conditions.py (relative-to-air, n(lam,T,P)), abbe.py + buchdahl.py (model glasses), gradient_material.py (real GRIN), definition.py (serde material spec); model_material.py 476 explicitly skipped.
- Optiland database layout + shipping plan: catalog-nk.yml (444K catalogue), data-nk/ (38M, 3107 files over 14 glass catalogs: schott 171, ohara 410, cdgm 314, hikari 375, hoya 190, sumita 176, ...), catalog_n2.yml + data-n2 (nonlinear, out of scope), catalog_nk.csv (3201-row index), glass_model_coefficients.npy (do not ship), info/ + doc/ (CC0 dedication, credits, formula PDF); ship a curated CC0 subset embedded, full tree on disk, one parse path via serde_yaml.
- navette 0.10.0 (LGPL-3.0, never copy): trait Dispersion::nk(nm)->Array1<Complex64>, enum Model, data-shaped MaterialSpec{model,params} over 26 model names, consumer trait MaterialProvider{nk,contains,grid,names} with bit-exact grid checks; one shared model means scalar core trait + slice nk_nm default impl + Complex<->Complex64 From + coefficients stored as published numbers, with the adapter living in taffeta-coatings.
- Porting order: units -> complex -> index -> tpt dispersion -> OpticsLab formulas -> material/thermal/database -> lines/sources -> AGF then refindex loader -> CC0 data -> model glasses/bounds/GRIN.
- Upstream tests worth porting (tpt dispersion/material/units/glass tests; OpticsLab spectral lib tests as the N-BK7 golden values, glass lib tests, thermal, agf) and Optiland test files usable as golden data (test_materials_extended.py, test_abbe_new.py, test_agf_material.py, test_material_at_conditions.py, test_material_bounds.py, catalog_nk.csv).

