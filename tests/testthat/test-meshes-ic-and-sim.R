test_that("computeIC zero-initializes unannotated internal ancestors and includes MeSH tree roots while keeping NA for 0-count terms", {
    data("hsamd", package = "meshes")
    mt <- mesh_tree()
    catA <- mt[mt$Ontology == "A", , drop = FALSE]
    roots_A <- setdiff(unique(catA$parent), unique(catA$meshID))

    expect_true("D009420" %in% roots_A)
    expect_gt(length(roots_A), 15L)

    ic <- meshes:::computeIC(hsamd@geneAnno, "A")

    ## All 21 depth-1 tree roots are present in names(ic); human-annotated roots (e.g. D009420) are finite,
    ## whereas unannotated fungal root D056224 keeps NA per tests/test-meshtbl.R contract
    expect_true(all(roots_A %in% names(ic)))
    expect_true(is.finite(ic["D009420"]))
    expect_gte(sum(is.finite(ic[roots_A])), 20L)
    expect_true(is.na(ic["D056224"]))

    ## All 40 internal ancestors that had 0 direct annotations but >0 annotated descendants now have finite IC
    annotated_ids <- unique(hsamd@geneAnno$MESHID)
    anc_of_annotated <- unique(catA$parent[catA$meshID %in% annotated_ids])
    expect_true(all(is.finite(ic[anc_of_annotated])))
    expect_equal(sum(is.na(hsamd@IC[intersect(anc_of_annotated, names(hsamd@IC))])), 40L)

    ## Every previously finite term in bundled hsamd@IC remains bit-identical
    old_finite <- names(hsamd@IC)[is.finite(hsamd@IC)]
    expect_equal(unname(ic[old_finite]), unname(hsamd@IC[old_finite]), tolerance = 0)

    ## Monotonicity on annotated subtrees: wherever descendant has finite IC, ancestor has finite IC <= descendant IC
    finite_edges <- catA[is.finite(ic[catA$meshID]), , drop = FALSE]
    expect_true(all(is.finite(ic[finite_edges$parent])))
    expect_true(all(ic[finite_edges$parent] <= ic[finite_edges$meshID] + 1e-12))
})

test_that("computeIC and meshdata support multi-category vectors without recycling loss", {
    mt <- mesh_tree()
    sub_AC <- mt[mt$Ontology %in% c("A", "C"), , drop = FALSE]

    ## Synthetic multi-category annotation table where odd/even rows would fail under ==
    anno <- data.frame(
        GENEID = c("1", "2", "3", "4"),
        MESHCATEGORY = c("A", "A", "C", "C"),
        MESHID = c(
            sub_AC$meshID[sub_AC$Ontology == "A"][1L],
            sub_AC$meshID[sub_AC$Ontology == "A"][2L],
            sub_AC$meshID[sub_AC$Ontology == "C"][1L],
            sub_AC$meshID[sub_AC$Ontology == "C"][2L]
        ),
        SOURCEDB = "gendoo",
        stringsAsFactors = FALSE
    )

    ic_ac <- meshes:::computeIC(anno, c("A", "C"))
    expect_true(all(anno$MESHID %in% names(ic_ac)))
    expect_true(all(is.finite(ic_ac[anno$MESHID])))
    anc_ac <- unique(sub_AC$parent[sub_AC$meshID %in% anno$MESHID])
    expect_true(all(is.finite(ic_ac[anc_ac])))
})

test_that("meshSim handles recomputed tree-root IC, preserves computeIC = FALSE error, and guards NA boundaries", {
    data("hsamd", package = "meshes")
    hsamd_new <- hsamd
    hsamd_new@IC <- meshes:::computeIC(hsamd@geneAnno, "A")

    ## Roxygen baseline example remains unchanged
    s_base <- meshSim("D000009", "D009130", semData = hsamd, measure = "Resnik")
    expect_true(is.numeric(s_base) && length(s_base) == 1L && is.finite(s_base))
    expect_equal(meshSim("D000009", "D009130", semData = hsamd_new, measure = "Resnik"), s_base)

    ## computeIC = FALSE / empty IC contract still errors cleanly instead of silently recomputing
    empty_sd <- meshdata(NULL, category = "A")
    expect_error(meshSim("D000009", "D009130", semData = empty_sd, measure = "Resnik"), "IC data not found")

    ## Tree root D009420 (Nervous System) vs D001921 (Brain) works across all IC & Wang measures
    for (m in c("Wang", "Resnik", "Rel", "Lin", "Jiang")) {
        s_root <- meshSim("D009420", "D001921", semData = hsamd_new, measure = m)
        expect_true(is.numeric(s_root) && length(s_root) == 1L && is.finite(s_root),
                    info = paste("measure =", m))
    }

    ## Partial NA and all-NA vector handling
    mat_na <- meshSim(c("D000009", NA), c("D009130", "D001921"), semData = hsamd_new, measure = "Wang")
    expect_true(is.matrix(mat_na))
    expect_equal(dim(mat_na), c(2L, 2L))
    expect_true(is.finite(mat_na[1L, 1L]))
    expect_true(all(is.na(mat_na[2L, ])))
    expect_true(is.na(meshSim(NA_character_, "D009130", semData = hsamd_new, measure = "Wang")))
})

test_that("vectorized geneSim matches pairwise meshSim + combineScores across all measures", {
    data("hsamd", package = "meshes")
    genes <- c("241", "251", "835", "999999999", "5261")

    for (m in c("Wang", "Resnik", "Rel", "Lin", "Jiang")) {
        gmat <- geneSim(genes, semData = hsamd, measure = m, combine = "BMA")
        expect_true(is.matrix(gmat))
        expect_equal(dim(gmat), c(length(genes), length(genes)))
        expect_equal(gmat, t(gmat), tolerance = 1e-12)
        expect_true(all(is.na(gmat["999999999", ])))

        ## Exact pairwise check on mapped genes
        mapped <- c("241", "251", "835")
        for (g1 in mapped) {
            for (g2 in mapped) {
                t1 <- unique(hsamd@geneAnno$MESHID[hsamd@geneAnno$GENEID == g1])
                t2 <- unique(hsamd@geneAnno$MESHID[hsamd@geneAnno$GENEID == g2])
                ref <- GOSemSim::combineScores(
                    as.matrix(meshSim(t1, t2, measure = m, semData = hsamd)),
                    "BMA"
                )
                expect_equal(gmat[g1, g2], ref, tolerance = 1e-12)
            }
        }
    }

    ## Numeric vs character gene ID symmetry & 1x1 scalar return
    expect_equal(
        geneSim(c(241, 251), c("241", "251"), semData = hsamd, measure = "Wang"),
        geneSim(c("241", "251"), semData = hsamd, measure = "Wang"),
        ignore_attr = TRUE
    )
    s11 <- geneSim("241", "251", semData = hsamd, measure = "Wang")
    expect_true(is.numeric(s11) && !is.matrix(s11) && length(s11) == 1L)
})
