context("PERMANOVA")
# Sample data setup
data(GlobalPatterns, package = "mia")
tse <- GlobalPatterns
tse <- transformAssay(tse, method = "relabundance")

test_that("getPERMANOVA works on SummarizedExperiment", {
    # Test basic PERMANOVA without homogeneity check
    res <- getPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType,
        test.homogeneity = FALSE,
        permutations = 99
    )
    expect_s3_class(res, "anova.cca")

    # Test PERMANOVA with homogeneity check enabled
    res <- getPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType,
        test.homogeneity = TRUE,
        permutations = 99
    )
    expect_type(res, "list")
    expect_true("permanova" %in% names(res))
    expect_true("homogeneity" %in% names(res))
    expect_s3_class(res$permanova, "anova.cca")
    expect_s3_class(res$homogeneity, "data.frame")

    # Test full results with nested structure validation for detailed outputs
    res <- getPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType,
        test.homogeneity = TRUE,
        full = TRUE,
        permutations = 99
    )
    expect_type(res, "list")
    expect_s3_class(res[[2]][[2]][[1]][[1]], "betadisper")
    expect_s3_class(res[[2]][[2]][[1]][[2]], "permutest.betadisper")
})

test_that("addPERMANOVA stores results in metadata", {
    # Test that addPERMANOVA saves results in metadata as expected
    tse_with_meta <- addPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType,
        permutations = 99,
        name = "permanova_test"
    )
    metadata_res <- metadata(tse_with_meta)[["permanova_test"]]
    expect_type(metadata_res, "list")
    expect_true("permanova" %in% names(metadata_res))
    expect_true("homogeneity" %in% names(metadata_res))
    expect_s3_class(metadata_res$permanova, "anova.cca")
})

test_that("getPERMANOVA input validations", {
    # Check error handling for a nonexistent assay type
    expect_error(
        getPERMANOVA(tse, assay.type = "nonexistent", formula = x ~ SampleType)
    )
    # Check that an incorrect formula type raises an error
    expect_error(
        getPERMANOVA(tse, assay.type = "relabundance", formula = "SampleType"),
        "'formula' must be formula or NULL."
    )
    # Check that dimension mismatches between matrix and covariate data raise an error
    expect_error(
        getPERMANOVA(
            assay(tse[, 1:10]), formula = x ~ SampleType, data = colData(tse)
        ),
        "Number of samples in 'x' should match with number of rows in 'data'"
    )
    # Check that invalid homogeneity test settings raise an error
    expect_error(
        getPERMANOVA(
            tse, assay.type = "relabundance",
            formula = x ~ SampleType,
            test.homogeneity = "invalid"
        ),
        "'test.homogeneity' must be TRUE or FALSE"
    )

    # Invalid assay type (non-existent type)
    expect_error(
        getPERMANOVA(tse, assay.type = "nonexistent", formula = x ~ SampleType)
    )

    # Invalid variable
    expect_error(
        getPERMANOVA(tse, assay.type = "relabundance", col.var = "invalid")
    )

    # Incorrect permutations
    expect_error(
        getPERMANOVA(
            tse, assay.type = "relabundance", formula = x ~ SampleType,
            permutations = -10
        )
    )

    # Incorrect 'by' parameter
    expect_error(
        getPERMANOVA(
            tse, assay.type = "relabundance", formula = x ~ SampleType,
            by = "invalid_option"
        )
    )

    # Missing or incorrect 'homogeneity.test' option
    expect_error(
        getPERMANOVA(
            tse, assay.type = "relabundance", formula = x ~ SampleType,
            homogeneity.test = "unsupported_test"
        )
    )
})

test_that("getPERMANOVA works on SingleCellExperiment", {
    # Convert tse to SingleCellExperiment format and test getPERMANOVA functionality
    sce <- as(tse, "SingleCellExperiment")
    res <- getPERMANOVA(
        sce, assay.type = "relabundance",
        formula = x ~ SampleType,
        permutations = 99
    )
    expect_s3_class(res$permanova, "anova.cca")
    expect_s3_class(res$homogeneity, "data.frame")
})

test_that("getPERMANOVA 'by' and 'homogeneity.test' options", {
    # Test 'by' parameter with 'terms' for PERMANOVA
    res_by_terms <- getPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType, by = "terms"
    )
    expect_s3_class(res_by_terms$permanova, "anova.cca")

    # Test homogeneity test with ANOVA option
    res_anova <- getPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType,
        homogeneity.test = "anova"
    )
    expect_s3_class(res_anova$homogeneity, "data.frame")

    # Test homogeneity test with Tukey HSD and full results
    res_tukey <- getPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType,
        homogeneity.test = "tukeyhsd",
        full = TRUE
    )
    expect_s3_class(res_tukey[[2]][[2]][[1]][[1]], "betadisper")
    expect_s3_class(res_tukey[[2]][[2]][[1]][[2]], "TukeyHSD")
})

test_that("getPERMANOVA handles edge cases", {
    # Test handling of a missing formula (default behavior)
    expect_no_error(getPERMANOVA(tse, assay.type = "relabundance"))

    # Test for error when permutations count is zero
    expect_error(
        getPERMANOVA(
            tse, assay.type = "relabundance",
            formula = x ~ SampleType, permutations = 0
        )
    )

    # Test for error when input matrix is NULL
    expect_error(getPERMANOVA(NULL, formula = x ~ SampleType))

    # Test for error when only one level exists in the factor variable
    tse_subset <- tse[, tse$SampleType == "Soil"]
    expect_error(
        getPERMANOVA(
            tse_subset, assay.type = "relabundance",
            formula = x ~ SampleType
        ),
        "Variables with only one group cannot be tested: 'SampleType'."
    )
})

test_that("getPERMANOVA matches direct calculations", {
    # Perform direct calculations with vegan package for comparison
    permanova_direct <- vegan::adonis2(
        t(assay(tse, "relabundance")) ~ SampleType,
        data = colData(tse),
        permutations = 99
    )
    homogeneity_direct <- vegan::betadisper(
        vegan::vegdist(t(assay(tse, "relabundance"))),
        group = tse$SampleType
    )

    # Run the getPERMANOVA function and compare results
    res <- getPERMANOVA(
        tse, assay.type = "relabundance",
        formula = x ~ SampleType,
        test.homogeneity = TRUE,
        full = TRUE,
        permutations = 99
    )

    # Verify permanova results match
    expect_equal(res$permanova$aov.tab, permanova_direct$aov.tab)

    # Verify homogeneity results match
    expect_equal(
        res[[2]][[2]][[1]][[1]]$distances, homogeneity_direct$distances)
})

test_that("getPERMANOVA and addPERMANOVA work with pre-calculated dissimilarity (dis.name)", {
    # Pre-calculate dissimilarity and store in metadata
    tse <- addDissimilarity(tse, method = "unifrac", name = "unifrac_dist")

    # Run getPERMANOVA using dis.name
    set.seed(42)
    res_precalc <- getPERMANOVA(
        tse, dis.name = "unifrac_dist",
        formula = x ~ SampleType, permutations = 99
    )
    expect_s3_class(res_precalc$permanova, "anova.cca")

    set.seed(42)
    res_dist <- getPERMANOVA(
        x = metadata(tse)[["unifrac_dist"]],
        formula = x ~ SampleType,
        data = colData(tse)[, "SampleType", drop = FALSE],
        permutations = 99
    )
    expect_equal(res_precalc$permanova$SumOfSqs, res_dist$permanova$SumOfSqs)
    expect_equal(res_precalc$permanova$F, res_dist$permanova$F)
})

test_that("getPERMANOVA input validations for dis.name and dist objects", {
    # Nonexistent dis.name in metadata
    expect_error(
        getPERMANOVA(tse, dis.name = "nonexistent", formula = x ~ SampleType),
        "'dis.name' must be a valid name of metadata"
    )

    # Invalid dis.name type
    expect_error(
        getPERMANOVA(tse, dis.name = 123, formula = x ~ SampleType),
        "'dis.name' must be a single non-empty character value."
    )

    # Dist object with sample size mismatch
    d <- getDissimilarity(tse, method = "bray")
    expect_error(
        getPERMANOVA(d, formula = x ~ SampleType, data = colData(tse)[1:10, ]),
        "Number of samples in 'x' should match"
    )

    # Invalid x (neither matrix nor dist)
    expect_error(
        getPERMANOVA(1:10, formula = x ~ SampleType, data = colData(tse)),
        "'x' must be a matrix or a 'dist' object"
    )
})


test_that("getPERMANOVA uses the rowTree for method = 'unifrac'", {
    data("GlobalPatterns", package = "mia")
    tse <- GlobalPatterns[, GlobalPatterns$SampleType %in% c("Feces", "Soil",
        "Ocean")]
    set.seed(1)
    res <- getPERMANOVA(tse, assay.type = "counts", method = "unifrac",
        formula = x ~ SampleType, permutations = 99, test.homogeneity = FALSE)
    # Same as with the pre-calculated UniFrac dissimilarity
    tse <- addDissimilarity(tse, method = "unifrac", name = "unifrac")
    set.seed(1)
    ref <- getPERMANOVA(tse, dis.name = "unifrac",
        formula = x ~ SampleType, permutations = 99, test.homogeneity = FALSE)
    expect_equal(res, ref)
})

test_that("getPERMANOVA drops unused factor levels", {
    data("GlobalPatterns", package = "mia")
    tse <- GlobalPatterns[, GlobalPatterns$SampleType %in% c("Feces", "Soil")]
    # SampleType keeps all 9 levels after subsetting
    expect_gt(nlevels(tse$SampleType), 2L)
    res <- getPERMANOVA(tse, assay.type = "counts", formula = x ~ SampleType,
        permutations = 99, test.homogeneity = FALSE)
    expect_equal(res["SampleType", "Df"], 1)
})

test_that("getPERMANOVA pairwise = TRUE equals tests on subsets", {
    tse <- tse[, tse$SampleType %in% c("Feces", "Skin", "Soil")]
    set.seed(1)
    res <- getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ SampleType, pairwise = TRUE, permutations = 99)
    expect_named(res, c("permanova", "homogeneity"))
    expect_equal(nrow(res$permanova), 3L)
    expect_equal(nrow(res$homogeneity), 3L)
    expect_equal(colnames(res$permanova), c("group1", "group2", "n", "Df",
        "SumOfSqs", "R2", "F", "Pr(>F)", "p.adj"))
    # The first pair is the same as PERMANOVA on its samples only
    pair <- unlist(res$permanova[1L, c("group1", "group2")])
    set.seed(1)
    ref <- getPERMANOVA(tse[, tse$SampleType %in% pair],
        assay.type = "relabundance", formula = x ~ SampleType,
        permutations = 99)
    expect_equal(res$permanova$n[1L], sum(tse$SampleType %in% pair))
    expect_equal(unlist(res$permanova[1L, 4:8]),
        unlist(ref$permanova["SampleType", ]), ignore_attr = TRUE)
    expect_equal(unlist(res$homogeneity[1L, 4:11]),
        unlist(ref$homogeneity[1L, ]), ignore_attr = TRUE)
    # p-values are adjusted across the pairs
    res <- getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ SampleType, pairwise = TRUE, p.adj.method = "holm",
        test.homogeneity = FALSE, permutations = 99)
    expect_s3_class(res, "data.frame")
    expect_equal(res$p.adj, p.adjust(res[["Pr(>F)"]], method = "holm"))
    # The grouping variable must be categorical
    tse$num <- seq_len(ncol(tse))
    expect_error(getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ num + SampleType, pairwise = TRUE),
        "must be categorical")
    # Without a row for the grouping variable, no other row is reported
    tse$batch <- rep(c("a", "b"), length.out = ncol(tse))
    expect_error(getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ SampleType * batch, pairwise = TRUE,
        test.homogeneity = FALSE, permutations = 9),
        "must have a row for 'SampleType'")
    expect_error(getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ SampleType, pairwise = "TRUE"),
        "'pairwise' must be TRUE or FALSE")
})

test_that("pairwise PERMANOVA works with dis.name and addPERMANOVA", {
    tse <- tse[, tse$SampleType %in% c("Feces", "Skin", "Soil")]
    tse <- addDissimilarity(tse, assay.type = "relabundance", method = "bray",
        name = "bray")
    # Subsets of a stored dissimilarity give the same result as dissimilarity
    # calculated on each pair
    set.seed(1)
    res <- getPERMANOVA(tse, dis.name = "bray", formula = x ~ SampleType,
        pairwise = TRUE, permutations = 99)
    set.seed(1)
    ref <- getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ SampleType, pairwise = TRUE, permutations = 99)
    expect_equal(res, ref)
    # Results are stored to metadata; col.var gives the grouping variable
    set.seed(1)
    tse <- addPERMANOVA(tse, assay.type = "relabundance",
        col.var = "SampleType", pairwise = TRUE, permutations = 99,
        name = "pairwise")
    expect_equal(metadata(tse)[["pairwise"]], ref)
})

test_that("pairwise PERMANOVA on UniFrac equals tests on subsets (#851)", {
    tse <- tse[, tse$SampleType %in% c("Feces", "Skin", "Soil")]
    res <- getPERMANOVA(tse, assay.type = "counts", method = "unifrac",
        formula = x ~ SampleType, pairwise = TRUE, test.homogeneity = FALSE,
        permutations = 99)
    # UniFrac calculated once, then each pair tested on its samples
    dis <- as.matrix(getDissimilarity(
        tse, assay.type = "counts", method = "unifrac"))
    ref <- vapply(seq_len(nrow(res)), function(i){
        keep <- tse$SampleType %in% unlist(res[i, c("group1", "group2")])
        r <- getPERMANOVA(as.dist(dis[keep, keep]), formula = x ~ SampleType,
            data = colData(tse)[keep, ], test.homogeneity = FALSE,
            permutations = 99)
        unlist(r["SampleType", c("R2", "F")])
    }, numeric(2L))
    expect_equal(res$R2, ref["R2", ])
    expect_equal(res$F, ref["F", ])
})

test_that("getPERMANOVA takes a one-sided formula", {
    set.seed(1)
    ref <- getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ SampleType, permutations = 99, test.homogeneity = FALSE)
    set.seed(1)
    res <- getPERMANOVA(tse, assay.type = "relabundance",
        formula = ~ SampleType, permutations = 99, test.homogeneity = FALSE)
    expect_equal(res, ref)
    # Pre-calculated dissimilarity with a covariate table
    d <- getDissimilarity(tse, assay.type = "relabundance", method = "bray")
    df <- data.frame(SampleType = tse$SampleType)
    set.seed(1)
    ref <- getPERMANOVA(d, formula = x ~ SampleType, data = df,
        permutations = 99, test.homogeneity = FALSE)
    set.seed(1)
    res <- getPERMANOVA(d, formula = ~ SampleType, data = df,
        permutations = 99, test.homogeneity = FALSE)
    expect_equal(res, ref)
    # Pairwise PERMANOVA
    tse <- tse[, tse$SampleType %in% c("Feces", "Skin", "Soil")]
    set.seed(1)
    ref <- getPERMANOVA(tse, assay.type = "relabundance",
        formula = x ~ SampleType, pairwise = TRUE, permutations = 99,
        test.homogeneity = FALSE)
    set.seed(1)
    res <- getPERMANOVA(tse, assay.type = "relabundance",
        formula = ~ SampleType, pairwise = TRUE, permutations = 99,
        test.homogeneity = FALSE)
    expect_equal(res, ref)
})
