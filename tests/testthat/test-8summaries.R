context("summary")

test_that("summary", {

    data(GlobalPatterns, package="mia")
    sumdf <- summary(GlobalPatterns, assay.type="counts")
    samples.sum <- sumdf$samples

    # check samples
    colnames.samples <- c("total_counts", "min_counts",
                          "max_counts", "median_counts",
                          "mean_counts" ,"stdev_counts")
    expect_equal(colnames(samples.sum),
                 colnames.samples)
    sample.exp.vals <- c(28216678.0, 58688.0, 2357181.0,
                         1106849.0, 1085256.8, 650145.3)
    expect_equal(ceiling(as.numeric(samples.sum[1,])),
                 ceiling(sample.exp.vals))
    # check features
    feature.sum <- sumdf$features
    colnames.feature <- c("total", "singletons",
                          "per_sample_avg")
    expect_equal(colnames(feature.sum),
                 colnames.feature)
    feature.exp.vals <- c(19216.000,2134.000, 4022.231)
    expect_equal(ceiling(as.numeric(feature.sum[1,])),
                 ceiling(feature.exp.vals))
})


context("getUnique")

test_that("getUnique", {

    data(GlobalPatterns, package="mia")
    exp.phy <- c("Crenarchaeota","Euryarchaeota",
                 "Actinobacteria","Spirochaetes","MVP-15")

    expect_equal(getUnique(GlobalPatterns, "Phylum")[1:5],
                 exp.phy)
})

context("summaries")

test_that("summaries", {

    data(GlobalPatterns, package="mia")
    expect_equal( getTop(GlobalPatterns,
                             method = "mean",
                             top = 5,
                             assay.type = "counts"),
                  getTop(GlobalPatterns,
                                 method = "mean",
                                 top = 5,
                                 assay.type = "counts") )

    expect_equal( summarizeDominance(GlobalPatterns),
                  summarizeDominance(GlobalPatterns))

    # Test with multiple equal dominant taxa in one sample
    assay(GlobalPatterns)[1, 1] <- max(assay(GlobalPatterns)[, 1])
    expect_warning(summarizeDominance(GlobalPatterns, complete = FALSE))

    # getTop with rank aggregation matches explicit agglomeration
    agg <- agglomerateByRank(GlobalPatterns, rank = "Genus")
    expect_identical(
        getTop(GlobalPatterns, rank = "Genus", method = "mean", top = 5,
               assay.type = "counts"),
        getTop(agg, method = "mean", top = 5, assay.type = "counts")
    )

    # getTop with sd returns the most variable features
    sds <- apply(assay(GlobalPatterns, "counts"), 1, sd)
    expect_identical(
        getTop(GlobalPatterns, method = "sd", top = 5),
        names(sort(sds, decreasing = TRUE))[seq_len(5)]
    )
    # getTop with cv divides the standard deviation by the mean. Prevalent
    # taxa are used, as taxa present in one sample share the maximum value.
    tse <- addPrevalence(GlobalPatterns)
    tse <- subsetBy(tse, rows = prevalence > 0.5)
    mat <- assay(tse, "counts")
    cvs <- apply(mat, 1, sd) / rowMeans(mat)
    expect_identical(
        getTop(tse, method = "cv", top = 5),
        names(sort(cvs, decreasing = TRUE))[seq_len(5)]
    )

    # getTop with prevalence uses include.lowest = FALSE by default, matching
    # getPrevalence(), excludes all-zero features, and accepts include.lowest
    # and sort arguments.
    tse_prev <- GlobalPatterns[seq_len(20), ]
    assay(tse_prev, "counts")[20, ] <- 0
    top_prev <- getTop(tse_prev, method = "prevalence", top = 5)
    expected_prev <- names(head(getPrevalence(tse_prev, sort = TRUE), 5))
    expect_identical(top_prev, expected_prev)
    expect_false(rownames(tse_prev)[20] %in% top_prev)
    expect_identical(
        getTop(tse_prev, method = "prevalence", top = 5, sort = TRUE),
        sort(expected_prev)
    )
    expect_identical(
        getTop(
            tse_prev, method = "prevalence", top = 5, detection = 1,
            include.lowest = TRUE
        ),
        names(head(
            getPrevalence(
                tse_prev, detection = 1, include.lowest = TRUE, sort = TRUE
            ),
            5
        ))
    )
    # getTop with na.rm removes NA names when na.rm = TRUE and keeps them
    # when na.rm = FALSE
    mat <- matrix(
        c(10, 1, 5, 20, 2, 6, 30, 3, 7), nrow = 3, byrow = TRUE,
        dimnames = list(c("A", NA, "C"), c("s1", "s2", "s3"))
    )
    se <- SummarizedExperiment(assays = list(counts = mat))
    expect_identical(getTop(se, top = 3, na.rm = TRUE), c("C", "A"))
    expect_identical(
        getTop(se, top = 3, na.rm = FALSE), c("C", NA_character_, "A"))
})
