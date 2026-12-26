context("nltt_diff")


test_that("nltt_diff handles polytomies, #37", {
  phylogeny_1 <- ape::read.tree(text = "(a:1,b:1):1;")
  phylogeny_2 <- ape::read.tree(
    text = "((d:0.0000001,c:0.0000001):1,b:1,a:1):1;")
  phylogeny_3 <- ape::read.tree(
    text = "(((d:0.000000001,c:0.000000001):1,b:1):0.000000001,a:1.000000001):1;") # nolint
  phylogeny_basal <- ape::read.tree(
    text = "((d:0.0000001,c:0.0000001):1,b:1,a:1);")
  phylogeny_internal <- ape::read.tree(text = "((a:1,b:1,c:1):1,d:2);")
  phylogeny_star3 <- ape::read.tree(text = "(a:1,b:1,c:1);")
  phylogeny_star4 <- ape::read.tree(text = "(a:1,b:1,c:1,d:1);")

  expect_equal(nLTT::nltt_diff(phylogeny_1, phylogeny_1), 0.00,
    tolerance = 0.0001)
  expect_equal(nLTT::nltt_diff(phylogeny_1, phylogeny_3), 0.25,
    tolerance = 0.0001)
  expect_equal(nLTT::nltt_diff(phylogeny_3, phylogeny_3), 0.00,
    tolerance = 0.0001)

  expect_equal(nLTT::nltt_diff(phylogeny_1, phylogeny_2), 0.25,
    tolerance = 0.0001)
  expect_equal(nLTT::nltt_diff(phylogeny_2, phylogeny_3), 0.00,
    tolerance = 0.0001)
  expect_equal(nLTT::nltt_diff(phylogeny_2, phylogeny_2), 0.00,
    tolerance = 0.0001)

  # Basal three-way split without root edge
  expect_equal(nLTT::nltt_diff(phylogeny_1, phylogeny_basal), 0.25,
    tolerance = 0.0001)
  expect_equal(nLTT::nltt_diff(phylogeny_star3, phylogeny_1), 0.00,
    tolerance = 0.0001)

  # Internal and multi-way polytomies
  expect_equal(nLTT::nltt_diff(phylogeny_1, phylogeny_internal), 0.25,
    tolerance = 0.0001)
  expect_equal(nLTT::nltt_diff(phylogeny_1, phylogeny_star4), 0.00,
    tolerance = 0.0001)
  expect_equal(
    nLTT::nltt_diff(phylogeny_1, phylogeny_star4, ignore_stem = FALSE),
    0.25,
    tolerance = 0.0001
  )

  # Wrapper functions also support polytomies
  expect_equal(nLTT::nLTTstat(phylogeny_1, phylogeny_2), 0.25,
    tolerance = 0.0001)
  expect_equal(nLTT::nLTTstat_exact(phylogeny_1, phylogeny_basal), 0.25,
    tolerance = 0.0001)
  expect_equal(nLTT::nltt_diff_exact(phylogeny_1, phylogeny_internal), 0.25,
    tolerance = 0.0001)
  expect_equal(
    nLTT::nltts_diff(phylogeny_1, c(phylogeny_2, phylogeny_basal)),
    c(0.25, 0.25),
    tolerance = 0.0001
  )
})

test_that("nltt_diff preserves RNG state and rejects unresolvable trees", {
  phylogeny_1 <- ape::read.tree(text = "(a:1,b:1):1;")
  phylogeny_2 <- ape::read.tree(
    text = "((d:0.0000001,c:0.0000001):1,b:1,a:1):1;")
  set.seed(123)
  seed_before <- .Random.seed
  nLTT::nltt_diff(phylogeny_1, phylogeny_2)
  expect_identical(.Random.seed, seed_before)

  phylogeny_singleton <- ape::read.tree(text = "((a:1):1,b:2);")
  expect_error(
    nLTT::nltt_diff(phylogeny_1, phylogeny_singleton),
    "phylogenies must both be binary"
  )
})
