context("nltt_plot")

test_that("use", {

  testthat::expect_silent(nltt_plot(ape::rcoal(10)))
  testthat::expect_silent(nltt_lines(ape::rcoal(10)))
})

test_that("nltt_plot and nltt_lines handle polytomies", {
  poly_tree <- ape::read.tree(text = "((d:0.0000001,c:0.0000001):1,b:1,a:1);")
  testthat::expect_silent(nltt_plot(poly_tree))
  testthat::expect_silent(nltt_lines(poly_tree))
})

test_that("abuse", {
  testthat::expect_error(
    nltt_plot("not a phylogeny"),
    "phylogeny must be of class 'phylo'"
  )
  testthat::expect_error(
    nltt_lines("not a phylogeny"),
    "phylogeny must be of class 'phylo'"
  )

})
