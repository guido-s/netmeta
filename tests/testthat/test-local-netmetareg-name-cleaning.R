#
# Setup
#

nms <- c("A:age", "age:A", "`B:age`", "C")

#
# Tests
#

test_that("covariate prefixes, suffixes, and backticks are removed", {
  expect_identical(clean_var_names(nms, "age"), c("A", "A", "B", "C"))
})

test_that("covariate names are treated as literal strings", {
  expect_identical(
    clean_var_names(c("A:age.group", "age.group:B", "C:ageXgroup"), "age.group"),
    c("A", "B", "C:ageXgroup"))
})

test_that("name cleaning requires an explicit covariate name", {
  expect_error(clean_var_names(nms), "covar.name")
})
