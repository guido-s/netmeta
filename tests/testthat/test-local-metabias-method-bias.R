#
# Setup
#

data(Senn2013, package = "netmeta")
#
nma <- netmeta(TE, seTE, treat1, treat2, studlab,
               data = Senn2013, sm = "MD")

#
# Tests
#

test_that("metabias() conducts the test given in argument 'method.bias'", {
  for (i in c("Egger", "Begg", "Thompson")) {
    mb <- metabias(nma, order = "plac", method.bias = i)
    expected <- metabias(mb$x, method.bias = i)
    #
    expect_equal(mb$method.bias, i)
    expect_equal(mb$statistic, expected$statistic)
    expect_equal(mb$pval, expected$pval)
  }
})
