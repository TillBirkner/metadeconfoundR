library(testthat)
library(metadeconfoundR)

test_that("standard options", {

  feature <- reduced_feature
  metaMat <- metaMatMetformin

  example_output <- readRDS("2026_12_08_example_output.rds")

  minQValues <- ImportLongPrior(longPrior = example_output,
                                featureMat = feature,
                                metaMat = metaMat
                                )

  result <- MetaDeconfound(featureMat = feature,
                           metaMat = metaMat,
                           minQValues = minQValues,
                           returnLong = T
                           )
  expect_equal(result, example_output)

  # only names
  expect_no_error(
    ImportLongPrior(
      longPrior = example_output[, c("feature", "metaVariable")],
      featureMat = feature,
      metaMat = metaMat
    )
  )
  # no status labels
  expect_no_error(
    ImportLongPrior(
      longPrior = example_output[, c("feature", "metaVariable", "Qs")],
      featureMat = feature,
      metaMat = metaMat
    )
  )
  # no explicit Qs
  expect_no_error(
    ImportLongPrior(
      longPrior = example_output[, c("feature", "metaVariable", "status")],
      featureMat = feature,
      metaMat = metaMat
    )
  )
})
