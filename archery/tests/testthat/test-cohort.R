test_that("archery_cohort validates required columns", {
  bad <- data.frame(patientID = "P1", variantID = "X")
  expect_error(archery_cohort(bad), "missing required column")
})

test_that("archery_cohort catches malformed CCF strings", {
  bad <- data.frame(patientID = "P1", variantID = "X", cluster = "1",
                     is.driver = TRUE, CCF = "not_a_ccf_string")
  expect_error(archery_cohort(bad), "malformed CCF")
})

test_that("archery_cohort warns on numeric patientID (leading-zero bug)", {
  # this exact bug occurred during development via a naive CSV round-trip
  d <- rbind(data.frame(patientID=5, variantID="X", cluster="1", is.driver=TRUE, CCF="S1:0.9"),
             data.frame(patientID=5, variantID="Y", cluster="2", is.driver=TRUE, CCF="S1:0.5"))
  expect_warning(archery_cohort(d), "leading zeros")
})

test_that("archery_cohort correctly identifies root as highest-mean-CCF cluster", {
  d <- data.frame(
    patientID = rep("P1", 4),
    variantID = c("A", "B", "C", "D"),
    cluster   = c("1", "1", "2", "2"),
    is.driver = TRUE,
    CCF       = c("S1:0.9;S2:0.85", "S1:0.9;S2:0.85", "S1:0.3;S2:0.2", "S1:0.3;S2:0.2")
  )
  cohort <- archery_cohort(d)
  expect_equal(cohort$patients[["P1"]]$root, "1")
})

test_that("archery_cohort skips patients with fewer than 2 clusters", {
  d <- data.frame(patientID = c("P1", "P2"), variantID = c("A", "B"),
                   cluster = c("1", "1"), is.driver = TRUE,
                   CCF = c("S1:0.9", "S1:0.9"))
  expect_warning(cohort <- archery_cohort(d), "skipped")
  expect_equal(cohort$skipped, c("P1", "P2"))
  expect_equal(cohort$n_patients, 0)
})

test_that("cn_data with timing instead of CCF inherits cluster CCF correctly", {
  mut <- data.frame(patientID = c("P1", "P1"), variantID = c("GENE_A", "GENE_B"),
                     cluster = c("1", "2"), is.driver = TRUE,
                     CCF = c("S1:0.95;S2:0.90", "S1:0.30;S2:0.05"))
  cn <- data.frame(patientID = "P1", variantID = "ARM1_loss", cluster = "1",
                    is.driver = TRUE, timing = "clonal")
  cohort <- archery_cohort(mut, cn)
  expect_equal(unname(cohort$patients[["P1"]]$M["1", ]), c(0.95, 0.90))
})

test_that("cn_data timing with no CCF anchor anywhere raises a clear error", {
  mut <- data.frame(patientID = "P1", variantID = "GENE_A", cluster = "1",
                     is.driver = TRUE, CCF = "S1:0.95")
  cn <- data.frame(patientID = "P1", variantID = "4q_loss", cluster = "3",
                    is.driver = TRUE, timing = "subclonal")
  expect_error(archery_cohort(mut, cn), "no CCF anchor")
})

test_that("archery_cohort works with cn_data = NULL (mutation-only cohort)", {
  mut <- data.frame(
    patientID = c("P1", "P1"), variantID = c("A", "B"), cluster = c("1", "2"),
    is.driver = TRUE, CCF = c("S1:0.9", "S1:0.3")
  )
  cohort <- archery_cohort(mut)
  expect_false(cohort$has_cn)
  expect_equal(cohort$n_patients, 1)
})
