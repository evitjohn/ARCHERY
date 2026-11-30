toy_traj <- function() {
  s <- function(v) paste0(c("s1", "s2"), ":", v, collapse = ";")
  d <- data.frame(patientID = "p1", variantID = c("A", "B", "C"), cluster = c("1", "1", "2"),
                  is.driver = TRUE, CCF = c(s(c(1, 1)), s(c(1, 1)), s(c(.5, .4))))
  d2 <- data.frame(patientID = "p2", variantID = c("A", "C"), cluster = c("1", "2"),
                   is.driver = TRUE, CCF = c(s(c(1, 1)), s(c(.5, .4))))
  d3 <- transform(d, patientID = "p3")
  archery_trajectories(suppressWarnings(archery_cohort(rbind(d, d2, d3))), min_recurrence = 1,
                       verbose = FALSE, check_robustness = FALSE)
}

test_that("information transfer: nearest-ancestor edges, expansion by Stage 1", {
  tr <- toy_traj()
  it <- archery_information_transfer(tr); e <- it[it$patient == "p1", ]
  expect_setequal(paste(e$from, e$to), c("* A", "* B", "A C", "B C"))
  res <- function(ev) if (all(c("A", "B") %in% ev)) data.frame(x = "A", y = "B") else NULL
  e2 <- archery_information_transfer(tr, res); e2 <- e2[e2$patient == "p1", ]
  expect_setequal(paste(e2$from, e2$to), c("* A", "A B", "B C"))
})

test_that("symdiff counts only non-shared edges; revolver_code counts the union", {
  tr <- toy_traj()
  ds <- archery_revolver_distance(tr, min_patients = 1, method = "symdiff")
  du <- archery_revolver_distance(tr, min_patients = 1, method = "revolver_code")
  expect_equal(ds$D["p1", "p3"], 0)                  # identical patients
  expect_gt(du$D["p1", "p3"], 0)                     # REVOLVER code: identical patients still apart
  w <- ds$weights                                    # p1 vs p2 differ by *->B (w=2) and B->C (w=2)
  expect_equal(ds$D["p1", "p2"], unname(w["* -> B"] + w["B -> C"]))
})
