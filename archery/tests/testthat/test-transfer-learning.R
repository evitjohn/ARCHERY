test_that("nearest_ancestor_events uses the nearest non-empty ancestor, '*' at the top", {
  tree <- c(b = "a", c = "b", d = "a")          # a is root
  ebc <- list(a = "E1", b = character(0), c = "E2", d = "E3")
  na <- archery:::nearest_ancestor_events(tree, "a", ebc)
  expect_equal(na$E1, "*")
  expect_equal(na$E2, "E1")                      # skips empty cluster b
  expect_equal(na$E3, "E1")
})

test_that("an event stacked on ancestor and descendant never precedes itself", {
  pt <- list(root = "a", events_by_cluster = list(a = "G1", b = "G1"))
  rel <- archery:::.full_order_relation(pt, c(b = "a"), "G1")
  expect_false(any(diag(rel$precedes)))
})

mini_cohort <- function() {
  mk <- function(p, ccf_b, ccf_c) {
    s <- c("s1", "s2")
    str <- function(v) paste0(s, ":", v, collapse = ";")
    data.frame(patientID = p, variantID = c("X", "Y", "Z"), cluster = c("a", "b", "c"),
               is.driver = TRUE, CCF = c(str(c(1, 1)), str(ccf_b), str(ccf_c)))
  }
  d <- rbind(mk("p1", c(.8, .7), c(.3, .2)), mk("p2", c(.6, .6), c(.3, .3)),
             mk("p3", c(.9, .5), c(.4, .1)), mk("p4", c(.5, .5), c(.45, .45)))
  suppressWarnings(archery_cohort(d))
}

test_that("transfer learning converges and w counts nearest-ancestor edges", {
  coh <- mini_cohort()
  tr <- archery_trajectories(coh, min_recurrence = 1, verbose = FALSE, check_robustness = FALSE)
  expect_true(tr$fit$converged)
  w <- tr$fit$w
  expect_equal(sum(w), 4 * 3)                     # 3 events per patient, one ancestor each
  expect_equal(unname(w["*", "X"]), 4)
})

test_that("archery_trajectories leaves the caller's RNG stream untouched", {
  coh <- mini_cohort()
  set.seed(99); a <- runif(1); set.seed(99)
  invisible(archery_trajectories(coh, min_recurrence = 1, verbose = FALSE))
  expect_equal(runif(1), a)
})

test_that("consensus clustering is invariant to row order", {
  set.seed(5); n <- 18; g <- rep(1:3, each = 6)
  D <- outer(g, g, function(a, b) ifelse(a == b, 0.1, 0.6)); D[D == 0.6] <- 0.6; diag(D) <- 0
  D[sample(which(upper.tri(D)), 20)] <- 0.35; D[lower.tri(D)] <- t(D)[lower.tri(D)]
  dimnames(D) <- list(paste0("p", 1:n), paste0("p", 1:n))
  a <- archery_cluster_consensus(D, n_tiebreak = 40)
  o <- sample(n); b <- archery_cluster_consensus(D[o, o], n_tiebreak = 40)
  same <- outer(a$labels, a$labels, "==") & a$labels > 0
  same_b <- outer(b$labels[names(a$labels)], b$labels[names(a$labels)], "==") & b$labels[names(a$labels)] > 0
  expect_identical(unname(same), unname(same_b))
})
