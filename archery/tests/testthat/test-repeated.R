mk_pt <- function() list(root = "a", events_by_cluster = list(a = c("ARM1", "GENE_A", "ARM2"), b = c("ARM3")))
res <- function(ev) {                       # Step 1 knows ARM1 < GENE_A only
  if (all(c("ARM1", "GENE_A") %in% ev)) data.frame(x = "ARM1", y = "GENE_A") else NULL
}
test_that("expansion orders resolved co-clonal events and leaves the rest parallel", {
  t <- archery:::.patient_trajectories(mk_pt(), c(b = "a"), c("ARM1", "GENE_A", "ARM2", "ARM3"), res)
  expect_true("ARM1 -> GENE_A" %in% t)
  expect_true("* -> ARM1" %in% t); expect_true("* -> ARM2" %in% t)
  expect_false("ARM2 -> GENE_A" %in% t)          # unresolved truncal event is not made GENE_A's parent
  expect_setequal(t[endsWith(t, "ARM3")], c("GENE_A -> ARM3", "ARM2 -> ARM3"))   # child clone follows maximal events
})
test_that("without Step 1, co-clonal events are all parallel", {
  t <- archery:::.patient_trajectories(mk_pt(), c(b = "a"), c("ARM1", "GENE_A", "ARM2", "ARM3"), NULL)
  expect_setequal(t[startsWith(t, "* -> ")], c("* -> ARM1", "* -> GENE_A", "* -> ARM2"))
  expect_length(t[endsWith(t, "ARM3")], 3)
})
test_that("trajectory distance: identical sets 0, disjoint 1, weights by frequency", {
  X <- rbind(p1 = c(1, 1, 0), p2 = c(1, 1, 0), p3 = c(0, 0, 1))
  colnames(X) <- c("a -> b", "b -> c", "c -> d")
  rp <- structure(list(X = X, freq = colSums(X)), class = "archery_repeated")
  D <- archery_trajectory_distance(rp)$D
  expect_equal(D["p1", "p2"], 0); expect_equal(D["p1", "p3"], 1)
})
