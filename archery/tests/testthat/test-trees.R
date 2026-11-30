toy_M <- function(a, b) {
  M <- rbind(R = c(1, 1), A = c(a, a), B = c(b, b)); colnames(M) <- c("s1", "s2"); M
}

test_that("vectorised enumeration equals recursive enumeration + score_tree", {
  set.seed(3)
  for (k in 1:15) {
    nc <- sample(3:6, 1); ns <- sample(1:4, 1)
    M <- matrix(runif(nc * ns, 0, 0.9), nc, ns); M[1, ] <- 1
    rownames(M) <- paste0("c", seq_len(nc)); colnames(M) <- paste0("s", seq_len(ns))
    cl <- sort(rownames(M)); M <- M[cl, , drop = FALSE]
    cg <- archery:::candidate_graph(M, "c1")
    rec <- archery:::enumerate_exhaustive(cg$compatible, "c1", cl, max_trees = 1e6)
    sc <- vapply(rec, function(t) archery:::score_tree(t, M, cg$lambda)$eta, 0)
    o <- order(-sc)
    v <- archery:::enumerate_vectorized_topk(cg$compatible, "c1", cl, M, cg$lambda, K = 1e6)
    expect_equal(v$n_total_examined, length(rec))
    expect_equal(v$scores, sc[o])
    expect_identical(lapply(v$trees, function(t) t[sort(names(t))]),
                     lapply(rec[o], function(t) t[sort(names(t))]))
  }
})

test_that("enumeration counts all rooted trees when every edge is allowed (Cayley)", {
  cl <- c("r", "a", "b", "c")
  comp <- matrix(TRUE, 4, 4, dimnames = list(cl, cl)); diag(comp) <- FALSE; comp[, "r"] <- FALSE
  M <- matrix(1, 4, 1, dimnames = list(cl, "s"))
  lam <- matrix(1, 4, 4, dimnames = list(cl, cl))
  v <- archery:::enumerate_vectorized_topk(comp, "r", cl, M, lam, K = 100)
  expect_equal(v$n_total_examined, 4^2)        # (n+1)^(n-1) with n = 3 non-root nodes
})

test_that("scores do not depend on the row order of M (name-based lambda lookup)", {
  M <- toy_M(0.7, 0.2); pt <- list(M = M, root = "R", clusters = c("A", "B", "R"))
  pt2 <- pt; pt2$M <- M[c("B", "R", "A"), ]
  for (v in c("v1", "v2")) {
    a <- archery_build_patient_trees(pt, version = v); b <- archery_build_patient_trees(pt2, version = v)
    expect_equal(sort(a$all_scores), sort(b$all_scores))
  }
})

test_that("v1 does not score the root's pigeonhole term; v2 does", {
  M <- toy_M(0.7, 0.7)                 # siblings under root would sum to 1.4
  lam <- matrix(1, 3, 3, dimnames = list(rownames(M), rownames(M)))
  star <- c(A = "R", B = "R")
  expect_equal(archery:::score_tree(star, M, lam)$eta, 1)          # v1: violation invisible
  pt <- list(M = M, root = "R", clusters = c("A", "B", "R"))
  b2 <- archery_build_patient_trees(pt, version = "v2")
  star_score <- b2$all_scores[vapply(b2$all_trees, function(t) all(t == "R"), TRUE)]
  expect_equal(star_score, 0)
  expect_true(max(b2$all_scores) > 0)
})

test_that("v2 lambda equals per-sample edge frequency among compatible trees", {
  g <- archery:::candidate_graph_v2(toy_M(0.7, 0.2), "R")
  # B fits under R or under A in both samples -> 1/2 each; A only under R
  expect_equal(unname(g$lambda["R", "B"]), 0.5)
  expect_equal(unname(g$lambda["A", "B"]), 0.5)
  expect_equal(unname(g$lambda["R", "A"]), 1)
  expect_equal(unname(colSums(g$lambda[, c("A", "B")])), c(1, 1))
})

test_that("v1 can give every tree eta = 0 when CCFs tie (documented degeneracy)", {
  pt <- list(M = toy_M(0.7, 0.7), root = "R", clusters = c("A", "B", "R"))
  expect_true(all(archery_build_patient_trees(pt, version = "v1")$all_scores == 0))
})
