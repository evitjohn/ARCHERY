seg_diploid <- function(samples, purity = 0.8) {
  do.call(rbind, lapply(samples, function(s) data.frame(
    sample = s, chr = as.character(1:22), start = 1, end = 2.5e8, nMajor = 1, nMinor = 1,
    purity = purity, ploidy = 2)))
}

test_that("variant CCF follows the purity/copy-number formula", {
  seg <- seg_diploid("s1", purity = 0.5)
  v <- data.frame(patient = "p", sample = "s1", chr = "1", pos = 1000, ref = "A", alt = "T",
                  ref_count = 75, alt_count = 25)        # VAF 0.25, purity 0.5, CN 2 -> CCF 1
  out <- archery:::.variant_ccf(v, seg)
  expect_equal(out$ccf_est, 1)
  expect_equal(out$mult, 1)
})

test_that("indel assignment recovers the generating cluster, using absence", {
  set.seed(1)
  M <- rbind(c1 = c(s1 = 1, s2 = 1, s3 = 1), c2 = c(0.6, 0.6, 0), c3 = c(0, 0.3, 0.5))
  seg <- seg_diploid(colnames(M), purity = 0.8)
  truth <- sample(rownames(M), 60, TRUE)
  rows <- do.call(rbind, lapply(seq_along(truth), function(i) {
    f <- 0.8 * M[truth[i], ] / 2
    alt <- rbinom(3, 100, f)
    d <- data.frame(patient = "p", sample = colnames(M), chr = "2", pos = 1000 + i, ref = "A", alt = "AT",
                    ref_count = 100 - alt, alt_count = alt)
    d[d$alt_count > 0, ]                                  # indel tables list only called samples
  }))
  a <- archery_assign_indels(rows, list(p = M), seg, min_posterior = 0)
  a <- a[order(as.integer(sub(".*:(\\d+):A:AT$", "\\1", a$key))), ]
  expect_gt(mean(a$cluster == truth), 0.9)
  a0 <- archery_assign_indels(rows, list(p = M), seg, min_posterior = 0, absent_depth = NULL)
  a0 <- a0[order(as.integer(sub(".*:(\\d+):A:AT$", "\\1", a0$key))), ]
  expect_gte(mean(a$cluster == truth), mean(a0$cluster == truth))
})

test_that("arm events and WGD calls", {
  seg <- seg_diploid(c("s1", "s2"))
  seg$nMinor[seg$sample == "s1" & seg$chr == "3"] <- 0                   # whole chr3 LOH + loss in s1
  seg <- rbind(seg[!(seg$sample == "s2"), ], transform(seg[seg$sample == "s2", ], nMajor = 2, nMinor = 2, ploidy = 4))
  ev <- archery_arm_events(seg)
  expect_equal(ev$loss[ev$sample == "s1" & ev$arm == "3p"], 1)
  expect_equal(ev$LOH[ev$sample == "s1" & ev$arm == "3q"], 1)
  expect_equal(sum(ev$loss[ev$sample == "s2"]), 0)                       # 4 copies at ploidy 4 = neutral
  w <- archery:::.wgd_per_sample(seg)
  expect_false(w[["s1"]]); expect_true(w[["s2"]])
})

test_that("archery_prepare validates its inputs", {
  snv <- data.frame(patient = "p", sample = c("s1", "s2"), chr = "1", pos = 1, ref = "A", alt = "T",
                    cluster = 1, ccf = 1, ref_count = 10, alt_count = 10)
  expect_error(archery_prepare(snv[, -8], seg_diploid(c("s1", "s2"))), "missing required column")
  expect_error(archery_prepare(snv, seg_diploid("s1")), "no rows in `segments`")
})
