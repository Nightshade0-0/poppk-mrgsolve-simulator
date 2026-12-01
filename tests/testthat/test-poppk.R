library(testthat)
library(mrgsolve)

test_that("2-compartment C++ model compiles and scales linearly with dose when IIV = 0", {
  mod <- mread("../../model/poppk_2cmt.cpp") %>% zero_re()
  out_100 <- mod %>% ev(amt = 100, ii = 24, addl = 6) %>% mrgsim(end = 168, delta = 1) %>% as.data.frame()
  out_200 <- mod %>% ev(amt = 200, ii = 24, addl = 6) %>% mrgsim(end = 168, delta = 1) %>% as.data.frame()
  
  expect_equal(max(out_200$CP), 2 * max(out_100$CP), tolerance = 1e-5)
  expect_true(all(out_100$CP >= 0))
})