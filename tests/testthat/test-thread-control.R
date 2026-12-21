## See https://github.com/Bioconductor/SparseArray/issues/29
## .pause_resource() must never warn, even when called repeatedly without
## an intervening OpenMP parallel region (which is what a clang/libomp
## build does on every SparseArray.Call()). A non-zero return from
## omp_pause_resource() in that situation is expected, not an error.
test_that(".pause_resource() does not warn on repeated calls", {
    expect_no_warning(SparseArray:::.pause_resource())
    expect_no_warning(SparseArray:::.pause_resource())
    expect_no_warning(SparseArray:::.pause_resource())
})

test_that("SparseArray.Call() does not warn across repeated calls", {
    nam <- NaArray(dim = c(15, 6), type = "integer")
    expect_no_warning(nam[cbind(1:15, 2)] <- 100:114)
    expect_no_warning(nam[cbind(1:15, 5)] <- -(114:100))
    expect_no_warning(print(nam))
})
