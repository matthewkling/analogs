# CRAN allows at most two cores during checks
RcppParallel::setThreadOptions(numThreads = 2)
withr::defer(RcppParallel::setThreadOptions(numThreads = "auto"), teardown_env())
