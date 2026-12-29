test_that("native routines use their registered symbols and arities", {
  dll <- getLoadedDLLs()[["eigencore"]]
  calls <- getDLLRegisteredRoutines(dll)$.Call
  ns <- asNamespace("eigencore")
  expect_false(dll[["dynamicLookup"]])
  matches <- vapply(names(calls), function(name) {
    entry <- ns[[name]]
    inherits(entry, "CallRoutine") && identical(entry$name, name) &&
      identical(entry$numParameters, calls[[name]]$numParameters) &&
      identical(entry$dll[["name"]], dll[["name"]])
  }, logical(1))
  expect_length(names(calls)[!matches], 0L)
  expect_true(is.finite(.Call(eigencore:::eigencore_work_clock)))
  # Even for a registered routine, the DLL must reject string lookup.
  expect_error(.Call("eigencore_work_clock", PACKAGE = "eigencore"))
})
