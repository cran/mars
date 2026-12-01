skip_unless_extended <- function() {
  skip_if(
    tolower(Sys.getenv("MARS_EXTENDED_TESTS", "false")) != "true",
    "Extended validation; set MARS_EXTENDED_TESTS=true to run"
  )
}
