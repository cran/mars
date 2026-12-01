becker_diagnostic_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      fit <<- mars(
        data = becker09, structure = "DIAG1", studyID = "ID",
        effectID = "numID", sample_size = "N", effectsize_type = "cor",
        varcov_type = "weighted",
        variable_names = c("Cognitive_Performance", "Somatic_Performance",
          "Selfconfidence_Performance", "Somatic_Cognitive",
          "Selfconfidence_Cognitive", "Selfconfidence_Somatic")
      )
    }
    fit
  }
})
