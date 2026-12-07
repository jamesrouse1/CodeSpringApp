library(shiny)
helpers <- c("%||%", "append_plan_message", "parse_sbatch_job_id", "submit_screen_message",
             "sample_submission_message", "sample_submission_ui")
for (expr in parse("app.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers) eval(expr)
}

samples <- c(paste0("control_", 1:3), paste0("treated_", 1:3))
ids <- c("4436293", "4436294", "4436295", "4436297", "4436298", "4436299")
responses <- mapply(submit_screen_message, "Cutadapt", samples, ids, USE.NAMES = FALSE)
render <- function(samples, messages, note = "") {
  result <- sample_submission_message("Cutadapt", samples, messages, list(message = note))
  xml2::read_html(as.character(sample_submission_ui(attr(result, "receipt"))))
}

page <- render(samples, responses)
rows <- xml2::xml_find_all(page, "//tbody/tr")
stopifnot(identical(xml2::xml_text(xml2::xml_find_first(page, "//strong")), "Cutadapt submitted for 6 samples"),
          identical(xml2::xml_text(xml2::xml_find_first(rows, "./th")), samples),
          identical(xml2::xml_text(xml2::xml_find_first(rows, "./td")), ids),
          length(xml2::xml_find_all(page, "//button[text()='View logs']")) == 1L,
          length(xml2::xml_find_all(page, "//details[@open]")) == 0L)
responses[2] <- "ERROR: scheduler refused <request>"
page <- render(samples, responses, "Skipped active samples: treated_4")
stopifnot(grepl("5 samples · 1 failed to submit", xml2::xml_text(page), fixed = TRUE),
          identical(xml2::xml_text(xml2::xml_find_first(page, "//tbody/tr[2]/td[2]")), responses[2]),
          length(xml2::xml_find_all(page, "//details[@open]")) == 1L,
          grepl("Skipped active samples: treated_4", xml2::xml_text(page), fixed = TRUE))
page <- render(character(), character(), "Skipped completed samples: control_1")
stopifnot(grepl("No Cutadapt jobs submitted", xml2::xml_text(page), fixed = TRUE),
          length(xml2::xml_find_all(page, "//table")) == 0L)
cat("Sample submission receipt checks passed.\n")
