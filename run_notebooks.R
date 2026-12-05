# Run from the NAP project. Each notebook posts its saved rates to Slack.
notebooks <- c(
    "conv_in_m.Rmd",
    "conv_in_tau.Rmd",
    "cov_in_h.Rmd",
    "cov_in_h_rough.Rmd",
    "kappa0_conv_in_m.Rmd",
    "kappa0_conv_in_tau.Rmd",
    "kappa0_cov_in_h.Rmd"
)

for (notebook in notebooks) {
    rmarkdown::render(input = here::here(notebook))
}
