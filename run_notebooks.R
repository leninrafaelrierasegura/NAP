# Run from the NAP project. Each notebook posts its saved rates to Slack.
notebooks <- c(
    "conv_in_m_isolated.Rmd",
    "conv_in_tau_mat.Rmd",
    "cov_in_h_mat.Rmd",
    "cov_in_h_rough_as_in_mat.Rmd",
    "nonzero_mean_conv_in_m_isolated.Rmd",
    "nonzero_mean_conv_in_tau_mat.Rmd",
    "nonzero_mean_cov_in_h_mat.Rmd"
)

for (notebook in notebooks) {
    rmarkdown::render(input = here::here(notebook))
}
