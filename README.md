# Numerical approximation experiments

[Numerical experiments](index.Rmd) links the retained notebooks.
The published website is in [docs/](docs/index.html). It is built from the
notebooks and the eight saved datasets in `data_files/`.

## Build and recompute

Open `NAP.Rproj` or start R in the repository root. Use the packages in
`renv.lock`. To install and load the locked project libraries with renv
installed, run:

```r
renv::restore()
renv::load()
rmarkdown::render_site()
```

Site rendering also needs Pandoc. Knitting uses the saved data. For a fresh
numerical run, edit the notebook parameters and manually run the recompute
chunk. It overwrites that notebook's dataset. Run the remaining chunks to
load and plot the new results. Figure chunks save PNG files under `figures/`
and display them from disk. Recomputing the compiled studies requires a C++
compiler.

`kappa0func.Rmd` contains the shared solver and initial-mode projection.
The combined figure in `about.Rmd` reads the saved isolated-order and rough
spatial results. Its manual figure chunk uses `gridExtra`, `tikzDevice`,
LaTeX with TikZ and mathpazo, and Poppler's `pdftoppm`. The saved PNG is in `figures/` and the
PDF is in `data_files/rough_h_as_in_mat/`.
