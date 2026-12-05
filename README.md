# Numerical approximation experiments

We describe the [numerical experiments](index.Rmd) in the R Markdown notebooks.
The [companion site](docs/index.html) is built from these notebooks and the
eight saved datasets in `data_files/`.

## Build and recompute

We build the site in R from the repository root using Pandoc and the
package versions in `renv.lock`. We restore and load that environment
with `renv`.

```r
renv::restore()
renv::load()
rmarkdown::render_site()
```

Rendering uses the saved datasets. In each notebook, the parameter chunk
specifies the experiment, and the recompute chunk overwrites the matching
dataset when executed. The figure chunks load the results and save PNGs in
`figures/`. The compiled studies require a C++ compiler for recomputation.

`funcionality.Rmd` contains the shared solver and initial-mode projection.
The combined figure in `contents.Rmd` reads the saved isolated-order and rough
spatial results. Its manual figure chunk uses `gridExtra`, `tikzDevice`,
LaTeX with TikZ and mathpazo, and Poppler's `pdftoppm`. The saved PNG is in
`figures/contents/` and the PDF is in `data_files/contents/`.
