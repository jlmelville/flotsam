# Maintaining the website

Build the site locally from the package root:

```r
pkgdown::build_site()
```

The site is written to `docs/`. To serve the existing output locally, install
the optional `nanonext` package and run `pkgdown::preview_site()`. Stop the
server with `pkgdown::stop_preview()`.

The site has one version. CI rebuilds it on pushes to `main` and when a
GitHub release is published. The build runs with read-only permissions,
then a separate job publishes the site to the `gh-pages` branch.

The publishing workflow adds the legacy `articles/LTSA.html` redirect on Linux;
adding it to the local site configuration would overwrite `articles/ltsa.html`
on case-insensitive filesystems.
