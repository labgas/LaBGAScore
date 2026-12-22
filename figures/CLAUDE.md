# CLAUDE.md

Scoped to `figures/`, mainly `LaBGAScore_brain_figure.m`. Repo-wide concerns are in
the root `CLAUDE.md`. Usage and defaults: [`README.md`](README.md). Measurements and
test runs: [`VALIDATION.md`](VALIDATION.md). `plugin_set_figure_size.m` (report
sizing) is documented in its own header.

## What not to break in `LaBGAScore_brain_figure.m`

Each of these works around a CanlabCore or MATLAB R2021a behaviour. Undoing one brings
the defect back silently: the figure still renders, just wrong.

- **fsLR surfaces and everything else are painted in separate `addblobs` calls.**
  `render_on_surface` switches projection off for the WHOLE call as soon as one surface
  lacks a left/right tag, which every cutaway and subcortical patch does.
- **Surface-only layers get the figure's colour range back explicitly.** `addblobs`
  keeps an explicit `'cmaprange'` only when the same call draws a montage; a
  surface-only call recomputes it from the data (`canlab_default_cmaprange`). The
  function registers the layer with `'no_surface'`, sets the range, and draws it with
  `render_layer_surfaces`. Without this every surface is on its own scale, not the
  colorbar's (the v1.3.1 defect; [VALIDATION.md](VALIDATION.md#surface-colour-range-v131)).
- **Export uses `print` on a fixed paper size, not `exportgraphics`**, which crops to
  the content and so misses the width a journal asks for
  ([numbers](VALIDATION.md#export-print-not-exportgraphics)).
- **Raster pdf / svg are built from the png.** `print`'s `'-image'` option does not
  exist in R2021a; the figure is printed to png at `'dpi'` and placed on a page of
  exactly the figure's size, which also works headless.
- **The display controller stays off.** `fmridisplay` opens its interactive controller
  as a hidden uifigure for every object (CanlabCore suppresses it only under `-batch`,
  not `-nodisplay`), and they accumulate across calls. Create objects with
  `'nocontroller'` and close the ones `canlab_results_fmridisplay` opens.
- **The underlay is read once per figure** and handed to each slice
  (`'volume_data'`), not once per slice.
- **Layers never overlap.** CanlabCore does not restack blobs, so a stricter threshold
  layer can land under a lenient one. Each threshold level shows only the voxels that
  do not also pass the next level, and the pale layer of `'unthresholded_outline'`
  leaves out the significant voxels, so draw order cannot matter
  ([evidence](VALIDATION.md#threshold-layers)).
- **Preset layouts are cropped by each axes' projected data box, not its
  `Position`.** CanlabCore's slice axes are taller than the figure (1.16 of its height
  for `compact2`), each slice letterboxed inside.
- **Never subset images with `get_wh_image`**; see
  [README](README.md#design-decisions).

After a change, rerun `LaBGAScore_brain_figure_example.m` headless and compare with the
gallery, as in [VALIDATION.md](VALIDATION.md#test-runs); record the run there.
