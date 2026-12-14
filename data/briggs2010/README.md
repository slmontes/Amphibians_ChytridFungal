# Briggs et al. 2010: parameters and Fig. 2 curves

- **Paper**: Briggs CJ, Knapp RA, Vredenburg VT (2010) Enzootic and epizootic dynamics of the
  chytrid fungal pathogen of amphibians. *PNAS* 107(21):9695–9700.
  https://doi.org/10.1073/pnas.0912886107
- **`parameters.toml`**: V, γ, μ, η, σ from the Fig. 2B legend, ν and f from the Fig. 2C
  legend, Smax from the text and Fig. 4.
- **`fig2c_extracted.csv`**: the two curves of Fig. 2C (Bd growth rate λ, and days to reach
  Smax, against the number of frogs N). Fig. 2C is drawn with vector paths in the published
  PDF, so the curves were extracted from the paths themselves (centrelines of the drawn
  strokes), not read off by eye. Axes come from the plot frame. End caps of the λ curve
  (N < 2.5, N > 98) and points of the days curve above 400 (outside the plot) are dropped.
- **`fig2b_digitised.csv`**: points on the λ contours of Fig. 2B (levels −0.15, 0, 0.15, 0.3,
  0.45). Fig. 2B is a raster image, so its dark-green contour pixels were picked out by colour
  at 500 dpi and thinned to one point per 4×4 pixel cell. Which contour a point is on is not
  recorded.

Both files were made once from the [paper's PDF](https://pmc.ncbi.nlm.nih.gov/articles/PMC2906864/), as described above (with
poppler's `pdftocairo` for the vector paths and `pdftoppm` for the raster), by a script
that has since been removed; the files are the record.

Two readings are inferred, not stated in the paper:

- The Fig. 2C "days to reach Smax" curve is growth from one sporangium, log(Smax)/λ. It fits
  the extracted curve to a median 0.8%; starting from 10 sporangia, or from zoospores in the
  pool, does not (errors of 23–90%).
- Fig. 2B shows λ with no pool feedback (N = 0), the self-reinfection rate ηνf − σ. The
  digitised points lie a median 0.002 per day from their contour levels at N = 0, against
  0.016 at N = 1 and more at larger N.
