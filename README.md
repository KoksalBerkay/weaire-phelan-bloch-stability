# All-Wavelength Bloch Stability of the Flat Weaire–Phelan Foam

[Read the paper](paper/Denktas%20-%20All-Wavelength%20Bloch%20Stability%20of%20the%20Flat%20Weaire%E2%80%93Phelan%20Foam.pdf) · [LaTeX](paper/paper.tex) · [Citation](CITATION.cff) · [CC BY 4.0](LICENSE)

Does a distortion spreading over many cubes lower the area of the flat A15 foam? Each conventional cube contains eight cells. The sites can move and the weights adjust to keep every cell at volume one. At each fixed finite-index period the answer for sufficiently small distortions is no, up to translation and the common weight shift.

For nonzero dimensionless wavevector $k$ in the first Brillouin zone, the reduced site Hessian satisfies

$$H_{\mathrm{red}}(k) \succeq \frac{\lVert k\rVert_\infty^2}{3000} I.$$

Area counts each interface twice. Both area and the squared displacement norm use one conventional cube. The bound weakens towards zero, so it supplies no period-independent spectral gap or common neighborhood of minimality.

## What changes at long wavelengths

[Jeong's Theorem 2.3](https://hexagonmath.org/pdf/2612.00384v1) treats a single cube and a two-by-two-by-two array, including homogeneous strains. A period of three cubes already allows a phase missing from those eight sectors. Here the period lattice stays fixed and the wavevector ranges continuously. The proof separates the translation and weight modes at zero, rescales them at different rates and bounds the resulting matrix between grid points.

The competitors are flat Laguerre cells. [Jeong's curved result](https://doi.org/10.5281/zenodo.25474964) addresses Plateau films on a fixed cubic torus. Global optimality in Kelvin's problem remains outside the present result.

## Reproduce the certificate

Use a POSIX shell, Lean 4.36.0 (pinned for elan) and Node.js 20 or later. The reference replay used Node.js 22.22.3. No Mathlib or npm packages are required. From the repository root run

```sh
./check.sh
```

Set `LEAN` to the Lean executable if needed. The script compares the 11 declarations in [A15Checks.lean](A15Checks.lean) with [the axiom report](AXIOMS.txt), then runs [the verifier](certify-a15.mjs). For the full numerical transcript run

```sh
node certify-a15.mjs > replay.ndjson
cmp replay.ndjson certificate.ndjson
```

The [reference log](certificate.ndjson) records 34,545 distinct nodes. Of 6,720 coarse boxes, 3,056 pass directly and 3,664 split into 29,312 fine boxes. The script requires the reference counts and a successful replay. It warns about other differences in the diagnostics. Inspect any differences before relying on a new run.

* **Lean** checks exact arithmetic for radical brackets, Taylor estimates, error allowances, grid counts, interpolation margins and the final scaling.
* **Node.js** reconstructs the cells, assembles 237 offsets of a 32-by-32 symbol, bounds derivatives and checks shifted factorizations and grid coverage. Section 4 specifies the binary64 assumptions and error budget.
* **The manuscript** proves stationarity, constrained reduction, cancellation at zero, interpolation over the continuum and the implication for each finite cover. The analytic argument and the numerical implementation are outside the Lean formalization.

## Build the paper

Use pdfLaTeX with TikZ, Latin Modern, microtype, booktabs and the packages listed in the preamble. [The cell drawings](paper/cells.tex) are included. For a reproducible build with the same TeX installation run

```sh
cd paper
export SOURCE_DATE_EPOCH=1797811200 FORCE_SOURCE_DATE=1
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode paper.tex || exit 1
done
cmp paper.pdf 'Denktas - All-Wavelength Bloch Stability of the Flat Weaire–Phelan Foam.pdf'
```

Different TeX versions or fonts can change the PDF bytes. The manuscript and accompanying materials are released under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
