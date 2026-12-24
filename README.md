# A star of magnitude 12 at the position of Nova V1405 Centauri in 1908

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](v1405-cen-1908.pdf) | [LaTeX source](v1405-cen-1908.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

V1405 Centauri is a nova that was discovered in May 2017. Photographic plates taken in 1908 at
Harvard's station in Arequipa, Peru, show a star at the same position.

Kazuma Hakushi
[reported this star](https://github.com/kazumah1/historical-findings/tree/ded894f01743ebe4721c37f6aaf1869c073e37c7/astronomy/recurrent-nova)
on 15 December 2026 as a candidate, from six plates. We found it in our own search before we knew
of that report. The paper claims no discovery and no priority. It measures the star on 20 plates and
adds a test on unused plates, control plates and a comparison with the nova of 2017. It uses the
public scans and measurements of the project [DASCH](https://dasch.cfa.harvard.edu/).

- The star is on 20 plates from 12 nights and three telescopes. It is first clearly recorded on
  9 April 1908 at blue magnitude 11.9 and fades to 14.3 by 8 June.
- On seven plates it lies 0.21 arcsec from the star that erupted in 2017, with an error of
  0.15 arcsec in each coordinate. The nearest other star known is 2.3 arcsec from the measured
  place.
- Two plates that were not used in the search show the star with the expected brightness. None
  of 272 control plates shows such an image.
- On 35 plates from March 1907 to 7 April 1908 the archive lists one image at the position, of
  28 February 1908. Another plate of the same night does not show it, and it is not counted.
- Danielius Stasiulis [reported](https://doi.org/10.5281/zenodo.25602585) on 24 December 2026 a
  further brightening at the position, from November 1939 to January 1940. Images listed in the
  archive support it.

The simplest interpretation is that the nova has erupted before. The paper also gives what speaks
against it. No spectrum from 1908 is known. A published estimate of the mass of the white dwarf is
too low for eruptions within a century. A
[search of the same plates](https://arxiv.org/abs/2511.04787) published in 2025 reports no
earlier eruption of this nova. The star of 1908, counted from 9 April, faded in half the time of the
nova of 2017.

## Files

| File | Contents |
|---|---|
| [v1405-cen-1908.pdf](v1405-cen-1908.pdf), [v1405-cen-1908.tex](v1405-cen-1908.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The one package that the program needs, NumPy |
| [data/](data/README.md) | Light curves, plate measurements, plate scans, Gaia data and the list of the novae searched, with sources and terms |
| [figures/](figures) | The plate pictures of Figure 1 |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reproduction

### Rebuild the PDF

Use Tectonic or a standard pdfLaTeX installation. Figure 2 is drawn from tables in `data/`
during the run.

```sh
tectonic v1405-cen-1908.tex
```

or

```sh
pdflatex -halt-on-error v1405-cen-1908.tex
pdflatex -halt-on-error v1405-cen-1908.tex
```

### Reproduce the numbers

Run the following with Python 3.9 or later:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program reads only the files in `data/`, compares the numbers with the values printed in
the paper and takes a few seconds. It does not repeat the search of the 662 novae, whose
outcome is listed in `data/search_events.csv`. Section 10 of the paper names the other statements
that it does not cover. Expected output is recorded in [verification.txt](verification.txt).

## Status and disclosure

This is a research preprint. It has not been reviewed by a human expert. Nobody has looked at
the glass plates for this work, and the curators of the plates have not been contacted.
Section 9 of the paper lists the limitations.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools carried out the archive
searches, wrote the programs, and prepared the manuscript under the author's direction.
Separate AI sessions searched the raw light curves again, reviewed the argument, and compared the
paper with the data and the sources.

The code and the text are under the [MIT License](LICENSE). The data keep the terms of their
sources, see [data/README.md](data/README.md).
