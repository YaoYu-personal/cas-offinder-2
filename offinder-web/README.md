# Cas-OFFinder web app (local)

A small browser front end for Cas-OFFinder 2.4: enter a guide sequence and a PAM,
search a genome, and look at the off-target hits.

Everything runs on your own machine. Nothing is uploaded anywhere.

## Running it

Python 3.8 or newer, no packages to install:

```
cd cas-offinder-2.4.1\offinder-web
python server.py
```

It opens http://127.0.0.1:8765 in your browser. Ctrl+C in the terminal stops it.

## What it does

* **Genomes** — human and mouse are pre-listed; you set the path to each one once
  (a folder of chromosome FASTA files, or a single `.2bit` file) and it is remembered
  in `genomes.json`. The dot next to the dropdown turns green when the path is found.
* **Nuclease presets** — SpCas9 (NGG / NAG / NRG), SaCas9, StCas9, NmCas9 and
  Cas12a, or a custom PAM on either the 3′ or 5′ side. The app builds the
  Cas-OFFinder pattern and query lines for you, so you never write the input file
  by hand.
* **Guides** — one protospacer per line, without the PAM. They must all be the
  same length, which is a Cas-OFFinder requirement. Many guides run together in
  the same passes over the genome, so a list costs little more than one guide.
* **Pasting from a spreadsheet** — select the ID and sequence columns in Excel,
  Google Sheets or Numbers and paste the block straight into the guide box. The
  app reads a two-column row in either order, skips a header row, ignores
  quotes and stray whitespace, and accepts tab, comma or semicolon separated
  rows. `U` is read as `T`. A row that holds no DNA sequence is reported by its
  line number rather than dropped silently, a repeated ID is numbered, and a
  sequence listed twice is searched once. A guide given without an ID keeps
  showing its sequence, as before. Each guide's ID then travels with its sites
  into the table, the shortlist, the alignment view, the specificity table, the
  CSV (a `guide_id` column) and every PDF.
* **One result set per guide** — a run of several guides is several searches
  that happened to share the passes over the genome, so nothing is pooled.
  **Most plausible off-targets** is one card per guide, the **Alignment** draws
  one block per guide, and all three charts give each guide a bar of its own at
  every mismatch count, protospacer position and sequence, in one colour per
  guide. **All sites** becomes one sheet per guide, tabbed like a spreadsheet,
  with the guide ID and that guide's site count on each tab; the **Guide**
  column drops out of the table, since the tab already says it. The guides keep
  the order they were typed in, everywhere. A single-guide run looks exactly as
  it did before, Guide column included.
* **DNA and RNA bulges** — 1 nt by default, 2 nt available, or off. A DNA bulge is an extra base
  in the genome relative to the guide; an RNA bulge is an extra base in the guide
  that the genome lacks. Cas-OFFinder itself has no bulge support, so the app
  expands each guide into the bulged query set and runs one pass per window
  length, then merges the results and labels the bulge type, size and position.
  Sibling alignments of one site are collapsed. A DNA bulge grows the search
  window and an RNA bulge shrinks it, so between two bulged readings of one site
  the shifts add: hits are the same site when their starts and their PAM
  coordinates each differ by no more than the sum of their bulge sizes, which
  merges siblings without touching neighbouring protospacers. Clustering is
  complete-linkage, so a run of nearby sites cannot chain into one. The
  alignment with fewest total edits is reported, fewest mismatches breaking
  ties, and the discarded readings are kept with their positions. Each extra bulge size costs
  one more pass over the genome.
* **Weighted difference budget** — instead of a flat mismatch limit, one budget
  is spent across both kinds of difference: a mismatch costs 1, a bulge costs a
  penalty per nt (1 by default, so a 1 nt bulge costs the same as one mismatch
  and a 2 nt bulge the same as two). Each pass searches one bulge size, so the
  budget turns straight into that pass's mismatch limit — with the default budget of 4 and
  a penalty of 1, an unbulged window may spend 4 mismatches, a 1 nt bulge 3, and
  a 2 nt bulge 2. The budget goes up to 5, which is a much wider net than it
  sounds: on a 20 nt guide one guide's output went from 3,248 rows at budget 4
  to 40,820 at budget 5.
  A bulge size that alone exceeds the budget is not searched at all, which also
  saves a genome pass. This is what keeps bulge output readable: the same guide
  on hg38 gave 14,927 sites under a flat 3-mismatch limit, almost all of them
  18-mers matching with 3 mismatches. The same score ranks the results and
  chooses between alternative alignments, so the tool never shows one order
  while having searched by another.
* **Gene annotation** — optionally give each genome a RefSeq GTF. Hits then carry
  the gene they fall in and whether the overlap is exonic, intronic or intergenic
  (with the nearest gene and distance for intergenic sites). The GTF is parsed once
  and cached, so the first search after starting the app is a minute slower.
* **CFD and MIT scores** — every ungapped site gets the two published off-target
  scores, so "three mismatches" turns into "how likely is this to be cut":
  * **CFD** (Cutting Frequency Determination, Doench et al. 2016), 0-1. One
    empirical penalty per mismatch - which base pairs with which, at which
    position - times a penalty for the PAM dinucleotide. Above 0.2 is the usual
    line for a site worth checking in the lab.
  * **MIT / Hsu** (Hsu et al. 2013, the crispr.mit.edu score), 0-100. Position
    weights for each mismatch, then penalties for mismatches that cluster and
    for the total count.

  Both are also folded into a per-guide **specificity** score, 100 / (100 + the
  summed off-target scores), which is the number to compare guides on. The
  implementation is checked against the reference values in CRISPOR.

  Three cases carry no score, and say so rather than showing a number that would
  mean nothing: a **bulged** site, because neither score defines a term for an
  inserted or deleted base; a **5' PAM** nuclease such as Cas12a; and a
  protospacer under 15 nt. A 19 nt or longer guide is scored on the 20 nt next to
  the PAM, and under 20 nt gives MIT only, since the CFD matrix is 20 nt exactly.
* **Shortlist** — the results open with the most plausible off-targets first,
  ranked by CFD score where it applies and otherwise by weighted difference, then
  canonical NGG PAM, then gene context, so you are not reading hundreds of rows to
  find the few that matter. Bulged sites carry no score, so they are ranked by
  weighted difference and listed after the scored ones.
* **Alignment** — the shortlisted sites again, drawn the way an off-target
  table is usually read: the guide across the top with its position numbers and
  the PAM labelled, then one row per site with a dot wherever the base matches
  and the base the genome carries, coloured, wherever it differs. The seed is
  shaded blue and the PAM amber. A bulge never shifts a row out of its columns:
  an RNA bulge (a guide base the genome lacks) leaves an empty column, and a DNA
  bulge's extra genomic base is drawn small on the boundary between the two
  columns it falls between, so it takes no column of its own. Only the shortlist
  is drawn; the full table stays as text.
* **Export** — every result card carries PNG and PDF buttons, so any chart, the
  summary, the shortlist or the table can be saved as it appears. Both are made
  in the browser with no library and no network, so they work offline. A very
  long table cannot be rasterised; filter it down or use the CSV.
* **Exports come out on white** — the app is dark on screen, but a dark export
  is a black rectangle in a printout, a manuscript figure or a slide, so the
  copy that is rasterised carries a light theme: white page, near-black text,
  pale gridlines, and darker series and base colours chosen to read on white
  (the inks clear 4.5:1 and the bars 3:1). The coloured chips in the alignment
  keep the colours the app shows, since they carry dark ink of their own. The
  app on screen does not change.
* **Export full report (PDF)** — a button above the results opens a short list
  of options: which sections to include (run log, summary, shortlist, each
  chart, the site table) and how many sites the table should carry — top 20,
  50, 100, or every row. Nothing is written until you press Export PDF. The
  result is one multi-page PDF, a page per section. The table's top slice is
  the on-target sites first and then the best-ranked off-targets, by the same
  weighted difference the shortlist uses. With several guides the split carries
  through: each guide's shortlist is a page of its own, and the site table
  contributes one page per sheet, headed by the guide it belongs to. Use
  Download CSV when you want every site in a spreadsheet.
* **CSV** — a CSV file has no sheets, so the split is two buttons instead:
  **Download CSV (this sheet)** writes the guide whose tab is open, named after
  it, and **Download CSV (all guides)** writes every site in one file, one
  guide's block after another in input order, kept apart by the `guide_id`
  column. A single-guide run keeps the one **Download CSV** button it had.
* **Choosing the file name and folder** — every export (report, card PNG/PDF,
  CSV) asks where to save. In Chrome and Edge this is the system Save window,
  so you pick both the name and the folder, and the next export starts in the
  folder you used last. The report panel also has a File name box, prefilled
  as `<guide>-report.pdf` for a single guide, using its ID when it has one, and
  as `<n>-guides-report.pdf` for a list, rather than naming the whole run after
  whichever guide happens to be first. Firefox and Safari cannot pick a folder from a web
  page: they ask for a name and save into the browser's download folder,
  unless the browser is set to ask where to save each file.
* **Results** — a summary (on-target, 1–2 mismatch, 3+ mismatch counts), a
  mismatch-count distribution, a plot of where along the protospacer the
  mismatches fall with the seed region highlighted, hits per chromosome, and a
  sortable, filterable table with CSV download.

## Stopping a search

A running search can be stopped from the page with the Stop button. That kills the
Cas-OFFinder process group, so nothing is left running in the background, and the
server stays up for the next search. Ctrl+C on the server does the same before it
exits, so a search is never orphaned.

## Search backends

The app looks for a compiled `cas-offinder` executable in this folder, the parent
folder, `..\build`, `..\build\Release`, the `CASOFFINDER_BIN` environment variable,
and finally your PATH. The badge in the top right says what it found.

If no binary is there it falls back to a pure-Python search that gives the same
results. That fallback is fine for a plasmid or a single small chromosome and far
too slow for hg38 or mm39, so for real work build the binary:

```
cd cas-offinder-2.4.1
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . --config Release
```

This needs CMake, a C++ compiler, and an OpenCL SDK/runtime — see the main
Cas-OFFinder README.

## Genome data

Cas-OFFinder reads plain FASTA or `.2bit`. For human and mouse:

* hg38: <https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit>
* mm39: <https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.2bit>

The `.2bit` files are about 800 MB each and are the simplest option — point the
genome path straight at the downloaded file.

## Files

| file | what it is |
|---|---|
| `server.py` | the local HTTP server and job runner (standard library only) |
| `engine.py` | input-file generation, output parsing, the two search backends |
| `index.html` | the whole UI, inline — no CDN, works offline |
| `scores.py` | CFD and MIT scoring, with the published score tables |
| `genomes.json` | your saved genome and GTF paths (created on first run) |
