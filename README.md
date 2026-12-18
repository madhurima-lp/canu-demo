# Canu, step by step

Live site: https://madhurima-lp.github.io/canu-demo/

A teaching website about the Canu long-read genome assembler
(Koren et al. 2017, *Genome Research* 27:722-736, doi:10.1101/gr.215087.116).

* `index.html`: the guide. Every step from collecting DNA to finished contigs, in plain language.
* `lab.html`: the interactive lab. Paste or upload a FASTA file (for example part of a fruit fly
  or human chromosome, `.fa` or `.fa.gz`), simulate long-read sequencing, and watch a small
  re-implementation of every Canu stage run in the browser, with a drawing for each step.

Everything runs in the visitor's browser. Nothing is uploaded, and no server code is needed.

**Important:** the lab ("canu-lite", in `js/pipeline.js`) is a simplified teaching version of
Canu's ideas, sized for 10-200 thousand letters. It is not the Canu program; use
https://github.com/marbl/canu for real data.

## Put it on GitHub Pages

1. Create a new repository on GitHub, for example `canu-step-by-step` (public).
2. Upload the contents of this folder to the repository's main branch. Upload what is
   *inside* the folder (`index.html`, `lab.html`, `css/`, `js/`, `.nojekyll`,
   `README.md`), not the folder itself. In the browser: **Add file > Upload files**, drag
   everything in, then **Commit changes**. Or with git:
   ```
   git init
   git add .
   git commit -m "Canu step-by-step site"
   git branch -M main
   git remote add origin https://github.com/YOUR-USERNAME/canu-step-by-step.git
   git push -u origin main
   ```
3. In the repository, go to **Settings > Pages**. Under "Build and deployment", choose
   **Source: Deploy from a branch**, **Branch: main**, folder **/ (root)**, then **Save**.
4. After a minute or two the site is live at
   `https://YOUR-USERNAME.github.io/canu-step-by-step/`.

## Try it on your own computer

Double-clicking `index.html` works. The lab works too, but some browsers block background
workers for files opened from disk, so the lab then runs on the page itself and feels a
little less smooth. For the full experience, serve the folder locally:

```
python3 -m http.server 8000
```

Then open http://localhost:8000.

## Where to get FASTA files

* Fruit fly (dm6): https://hgdownload.soe.ucsc.edu/goldenPath/dm6/chromosomes/ (for example `chr2L.fa.gz`)
* Human (hg38): https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/ (`chr21.fa.gz` is the smallest)

The lab reads `.fa.gz` files directly. It scans a large file once, then reads only the region
you choose (10,000 to 200,000 letters).

## Files

| File | What it does |
|---|---|
| `js/pipeline.js` | The assembly engine: read simulation, k-mer counting, tf-idf MinHash, Mash overlaps, correction, trimming, error adjustment, Bogart, consensus, evaluation |
| `js/runner.js` | Runs the engine one stage at a time and packages results for drawing |
| `js/worker.js` | Runs the engine in the background |
| `js/fasta.js` | Reads pasted text, large FASTA files and `.gz` files |
| `js/demo.js` | The built-in demo genome |
| `js/charts.js`, `js/lab.js` | Drawings and page logic for the lab |
| `css/style.css` | Styles (light and dark) |
