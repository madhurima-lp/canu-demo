/* The interactive lab: input, controls, and one drawing per stage. */
(function () {
  'use strict';
  const $ = id => document.getElementById(id);
  const CH = window.Charts;
  const col = n => CH.css(n);
  const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  const num = v => Number(v).toLocaleString('en-US');
  const pct = (v, d) => v == null ? 'n/a' : (v * 100).toFixed(d == null ? 1 : d) + '%';
  const MAX_REGION = 200000;

  // ------------------------------------------------------------ step texts
  const STEPS = [
    { id: 's-seq', title: 'Sequencing: from DNA to reads', canu: 'before Canu: the sequencer and base caller',
      what: 'The machine reads many single DNA molecules, each from a random place and either strand, and makes mistakes as it goes. The reads are what Canu receives, usually as a FASTA or FASTQ file. Coverage is the total letters read divided by the genome size.',
      demo: 'We cut reads from your sequence at random places and add errors that imitate the chosen machine. Read lengths follow a log-normal curve, as PacBio lengths do. Because we know where every read came from, later steps can check themselves against the truth.' },
    { id: 's-kmer', title: 'Counting k-mers and setting tf-idf weights', canu: 'every stage starts with k-mer counting (meryl)',
      what: 'A k-mer is a run of k letters. Canu counts how often each k-mer occurs across all reads. Very common k-mers usually come from repeats. Instead of discarding them (the old "fixed threshold" approach), Canu gives them a lower weight using tf-idf, as search engines do with common words. Only the most abundant k-mers are recorded; all others get the maximum weight.',
      demo: 'Same formula as the paper\'s Equation 2: idf = T(log(fmax / f) - a), rescaled to run from 1 up to idf max. Defaults: a = 0.9, idf max = 3. Our k is smaller (12 instead of 16) because our reads are shorter.' },
    { id: 's-minhash', title: 'MinHash sketches: finding candidate overlaps fast', canu: 'correction stage: MHAP, first-stage filter',
      what: 'Comparing every pair of reads letter by letter is far too slow. MHAP shrinks each read to a fixed-size sketch: for each of s hash functions, keep only the k-mer with the smallest hash. Two reads share a sketch slot with probability equal to their Jaccard similarity, so reads sharing enough slots become candidates. With tf-idf, an informative k-mer gets several lottery tickets per slot and a repeat k-mer gets one.',
      demo: 'Drawing the smallest of w tickets is done in one step with a transform that gives exactly the same odds (Chum et al. 2008), so the demo runs fast. The comparison run uses the old method: k-mers seen more often than a fixed threshold are thrown away.' },
    { id: 's-mash', title: 'Second-stage filter: estimating each overlap with Mash', canu: 'correction stage: MHAP bottom sketch and Mash distance',
      what: 'For each candidate pair, MHAP keeps the s smallest hashes of each read with their positions (a "bottom sketch", as in the Mash tool). Shared entries reveal which strand the other read is on and how far it is shifted. The share of k-mers in common inside the overlap is turned into an estimated error rate with the Mash distance, without doing any alignment.',
      demo: 'Mash distance: D = -1/k × ln(2J / (1 + J)), where J is the Jaccard similarity inside the overlap. Note that D measures the difference between two noisy reads, so it is roughly the sum of both reads\' error rates.' },
    { id: 's-correct', title: 'Read correction', canu: 'correction stage: global and local filters, falcon_sense',
      what: 'Each read may give evidence to at most C other reads, its C best overlaps by length times identity (the global filter). Each read then accepts at most 2C pieces of evidence (the local filter). The evidence reads are aligned to it and every position takes a majority vote. Where too few reads support a stretch, the read is cut rather than guessed.',
      demo: 'C is the expected coverage. Alignment is a banded edit-distance alignment guided by exact shared k-mers, standing in for Myers\' O(ND) algorithm. The majority vote stands in for falcon_sense\'s heaviest path through a graph. Letters with fewer than 4 supporting reads are dropped, as in the paper.' },
    { id: 's-trim', title: 'Read trimming: cleaning edges, chimeras and hairpins', canu: 'trimming stage: overlap-based trimming',
      what: 'Canu overlaps the corrected reads again, now with full alignments, and keeps the largest part of each read that enough good overlaps cover. A chimera (two unrelated pieces glued together) shows as a point that no other read crosses. A missed hairpin adapter makes a read contain its own mirror image. Both are cut.',
      demo: 'Overlaps are found with shared 14-mers and measured with alignment, standing in for overlapInCore. Hairpins are found by looking for the mirror-image pattern directly, which is simpler than Canu\'s method.' },
    { id: 's-oea', title: 'Overlaps for assembly and error adjustment', canu: 'assembly stage: overlapping, then overlap error adjustment',
      what: 'The trimmed reads are overlapped once more. Canu then votes on every letter of every read: a letter that the overlapping reads outvote, and that no other read supports, is probably a leftover sequencing error. The reads are not changed. Instead, each overlap\'s error rate is recomputed as if those errors were fixed. This widens the gap between true overlaps and overlaps between different repeat copies.',
      demo: 'A letter counts as a probable error if at least 3 overlapping reads disagree with it, more than half disagree, and fewer than 2 agree. Requiring no support from other reads protects real differences between repeat copies.' },
    { id: 's-bogart', title: 'Bogart, part 1: the error cutoff and the best overlap graph', canu: 'assembly stage: Bogart best overlap graph',
      what: 'Contained reads (lying wholly inside another read) are set aside. Each read end keeps only its best overlap, the longest one. From the error rates of those best overlaps, Bogart learns a cutoff: median + 6 × MAD (median absolute deviation). Overlaps worse than the cutoff are ignored, so repeat copies or parental copies that differ by more than the cutoff stay apart. Reads with a gap in their overlap coverage (possible chimeras) are also set aside.',
      demo: 'The paper\'s Figure 2A shows the same chart for fruit fly data, where the cutoff came out at 1.6%. Our cruder correction leaves more errors, so our cutoff is usually higher, about 3 to 6%.' },
    { id: 's-contigs', title: 'Bogart, part 2: contigs, placement, bubbles and repeats', canu: 'assembly stage: Bogart contig construction and repeat splitting',
      what: 'Following best overlaps from read to read builds the first contigs. Contained reads are then placed where their overlaps fit the contig\'s local error profile. Small redundant contigs, usually the other parental copy, are "bubbles" and are folded back in. Finally every contig is checked for repeats: where other reads suggest a different path, the contig is kept only if one read spans the whole region or the alternative is clearly worse. Otherwise it is split.',
      demo: 'Shaded regions are where other reads offered an alternative path. Labels give Bogart\'s verdict: spanned, alternative clearly worse, at contig end, or split. Reads that fit nowhere become "unassembled" output, as in Canu.' },
    { id: 's-consensus', title: 'Consensus, outputs and evaluation', canu: 'assembly stage: consensus (pbdagcon-like), outputs',
      what: 'For each contig, Canu splices a rough template from the reads, aligns every read back to it, and takes a consensus. The outputs are contigs in FASTA, the assembly graph in GFA, and unassembled reads. Assemblies are judged by continuity (NG50), structural correctness and letter-level accuracy.',
      demo: 'Because we know the true sequence, we can place each contig on it and measure its identity, as the paper does with MUMmer. Our error cutoff is higher than real Canu\'s, so reads from repeat copies that differ by only a few percent can be mixed into one consensus, which lowers identity a little. NG50: sort contigs longest first and add up their lengths; NG50 is the length of the contig at which the total passes half the genome size.' }
  ];

  // ------------------------------------------------------------- state
  let input = null;           // {kind:'genome', records, label} or {kind:'reads', reads, genomeSize, label}
  let source = null;          // {type:'mem', records} | {type:'index', index}
  let engine = null, useWorker = true;
  let results = [], nextStep = 0, busy = false, runAll = false, ready = false, t0 = 0;

  // -------------------------------------------------------------- build step cards
  function buildCards() {
    const box = $('steps'); box.innerHTML = '';
    const dots = $('dots'); dots.innerHTML = '';
    STEPS.forEach((s, i) => {
      const sec = document.createElement('section');
      sec.className = 'card stepcard pending'; sec.id = 'step' + i;
      sec.innerHTML = '<div class="stephead"><h2>Step ' + (i + 1) + '. ' + esc(s.title) + '</h2><span class="canu">' + esc(s.canu) + '</span></div>' +
        '<div class="explain"><div><b>What Canu does.</b> ' + esc(s.what) + ' <a href="index.html#' + s.id + '">Read more in the guide</a></div><div class="demo"><b>In this demo.</b> ' + esc(s.demo) + '</div></div>' +
        '<div class="out"><div class="placeholder">Not run yet.</div></div>';
      box.appendChild(sec);
      const a = document.createElement('a'); a.href = '#step' + i; a.textContent = i + 1; a.title = s.title; dots.appendChild(a);
    });
  }

  // ------------------------------------------------------------------ input
  document.querySelectorAll('.tabs button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('.tabs button').forEach(x => x.classList.toggle('on', x === b));
    document.querySelectorAll('.tabpane').forEach(p => p.classList.toggle('on', p.id === 'tab-' + b.dataset.tab));
  }));

  function maskRuns(seq) {
    const runs = []; let s = -1;
    for (let i = 0; i <= seq.length; i++) {
      const low = i < seq.length && seq.charCodeAt(i) >= 97;
      if (low && s < 0) s = i;
      else if (!low && s >= 0) { if (i - s >= 30) runs.push([s, i]); s = -1; }
    }
    return runs;
  }
  function nRuns(seq) {
    const runs = []; let s = -1;
    for (let i = 0; i <= seq.length; i++) {
      const n = i < seq.length && (seq[i] === 'N' || seq[i] === 'n');
      if (n && s < 0) s = i; else if (!n && s >= 0) { runs.push([s, i]); s = -1; }
    }
    return runs;
  }

  function setGenome(records, label) {
    records.forEach(r => { r.masks = r.masks || maskRuns(r.seq); r.gaps = nRuns(r.seq); });
    input = { kind: 'genome', records: records, label: label };
    const total = records.reduce((s, r) => s + r.seq.length, 0);
    const comp = Fasta.composition(records.map(r => r.seq).join(''));
    let html = '<b>Using:</b> ' + esc(label) + '<br>' + records.length + ' sequence' + (records.length > 1 ? 's' : '') + ', ' + num(total) + ' letters, GC ' + pct(comp.gc) +
      ', soft-masked (lower-case) ' + pct(comp.lowerFrac) + ', N ' + pct(comp.nFrac);
    if (records.some(r => (r.copy || 1) > 1)) html += '<br>Copy numbers: ' + records.map(r => esc(r.name) + ' × ' + (r.copy || 1)).join(', ');
    if (comp.nFrac > 0.05) html += '<br><span class="bad">More than 5% of this region is N (a gap in the reference). Pick another region for a cleaner run.</span>';
    if (total < 3000) html += '<br><span class="bad">This is very short; reads will barely overlap. Use at least about 10,000 letters.</span>';
    if (total > 60000) html += '<br><span class="bad">Large input: expect the run to take a few minutes. 20,000 to 40,000 letters is a good size.</span>';
    $('inputSummary').innerHTML = html;
    resetRun();
  }
  function setReads(reads, gsize, label) {
    input = { kind: 'reads', reads: reads, genomeSize: gsize, label: label };
    const bases = reads.reduce((s, r) => s + r.seq.length, 0);
    $('inputSummary').innerHTML = '<b>Using reads:</b> ' + esc(label) + '<br>' + num(reads.length) + ' reads, ' + num(bases) + ' letters, about ' + (bases / gsize).toFixed(1) + '× coverage of a ' + num(gsize) + '-letter genome. With real reads there is no "truth", so steps that check against the true sequence are skipped.';
    resetRun();
  }

  $('useDemo').addEventListener('click', () => {
    const d = CanuDemo.makeDemoGenome(11);
    setGenome(d.records.map(r => Object.assign({}, r)), 'built-in demo genome (chromosome + 3-copy plasmid)');
    $('regionBox').hidden = true; $('readsBox').hidden = true;
  });

  function looksLikeReads(recs) {
    if (recs.length < 30) return false;
    const lens = recs.map(r => r.len != null ? r.len : r.seq.length).sort((a, b) => a - b);
    return lens[lens.length >> 1] < 60000;
  }

  function offerSource(src, readsLike) {
    source = src;
    const recs = src.type === 'mem' ? src.records.map(r => ({ name: r.name, len: r.seq.length })) : src.index.records;
    $('readsBox').hidden = !readsLike;
    $('regionBox').hidden = false;
    const sel = $('recSel'); sel.innerHTML = '';
    recs.slice(0, 5000).forEach((r, i) => { const o = document.createElement('option'); o.value = i; o.textContent = r.name + ' (' + num(r.len) + ' letters)'; sel.appendChild(o); });
    const total = recs.reduce((s, r) => s + r.len, 0);
    $('useAllWrap').hidden = !(src.type === 'mem' && total <= MAX_REGION && recs.length <= 50);
    $('useAll').checked = !$('useAllWrap').hidden && recs.length > 1 && !readsLike;
    const first = recs[0];
    $('regLen').value = Math.min(20000, first.len);
    $('regStart').value = first.len > 20000 ? Math.floor(first.len / 2 / 1000) * 1000 : 0;
    if (readsLike) $('genomeSizeIn').value = Math.max(5000, Math.round(total / 25 / 1000) * 1000);
  }

  $('readPaste').addEventListener('click', () => {
    const recs = Fasta.parseText($('pasteBox').value).filter(r => r.seq && r.seq.length);
    if (!recs.length) { $('pasteMsg').textContent = 'No sequence found. A FASTA record starts with a ">" line.'; return; }
    $('pasteMsg').textContent = recs.length + ' record(s) read.';
    offerSource({ type: 'mem', records: recs }, looksLikeReads(recs));
  });

  $('fileInput').addEventListener('change', async e => {
    const f = e.target.files[0]; if (!f) return;
    const msg = $('fileMsg'), bar = $('fileProg'); bar.hidden = false; bar.firstElementChild.style.width = '0%';
    try {
      if (f.size < 30e6 && !/\.gz$/i.test(f.name)) {
        msg.textContent = 'Reading ' + f.name + '…';
        const recs = Fasta.parseText(await f.text()).filter(r => r.seq && r.seq.length);
        if (!recs.length) throw new Error('No FASTA or FASTQ records found in this file.');
        bar.firstElementChild.style.width = '100%';
        msg.textContent = f.name + ': ' + recs.length + ' record(s), ' + num(recs.reduce((s, r) => s + r.seq.length, 0)) + ' letters.';
        offerSource({ type: 'mem', records: recs }, looksLikeReads(recs));
      } else {
        msg.textContent = 'Scanning ' + f.name + ' (only once; large files take a while)…';
        const idx = await Fasta.indexFile(f, (p, n, tot) => { bar.firstElementChild.style.width = Math.min(100, p * 100).toFixed(0) + '%'; msg.textContent = 'Scanning ' + f.name + ': ' + n + ' record(s), ' + num(tot) + ' letters so far…'; });
        bar.firstElementChild.style.width = '100%';
        if (!idx.records.length) throw new Error('No FASTA records found.');
        msg.textContent = f.name + ': ' + idx.records.length + (idx.moreRecords ? '+' : '') + ' record(s), ' + num(idx.totalSeq) + ' letters.';
        offerSource({ type: 'index', index: idx }, looksLikeReads(idx.records));
      }
    } catch (err) { msg.textContent = 'Could not read this file: ' + err.message; bar.hidden = true; }
  });

  async function getRegion(recIdx, start, len) {
    if (source.type === 'mem') { const s = source.records[recIdx].seq; return s.slice(start, start + len); }
    const bar = $('fileProg');
    return Fasta.extract(source.index, recIdx, start, len, p => { bar.firstElementChild.style.width = (p * 100).toFixed(0) + '%'; });
  }
  function recLen(i) { return source.type === 'mem' ? source.records[i].seq.length : source.index.records[i].len; }
  function recName(i) { return source.type === 'mem' ? source.records[i].name : source.index.records[i].name; }

  $('useRegion').addEventListener('click', async () => {
    if (!source) return;
    if ($('useAll').checked && source.type === 'mem') {
      setGenome(source.records.map(r => ({ name: r.name, seq: r.seq, circular: false, copy: 1 })), 'all ' + source.records.length + ' records');
      return;
    }
    const i = +$('recSel').value, L = recLen(i);
    let start = Math.max(0, Math.min(+$('regStart').value || 0, L - 1));
    let len = Math.max(1000, Math.min(+$('regLen').value || 20000, MAX_REGION, L - start));
    $('inputSummary').textContent = 'Reading the region…';
    const seq = await getRegion(i, start, len);
    setGenome([{ name: recName(i) + ':' + (start + 1) + '-' + (start + seq.length), seq: seq, circular: false, copy: 1 }], recName(i) + ', letters ' + num(start + 1) + ' to ' + num(start + seq.length));
  });

  $('randRegion').addEventListener('click', async () => {
    if (!source) return;
    const i = +$('recSel').value, L = recLen(i);
    const len = Math.max(1000, Math.min(+$('regLen').value || 20000, MAX_REGION, L));
    let best = null;
    $('inputSummary').textContent = 'Looking for a region without gaps…';
    for (let t = 0; t < 12; t++) {
      const start = Math.floor(Math.random() * Math.max(1, L - len));
      const seq = await getRegion(i, start, len);
      const c = Fasta.composition(seq);
      if (!best || c.nFrac < best.n) best = { start: start, seq: seq, n: c.nFrac };
      if (c.nFrac === 0) break;
    }
    $('regStart').value = best.start;
    setGenome([{ name: recName(i) + ':' + (best.start + 1) + '-' + (best.start + best.seq.length), seq: best.seq, circular: false, copy: 1 }], recName(i) + ', letters ' + num(best.start + 1) + ' to ' + num(best.start + best.seq.length) + ' (random)');
  });

  $('useReads').addEventListener('click', async () => {
    if (!source) return;
    const gs = Math.max(1000, +$('genomeSizeIn').value || 50000);
    let recs;
    if (source.type === 'mem') recs = source.records; else recs = await Fasta.collectRecords(source.index.file, 4e6);
    if ($('readsMode').value === 'genome') {
      let total = 0; const keep = [];
      for (const r of recs) { if (total + r.seq.length > MAX_REGION) break; keep.push({ name: r.name, seq: r.seq, circular: false, copy: 1 }); total += r.seq.length; }
      setGenome(keep, keep.length + ' records as a genome');
    } else {
      let total = 0; const keep = [];
      for (const r of recs) { if (total > 4e6) break; keep.push({ name: r.name, seq: r.seq }); total += r.seq.length; }
      setReads(keep, gs, keep.length + ' reads');
    }
  });

  // ------------------------------------------------------------- settings
  const SETTINGS = ['preset', 'coverage', 'meanLen', 'sdLen', 'chim', 'hair', 'seed', 'bothStrands', 'k', 'sketchSize', 'minShared', 'a', 'idfMax', 'topFrac', 'minOverlap', 'minSupport', 'madMult', 'compareFixed'];
  SETTINGS.forEach(id => $(id).addEventListener('change', () => { if (input) resetRun('Settings changed. Press "Run next step" to start again.'); }));
  function params() {
    const v = id => +$(id).value;
    return {
      preset: $('preset').value, coverage: v('coverage'), meanLen: v('meanLen'), sdLen: v('sdLen'),
      chimeraRate: v('chim') / 100, hairpinRate: v('hair') / 100, seed: v('seed'), bothStrands: $('bothStrands').checked,
      k: Math.max(8, Math.min(16, v('k'))), sketchSize: v('sketchSize'), minShared: v('minShared'), a: v('a'), idfMax: v('idfMax'), topFrac: v('topFrac') / 100,
      minOverlap: v('minOverlap'), minSupport: v('minSupport'), madMult: v('madMult'), compareFixed: $('compareFixed').checked,
      genomeSize: input && input.kind === 'reads' ? input.genomeSize : 0
    };
  }

  // -------------------------------------------------------------- engine
  function onMsg(m) {
    if (m.type === 'progress') { setStatus(m.text + '…'); return; }
    if (m.type === 'ready') { ready = true; runStep(); return; }
    if (m.type === 'error') { busy = false; runAll = false; setStatus('Error: ' + m.text, true); console.error(m.stack); updateButtons(); markDots(); return; }
    if (m.type === 'result') {
      results[m.step] = m.data; nextStep = m.step + 1; busy = false;
      try { render(m.step); } catch (e) { console.error(e); setStatus('Drawing error in step ' + (m.step + 1) + ': ' + e.message, true); }
      setStatus('Step ' + (m.step + 1) + ' done in ' + (m.ms / 1000).toFixed(1) + ' s.' + (nextStep < STEPS.length ? '' : ' Assembly finished in ' + ((Date.now() - t0) / 1000).toFixed(0) + ' s.'));
      markDots(); updateButtons();
      if (!runAll) $('step' + m.step).scrollIntoView({ behavior: 'smooth', block: 'start' });
      if (runAll && nextStep < STEPS.length) setTimeout(runStep, 30); else runAll = false;
      updateButtons();
    }
  }
  function makeEngine() {
    if (engine) return engine;
    if (useWorker) {
      try {
        const w = new Worker('js/worker.js');
        w.onmessage = e => onMsg(e.data);
        w.onerror = e => { e.preventDefault(); console.warn('Worker failed, running on the page instead', e); useWorker = false; engine = null; w.terminate(); restartOnPage(); };
        engine = { post: m => w.postMessage(m), kill: () => w.terminate() };
        return engine;
      } catch (e) { useWorker = false; }
    }
    const R = CanuRunner.create(m => setTimeout(() => onMsg(m), 0));
    engine = { post: m => setTimeout(() => { try { if (m.cmd === 'init') R.init(m); else R.step(m.step); } catch (err) { onMsg({ type: 'error', text: err.message, stack: err.stack }); } }, 20), kill: () => {} };
    return engine;
  }
  function restartOnPage() {
    // opened from disk in some browsers: workers are blocked, so run here
    const wasAll = runAll; resetRun('Running on the page (a little less smooth).'); runAll = wasAll; start();
  }
  function start() {
    if (!input) return;
    t0 = Date.now();
    const e = makeEngine(); busy = true; updateButtons();
    setStatus('Starting…');
    if (input.kind === 'genome') e.post({ cmd: 'init', records: input.records.map(r => ({ name: r.name, seq: r.seq, circular: !!r.circular, copy: r.copy || 1 })), params: params() });
    else e.post({ cmd: 'init', reads: input.reads, params: params() });
  }
  function runStep() {
    if (!ready) { start(); return; }
    if (nextStep >= STEPS.length) return;
    busy = true; updateButtons(); markDots();
    setStatus('Running step ' + (nextStep + 1) + ': ' + STEPS[nextStep].title + '…');
    engine.post({ cmd: 'step', step: nextStep });
  }
  function resetRun(msg) {
    if (engine) { engine.kill(); engine = null; }
    results = []; nextStep = 0; busy = false; runAll = false; ready = false;
    buildCards(); updateButtons();
    setStatus(msg || (input ? 'Ready. Press "Run next step" to go one stage at a time, or "Run all steps".' : 'Choose a sequence to begin.'));
  }
  function setStatus(t, err) { const s = $('status'); s.textContent = t; s.classList.toggle('err', !!err); }
  function updateButtons() {
    $('runNext').disabled = !input || busy || nextStep >= STEPS.length;
    $('runAll').disabled = !input || busy || nextStep >= STEPS.length;
    $('reset').disabled = !input || busy && !runAll;
  }
  function markDots() {
    [...$('dots').children].forEach((a, i) => { a.classList.toggle('done', i < nextStep); a.classList.toggle('running', busy && i === nextStep); });
  }
  $('runNext').addEventListener('click', () => { runAll = false; runStep(); });
  $('runAll').addEventListener('click', () => { runAll = true; runStep(); });
  $('reset').addEventListener('click', () => resetRun());

  // --------------------------------------------------------------- render helpers
  function out(i) { const sec = $('step' + i); sec.classList.remove('pending'); const o = sec.querySelector('.out'); o.innerHTML = ''; return o; }
  function chips(parent, items) {
    const d = document.createElement('div'); d.className = 'chips';
    d.innerHTML = items.filter(Boolean).map(([k, v]) => '<div class="chip"><div class="v">' + v + '</div><div class="k">' + k + '</div></div>').join('');
    parent.appendChild(d);
  }
  function viz(parent, title, cap) {
    const d = document.createElement('div'); d.className = 'viz';
    if (title) { const h = document.createElement('h4'); h.textContent = title; d.appendChild(h); }
    if (cap) { const p = document.createElement('div'); p.className = 'cap'; p.innerHTML = cap; d.appendChild(p); }
    parent.appendChild(d); return d;
  }
  function grid2(parent) { const g = document.createElement('div'); g.className = 'grid2'; parent.appendChild(g); return [g, (() => { const a = document.createElement('div'); g.appendChild(a); return a; })(), (() => { const b = document.createElement('div'); g.appendChild(b); return b; })()]; }
  function html(parent, h) { const d = document.createElement('div'); d.innerHTML = h; parent.appendChild(d); return d; }
  function download(name, text) {
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([text], { type: 'text/plain' }));
    a.download = name; document.body.appendChild(a); a.click();
    setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
  }
  function copyBtn(parent, text, label) {
    const b = document.createElement('button'); b.className = 'btn'; b.textContent = label;
    b.onclick = async () => { try { await navigator.clipboard.writeText(text); b.textContent = 'Copied'; } catch (e) { b.textContent = 'Copy not allowed here'; } setTimeout(() => { b.textContent = label; }, 1800); };
    parent.appendChild(b);
  }
  function edgesFor(values, n, max) {
    let mx = max != null ? max : Math.max.apply(null, values.concat([1e-9]));
    const e = []; for (let i = 0; i <= n; i++) e.push(mx * i / n); return e;
  }
  // records laid end to end on one axis
  function genomeAxis(records, l, r) {
    const total = records.reduce((s, x) => s + x.len, 0), gap = total * 0.02;
    const span = total + gap * (records.length - 1);
    const offs = []; let o = 0; records.forEach(x => { offs.push(o); o += x.len + gap; });
    return { x: (rec, p) => l + (offs[rec] + p) / span * (r - l), offs: offs, span: span, total: total };
  }
  function lanes(items, gapPx, maxLanes) {
    const ends = []; const lane = [];
    items.forEach((it, i) => {
      let k = ends.findIndex(e => e + gapPx <= it.x0);
      if (k < 0) { k = ends.length < maxLanes ? ends.length : ends.indexOf(Math.min.apply(null, ends)); }
      ends[k] = it.x1; lane[i] = k;
    });
    return { lane: lane, n: Math.max(1, ends.length) };
  }

  const renderers = [];

  // Step 1: sequencing
  renderers[0] = function (d, o) {
    chips(o, [['reads', num(d.n)], ['letters read', num(d.bases)], ['coverage', d.coverage.toFixed(1) + '×'], ['read N50 (half the letters are in reads at least this long)', num(d.readsN50)],
      d.model ? ['average error rate', pct(d.reads.reduce((s, r) => s + r.err, 0) / d.n)] : null]);
    if (d.records && input && input.kind === 'genome') {
      const v = viz(o, 'Where each read came from', 'Top: the sequence. Shaded blocks are lower-case (soft-masked) repeats, or the demo\'s repeat copies; red marks gaps (N). Middle: coverage. Bottom: every read at its true position. Blue reads are from the forward strand, orange from the reverse strand, violet are chimeras, magenta have a hairpin. Hover for details.');
      CH.legend(v, [{ color: col('--series-1'), label: 'forward strand' }, { color: col('--series-2'), label: 'reverse strand' }, { color: col('--series-7'), label: 'chimera' }, { color: col('--series-5'), label: 'hairpin' }, { color: CH.alpha(col('--series-4'), 0.5), label: 'repeat / soft-masked' }]);
      const recs = d.records, H0 = 40, covH = 50;
      const items = d.reads.map(r => r.truth).filter(Boolean);
      const maxL = 46;
      const W = Math.max(300, v.clientWidth);
      const ga = genomeAxis(recs, 60, W - 14);
      const its = d.reads.map(r => ({ r: r, x0: ga.x(r.truth.rec, r.truth.start), x1: ga.x(r.truth.rec, Math.min(r.truth.end, recs[r.truth.rec].len)) })).sort((a, b) => a.x0 - b.x0);
      const L = lanes(its, 2, maxL);
      const laneH = Math.max(3, Math.min(6, 260 / L.n));
      const c = CH.make(v, H0 + covH + 24 + L.n * laneH + 10);
      const ctx = c.ctx;
      ctx.fillStyle = col('--text-secondary'); ctx.font = '11px ' + col('--sans');
      recs.forEach((rec, ri) => {
        const x0 = ga.x(ri, 0), x1 = ga.x(ri, rec.len);
        ctx.fillStyle = col('--muted-mark'); ctx.fillRect(x0, 18, x1 - x0, 10);
        const src = input.records[ri];
        if (src) {
          (src.masks || []).forEach(([s, e]) => { ctx.fillStyle = CH.alpha(col('--series-4'), 0.75); ctx.fillRect(ga.x(ri, s), 16, Math.max(1, ga.x(ri, e) - ga.x(ri, s)), 14); c.hit(ga.x(ri, s), 14, Math.max(3, ga.x(ri, e) - ga.x(ri, s)), 18, 'Lower-case (repeat) region<br>' + num(s) + ' to ' + num(e)); });
          (src.gaps || []).forEach(([s, e]) => { ctx.fillStyle = col('--status-bad'); ctx.fillRect(ga.x(ri, s), 16, Math.max(1, ga.x(ri, e) - ga.x(ri, s)), 14); });
          (src.notes || []).forEach(nt => { c.hit(ga.x(ri, nt.start), 14, ga.x(ri, nt.end) - ga.x(ri, nt.start), 18, '<b>' + esc(nt.label) + '</b><br>' + num(nt.start) + ' to ' + num(nt.end)); });
        }
        ctx.fillStyle = col('--text-primary'); ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
        ctx.fillText(rec.name.length > 30 ? rec.name.slice(0, 28) + '…' : rec.name + (rec.copy > 1 ? ' (×' + rec.copy + ')' : ''), x0, 7);
        // coverage
        const tr = d.tracks[ri]; if (!tr) return;
        const mx = Math.max.apply(null, d.tracks.map(t => Math.max.apply(null, t.depth.concat([1]))));
        ctx.fillStyle = CH.alpha(col('--series-1'), 0.35); ctx.strokeStyle = col('--series-1'); ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(x0, H0 + covH);
        tr.depth.forEach((dv, k) => { const x = x0 + (k + 0.5) / tr.depth.length * (x1 - x0); ctx.lineTo(x, H0 + covH - dv / mx * (covH - 4)); });
        ctx.lineTo(x1, H0 + covH); ctx.closePath(); ctx.fill();
        const avg = tr.depth.reduce((s, x) => s + x, 0) / tr.depth.length;
        c.hit(x0, H0, x1 - x0, covH, '<b>' + esc(rec.name) + '</b><br>average depth ' + avg.toFixed(1) + '×');
      });
      ctx.fillStyle = col('--text-secondary'); ctx.textAlign = 'right'; ctx.fillText('depth', 54, H0 + covH / 2); ctx.fillText('reads', 54, H0 + covH + 30);
      its.forEach((it, i) => {
        const r = it.r, y = H0 + covH + 24 + L.lane[i] * laneH;
        const k = r.truth.kind;
        ctx.strokeStyle = k === 'chimera' ? col('--series-7') : k === 'hairpin' ? col('--series-5') : r.truth.strand > 0 ? col('--series-1') : col('--series-2');
        ctx.lineWidth = Math.max(1.5, laneH - 1.5); ctx.lineCap = 'round';
        ctx.beginPath(); ctx.moveTo(it.x0 + 1, y + laneH / 2); ctx.lineTo(Math.max(it.x0 + 2, it.x1 - 1), y + laneH / 2); ctx.stroke();
        c.hit(it.x0, y, it.x1 - it.x0, laneH, '<b>read ' + (r.id + 1) + '</b> (' + k + ')<br>' + num(r.len) + ' letters, ' + pct(r.err) + ' errors<br>from ' + esc(recs[r.truth.rec].name) + ' ' + num(r.truth.start) + ' to ' + num(r.truth.end) + ', ' + (r.truth.strand > 0 ? 'forward' : 'reverse') + ' strand');
      });
    }
    const [, a, b] = grid2(o);
    const va = viz(a, 'Read lengths', 'Long-tailed, like real PacBio read lengths. The rare very long reads are the ones that span repeats.');
    const lens = d.reads.map(r => r.len);
    CH.histogram(va, { bins: edgesFor(lens, 24), series: [{ name: 'reads', color: col('--series-1'), values: lens }], xLabel: 'read length (letters)', yLabel: 'reads', height: 200 });
    const vb = viz(b, 'One read compared with the true sequence', d.example ? 'Coloured letters are machine errors: <span class="seqview mm" style="padding:0 3px">changed letter</span>, <span class="seqview ins" style="padding:0 3px">extra letter</span>, and "-" for a missing letter.' : 'Real reads have no known true sequence to compare with.');
    if (d.example) {
      const ex = d.example; let tLine = '', rLine = '', ti = 0, ri = 0;
      for (const op of ex.ops) {
        if (tLine.replace(/<[^>]+>/g, '').length >= 60) break;
        if (op === 'm') { tLine += ex.truth[ti] || ''; rLine += ex.read[ri] || ''; ti++; ri++; }
        else if (op === 's') { tLine += ex.truth[ti] || ''; rLine += '<span class="mm">' + (ex.read[ri] || '') + '</span>'; ti++; ri++; }
        else if (op === 'd' || op === 'h') { tLine += ex.truth[ti] || ''; rLine += '<span class="gap">-</span>'; ti++; }
        else if (op === 'i') { tLine += '<span class="gap">-</span>'; rLine += '<span class="ins">' + (ex.read[ri] || '') + '</span>'; ri++; }
      }
      html(vb, '<div class="seqview"><span class="rl">true DNA</span>' + tLine + '\n<span class="rl">the read</span>' + rLine + '</div><div class="hint">This read has ' + pct(ex.err) + ' errors overall.</div>');
    }
    const dl = html(o, '<div class="downloads"></div>').firstChild;
    const btn = document.createElement('button'); btn.className = 'btn'; btn.textContent = 'Download the reads (FASTA)'; btn.onclick = () => download('reads.fasta', d.readsFasta); dl.appendChild(btn); copyBtn(dl, d.readsFasta, 'Copy the reads');
  };

  // Step 2: k-mers
  renderers[1] = function (d, o) {
    chips(o, [['k (letters per k-mer)', d.k], ['different k-mers', num(d.distinct)], ['most common k-mer seen', num(d.fmax) + ' times'], ['recorded as "common" (top ' + (d.topFrac * 100).toFixed(2) + '%)', num(d.nTop) + ' k-mers, seen ' + d.topCut + '+ times'], ['old-style fixed threshold', 'over ' + d.fixedThreshold + ' times']]);
    const [, a, b] = grid2(o);
    const va = viz(a, 'How often each k-mer occurs (the k-mer spectrum)', 'The tall bar at 1 is mostly k-mers containing a sequencing error. The hump to the right is real sequence seen in several reads. Anything far to the right comes from repeats or extra copies (the demo plasmid). The y axis is logarithmic.');
    const c = CH.make(va, 230);
    const box = { l: 52, t: 14, r: c.W - 14, b: c.H - 38 };
    const sp = d.spectrum, maxF = sp.length ? sp[sp.length - 1][0] : 1;
    const ymax = Math.max.apply(null, sp.map(x => x[1]));
    const xs = CH.linear(0.5, maxF + 0.5, box.l, box.r), ys = CH.log(0.8, ymax * 1.5, box.b, box.t);
    CH.axes(c, box, xs, ys, { xLabel: 'times a k-mer was seen across all reads', yLabel: 'number of k-mers' });
    const bw = Math.max(1, (box.r - box.l) / maxF - 1);
    sp.forEach(([f, n]) => {
      const x = xs(f) - bw / 2, y = ys(n);
      c.ctx.fillStyle = f >= d.topCut ? col('--series-2') : col('--series-1');
      CH.roundTop(c.ctx, x, y, bw, box.b - y, bw > 6 ? 2 : 0); c.ctx.fill();
      c.hit(x, box.t, bw + 1, box.b - box.t, 'seen <b>' + f + '</b> time' + (f > 1 ? 's' : '') + ': ' + num(n) + ' different k-mers');
    });
    CH.drawMarkers(c, box, xs, [{ x: d.topCut - 0.5, label: 'tf-idf down-weights from here', color: col('--series-2') }, { x: d.fixedThreshold + 0.5, label: 'fixed filter discards beyond', color: col('--text-primary'), dash: true }]);
    CH.legend(va, [{ color: col('--series-1'), label: 'keeps full weight' }, { color: col('--series-2'), label: 'recorded as common: lower weight' }]);
    const vb = viz(b, 'The idf weight of a k-mer, by how often it is seen', 'Rare k-mers (not recorded) get the maximum weight. The more often a recorded k-mer is seen, the fewer lottery tickets it gets, but never fewer than one.');
    CH.lines(vb, { series: [{ name: 'idf', color: col('--series-1'), points: d.curve }], xLabel: 'times seen (f)', yLabel: 'idf weight', yMin: 0, yMax: d.idfMax, height: 230, tip: (x, y) => 'seen ' + Math.round(x) + ' times: weight ' + y.toFixed(2) });
    html(o, '<h4>The most common k-mers</h4><table class="tbl"><tr><th>k-mer</th><th>times seen</th><th>idf weight</th></tr>' + d.top.map(t => '<tr><td class="mono">' + t.kmer + '</td><td>' + num(t.f) + '</td><td>' + t.w.toFixed(2) + '</td></tr>').join('') + '</table>');
  };

  // Step 3: MinHash
  renderers[2] = function (d, o) {
    const T = d.tfidf;
    chips(o, [['candidate pairs (tf-idf)', num(T.found)], d.hasTruth ? ['truly overlapping pairs', num(T.trueTotal)] : null,
      d.hasTruth ? ['sensitivity (true pairs found)', pct(T.sensitivity)] : null, d.hasTruth ? ['PPV (candidates that are real)', pct(T.ppv)] : null]);
    if (d.example) {
      const ex = d.example;
      const v = viz(o, 'Worked example: two overlapping reads, slot by slot', 'Each square is one of the ' + ex.slots + ' sketch slots (one hash function each). Blue squares are slots where both reads kept the same minimum k-mer. The fraction of blue squares estimates how similar the reads are.');
      const c = CH.make(v, 20 + Math.ceil(ex.slots / 48) * 14 + 8);
      const per = 48, sz = Math.min(12, (c.W - 20) / per - 2); const set = new Set(ex.match);
      for (let i = 0; i < ex.slots; i++) {
        const x = 10 + (i % per) * (sz + 2), y = 10 + Math.floor(i / per) * (sz + 2);
        c.ctx.fillStyle = set.has(i) ? col('--series-1') : col('--muted-mark');
        c.ctx.fillRect(x, y, sz, sz);
        c.hit(x, y, sz, sz, 'slot ' + (i + 1) + ': ' + (set.has(i) ? 'same minimum k-mer in both reads' : 'different minimum k-mers'));
      }
      chips(v, [['shared slots', ex.match.length + ' of ' + ex.slots], ['estimated similarity (weighted)', pct(ex.estJ)], ['actual Jaccard similarity of their k-mer sets', pct(ex.trueJ)], ['k-mers in read A / read B / both', num(ex.kmersA) + ' / ' + num(ex.kmersB) + ' / ' + num(ex.shared)]]);
      html(v, '<div class="hint">The two percentages are close, though not equal: the sketch is a random sample, and tf-idf weighting tilts it towards informative k-mers. Most k-mers are not shared because each read has about 10% errors, and one wrong letter spoils every k-mer that covers it.</div>');
    }
    const v2 = viz(o, 'Which pairs were found', d.hasTruth ? 'Each square plot has one row and one column per read, sorted by where the read truly comes from, so true overlaps sit along the diagonal. <b>Blue</b>: a candidate that really overlaps. <b>Orange</b>: a false candidate. <b>Grey</b>: a true overlap that was missed. In the demo, the bottom-right block is the 3-copy plasmid.' : 'Each dot is a candidate pair (no truth is known for real reads).');
    CH.legend(v2, [{ color: col('--series-1'), label: 'found, real' }, { color: col('--series-2'), label: 'found, false' }, { color: col('--muted-mark'), label: 'missed' }]);
    const g = document.createElement('div'); g.className = 'grid2'; v2.appendChild(g);
    const order = orderReads();
    const panels = [['With tf-idf weighting (Canu)', d.tfidfPairs, d.tfidf]];
    if (d.fixedPairs) panels.push(['With a fixed threshold (older assemblers)', d.fixedPairs, d.fixed]);
    panels.forEach(([title, pairs, sc]) => {
      const cell = document.createElement('div'); g.appendChild(cell);
      const h = document.createElement('h4'); h.textContent = title; cell.appendChild(h);
      matrix(cell, d.n, order, pairs, d.truePairs);
      if (d.hasTruth) html(cell, '<div class="hint">found ' + pct(sc.sensitivity) + ' of true overlaps; ' + pct(sc.ppv) + ' of candidates were real' + (sc.hcSensitivity != null ? '; on the high-copy plasmid: <b>' + pct(sc.hcSensitivity) + '</b>' : '') + '.</div>');
    });
    if (d.fixed && d.hasTruth) {
      html(o, '<h4>Compared side by side</h4><table class="tbl"><tr><th>method</th><th>sensitivity</th><th>PPV</th>' + (d.tfidf.hcSensitivity != null ? '<th>sensitivity on high-copy plasmid</th>' : '') + '</tr>' +
        [['tf-idf weighting', d.tfidf], ['fixed threshold (over ' + d.fixedThreshold + ')', d.fixed]].map(([n, s]) => '<tr><td>' + n + '</td><td>' + pct(s.sensitivity) + '</td><td>' + pct(s.ppv) + '</td>' + (s.hcSensitivity != null ? '<td>' + pct(s.hcSensitivity) + '</td>' : '') + '</tr>').join('') + '</table>' +
        '<div class="hint">In the paper\'s anthrax test, the plasmid was sequenced six times deeper than the chromosome. MHAP with a fixed threshold found 26% of the plasmid\'s true overlaps; with tf-idf, 89% at 99.5% PPV.</div>');
    }
  };
  function orderReads() {
    const r0 = results[0];
    const idx = r0.reads.map((r, i) => i);
    if (r0.reads[0] && r0.reads[0].truth) idx.sort((a, b) => { const A = r0.reads[a].truth, B = r0.reads[b].truth; return A.rec - B.rec || A.start - B.start; });
    const pos = new Array(idx.length); idx.forEach((r, k) => { pos[r] = k; });
    return pos;
  }
  function matrix(parent, n, pos, pairs, truePairs) {
    const size = Math.min(parent.clientWidth || 360, 380);
    const c = CH.make(parent, size);
    const px = (size - 2) / n, ctx = c.ctx;
    ctx.fillStyle = col('--surface-2'); ctx.fillRect(0, 0, size, size);
    const found = new Set(pairs.map(p => p[0] * 100000 + p[1]));
    ctx.fillStyle = col('--muted-mark');
    (truePairs || []).forEach(([a, b]) => { if (found.has(a * 100000 + b)) return; const x = pos[a] * px, y = pos[b] * px; ctx.fillRect(x, y, Math.max(1, px), Math.max(1, px)); ctx.fillRect(y, x, Math.max(1, px), Math.max(1, px)); });
    pairs.forEach(([a, b, t]) => { ctx.fillStyle = t ? col('--series-1') : col('--series-2'); const x = pos[a] * px, y = pos[b] * px; ctx.fillRect(x, y, Math.max(1, px), Math.max(1, px)); ctx.fillRect(y, x, Math.max(1, px), Math.max(1, px)); });
    c.hit(0, 0, size, size, 'rows and columns: reads in genome order<br>blue = real overlap found, orange = false candidate, grey = missed');
  }

  // Step 4: Mash
  renderers[3] = function (d, o) {
    chips(o, [['candidates checked', num(d.candidates)], ['overlaps kept', num(d.kept)], d.score.sensitivity != null ? ['sensitivity', pct(d.score.sensitivity)] : null, d.score.ppv != null ? ['PPV', pct(d.score.ppv)] : null, ['bottom sketch size', num(d.bottomSize)]]);
    const [, a, b] = grid2(o);
    const errsT = d.ovls.filter(x => x[4]).map(x => x[3]), errsF = d.ovls.filter(x => !x[4]).map(x => x[3]);
    const hasT = results[0].reads[0] && results[0].reads[0].truth;
    const va = viz(a, 'Estimated error of each overlap (Mash distance)', hasT ? 'True overlaps cluster near twice the reads\' error rate, because both reads contribute errors. False candidates sit higher.' : 'Estimated without any alignment.');
    if (hasT) CH.legend(va, [{ color: col('--series-1'), label: 'real overlaps' }, { color: col('--series-2'), label: 'false candidates' }]);
    CH.histogram(va, { bins: edgesFor([], 30, 0.45), series: hasT ? [{ name: 'real', color: col('--series-1'), values: errsT }, { name: 'false', color: col('--series-2'), values: errsF }] : [{ name: 'overlaps', color: col('--series-1'), values: d.ovls.map(x => x[3]) }], xLabel: 'estimated error (Mash distance)', yLabel: 'overlaps', xFmt: v => (v * 100).toFixed(0) + '%', binLabel: (x0, x1) => pct(x0, 0) + ' to ' + pct(x1, 0), stack: true });
    const vb = viz(b, 'Estimated overlap length vs true overlap length', hasT ? 'Each dot is one real overlap. Dots on the diagonal mean the bottom sketch placed the overlap correctly, using only the positions of shared sketch entries.' : 'Needs the true positions, which real reads do not have.');
    if (hasT && d.lenCompare.length) {
      const c = CH.make(vb, 220); const box = { l: 52, t: 14, r: c.W - 14, b: c.H - 38 };
      const mx = Math.max.apply(null, d.lenCompare.map(p => Math.max(p[0], p[1])));
      const xs = CH.linear(0, mx, box.l, box.r), ys = CH.linear(0, mx, box.b, box.t);
      CH.axes(c, box, xs, ys, { xLabel: 'true overlap length', yLabel: 'estimated' });
      c.ctx.strokeStyle = col('--axis'); c.ctx.setLineDash([4, 4]); c.ctx.beginPath(); c.ctx.moveTo(xs(0), ys(0)); c.ctx.lineTo(xs(mx), ys(mx)); c.ctx.stroke(); c.ctx.setLineDash([]);
      c.ctx.fillStyle = CH.alpha(col('--series-1'), 0.45);
      d.lenCompare.forEach(([t, e]) => { c.ctx.beginPath(); c.ctx.arc(xs(t), ys(e), 2.5, 0, 7); c.ctx.fill(); });
      c.hit(box.l, box.t, box.r - box.l, box.b - box.t, 'each dot: one real overlap<br>x = true length, y = estimated length');
    }
  };

  // Step 5: correction
  renderers[4] = function (d, o) {
    const acc = d.acc || [];
    const mb = acc.length ? acc.reduce((s, a) => s + a.before, 0) / acc.length : null, ma = acc.length ? acc.reduce((s, a) => s + a.after, 0) / acc.length : null;
    chips(o, [['C (expected coverage)', d.C], ['reads corrected', num(d.chosen)], ['corrected pieces out', num(d.corrected)], ['reads split for lack of support', num(d.splits)], ['average evidence offered / kept', d.meanOffered.toFixed(1) + ' / ' + d.meanKept.toFixed(1)],
      mb != null ? ['errors before → after (sample)', pct(mb) + ' → ' + pct(ma)] : null]);
    const ex = d.example;
    if (ex) {
      const v = viz(o, 'Inside the vote for one read (60 letters from its middle)', 'Each row below the read is another read aligned to it. Letters that disagree with the majority are highlighted; "-" means that read has no letter here. The majority row is the corrected read; green marks where it fixed the original. Evidence for this read: ' + ex.evidence.offered + ' overlaps offered, ' + ex.evidence.afterGlobal + ' left after the global filter, ' + ex.evidence.kept + ' kept (at most 2C).');
      const maj = ex.majority, orig = ex.original;
      let lines = '';
      if (ex.truth) lines += '<span class="rl">true DNA</span><span class="gap">(for comparison, roughly aligned)</span>\n<span class="rl"></span>' + esc(ex.truth.slice(3, 63)) + '\n';
      lines += '<span class="rl">this read</span>' + [...orig].map((ch, i) => maj[i] && ch !== maj[i] ? '<span class="mm">' + ch + '</span>' : ch).join('') + '\n';
      ex.rows.forEach((r, k) => {
        const m = new Map(r.cells);
        let s = '';
        for (let p = ex.window; p < ex.window + orig.length; p++) {
          const ch = m.get(p);
          if (ch == null) s += ' ';
          else { const c1 = ch[0]; s += c1 === '-' ? '<span class="gap">-</span>' : (c1 !== maj[p - ex.window] ? '<span class="mm">' + c1 + '</span>' : c1); }
        }
        lines += '<span class="rl">read ' + (r.other + 1) + '</span>' + s + '\n';
      });
      lines += '<span class="rl"><b>majority</b></span>' + [...maj].map((ch, i) => ch !== orig[i] ? '<span class="fix">' + ch + '</span>' : ch).join('');
      html(v, '<div class="seqview">' + lines + '</div><div class="hint">A row that disagrees almost everywhere comes from a different place in the genome (a false overlap, often a repeat copy). It is simply outvoted.</div>');
      const v2 = viz(o, 'How many reads support each position of this read', 'Wherever fewer than ' + d.minSupport + ' reads cover a position, the read is cut there rather than guessed. Support is lower at the ends, where fewer reads overlap.');
      const pts = ex.cover.map((cv, i) => [i * ex.len / ex.cover.length, cv]);
      CH.lines(v2, { series: [{ name: 'support', color: col('--series-1'), points: pts }], xLabel: 'position in the read', yLabel: 'reads', yMin: 0, height: 170, tip: (x, y) => 'position ' + Math.round(x) + ': ' + y + ' reads', markers: [] });
    }
    if (acc.length) {
      const v3 = viz(o, 'Error rate of sampled reads, before and after correction', 'Each line is one read, measured against the true sequence.');
      const c = CH.make(v3, 220), box = { l: 60, t: 14, r: Math.min(c.W - 14, 420), b: c.H - 30 };
      const mx = Math.max.apply(null, acc.map(a => Math.max(a.before, a.after)));
      const ys = CH.linear(0, mx * 1.05, box.b, box.t), xs = CH.linear(0, 1, box.l + 30, box.r - 30);
      CH.axes(c, box, xs, ys, { xTickValues: [], yFmt: v => (v * 100).toFixed(0) + '%', yLabel: 'errors' });
      const ctx = c.ctx; ctx.textAlign = 'center'; ctx.fillStyle = col('--text-secondary'); ctx.fillText('before', xs(0), box.b + 14); ctx.fillText('after', xs(1), box.b + 14);
      acc.forEach(a => {
        ctx.strokeStyle = CH.alpha(col('--series-1'), 0.45); ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(xs(0), ys(a.before)); ctx.lineTo(xs(1), ys(a.after)); ctx.stroke();
        ctx.fillStyle = col('--series-1'); ctx.beginPath(); ctx.arc(xs(0), ys(a.before), 3, 0, 7); ctx.arc(xs(1), ys(a.after), 3, 0, 7); ctx.fill();
        c.hit(xs(1) - 5, ys(a.after) - 5, 10, 10, 'before ' + pct(a.before) + ', after ' + pct(a.after));
      });
    }
  };

  // Step 6: trimming
  renderers[5] = function (d, o) {
    const ts = d.truthStats;
    chips(o, [['reads in / out', num(d.input) + ' / ' + num(d.output)], ['overlaps used', num(d.overlaps)], ['chimeric junctions cut', d.chimeras], ['hairpins cut', d.hairpins], ['letters removed', num(d.removed)],
      ts ? ['true chimeras caught', ts.chimHit + ' of ' + ts.chimTrue] : null, ts ? ['true hairpins caught', ts.hairHit + ' of ' + ts.hairTrue] : null]);
    const v = viz(o, 'Overlap depth along a few reads', 'Each row is one corrected read. The blue area shows how many good overlaps cover each position; the black frame marks the part that was kept. A faulty read can be cleaned either because its bad part has too few overlaps (the frame stops early) or by a cut. A red line is a junction no read crosses (a chimera); a violet line is the middle of a hairpin. Rows marked with a true kind come from reads the simulator made faulty on purpose.');
    CH.legend(v, [{ color: CH.alpha(col('--series-1'), 0.45), label: 'overlap depth' }, { color: col('--text-primary'), label: 'kept region', line: true }, { color: col('--series-8'), label: 'chimera cut', line: true }, { color: col('--series-7'), label: 'hairpin cut', line: true }]);
    const rows = d.show, rh = 40;
    const c = CH.make(v, rows.length * rh + 10), ctx = c.ctx;
    const maxLen = Math.max.apply(null, rows.map(r => r.len));
    const L = 150, R = c.W - 10;
    rows.forEach((r, i) => {
      const y = 6 + i * rh, h = rh - 10, xw = (R - L) * r.len / maxLen;
      const mx = Math.max(2, Math.max.apply(null, r.depth));
      ctx.fillStyle = CH.alpha(col('--series-1'), 0.4);
      ctx.beginPath(); ctx.moveTo(L, y + h);
      r.depth.forEach((dv, k) => ctx.lineTo(L + (k + 0.5) / r.depth.length * xw, y + h - dv / mx * h));
      ctx.lineTo(L + xw, y + h); ctx.closePath(); ctx.fill();
      ctx.strokeStyle = col('--axis'); ctx.lineWidth = 1; ctx.strokeRect(L + 0.5, y + 0.5, xw, h);
      if (r.trimS >= 0) { ctx.strokeStyle = col('--text-primary'); ctx.lineWidth = 2; ctx.strokeRect(L + r.trimS / r.len * xw, y, (r.trimE - r.trimS) / r.len * xw, h); }
      if (r.chimera != null) { ctx.strokeStyle = col('--series-8'); ctx.lineWidth = 2.5; const x = L + r.chimera / r.len * xw; ctx.beginPath(); ctx.moveTo(x, y - 2); ctx.lineTo(x, y + h + 2); ctx.stroke(); }
      if (r.hairpin != null) { ctx.strokeStyle = col('--series-7'); ctx.lineWidth = 2.5; const x = L + r.hairpin / r.len * xw; ctx.beginPath(); ctx.moveTo(x, y - 2); ctx.lineTo(x, y + h + 2); ctx.stroke(); }
      ctx.fillStyle = col('--text-primary'); ctx.textAlign = 'left'; ctx.font = '12px ' + col('--sans');
      ctx.fillText('read ' + (r.id + 1), 6, y + h / 2 - 6);
      ctx.fillStyle = col('--text-secondary'); ctx.font = '11px ' + col('--sans');
      ctx.fillText(r.kind ? 'truth: ' + r.kind : num(r.len) + ' letters', 6, y + h / 2 + 8);
      c.hit(L, y, xw, h, '<b>read ' + (r.id + 1) + '</b>, ' + num(r.len) + ' letters' + (r.kind ? ' (truth: ' + r.kind + ')' : '') + '<br>kept ' + (r.trimS >= 0 ? num(r.trimS) + ' to ' + num(r.trimE) : 'nothing') + (r.chimera != null ? '<br>chimera junction near ' + num(r.chimera) : '') + (r.hairpin != null ? '<br>hairpin centre near ' + num(r.hairpin) : ''));
    });
  };

  // Step 7: overlaps + error adjustment
  renderers[6] = function (d, o) {
    const raw = d.list.map(x => x[0]), adj = d.list.map(x => x[1]);
    const mean = a => a.length ? a.reduce((s, x) => s + x, 0) / a.length : 0;
    chips(o, [['reads', num(d.reads)], ['overlaps', num(d.overlaps)], ['letters flagged as probable errors', num(d.flaggedLetters)], ['average overlap error before → after adjustment', pct(mean(raw)) + ' → ' + pct(mean(adj))]]);
    const mx = Math.min(0.2, Math.max.apply(null, raw.concat([0.02])));
    const [, a, b] = grid2(o);
    const va = viz(a, 'Overlap error rates, before and after adjustment', 'Adjustment removes most leftover sequencing errors from the error count, so true overlaps move towards zero.');
    CH.legend(va, [{ color: col('--muted-mark'), label: 'measured' }, { color: col('--series-1'), label: 'adjusted' }]);
    CH.histogram(va, { bins: edgesFor([], 30, mx), series: [{ name: 'measured', color: col('--muted-mark'), values: raw }, { name: 'adjusted', color: col('--series-1'), values: adj }], xLabel: 'overlap error', yLabel: 'overlaps', xFmt: v => (v * 100).toFixed(0) + '%', binLabel: (x0, x1) => pct(x0) + ' to ' + pct(x1) });
    const hasT = d.list.length && d.list[0][3] >= 0;
    const vb = viz(b, 'Adjusted errors: real overlaps vs overlaps between different places', hasT ? 'Overlaps between different repeat copies (orange) keep their real differences, so they stay to the right where the cutoff in the next step can reject them.' : 'Needs the true positions.');
    if (hasT) {
      CH.legend(vb, [{ color: col('--series-1'), label: 'real overlap' }, { color: col('--series-2'), label: 'different places (e.g. repeat copies)' }]);
      CH.histogram(vb, { bins: edgesFor([], 30, mx), series: [{ name: 'real', color: col('--series-1'), values: d.list.filter(x => x[3] === 1).map(x => x[1]) }, { name: 'different places', color: col('--series-2'), values: d.list.filter(x => x[3] === 0).map(x => x[1]) }], xLabel: 'adjusted overlap error', yLabel: 'overlaps', logY: true, xFmt: v => (v * 100).toFixed(0) + '%', binLabel: (x0, x1) => pct(x0) + ' to ' + pct(x1) });
    }
  };

  // Step 8: Bogart part 1
  renderers[7] = function (d, o) {
    chips(o, [['median error of best overlaps', pct(d.median, 2)], ['MAD', pct(d.mad, 2)], ['cutoff = median + ' + d.madMult + ' × MAD', pct(d.cutoff, 2)], ['contained reads set aside', num(d.contained)], ['suspicious reads set aside', num(d.suspicious + d.lopsided)], ['first contigs from the walk', num(d.initialTigs.length)]]);
    const v = viz(o, 'Error rates of every read end\'s best overlap (compare the paper\'s Figure 2A)', 'The dashed line is the cutoff Bogart chose from this data. Overlaps with more error than this are not used to build the graph, so two repeat copies (or two parental copies) that differ by more than this stay apart.');
    const mx = Math.min(0.15, Math.max(d.cutoff * 2.2, Math.max.apply(null, d.bestErrs.concat([0.01]))));
    CH.histogram(v, { bins: edgesFor([], 40, mx), series: [{ name: 'best overlaps', color: col('--series-1'), values: d.bestErrs }], xLabel: 'overlap error', yLabel: 'read ends', xFmt: v2 => (v2 * 100).toFixed(1) + '%', binLabel: (x0, x1) => pct(x0, 2) + ' to ' + pct(x1, 2),
      band: { x0: Math.max(0, d.median - d.mad), x1: d.median + d.mad }, markers: [{ x: d.median, label: 'median ' + pct(d.median, 2) }, { x: d.cutoff, label: 'cutoff ' + pct(d.cutoff, 2), dash: true }] });
    html(v, '<div class="hint">The yellow band is the median plus or minus one MAD.</div>');
    if (!d.records) { html(o, '<div class="placeholder">The graph picture needs the true read positions, which real reads do not have. Step 9 shows the contigs.</div>'); return; }
    const v2 = viz(o, 'The best overlap graph, drawn at the reads\' true positions', 'Each line is a trimmed read, stacked so they do not overlap. Arcs join each read end to its best overlap. Grey reads are contained in another read; orange reads were set aside as suspicious. In the demo, the shaded blocks are the three repeat copies. Watch for arcs that jump between them.');
    CH.legend(v2, [{ color: col('--series-1'), label: 'used in the graph' }, { color: col('--muted-mark'), label: 'contained' }, { color: col('--series-2'), label: 'suspicious' }, { color: CH.alpha(col('--series-7'), 0.6), label: 'best overlap', line: true }]);
    const W = Math.max(300, v2.clientWidth), ga = genomeAxis(d.records, 20, W - 20);
    const its = d.reads.map((r, i) => ({ i: i, r: r, x0: ga.x(r.truth.rec, r.truth.start), x1: ga.x(r.truth.rec, Math.min(r.truth.end, d.records[r.truth.rec].len)) })).sort((a, b) => a.x0 - b.x0);
    const L = lanes(its, 3, 60), lh = Math.max(4, Math.min(8, 320 / L.n));
    const c = CH.make(v2, 34 + L.n * lh + 10), ctx = c.ctx;
    d.records.forEach((rec, ri) => {
      ctx.fillStyle = col('--muted-mark'); ctx.fillRect(ga.x(ri, 0), 10, ga.x(ri, rec.len) - ga.x(ri, 0), 6);
      const src = input.records && input.records[ri];
      if (src) (src.masks || []).forEach(([s, e]) => { ctx.fillStyle = CH.alpha(col('--series-4'), 0.18); ctx.fillRect(ga.x(ri, s), 8, ga.x(ri, e) - ga.x(ri, s), c.H - 8); });
    });
    const yOf = {};
    its.forEach((it, k) => { yOf[it.i] = 30 + L.lane[k] * lh + lh / 2; it.y = yOf[it.i]; });
    const endX = (i, e) => { const r = d.reads[i]; const fwd = r.truth.strand > 0; const left = ga.x(r.truth.rec, r.truth.start), right = ga.x(r.truth.rec, Math.min(r.truth.end, d.records[r.truth.rec].len)); return (e === 1) === fwd ? right : left; };
    ctx.strokeStyle = CH.alpha(col('--series-7'), 0.55); ctx.lineWidth = 1;
    d.bestEdges.forEach(e => {
      if (e.from > e.to) return;
      const x1 = endX(e.from, e.fromEnd), y1 = yOf[e.from], x2 = endX(e.to, e.toEnd), y2 = yOf[e.to];
      if (y1 == null || y2 == null) return;
      ctx.beginPath(); ctx.moveTo(x1, y1); ctx.bezierCurveTo(x1, (y1 + y2) / 2 - 10, x2, (y1 + y2) / 2 - 10, x2, y2); ctx.stroke();
    });
    its.forEach(it => {
      const i = it.i, exc = d.excluded[i], cont = d.containedIn[i] >= 0;
      ctx.strokeStyle = cont ? col('--muted-mark') : exc ? col('--series-2') : col('--series-1');
      ctx.lineWidth = Math.max(2, lh - 2); ctx.lineCap = 'butt';
      ctx.beginPath(); ctx.moveTo(it.x0, it.y); ctx.lineTo(Math.max(it.x0 + 1, it.x1), it.y); ctx.stroke();
      c.hit(it.x0, it.y - lh / 2, it.x1 - it.x0, lh, '<b>read ' + (i + 1) + '</b> (' + num(it.r.len) + ' letters)<br>' + (cont ? 'contained in read ' + (d.containedIn[i] + 1) : exc ? 'set aside as suspicious' : 'in the graph'));
    });
  };

  // Step 9: Bogart part 2
  renderers[8] = function (d, o) {
    const reg = d.repeats.flatMap(r => r.regions);
    const cnt = s => reg.filter(x => x.status === s).length;
    chips(o, [['first contigs', num(d.initialTigs)], ['final contigs', num(d.tigs.length)], ['reads placed later', num(d.placed)], ['bubbles folded in', num(d.popped)], ['unassembled reads', num(d.unplacedN)],
      ['possible repeats: spanned', cnt('spanned')], ['alternative clearly worse', cnt('alternative clearly worse')], ['split', cnt('split')]]);
    const v = viz(o, 'Each contig with its reads', 'Reads are stacked under each contig: blue reads came from the walk along best overlaps, grey are contained reads placed later, aqua are other reads placed later, yellow came from bubbles. Shaded regions are where other reads suggested a different path, with Bogart\'s verdict. The thin line under each contig is its local error profile (the most error a placed read may show there).');
    CH.legend(v, [{ color: col('--series-1'), label: 'walk (best overlaps)' }, { color: col('--muted-mark'), label: 'contained, placed' }, { color: col('--series-3'), label: 'set aside, then placed' }, { color: col('--series-4'), label: 'from a bubble' }, { color: CH.alpha(col('--series-8'), 0.25), label: 'possible repeat' }]);
    const maxLen = Math.max.apply(null, d.tigs.map(t => t.len));
    d.tigs.forEach((t, ti) => {
      const L = 10, R = Math.max(300, v.clientWidth) - 10;
      const sx = p => L + p / maxLen * (R - L);
      const its = t.layout.map(x => ({ x: x, x0: sx(x.start), x1: sx(x.end) })).sort((a, b) => a.x0 - b.x0);
      const ln = lanes(its, 2, 30), lh = Math.max(3, Math.min(6, 150 / ln.n));
      const h = document.createElement('div'); h.className = 'hint'; h.style.marginTop = '10px';
      const regs = t.regions || [];
      h.innerHTML = '<b>' + t.name + '</b>, ' + num(t.len) + ' letters, ' + t.layout.length + ' reads' + (t.repeat ? ' (cut out as a repeat)' : '') + (t.circular ? ' (looks circular)' : '');
      v.appendChild(h);
      const c = CH.make(v, 26 + ln.n * lh + 34), ctx = c.ctx;
      ctx.fillStyle = col('--text-primary'); ctx.fillRect(L, 8, sx(t.len) - L, 6);
      its.forEach((it, k) => {
        const y = 22 + ln.lane[k] * lh + lh / 2;
        const kind = it.x.kind;
        ctx.strokeStyle = kind === 'path' ? col('--series-1') : kind === 'contained' ? col('--muted-mark') : kind === 'bubble' ? col('--series-4') : col('--series-3');
        ctx.lineWidth = Math.max(1.5, lh - 1.5);
        ctx.beginPath(); ctx.moveTo(it.x0, y); ctx.lineTo(Math.max(it.x0 + 1, it.x1), y); ctx.stroke();
        const tr = it.x.truth;
        c.hit(it.x0, y - lh / 2, it.x1 - it.x0, lh, '<b>read ' + (it.x.read + 1) + '</b>: ' + kind + '<br>contig position ' + num(it.x.start) + ' to ' + num(it.x.end) + ', ' + (it.x.fwd ? 'forward' : 'reversed') + (tr ? '<br>truly from ' + num(tr.start) + ' to ' + num(tr.end) : ''));
      });
      const yb = 22 + ln.n * lh + 6;
      // local error profile
      if (t.profile && t.profile.length) {
        const pm = Math.max(d.cutoff, Math.max.apply(null, t.profile));
        ctx.strokeStyle = col('--series-7'); ctx.lineWidth = 1.5; ctx.beginPath();
        t.profile.forEach((p, k) => { const x = sx(Math.min(t.len, (k + 0.5) * t.len / t.profile.length)); const y = yb + 22 - p / pm * 18; if (k) ctx.lineTo(x, y); else ctx.moveTo(x, y); });
        ctx.stroke();
        c.hit(L, yb, sx(t.len) - L, 24, 'local error profile: ' + t.profile.map(p => pct(p, 1)).join(', '));
      }
      regs.forEach(r => {
        ctx.fillStyle = CH.alpha(col('--series-8'), 0.16);
        ctx.fillRect(sx(r.s), 4, Math.max(2, sx(r.e) - sx(r.s)), c.H - 8);
        ctx.fillStyle = col('--text-primary'); ctx.font = '11px ' + col('--sans'); ctx.textAlign = 'left';
        ctx.fillText(r.status, sx(r.s) + 3, yb + 4);
        c.hit(sx(r.s), 4, Math.max(4, sx(r.e) - sx(r.s)), 14, '<b>possible repeat</b> ' + num(Math.round(r.s)) + ' to ' + num(Math.round(r.e)) + '<br>' + r.n + ' alternative overlap(s), best ' + pct(r.minErr) + ' error<br>verdict: <b>' + r.status + '</b>' + (r.spanner != null ? ' (read ' + (r.spanner + 1) + ' spans it)' : ''));
      });
    });
    if (d.unplaced.length) {
      const why = {}; d.unplaced.forEach(u => { why[u.why] = (why[u.why] || 0) + 1; });
      html(o, '<h4>Why reads ended up unassembled</h4><table class="tbl"><tr><th>reason</th><th>reads</th></tr>' + Object.entries(why).map(([k, n]) => '<tr><td>' + esc(k) + '</td><td>' + n + '</td></tr>').join('') + '</table>');
    }
  };

  // Step 10: consensus, outputs, evaluation
  renderers[9] = function (d, o) {
    const ns = d.nstats, ev = d.eval;
    const mapped = ev ? ev.filter(e => e.mapped && e.identity != null) : [];
    const ident = mapped.length ? mapped.reduce((s, e) => s + e.identity * e.len, 0) / mapped.reduce((s, e) => s + e.len, 0) : null;
    chips(o, [['contigs', num(d.contigs.length)], ['total length', num(ns.total)], ['genome size used for NG50', num(d.genomeSize)], ['NG50', num(ns.ng50)], ['largest contig', num(ns.max)],
      ident != null ? ['identity to the true sequence', pct(ident, 2)] : null, ev ? ['contigs with a structural error', ev.filter(e => e.breakpoints).length] : null, ['unassembled reads', num(d.unassembled)]]);
    const [, a, b] = grid2(o);
    const va = viz(a, 'Working out NG50', 'Contigs sorted longest first. Add their lengths until the running total passes half the genome size (' + num(Math.round(d.genomeSize / 2)) + '). The contig where that happens, highlighted, gives the NG50.');
    const steps = ns.steps.slice(0, 40);
    const c = CH.make(va, 220), box = { l: 52, t: 14, r: c.W - 14, b: c.H - 38 };
    const xs = CH.linear(0, steps.length, box.l, box.r), ys = CH.linear(0, (steps[0] ? steps[0].len : 1) * 1.08, box.b, box.t);
    CH.axes(c, box, xs, ys, { xTickValues: [], yLabel: 'contig length' });
    const bw = Math.max(2, (box.r - box.l) / Math.max(1, steps.length) - 3);
    let passed = false;
    steps.forEach((s, i) => {
      const isNG = !passed && s.cum >= d.genomeSize / 2; if (isNG) passed = true;
      c.ctx.fillStyle = isNG ? col('--series-2') : col('--series-1');
      const x = xs(i) + 1.5, y = ys(s.len);
      CH.roundTop(c.ctx, x, y, bw, box.b - y, 4); c.ctx.fill();
      c.hit(x, box.t, bw, box.b - box.t, '<b>contig ' + (i + 1) + '</b>: ' + num(s.len) + ' letters<br>running total ' + num(s.cum) + ' (' + pct(s.cum / d.genomeSize, 0) + ' of genome)' + (isNG ? '<br><b>passes half the genome: NG50 = ' + num(s.len) + '</b>' : ''));
    });
    html(va, '<table class="tbl"><tr><th>contig</th><th>length</th><th>running total</th><th>share of genome</th></tr>' + steps.slice(0, 8).map((s, i) => '<tr><td>' + (i + 1) + '</td><td>' + num(s.len) + '</td><td>' + num(s.cum) + '</td><td>' + pct(s.cum / d.genomeSize, 0) + '</td></tr>').join('') + '</table>');
    const vb = viz(b, 'Contigs placed on the true sequence', ev ? 'Each bar under the reference shows where a contig lands and how many of its letters match. In a perfect assembly, every reference sequence is covered by one bar.' : 'Real reads have no reference to compare with.');
    if (ev && d.records) {
      const W = Math.max(300, vb.clientWidth), ga = genomeAxis(d.records, 10, W - 10);
      const items = mapped.map(e => ({ e: e, x0: ga.x(e.rec, e.refStart), x1: ga.x(e.rec, Math.min(e.refEnd, d.records[e.rec].len)) })).sort((p, q) => p.x0 - q.x0);
      const ln = lanes(items, 4, 12);
      const cc = CH.make(vb, 40 + ln.n * 22 + 10), ctx = cc.ctx;
      d.records.forEach((rec, ri) => {
        ctx.fillStyle = col('--text-primary'); ctx.fillRect(ga.x(ri, 0), 18, ga.x(ri, rec.len) - ga.x(ri, 0), 8);
        ctx.font = '11px ' + col('--sans'); ctx.textAlign = 'left'; ctx.fillText(rec.name.length > 26 ? rec.name.slice(0, 24) + '…' : rec.name, ga.x(ri, 0), 8);
      });
      items.forEach((it, k) => {
        const y = 38 + ln.lane[k] * 22;
        ctx.fillStyle = it.e.breakpoints ? col('--series-2') : col('--series-1');
        ctx.fillRect(it.x0, y, Math.max(2, it.x1 - it.x0), 12);
        ctx.fillStyle = col('--text-secondary'); ctx.font = '10px ' + col('--sans'); ctx.fillText(it.e.name + ' ' + pct(it.e.identity, 1), it.x0 + 2, y + 18);
        cc.hit(it.x0, y, it.x1 - it.x0, 14, '<b>' + it.e.name + '</b>, ' + num(it.e.len) + ' letters<br>lands at ' + num(it.e.refStart) + ' to ' + num(it.e.refEnd) + (it.e.fwd ? '' : ' (reversed)') + '<br>identity ' + pct(it.e.identity, 2) + (it.e.breakpoints ? '<br>parts land elsewhere too: a structural error' : ''));
      });
      CH.legend(vb, [{ color: col('--series-1'), label: 'contig in one piece' }, { color: col('--series-2'), label: 'parts land elsewhere (misassembly)' }]);
    }
    // GFA graph
    const vg = viz(o, 'The assembly graph (what Canu writes as GFA)', 'Each box is a contig, sized by length. A line joins two contigs when reads at their ends overlap: a place where the assembler stopped but the data still suggest a connection. Tools such as Bandage draw this for real assemblies.');
    const cg = CH.make(vg, 120), gx = cg.ctx;
    const tot = d.contigs.reduce((s, x) => s + x.len, 0), gap = 18, Wg = cg.W - 20 - gap * Math.max(0, d.contigs.length - 1);
    const pos = {}; let xx = 10;
    d.contigs.forEach(ct => { const w = Math.max(18, ct.len / tot * Wg); pos[ct.name] = [xx, xx + w]; gx.fillStyle = ct.repeat ? col('--series-8') : col('--series-1'); CH.roundTop(gx, xx, 60, w, 20, 4); gx.fill(); gx.fillStyle = col('--text-primary'); gx.font = '11px ' + col('--sans'); gx.textAlign = 'left'; if (w > 50) gx.fillText(ct.name, xx + 2, 92); cg.hit(xx, 60, w, 20, '<b>' + ct.name + '</b>: ' + num(ct.len) + ' letters, ' + ct.reads + ' reads' + (ct.repeat ? '<br>cut out as a repeat' : '')); xx += w + gap; });
    gx.strokeStyle = col('--series-7'); gx.lineWidth = 2;
    d.links.forEach(l => { const A = pos[l.a], B = pos[l.b]; if (!A || !B) return; const x1 = (A[0] + A[1]) / 2, x2 = (B[0] + B[1]) / 2; gx.beginPath(); gx.moveTo(x1, 60); gx.bezierCurveTo(x1, 10, x2, 10, x2, 60); gx.stroke(); });
    if (!d.links.length) html(vg, '<div class="hint">No links between contigs this time.</div>');
    // table
    html(o, '<h4>Contigs</h4><div class="tablewrap"><table class="tbl"><tr><th>contig</th><th>length</th><th>reads</th><th>letters changed by consensus</th>' + (ev ? '<th>lands at</th><th>identity</th><th>structural error</th>' : '') + '</tr>' +
      d.contigs.map((ct, i) => { const e = ev && ev[i]; return '<tr><td>' + ct.name + (ct.repeat ? ' (repeat)' : '') + '</td><td>' + num(ct.len) + '</td><td>' + ct.reads + '</td><td>' + num(ct.changed) + '</td>' + (ev ? '<td>' + (e && e.mapped ? esc(d.records[e.rec].name.slice(0, 20)) + ' ' + num(e.refStart) : 'not found') + '</td><td>' + (e && e.identity != null ? pct(e.identity, 2) : 'n/a') + '</td><td>' + (e && e.breakpoints ? 'yes' : 'no') + '</td>' : '') + '</tr>'; }).join('') + '</table></div>');
    const dl = html(o, '<div class="downloads"></div>').firstChild;
    [['contigs.fasta', d.fasta, 'Download contigs (FASTA)'], ['assembly.gfa', d.gfa, 'Download the graph (GFA)']].forEach(([n, t, l]) => { const bt = document.createElement('button'); bt.className = 'btn'; bt.textContent = l; bt.onclick = () => download(n, t); dl.appendChild(bt); });
    copyBtn(dl, d.fasta, 'Copy contigs'); copyBtn(dl, d.gfa, 'Copy GFA');
  };

  function render(i) {
    const o = out(i);
    renderers[i](results[i], o);
  }
  let rt = null;
  window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(() => { for (let i = 0; i < results.length; i++) if (results[i]) render(i); }, 250); });

  buildCards(); updateButtons();
  // deep link: lab.html#demo starts with the demo genome selected
  if (location.hash === '#demo') $('useDemo').click();
})();
