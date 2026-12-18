/*
 * canu-lite: a small, teaching-sized re-implementation of the main ideas in
 * Canu (Koren et al. 2017, Genome Research 27:722-736).
 *
 * It is NOT Canu. It follows the same stages and ideas on a few thousand to
 * a few hundred thousand letters, so every step can be drawn in a browser.
 * Each function says which part of the paper it imitates and what it simplifies.
 *
 * Works both inside a Web Worker (importScripts) and on the main page.
 */
(function (root) {
  'use strict';

  // ------------------------------------------------------------------ basics
  function makeRng(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function gauss(r) {
    let u = 0, v = 0;
    while (u === 0) u = r();
    while (v === 0) v = r();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }
  const BASES = 'ACGT';
  const COMP = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
  function revcomp(s) {
    const o = new Array(s.length);
    for (let i = 0, n = s.length; i < n; i++) o[n - 1 - i] = COMP[s[i]] || 'N';
    return o.join('');
  }
  const CODE = new Int8Array(128).fill(-1);
  CODE[65] = 0; CODE[67] = 1; CODE[71] = 2; CODE[84] = 3;
  CODE[97] = 0; CODE[99] = 1; CODE[103] = 2; CODE[116] = 3;

  // 32-bit finaliser from MurmurHash3 (the paper's MHAP uses MurmurHash3).
  function fmix32(h) {
    h ^= h >>> 16; h = Math.imul(h, 0x85ebca6b);
    h ^= h >>> 13; h = Math.imul(h, 0xc2b2ae35);
    h ^= h >>> 16; return h >>> 0;
  }
  function hash(x, seed) { return fmix32((Math.imul(x, 0x9E3779B1) ^ seed) >>> 0); }

  // Every k-mer of a sequence: forward code, canonical code (smaller of the
  // k-mer and its reverse complement, so both DNA strands match) and position.
  function kmers(seq, k) {
    const n = seq.length;
    const fw = new Uint32Array(Math.max(0, n - k + 1));
    const can = new Uint32Array(fw.length);
    const isRc = new Uint8Array(fw.length);
    const pos = new Int32Array(fw.length);
    const mask = k >= 16 ? 0xFFFFFFFF : ((1 << (2 * k)) - 1) >>> 0;
    const shift = 2 * (k - 1);
    let f = 0, r = 0, len = 0, c = 0;
    for (let i = 0; i < n; i++) {
      const b = CODE[seq.charCodeAt(i)];
      if (b < 0) { len = 0; f = 0; r = 0; continue; }
      f = (((f << 2) | b) & mask) >>> 0;
      r = ((r >>> 2) | ((3 - b) << shift)) >>> 0;
      len++;
      if (len >= k) {
        fw[c] = f; pos[c] = i - k + 1;
        if (r < f) { can[c] = r; isRc[c] = 1; } else { can[c] = f; isRc[c] = 0; }
        c++;
      }
    }
    return { fw: fw.subarray(0, c), can: can.subarray(0, c), isRc: isRc.subarray(0, c), pos: pos.subarray(0, c), n: c };
  }

  function median(arr) {
    if (!arr.length) return 0;
    const a = Float64Array.from(arr).sort();
    const m = a.length >> 1;
    return a.length % 2 ? a[m] : (a[m - 1] + a[m]) / 2;
  }
  function mad(arr, med) { return median(arr.map(x => Math.abs(x - med))); }

  // --------------------------------------------------- banded alignment
  // Global edit-distance alignment of a against b, restricted to a band of
  // width W around the straight line from (0,0) to (|a|,|b|). This stands in
  // for Myers' O(ND) aligner used in Canu: both are fast because similar
  // sequences stay close to the diagonal.
  // Returns {dist, len, ops} where ops is a Uint8Array path:
  // 0 = a[i] aligned to b[j], 1 = a[i] against a gap, 2 = b[j] against a gap.
  let BUF_D = new Int32Array(1 << 16), BUF_T = new Uint8Array(1 << 16);
  const ENC = new Uint8Array(128).fill(4);
  ENC[65] = 0; ENC[67] = 1; ENC[71] = 2; ENC[84] = 3; ENC[97] = 0; ENC[99] = 1; ENC[103] = 2; ENC[116] = 3;
  function enc(s) { const o = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) o[i] = ENC[s.charCodeAt(i) & 127]; return o; }

  // Exact shared k-mers near the expected diagonal ("anchors"). The band of
  // the alignment follows a line through them, so it can stay narrow.
  function anchorsFor(a, b, k) {
    k = k || 11;
    const ka = kmers(a, k), kb = kmers(b, k);
    if (!ka.n || !kb.n) return [];
    const m = new Map();
    for (let i = 0; i < ka.n; i++) { const f = ka.fw[i]; m.set(f, m.has(f) ? -1 : ka.pos[i]); }
    const ratio = a.length / Math.max(1, b.length);
    const pts = [];
    for (let j = 0; j < kb.n; j++) {
      const i = m.get(kb.fw[j]); if (i === undefined || i < 0) continue;
      const jj = kb.pos[j];
      if (Math.abs(i - jj * ratio) > 0.12 * a.length + 60) continue;
      pts.push([i, jj]);
    }
    pts.sort((x, y) => x[0] - y[0]);
    const chain = []; let li = -1, lj = -1;
    for (const [i, j] of pts) {
      if (i <= li || j <= lj) continue;
      if (li >= 0 && Math.abs((i - li) - (j - lj)) > 0.3 * (i - li) + 8) continue;
      chain.push([i, j]); li = i; lj = j;
    }
    return chain;
  }
  function centers(la, lb, anchors) {
    const cen = new Int32Array(la + 1);
    const pts = [[0, 0]];
    if (anchors) for (const p of anchors) if (p[0] > pts[pts.length - 1][0] && p[0] < la && p[1] < lb) pts.push(p);
    pts.push([la, lb]);
    for (let x = 0; x + 1 < pts.length; x++) {
      const [i0, j0] = pts[x], [i1, j1] = pts[x + 1];
      const di = i1 - i0;
      for (let i = i0; i <= i1; i++) cen[i] = di > 0 ? Math.round(j0 + (j1 - j0) * (i - i0) / di) : j1;
    }
    return cen;
  }
  function bandAlign(a, b, W, wantOps, anchors) {
    const la = a.length, lb = b.length;
    if (la === 0 || lb === 0) return { dist: Math.max(la, lb), len: Math.max(la, lb), ops: null };
    if (anchors === undefined) anchors = (la > 300 && lb > 300) ? anchorsFor(a, b, 11) : null;
    if (!anchors || anchors.length < 3) W = Math.max(W, 40, Math.round(0.06 * Math.max(la, lb)));
    const A = enc(a), B = enc(b);
    for (let j = 0; j < lb; j++) if (B[j] === 4) B[j] = 5; // N never matches N
    const cen = centers(la, lb, anchors);
    let G = 1; for (let i = 1; i <= la; i++) { const d = Math.abs(cen[i] - cen[i - 1]); if (d + 1 > G) G = d + 1; }
    const BW = 2 * W + 1, ST = BW + 2 * G, cells = (la + 1) * ST;
    if (BUF_D.length < cells) { BUF_D = new Int32Array(Math.ceil(cells * 1.5)); BUF_T = new Uint8Array(Math.ceil(cells * 1.5)); }
    const D = BUF_D, T = BUF_T, INF = 1 << 29;
    D.fill(INF, 0, ST);
    for (let k = 0; k < BW; k++) { const j = k - W; if (j >= 0 && j <= lb) D[G + k] = j; T[G + k] = 2; }
    for (let i = 1; i <= la; i++) {
      const lo = cen[i] - W, delta = lo - (cen[i - 1] - W);
      const row = i * ST + G, prow = row - ST + delta, ai = A[i - 1];
      const kS = Math.max(0, -lo), kE = Math.min(BW - 1, lb - lo);
      D.fill(INF, row - G, row + kS);
      D.fill(INF, row + kE + 1, row + BW + G);
      let left = INF;
      for (let k = kS; k <= kE; k++) {
        let best = D[prow + k - 1] + (ai === B[lo + k - 1] ? 0 : 1), t = 0;
        let v = D[prow + k] + 1; if (v < best) { best = v; t = 1; }
        v = left + 1; if (v < best) { best = v; t = 2; }
        D[row + k] = best; T[row + k] = t; left = best;
      }
    }
    const dist = D[la * ST + G + W];
    if (!wantOps) return { dist: dist, len: Math.max(la, lb) + Math.round(dist / 3), ops: null };
    const ops = [];
    let i = la, j = lb;
    while (i > 0 || j > 0) {
      if (i === 0) { ops.push(2); j--; continue; }
      const k = j - (cen[i] - W);
      const t = (j === 0 || k < 0 || k >= BW) ? 1 : T[i * ST + G + k];
      ops.push(t);
      if (t === 0) { i--; j--; } else if (t === 1) i--; else j--;
    }
    ops.reverse();
    return { dist: dist, len: ops.length, ops: Uint8Array.from(ops) };
  }

  // ------------------------------------------------ sequencing simulator
  // Stage "data collection": we cannot run a real sequencer, so we cut reads
  // from the chosen sequence and add errors that imitate the instruments.
  const PRESETS = {
    pacbio: { label: 'PacBio CLR-like (random errors, mostly insertions)', ins: 0.05, del: 0.035, sub: 0.015, hp: 0 },
    ont2d: { label: 'Nanopore 2D-like (random + systematic errors in runs of one letter)', ins: 0.03, del: 0.05, sub: 0.04, hp: 0.6 },
    ont1d: { label: 'Nanopore 1D-like (about 30% errors, very hard)', ins: 0.07, del: 0.12, sub: 0.09, hp: 0.7 },
    hifi: { label: 'Low error (1%), like corrected or HiFi reads', ins: 0.004, del: 0.004, sub: 0.002, hp: 0 },
    perfect: { label: 'Perfect reads (0% error)', ins: 0, del: 0, sub: 0, hp: 0 }
  };

  function cutSegment(rec, start, len) {
    const L = rec.seq.length;
    if (start + len <= L) return rec.seq.slice(start, start + len);
    if (rec.circular) return rec.seq.slice(start) + rec.seq.slice(0, start + len - L);
    return rec.seq.slice(start);
  }

  function addErrors(seg, gpos0, model, r, homoMask) {
    // Systematic (Nanopore-like) error: some runs of the same letter are
    // always read one letter too short. The choice depends on the genome
    // position, not on the read, so every read makes the SAME mistake there.
    const out = [];
    let edits = 0;
    const opsShow = [];
    for (let i = 0; i < seg.length; i++) {
      const c = seg[i].toUpperCase();
      if (model.hp > 0 && homoMask && homoMask(gpos0 + i, seg, i)) { edits++; if (opsShow.length < 400) opsShow.push('h'); continue; }
      const x = r();
      if (x < model.del) { edits++; if (opsShow.length < 400) opsShow.push('d'); continue; }
      if (x < model.del + model.ins) {
        out.push(BASES[(r() * 4) | 0]); edits++; if (opsShow.length < 400) opsShow.push('i');
        out.push(c); if (opsShow.length < 400) opsShow.push('m'); continue;
      }
      if (x < model.del + model.ins + model.sub) {
        let nb = c; while (nb === c) nb = BASES[(r() * 4) | 0];
        out.push(nb); edits++; if (opsShow.length < 400) opsShow.push('s'); continue;
      }
      out.push(c === 'N' ? BASES[(r() * 4) | 0] : c); if (opsShow.length < 400) opsShow.push('m');
    }
    return { seq: out.join(''), edits: edits, ops: opsShow.join('') };
  }

  function simulate(records, P) {
    const r = makeRng(P.seed || 7);
    const model = PRESETS[P.preset] || PRESETS.pacbio;
    const recs = records.map((x, i) => ({ name: x.name, seq: x.seq.toUpperCase(), circular: !!x.circular, copy: x.copy || 1, idx: i }));
    const genomeSize = recs.reduce((s, x) => s + x.seq.length, 0);
    const weightTot = recs.reduce((s, x) => s + x.seq.length * x.copy, 0);
    const target = P.coverage * weightTot;
    // log-normal read lengths (the paper notes PacBio lengths are log-normal)
    const mu = P.meanLen, sd = P.sdLen;
    const sigma2 = Math.log(1 + (sd * sd) / (mu * mu));
    const m = Math.log(mu) - sigma2 / 2, s = Math.sqrt(sigma2);
    function pickRec() {
      let x = r() * weightTot;
      for (const rc of recs) { x -= rc.seq.length * rc.copy; if (x <= 0) return rc; }
      return recs[recs.length - 1];
    }
    function homoMaskFor(rec) {
      // a run of >= 4 identical letters starting at p is shortened if a
      // position-dependent coin says so
      return function (gp, seg, i) {
        if (i === 0 || seg[i] !== seg[i - 1]) return false;
        let runStart = i; while (runStart > 0 && seg[runStart - 1] === seg[i]) runStart--;
        let runEnd = i; while (runEnd + 1 < seg.length && seg[runEnd + 1] === seg[i]) runEnd++;
        if (runEnd - runStart + 1 < 4) return false;
        if (i !== runEnd) return false;
        const g = (gp + rec.idx * 1000003) >>> 0;
        return hash(g, 0xABCD) / 4294967296 < model.hp;
      };
    }
    const reads = [];
    let total = 0, id = 0;
    const maxReads = P.maxReads || 4000;
    while (total < target && reads.length < maxReads) {
      const rec = pickRec();
      let len = Math.round(Math.exp(m + s * gauss(r)));
      len = Math.max(P.minLen || 300, Math.min(len, rec.circular ? Math.floor(rec.seq.length * 0.45) : rec.seq.length));
      const start = rec.circular ? Math.floor(r() * rec.seq.length) : Math.floor(r() * (rec.seq.length - len + 1));
      const strand = (P.bothStrands === false) ? 1 : (r() < 0.5 ? 1 : -1);
      let kind = 'normal';
      let seg = cutSegment(rec, start, len);
      let truth = { rec: rec.idx, start: start, end: start + seg.length, strand: strand };
      const x = r();
      if (x < (P.chimeraRate || 0)) {
        kind = 'chimera';
        const rec2 = pickRec();
        const len2 = Math.max(400, Math.min(Math.round(len * (0.4 + 0.6 * r())), rec2.seq.length));
        const start2 = Math.floor(r() * (rec2.seq.length - len2 + 1));
        truth.junction = seg.length;
        truth.part2 = { rec: rec2.idx, start: start2, end: start2 + len2 };
        seg = seg + cutSegment(rec2, start2, len2);
      } else if (x < (P.chimeraRate || 0) + (P.hairpinRate || 0)) {
        kind = 'hairpin';
        const back = Math.max(300, Math.round(seg.length * (0.3 + 0.7 * r())));
        truth.junction = seg.length;
        seg = seg + revcomp(seg.slice(seg.length - back));
      }
      const e = addErrors(seg, start, model, r, model.hp > 0 ? homoMaskFor(rec) : null);
      let sq = e.seq;
      if (strand < 0) sq = revcomp(sq);
      truth.kind = kind;
      reads.push({ id: id++, name: 'read' + id, seq: sq, truth: truth, errRate: e.edits / Math.max(1, seg.length), showOps: e.ops, showTruth: seg.slice(0, 120).toUpperCase() });
      total += sq.length;
    }
    return { reads: reads, genomeSize: genomeSize, model: model, bases: total };
  }

  // true overlap length between two reads, from the simulator's records
  function trueOverlap(ta, tb, recs) {
    if (!ta || !tb || ta.rec !== tb.rec) return 0;
    const L = recs[ta.rec].seq.length, circ = recs[ta.rec].circular;
    let best = 0;
    const shifts = circ ? [-L, 0, L] : [0];
    for (const sh of shifts) {
      const s = Math.max(ta.start, tb.start + sh), e = Math.min(ta.end, tb.end + sh);
      if (e - s > best) best = e - s;
    }
    return best;
  }

  // ------------------------------------------------------------ stage: k-mers
  // Canu counts k-mers before every overlap step. For tf-idf (Methods, Eq. 2)
  // only the most abundant k-mers are recorded; all others get the maximum weight.
  function countKmers(reads, k, topFrac) {
    const counts = new Map();
    const perRead = [];
    for (const rd of reads) {
      const km = kmers(rd.seq, k);
      perRead.push(km);
      for (let i = 0; i < km.n; i++) { const c = km.can[i]; counts.set(c, (counts.get(c) || 0) + 1); }
    }
    const freqs = Array.from(counts.values());
    let fmax = 1; for (const f of freqs) if (f > fmax) fmax = f;
    const spectrum = new Map();
    for (const f of freqs) spectrum.set(f, (spectrum.get(f) || 0) + 1);
    const sortedF = freqs.slice().sort((a, b) => b - a);
    const nTop = Math.max(1, Math.round(sortedF.length * topFrac));
    const topCut = sortedF[Math.min(nTop, sortedF.length) - 1];
    return { counts: counts, perRead: perRead, fmax: fmax, distinct: counts.size, spectrum: Array.from(spectrum.entries()).sort((a, b) => a[0] - b[0]), topCut: topCut, nTop: nTop };
  }

  // idf_q = T( log(fmax / f_q) - a ), rescaled linearly into [1, idfMax].
  function idfFunction(fmax, topCut, a, idfMax) {
    const lo = Math.log(fmax / fmax) - a;            // most common k-mer
    const hi = Math.log(fmax / Math.max(1, topCut)) - a; // least common recorded k-mer
    return function (f) {
      if (f < topCut) return idfMax;                   // not in the filter: max weight
      const raw = Math.log(fmax / f) - a;
      if (hi <= lo) return 1;
      return 1 + (idfMax - 1) * (raw - lo) / (hi - lo);
    };
  }

  // ---------------------------------------------------- stage: MinHash sketch
  // First-stage filter of MHAP: s hash functions, keep the minimum per function.
  // Weighted version (Canu): a k-mer with weight w gets w hash functions per
  // slot, i.e. w lottery tickets, so informative k-mers win slots more often.
  // Fixed-threshold version (what older assemblers did): k-mers above a count
  // threshold are thrown away entirely.
  // The minimum of w independent uniform tickets has the same odds as one
  // ticket transformed by 1 - (1-u)^(1/w) (the shortcut of Chum et al. 2008).
  // We use a lookup table for that transform, so a weight-3 k-mer costs the
  // same as a weight-1 k-mer while keeping exactly the same lottery odds.
  const WTAB = [];
  function wTable(w) {
    if (WTAB[w]) return WTAB[w];
    const t = new Float64Array(65537);
    for (let x = 0; x <= 65536; x++) t[x] = (1 - Math.pow(1 - x / 65536, 1 / w)) * 4294967295;
    return (WTAB[w] = t);
  }
  function weightedTicket(h, w) {
    if (w <= 1) return h;
    const t = wTable(w), hi = h >>> 16, lo = h & 0xFFFF;
    return Math.floor(t[hi] + (t[hi + 1] - t[hi]) * lo / 65536);
  }
  function sketchAll(reads, K, P, mode) {
    const s = P.sketchSize;
    const seeds = new Uint32Array(s);
    for (let i = 0; i < s; i++) seeds[i] = fmix32(i * 2654435761 + 12345);
    const idf = idfFunction(K.fmax, K.topCut, P.a, P.idfMax);
    const sketches = [];
    for (let ri = 0; ri < reads.length; ri++) {
      const km = K.perRead[ri];
      const tf = new Map();
      for (let i = 0; i < km.n; i++) tf.set(km.can[i], (tf.get(km.can[i]) || 0) + 1);
      const sk = new Float64Array(s).fill(4294967296);
      for (const [q, t] of tf) {
        const f = K.counts.get(q);
        let w = 1;
        if (mode === 'tfidf') w = Math.max(1, Math.min(12, Math.round(t * idf(f))));
        else if (mode === 'fixed') { if (f > P.fixedThreshold) continue; }
        for (let i = 0; i < s; i++) {
          const v = weightedTicket(hash(q, seeds[i]), w);
          if (v < sk[i]) sk[i] = v;
        }
      }
      sketches.push(sk);
    }
    return sketches;
  }

  function candidatesFromSketches(sketches, minShared) {
    const n = sketches.length, s = sketches[0] ? sketches[0].length : 0;
    const pairCount = new Map();
    for (let i = 0; i < s; i++) {
      const idx = new Map();
      for (let r = 0; r < n; r++) {
        const v = sketches[r][i];
        if (v >= 4294967296) continue;
        let l = idx.get(v); if (!l) { l = []; idx.set(v, l); } l.push(r);
      }
      for (const l of idx.values()) {
        if (l.length < 2 || l.length > 400) continue;
        for (let x = 0; x < l.length; x++) for (let y = x + 1; y < l.length; y++) {
          const key = l[x] * 100000 + l[y];
          pairCount.set(key, (pairCount.get(key) || 0) + 1);
        }
      }
    }
    const out = [];
    for (const [key, c] of pairCount) if (c >= minShared) out.push({ a: Math.floor(key / 100000), b: key % 100000, shared: c });
    return out;
  }

  // ------------------------------------------- stage: bottom sketch / Mash
  // Second-stage filter (Canu's MHAP update): one hash function, keep the s
  // smallest values with their positions. Shared entries give the orientation
  // and offset of the overlap; the Mash distance turns the Jaccard estimate
  // inside the overlap into an estimated error rate, without any alignment.
  function bottomSketches(reads, K, size) {
    const out = [];
    for (let ri = 0; ri < reads.length; ri++) {
      const km = K.perRead[ri];
      const ent = [];
      const seen = new Set();
      for (let i = 0; i < km.n; i++) {
        const h = hash(km.can[i], 0x5EED);
        if (seen.has(h)) continue; seen.add(h);
        ent.push([h, km.pos[i], km.isRc[i]]);
      }
      ent.sort((x, y) => x[0] - y[0]);
      const e = ent.slice(0, size);
      out.push({ h: Uint32Array.from(e.map(x => x[0])), p: Int32Array.from(e.map(x => x[1])), rc: Uint8Array.from(e.map(x => x[2])), max: e.length ? e[e.length - 1][0] : 0, full: ent.length <= size });
    }
    return out;
  }

  function mashOverlap(A, B, la, lb, k, P) {
    const T = Math.min(A.full ? 0xFFFFFFFF : A.max, B.full ? 0xFFFFFFFF : B.max);
    const same = [], opp = [];
    let i = 0, j = 0;
    while (i < A.h.length && j < B.h.length) {
      const x = A.h[i], y = B.h[j];
      if (x > T || y > T) break;
      if (x === y) {
        if (A.rc[i] === B.rc[j]) same.push(A.p[i] - B.p[j]);
        else opp.push(A.p[i] - (lb - B.p[j] - k));
        i++; j++;
      } else if (x < y) i++; else j++;
    }
    const useSame = same.length >= opp.length;
    const ds = useSame ? same : opp;
    if (ds.length < P.minSharedB) return null;
    const med = Math.round(median(ds));
    const tol = Math.max(60, 0.08 * Math.min(la, lb));
    let support = 0; for (const d of ds) if (Math.abs(d - med) <= tol) support++;
    if (support < P.minSharedB) return null;
    const d = med;
    const aS = Math.max(0, d), aE = Math.min(la, d + lb);
    const ovl = aE - aS;
    if (ovl < P.minOverlap) return null;
    // count sketch entries inside the overlap (Jaccard restricted to overlap)
    let nA = 0, nB = 0;
    for (let x = 0; x < A.h.length && A.h[x] <= T; x++) if (A.p[x] >= aS && A.p[x] < aE - k) nA++;
    const bS = aS - d, bE = aE - d; // region in oriented-b coordinates
    for (let x = 0; x < B.h.length && B.h[x] <= T; x++) {
      const pp = useSame ? B.p[x] : (lb - B.p[x] - k);
      if (pp >= bS && pp < bE - k) nB++;
    }
    const m = Math.min(support, nA, nB);
    const J = m / Math.max(1, nA + nB - m);
    const err = J > 0 ? Math.min(1, -Math.log(2 * J / (1 + J)) / k) : 1;
    if (err > P.maxMashErr) return null;
    return { ori: useSame ? 0 : 1, diag: d, len: ovl, err: err, J: J, shared: support };
  }

  // ------------------------------------------------ overlap helpers
  function orient(seq, ori) { return ori ? revcomp(seq) : seq; }
  // overlap region in a coordinates and oriented-b coordinates
  function region(o, la, lb) {
    const aS = Math.max(0, o.diag), aE = Math.min(la, o.diag + lb);
    return { aS: aS, aE: aE, bS: aS - o.diag, bE: aE - o.diag };
  }
  function ovlType(o, la, lb) {
    if (o.diag <= 0 && o.diag + lb >= la) return 'aInB';
    if (o.diag >= 0 && o.diag + lb <= la) return 'bInA';
    return 'dove';
  }
  // flip an overlap so that the other read is "a"
  function flip(o, la, lb) {
    // In a-coords b' = orient(b, ori) starts at diag. In b-coords a'' = orient(a, ori) starts at:
    const diag = o.ori ? (o.diag + lb - la) : -o.diag;
    return { a: o.b, b: o.a, ori: o.ori, diag: diag, len: o.len, err: o.err };
  }

  // ---------------------------------------------------------- correction
  // Global filter: each read gives evidence to at most C other reads (its C
  // best overlaps by length x identity). Local filter: each read accepts at
  // most 2C pieces of evidence. Then a falcon_sense-like vote: align every
  // supporting read, take the majority at each position, and cut the read
  // wherever fewer than minSupport reads agree (Canu drops weight < 4).
  function correct(reads, ovls, P, progress) {
    const n = reads.length;
    const C = P.C;
    const byRead = Array.from({ length: n }, () => []);
    for (const o of ovls) {
      byRead[o.a].push({ other: o.b, o: o, score: o.len * (1 - o.err) });
      byRead[o.b].push({ other: o.a, o: o, score: o.len * (1 - o.err) });
    }
    // global filter: reader "giver" chooses where it gives evidence
    const gives = new Set();
    for (let g = 0; g < n; g++) {
      byRead[g].sort((x, y) => y.score - x.score);
      for (let t = 0; t < Math.min(C, byRead[g].length); t++) gives.add(g * 100000 + byRead[g][t].other);
    }
    const evidence = Array.from({ length: n }, () => []);
    for (let t = 0; t < n; t++) {
      const offered = byRead[t].filter(e => gives.has(e.other * 100000 + t));
      offered.sort((x, y) => y.score - x.score);
      evidence[t] = { offered: byRead[t].length, afterGlobal: offered.length, kept: offered.slice(0, 2 * C) };
    }
    // select reads to correct: longest first, up to corOutCoverage
    const order = reads.map((r, i) => i).sort((x, y) => reads[y].seq.length - reads[x].seq.length);
    const budget = P.corOutCoverage * P.genomeSize;
    let used = 0; const chosen = new Set();
    for (const i of order) { if (used >= budget) break; chosen.add(i); used += reads[i].seq.length; }

    const corrected = [];
    const example = { read: -1 };
    let splits = 0;
    const exampleIdx = pickExample(reads, evidence, chosen);
    for (let t = 0; t < n; t++) {
      if (progress && t % 10 === 0) progress('Correcting read ' + (t + 1) + ' of ' + n);
      if (!chosen.has(t)) continue;
      const T = reads[t].seq, L = T.length;
      const votes = new Array(L);
      const cover = new Uint16Array(L);
      const ins = new Array(L + 1);
      for (let i = 0; i < L; i++) { votes[i] = { A: 0, C: 0, G: 0, T: 0, '-': 0 }; votes[i][T[i].toUpperCase()] = (votes[i][T[i].toUpperCase()] || 0) + 1; cover[i] = 1; }
      const pile = [];
      for (const e of evidence[t].kept) {
        const o = e.o.a === t ? e.o : flip(e.o, reads[e.o.a].seq.length, reads[e.o.b].seq.length);
        const Bq = orient(reads[o.b].seq, o.ori);
        const R = region(o, L, Bq.length);
        if (R.aE - R.aS < 50) continue;
        const aSeg = T.slice(R.aS, R.aE), bSeg = Bq.slice(R.bS, R.bE);
        const al = bandAlign(aSeg, bSeg, P.band, true);
        if (al.dist / Math.max(1, al.len) > 0.4) continue;
        let i = 0, j = 0;
        const rowShow = t === exampleIdx ? [] : null;
        for (let q = 0; q < al.ops.length; q++) {
          const op = al.ops[q];
          if (op === 0) { const ch = bSeg[j].toUpperCase(); votes[R.aS + i][ch] = (votes[R.aS + i][ch] || 0) + 1; cover[R.aS + i]++; if (rowShow) rowShow.push([R.aS + i, ch]); i++; j++; }
          else if (op === 1) { votes[R.aS + i]['-']++; cover[R.aS + i]++; if (rowShow) rowShow.push([R.aS + i, '-']); i++; }
          else { const p = R.aS + i; if (!ins[p]) ins[p] = new Map(); const key = bSeg[j].toUpperCase(); ins[p].set(key, (ins[p].get(key) || 0) + 1); if (rowShow) rowShow.push([p - 0.5, key.toLowerCase()]); j++; }
        }
        if (rowShow) pile.push({ other: o.b, aS: R.aS, aE: R.aE, row: rowShow, err: al.dist / al.len });
      }
      // consensus, cut where support < minSupport
      const pieces = []; let cur = [], curStart = -1;
      for (let i = 0; i <= L; i++) {
        if (i < L && cover[i] >= P.minSupport) {
          if (curStart < 0) curStart = i;
          const v = votes[i]; let best = '-', bv = -1;
          for (const ch of ['A', 'C', 'G', 'T', '-']) if (v[ch] > bv) { bv = v[ch]; best = ch; }
          if (best !== '-') cur.push(best);
          if (ins[i + 1] && i + 1 < L) {
            let insTot = 0, bestIns = '', bi = 0;
            for (const [ch, c] of ins[i + 1]) { insTot += c; if (c > bi) { bi = c; bestIns = ch; } }
            if (insTot > cover[i] / 2) cur.push(bestIns);
          }
        } else if (curStart >= 0) {
          pieces.push({ start: curStart, end: i, seq: cur.join('') });
          cur = []; curStart = -1;
        }
      }
      const good = pieces.filter(p => p.seq.length >= P.minReadLen);
      if (good.length > 1) splits++;
      good.forEach((p, pi) => {
        corrected.push({ id: corrected.length, parent: t, part: pi, seq: p.seq, from: p.start, to: p.end, truth: subTruth(reads[t], p.start, p.end) });
      });
      if (t === exampleIdx) {
        example.read = t; example.len = L; example.original = T; example.pile = pile;
        example.consensus = pieces.map(p => ({ start: p.start, end: p.end }));
        example.cover = Array.from(cover);
        const vv = []; for (let i = 0; i < L; i++) { const v = votes[i]; let best = '-', bv = -1; for (const ch of ['A', 'C', 'G', 'T', '-']) if (v[ch] > bv) { bv = v[ch]; best = ch; } vv.push(best); }
        example.majority = vv.join('');
        example.evidence = { offered: evidence[t].offered, afterGlobal: evidence[t].afterGlobal, kept: evidence[t].kept.length };
      }
    }
    const evStats = evidence.map(e => ({ offered: e.offered, afterGlobal: e.afterGlobal, kept: e.kept.length }));
    return { corrected: corrected, example: example, splits: splits, chosen: chosen.size, evStats: evStats };
  }
  function pickExample(reads, evidence, chosen) {
    let best = -1, bs = -1;
    for (let i = 0; i < reads.length; i++) {
      if (!chosen.has(i) || reads[i].truth && reads[i].truth.kind !== 'normal') continue;
      const s = Math.min(evidence[i].kept.length, 12) * 10000 + Math.min(reads[i].seq.length, 4000);
      if (s > bs) { bs = s; best = i; }
    }
    return best;
  }
  // approximate genome position of a piece of a read (for drawing only)
  function subTruth(read, from, to) {
    const t = read.truth; if (!t) return null;
    const sc = (t.end - t.start) / Math.max(1, read.seq.length);
    return Object.assign({}, t, mapPart(t, from, to, read.seq.length, sc, false));
  }
  function mapPart(t, from, to, L, sc, raw) {
    const f = raw ? from : from * sc, e = raw ? to : to * sc, span = t.end - t.start;
    if (t.strand > 0) return { start: Math.round(t.start + f), end: Math.round(t.start + Math.min(e, span)) };
    return { start: Math.round(t.end - Math.min(e, span)), end: Math.round(t.end - f) };
  }

  // ------------------------------------------- exact-ish overlaps (overlapInCore stand-in)
  // Seeds of length k shared between reads give the orientation and offset;
  // a banded alignment then measures the error of the overlap exactly.
  function seedOverlaps(reads, P, progress, keepOps) {
    const k = P.kOvl;
    const idx = new Map();
    const kms = reads.map(r => kmers(r.seq, k));
    for (let r = 0; r < reads.length; r++) {
      const km = kms[r];
      for (let i = 0; i < km.n; i++) {
        const c = km.can[i];
        if ((hash(c, 0x51) & 1) === 1) continue; // keep half of the k-mers, chosen by content so every read keeps the same ones
        let l = idx.get(c); if (!l) { l = []; idx.set(c, l); }
        l.push(r, km.pos[i], km.isRc[i]);
      }
    }
    const maxOcc = Math.max(20, 6 * P.coverageEst);
    const pairs = new Map();
    for (const l of idx.values()) {
      const m = l.length / 3; if (m < 2 || m > maxOcc) continue;
      for (let x = 0; x < m; x++) for (let y = x + 1; y < m; y++) {
        let ra = l[3 * x], rb = l[3 * y]; if (ra === rb) continue;
        let pa = l[3 * x + 1], pb = l[3 * y + 1], sa = l[3 * x + 2], sb = l[3 * y + 2];
        if (ra > rb) { const t1 = ra; ra = rb; rb = t1; const t2 = pa; pa = pb; pb = t2; const t3 = sa; sa = sb; sb = t3; }
        const key = ra * 100000 + rb;
        let e = pairs.get(key); if (!e) { e = { same: [], opp: [] }; pairs.set(key, e); }
        if (sa === sb) e.same.push(pa - pb); else e.opp.push(pa - (reads[rb].seq.length - pb - k));
      }
    }
    const out = [];
    let done = 0; const total = pairs.size;
    for (const [key, e] of pairs) {
      done++; if (progress && done % 200 === 0) progress('Aligning overlap ' + done + ' of ' + total);
      const a = Math.floor(key / 100000), b = key % 100000;
      const useSame = e.same.length >= e.opp.length;
      const ds = useSame ? e.same : e.opp;
      if (ds.length < P.minSeeds) continue;
      const d = Math.round(median(ds));
      let sup = 0; for (const x of ds) if (Math.abs(x - d) < 40) sup++;
      if (sup < P.minSeeds) continue;
      const la = reads[a].seq.length, lb = reads[b].seq.length;
      const o = { a: a, b: b, ori: useSame ? 0 : 1, diag: d };
      const R = region(o, la, lb);
      if (R.aE - R.aS < P.minOverlap) continue;
      const Bq = orient(reads[b].seq, o.ori);
      const al = bandAlign(reads[a].seq.slice(R.aS, R.aE), Bq.slice(R.bS, R.bE), P.bandOvl, keepOps);
      o.len = R.aE - R.aS; o.err = al.dist / Math.max(1, al.len);
      if (o.err > P.maxOvlErr) continue;
      if (keepOps) o.ops = al.ops;
      out.push(o);
    }
    return out;
  }

  // ------------------------------------------------------------ trimming
  // Overlap-based trimming: keep the largest region covered by at least
  // minDepth good overlaps; then split at chimeric junctions (no read spans
  // them) and cut undetected hairpins (the read contains its own mirror image).
  function findHairpin(seq, k) {
    const km = kmers(seq, k);
    const fwIdx = new Map();
    for (let i = 0; i < km.n; i++) { let l = fwIdx.get(km.fw[i]); if (!l) { l = []; fwIdx.set(km.fw[i], l); } l.push(km.pos[i]); }
    const rcs = kmers(revcomp(seq), k);
    const sums = new Map();
    const L = seq.length;
    for (let i = 0; i < rcs.n; i++) {
      const l = fwIdx.get(rcs.fw[i]); if (!l || l.length > 3) continue;
      const pr = L - rcs.pos[i] - k; // position in forward seq of the matching mirror k-mer
      for (const p of l) { if (p >= pr) continue; const sm = Math.round((p + pr + k) / 20); sums.set(sm, (sums.get(sm) || 0) + 1); }
    }
    let best = 0, bs = 0;
    for (const [s, c] of sums) { const tot = c + (sums.get(s - 1) || 0) + (sums.get(s + 1) || 0); if (tot > best) { best = tot; bs = s; } }
    if (best < 8) return null;
    return Math.round(bs * 20 / 2); // centre of the palindrome
  }

  function trim(reads, ovls, P) {
    const n = reads.length;
    const depth = reads.map(r => new Int32Array(r.seq.length + 1));
    const span = reads.map(r => new Int32Array(r.seq.length + 1));
    for (const o of ovls) {
      if (o.err > P.trimErr || o.len < P.minOverlap) continue;
      const la = reads[o.a].seq.length, lb = reads[o.b].seq.length;
      const R = region(o, la, lb);
      depth[o.a][R.aS]++; depth[o.a][R.aE]--;
      if (R.aE - R.aS > 2 * P.spanMargin) { span[o.a][R.aS + P.spanMargin]++; span[o.a][R.aE - P.spanMargin]--; }
      const f = flip(o, la, lb); const R2 = region(f, lb, la);
      depth[o.b][R2.aS]++; depth[o.b][R2.aE]--;
      if (R2.aE - R2.aS > 2 * P.spanMargin) { span[o.b][R2.aS + P.spanMargin]++; span[o.b][R2.aE - P.spanMargin]--; }
    }
    const out = [], info = [];
    let chim = 0, hair = 0, removed = 0, dropped = 0;
    for (let r = 0; r < n; r++) {
      const L = reads[r].seq.length;
      const d = new Int32Array(L), sp = new Int32Array(L);
      let c = 0, c2 = 0; for (let i = 0; i < L; i++) { c += depth[r][i]; d[i] = c; c2 += span[r][i]; sp[i] = c2; }
      // largest region with depth >= minDepth
      let bs = -1, be = -1, s = -1;
      for (let i = 0; i <= L; i++) {
        if (i < L && d[i] >= P.minDepth) { if (s < 0) s = i; }
        else if (s >= 0) { if (i - s > be - bs) { bs = s; be = i; } s = -1; }
      }
      const rec = { id: r, len: L, depth: downsample(d, 200), span: downsample(sp, 200), trimS: bs, trimE: be, chimera: null, hairpin: null, truthKind: reads[r].truth ? reads[r].truth.kind : null };
      if (bs < 0 || be - bs < P.minReadLen) { dropped++; removed += L; info.push(rec); continue; }
      // chimera: internal position with no spanning overlap
      let cs = bs, ce = be;
      const inner = [];
      for (let i = bs + P.spanMargin; i < be - P.spanMargin; i++) if (sp[i] === 0) inner.push(i);
      if (inner.length) {
        // pieces separated by unspanned positions; keep the largest
        const cuts = [bs]; let last = -10;
        for (const p of inner) { if (p - last > 1) cuts.push(p); last = p; }
        cuts.push(be);
        let bestLen = -1;
        for (let x = 0; x + 1 < cuts.length; x++) if (cuts[x + 1] - cuts[x] > bestLen) { bestLen = cuts[x + 1] - cuts[x]; cs = cuts[x]; ce = cuts[x + 1]; }
        rec.chimera = inner[0]; chim++;
      }
      // hairpin: read contains its own reverse complement
      const hp = findHairpin(reads[r].seq.slice(cs, ce), 13);
      if (hp != null && hp > 200 && hp < (ce - cs) - 200) {
        rec.hairpin = cs + hp; hair++;
        if (hp >= (ce - cs) - hp) ce = cs + hp; else cs = cs + hp;
      }
      rec.trimS = cs; rec.trimE = ce;
      if (ce - cs < P.minReadLen) { dropped++; removed += L; info.push(rec); continue; }
      removed += L - (ce - cs);
      out.push({ id: out.length, parent: r, seq: reads[r].seq.slice(cs, ce), truth: reads[r].truth ? Object.assign({}, reads[r].truth, mapPart(reads[r].truth, cs, ce, L, (reads[r].truth.end - reads[r].truth.start) / Math.max(1, L), false)) : null });
      info.push(rec);
    }
    return { trimmed: out, info: info, chimeras: chim, hairpins: hair, removed: removed, dropped: dropped };
  }
  function downsample(arr, m) {
    const out = []; const n = arr.length; if (!n) return out;
    const step = Math.max(1, n / m);
    for (let x = 0; x < n; x += step) out.push(arr[Math.floor(x)]);
    return out;
  }

  // -------------------------------------------- overlap error adjustment
  // Holt et al. 2002 idea used by Canu: find letters in each read that the
  // other reads outvote (probable leftover errors), then recompute each
  // overlap's error as if those letters were fixed. Reads are not changed.
  function errorAdjust(reads, ovls) {
    const n = reads.length;
    const votes = reads.map(r => ({ alt: new Uint16Array(r.seq.length), cov: new Uint16Array(r.seq.length), altB: new Uint8Array(r.seq.length), agree: new Uint16Array(r.seq.length) }));
    function walk(o, cb) {
      const la = reads[o.a].seq.length, lb = reads[o.b].seq.length;
      const R = region(o, la, lb);
      const A = reads[o.a].seq, Bq = orient(reads[o.b].seq, o.ori);
      let i = R.aS, j = R.bS;
      for (let q = 0; q < o.ops.length; q++) {
        const op = o.ops[q];
        const bPos = o.ori ? (lb - 1 - j) : j;
        cb(op, i, bPos, A[i], Bq[j]);
        if (op === 0) { i++; j++; } else if (op === 1) i++; else j++;
      }
    }
    for (const o of ovls) {
      if (!o.ops) continue;
      walk(o, function (op, i, bj, ca, cb) {
        if (op === 0) {
          const va = votes[o.a], vb = votes[o.b];
          if (i < va.cov.length) { va.cov[i]++; if (ca !== cb) { va.alt[i]++; } else va.agree[i]++; }
          if (bj >= 0 && bj < vb.cov.length) { vb.cov[bj]++; if (ca !== cb) vb.alt[bj]++; else vb.agree[bj]++; }
        } else if (op === 1) { const va = votes[o.a]; if (i < va.cov.length) { va.cov[i]++; va.alt[i]++; } }
        else { const vb = votes[o.b]; if (bj >= 0 && bj < vb.cov.length) { vb.cov[bj]++; vb.alt[bj]++; } }
      });
    }
    const flagged = votes.map(v => { const f = new Uint8Array(v.cov.length); for (let i = 0; i < f.length; i++) if (v.alt[i] >= 3 && v.agree[i] < 2 && v.alt[i] * 2 > v.cov[i]) f[i] = 1; return f; });
    let nFlag = 0; for (const f of flagged) for (let i = 0; i < f.length; i++) nFlag += f[i];
    for (const o of ovls) {
      o.errRaw = o.err;
      if (!o.ops) continue;
      let edits = 0, len = 0;
      const fa = flagged[o.a], fb = flagged[o.b];
      walk(o, function (op, i, bj, ca, cb) {
        len++;
        const fA = i < fa.length && fa[i], fB = bj >= 0 && bj < fb.length && fb[bj];
        if (op === 0) { if (ca !== cb && !fA && !fB) edits++; }
        else if (op === 1) { if (!fA) edits++; }
        else { if (!fB) edits++; }
      });
      o.err = edits / Math.max(1, len);
      delete o.ops;
    }
    return { flaggedLetters: nFlag };
  }

  // --------------------------------------------------------------- Bogart
  // Best overlap graph (Miller et al. 2008) with Canu's additions: error
  // cutoff learned from the data (median + 6 MAD), suspicious-read filters,
  // local error profiles, placement of contained reads, bubble popping, and
  // checking every contig for repeats before trusting it.
  function endKey(r, e) { return r * 2 + e; }
  // For an overlap o (a-coords), which read ends touch?
  function dovetailEnds(o, la, lb) {
    // returns [endOfA, endOfB] for a dovetail overlap
    if (o.diag > 0) return [1, o.ori ? 1 : 0];
    return [0, o.ori ? 0 : 1];
  }

  function bogart(reads, ovls, P) {
    const n = reads.length;
    const lens = reads.map(r => r.seq.length);
    // containment
    const containedIn = new Int32Array(n).fill(-1);
    for (const o of ovls) {
      if (o.err > P.initErr) continue;
      const t = ovlType(o, lens[o.a], lens[o.b]);
      if (t === 'aInB' && containedIn[o.a] < 0 && !(lens[o.a] === lens[o.b] && o.a < o.b)) containedIn[o.a] = o.b;
      else if (t === 'bInA' && containedIn[o.b] < 0 && !(lens[o.a] === lens[o.b] && o.b < o.a)) containedIn[o.b] = o.a;
    }
    function bestEdges(maxErr, excluded) {
      const best = new Array(2 * n).fill(null);
      for (const o of ovls) {
        if (o.err > maxErr) continue;
        if (excluded[o.a] || excluded[o.b]) continue;
        if (ovlType(o, lens[o.a], lens[o.b]) !== 'dove') continue;
        const [ea, eb] = dovetailEnds(o, lens[o.a], lens[o.b]);
        const ka = endKey(o.a, ea), kb = endKey(o.b, eb);
        if (!best[ka] || o.len > best[ka].len || (o.len === best[ka].len && o.err < best[ka].err)) best[ka] = { to: o.b, toEnd: eb, len: o.len, err: o.err, o: o };
        if (!best[kb] || o.len > best[kb].len || (o.len === best[kb].len && o.err < best[kb].err)) best[kb] = { to: o.a, toEnd: ea, len: o.len, err: o.err, o: o };
      }
      return best;
    }
    const excl0 = new Uint8Array(n); for (let i = 0; i < n; i++) if (containedIn[i] >= 0) excl0[i] = 1;
    const best0 = bestEdges(P.initErr, excl0);
    const bestErrs = best0.filter(Boolean).map(b => b.err);
    const med = median(bestErrs), md = mad(bestErrs, med);
    const cutoff = Math.max(P.minCutoff, med + P.madMult * md);

    // suspicious reads: a gap in the middle of the read that no good overlap covers
    const cov = reads.map(r => new Int32Array(r.seq.length + 1));
    for (const o of ovls) {
      if (o.err > cutoff) continue;
      const R = region(o, lens[o.a], lens[o.b]);
      cov[o.a][R.aS]++; cov[o.a][R.aE]--;
      const f = flip(o, lens[o.a], lens[o.b]); const R2 = region(f, lens[o.b], lens[o.a]);
      cov[o.b][R2.aS]++; cov[o.b][R2.aE]--;
    }
    const suspicious = new Uint8Array(n), why = new Array(n).fill(null);
    for (let r = 0; r < n; r++) {
      let c = 0, first = -1, last = -1; const L = lens[r]; const covered = new Uint8Array(L);
      for (let i = 0; i < L; i++) { c += cov[r][i]; if (c > 0) { covered[i] = 1; if (first < 0) first = i; last = i; } }
      if (first < 0) { suspicious[r] = 1; why[r] = 'no good overlaps'; continue; }
      for (let i = first; i < last; i++) if (!covered[i]) { suspicious[r] = 1; why[r] = 'gap inside read (possible chimera)'; break; }
    }
    // second filter: non-mutual best overlaps with a large length difference
    const excl1 = new Uint8Array(n); for (let i = 0; i < n; i++) if (containedIn[i] >= 0 || suspicious[i]) excl1[i] = 1;
    let best = bestEdges(cutoff, excl1);
    const lopsided = new Uint8Array(n);
    for (let r = 0; r < n; r++) {
      if (excl1[r]) continue;
      let bad = 0;
      for (let e = 0; e < 2; e++) {
        const b = best[endKey(r, e)]; if (!b) continue;
        const back = best[endKey(b.to, b.toEnd)];
        if (back && back.to !== r && Math.abs(back.len - b.len) > P.lopsided * back.len) bad++;
      }
      if (bad === 2) { lopsided[r] = 1; why[r] = 'non-mutual best overlaps with very different lengths'; }
    }
    const excl2 = new Uint8Array(n); for (let i = 0; i < n; i++) if (excl1[i] || lopsided[i]) excl2[i] = 1;
    best = bestEdges(cutoff, excl2);

    // walk the graph into initial contigs (follow mutual best edges)
    const tigOf = new Int32Array(n).fill(-1);
    const tigs = [];
    function mutual(r, e) {
      const b = best[endKey(r, e)]; if (!b) return null;
      const back = best[endKey(b.to, b.toEnd)];
      if (!back || back.to !== r || back.toEnd !== e) return null;
      return b;
    }
    // place read s relative to r using the overlap
    function placeNext(pr, o, r) {
      // pr = {read, start, end, fwd}; o is any overlap between r and s
      const oo = o.a === r ? o : flip(o, lens[o.a], lens[o.b]);
      const s = oo.b, ls = lens[s];
      if (pr.fwd) return { read: s, start: pr.start + oo.diag, end: pr.start + oo.diag + ls, fwd: oo.ori === 0 };
      const st = pr.start + lens[r] - oo.diag - ls;
      return { read: s, start: st, end: st + ls, fwd: oo.ori !== 0 };
    }
    const pairMap = new Map();
    for (const o of ovls) { if (o.err > cutoff) continue; const key = Math.min(o.a, o.b) * 100000 + Math.max(o.a, o.b); const p = pairMap.get(key); if (!p || o.len > p.len) pairMap.set(key, o); }
    const order = reads.map((r, i) => i).sort((x, y) => lens[y] - lens[x]);
    for (const seed of order) {
      if (excl2[seed] || tigOf[seed] >= 0) continue;
      const tid = tigs.length;
      const layout = [{ read: seed, start: 0, end: lens[seed], fwd: true }];
      tigOf[seed] = tid;
      const edges = [];
      let circular = false;
      // extend to the right (exit through 3' end when forward)
      for (const dir of [1, -1]) {
        let cur = layout[dir === 1 ? layout.length - 1 : 0];
        let guard = 0;
        while (guard++ < n) {
          const exitEnd = (cur.fwd === (dir === 1)) ? 1 : 0;
          const b = best[endKey(cur.read, exitEnd)];
          if (!b || tigOf[b.to] >= 0 || excl2[b.to]) break;
          const nx = placeNext(cur, b.o, cur.read);
          // circle check: the next read also touches the read at the other
          // end of the contig, although in a straight layout they would be far apart
          if (layout.length >= 3) {
            let closes = false;
            for (const u of layout) {
              if (u.read === cur.read) continue;
              const key = Math.min(u.read, b.to) * 100000 + Math.max(u.read, b.to);
              const apart = dir === 1 ? nx.start > u.end : nx.end < u.start;
              if (apart && pairMap.has(key)) { closes = true; break; }
            }
            if (closes) { circular = true; break; }
          }
          tigOf[b.to] = tid;
          edges.push({ from: cur.read, to: b.to, err: b.err, len: b.len, pos: dir === 1 ? nx.start : cur.start });
          if (dir === 1) layout.push(nx); else layout.unshift(nx);
          cur = nx;
        }
      }
      if (!circular && layout.length >= 3) {
        const f = layout[0], l = layout[layout.length - 1];
        const key = Math.min(f.read, l.read) * 100000 + Math.max(f.read, l.read);
        if (pairMap.has(key) && l.start > f.end) circular = true;
      }
      const minS = Math.min.apply(null, layout.map(x => x.start));
      layout.forEach(x => { x.start -= minS; x.end -= minS; x.kind = 'path'; });
      edges.forEach(e => { e.pos -= minS; });
      tigs.push({ id: tid, layout: layout, edges: edges, circular: circular, len: Math.max.apply(null, layout.map(x => x.end)) });
    }
    const initialTigs = tigs.map(t => ({ id: t.id, len: t.len, reads: t.layout.length }));

    // local error profile per contig (median + madMult * MAD of path edges in windows)
    function profile(t) {
      // windows along the contig; each uses every good overlap between two
      // walk reads that falls in it (more samples than the walk edges alone)
      const W = P.profileWin, nb = Math.max(1, Math.ceil(t.len / W));
      const bins = Array.from({ length: nb }, () => []);
      const pos = new Map(); t.layout.forEach(x => { if (x.kind === 'path' || !x.kind) pos.set(x.read, x); });
      const all = [];
      for (const o of ovls) {
        if (o.err > cutoff) continue;
        const A = pos.get(o.a), B = pos.get(o.b); if (!A || !B) continue;
        const s0 = Math.max(A.start, B.start), e0 = Math.min(A.end, B.end); if (e0 - s0 < P.minOverlap / 2) continue;
        const mid = (s0 + e0) / 2; bins[Math.min(nb - 1, Math.max(0, Math.floor(mid / W)))].push(o.err); all.push(o.err);
      }
      const gm = all.length >= 3 ? median(all) : med, gd = all.length >= 3 ? mad(all, gm) : md;
      t.profile = bins.map(b => {
        const m = b.length >= 4 ? median(b) : gm, d = b.length >= 4 ? Math.max(mad(b, m), gd / 2) : gd;
        return Math.min(cutoff, Math.max(P.minCutoff, m + P.madMult * d));
      });
    }
    tigs.forEach(profile);
    function allowedAt(t, pos) { return t.profile[Math.min(t.profile.length - 1, Math.max(0, Math.floor(pos / P.profileWin)))]; }

    // place contained and filtered reads at the placement with lowest error
    const placed = [], unplaced = [];
    const byRead = Array.from({ length: n }, () => []);
    for (const o of ovls) { if (o.err <= cutoff) { byRead[o.a].push(o); byRead[o.b].push(o); } }
    function bestPlacement(u, skipTig) {
      const cands = [];
      for (const o of byRead[u]) {
        const v = o.a === u ? o.b : o.a;
        const t = tigOf[v]; if (t < 0 || t === skipTig || tigs[t].dead) continue;
        const pv = tigs[t].layout.find(x => x.read === v); if (!pv) continue;
        const pu = placeNext(pv, o, v);
        if (pu.start < -100 || pu.end > tigs[t].len + 100) continue; // placements stay inside the contig
        cands.push({ tig: t, start: pu.start, end: pu.end, fwd: pu.fwd, err: o.err });
      }
      // group by contig and approximate position
      const groups = new Map();
      for (const c of cands) { const key = c.tig + ':' + Math.round(c.start / 200) + ':' + c.fwd; let g = groups.get(key); if (!g) { g = []; groups.set(key, g); } g.push(c); }
      let bestG = null, be = 9;
      for (const g of groups.values()) {
        const e = g.reduce((s, c) => s + c.err, 0) / g.length;
        const c0 = g[0];
        const allowed = allowedAt(tigs[c0.tig], (c0.start + c0.end) / 2);
        if (e > allowed) continue;
        if (e < be || (Math.abs(e - be) < 1e-9 && g.length > bestG.length)) { be = e; bestG = g; }
      }
      if (!bestG) return null;
      const c = bestG[0];
      const st = Math.round(median(bestG.map(x => x.start)));
      return { tig: c.tig, start: st, end: st + lens[u], fwd: c.fwd, err: be };
    }
    for (let u = 0; u < n; u++) {
      if (tigOf[u] >= 0) continue;
      const pl = bestPlacement(u, -1);
      if (pl) { tigOf[u] = pl.tig; tigs[pl.tig].layout.push({ read: u, start: pl.start, end: pl.end, fwd: pl.fwd, kind: containedIn[u] >= 0 ? 'contained' : 'rescued' }); placed.push(u); }
      else unplaced.push({ read: u, why: containedIn[u] >= 0 ? 'contained but no placement fit the local error profile' : (why[u] || 'no acceptable placement') });
    }
    tigs.forEach(t => { normalise(t); });

    // bubbles: small contigs whose reads mostly overlap another contig
    let popped = 0;
    for (const t of tigs.slice().sort((p, q) => p.len - q.len)) {
      const nr = t.layout.length;
      let toOther = 0;
      for (const x of t.layout) if (byRead[x.read].some(o => { const v = o.a === x.read ? o.b : o.a; return tigOf[v] >= 0 && tigOf[v] !== t.id; })) toOther++;
      const isBubble = nr < P.bubbleMinReads || toOther > 0.75 * nr;
      if (!isBubble || nr === 0) continue;
      if (!tigs.some(o => o !== t && !o.dead && o.len > t.len && o.layout.length > nr)) continue;
      // try to place all reads elsewhere
      const moves = [], stuck = [];
      for (const x of t.layout) { const pl = bestPlacement(x.read, t.id); if (pl) moves.push([x.read, pl]); else stuck.push(x.read); }
      if (moves.length < 0.5 * nr) continue;
      t.dead = true; t.bubble = true; popped++;
      for (const [u, pl] of moves) { tigOf[u] = pl.tig; tigs[pl.tig].layout.push({ read: u, start: pl.start, end: pl.end, fwd: pl.fwd, kind: 'bubble' }); }
      for (const u of stuck) { tigOf[u] = -1; unplaced.push({ read: u, why: 'in a bubble, but no placement fit elsewhere' }); }
    }
    tigs.forEach(t => { if (!t.dead) normalise(t); });

    // repeat detection and splitting
    const repeats = [];
    const finalTigs = [];
    for (const t of tigs) {
      if (t.dead) continue;
      profile(t);
      const posOf = new Map(); t.layout.forEach(x => posOf.set(x.read, x));
      const regions = [];
      for (const x of t.layout) {
        for (const o of byRead[x.read]) {
          const v = o.a === x.read ? o.b : o.a;
          if (ovlType(o, lens[o.a], lens[o.b]) !== 'dove') continue;
          const pv = posOf.get(v);
          if (!pv && (tigOf[v] < 0 || (tigs[tigOf[v]] && tigs[tigOf[v]].dead))) continue; // unplaced reads say nothing
          const expected = placeNext(x, o, x.read);
          const consistent = pv && Math.abs(pv.start - expected.start) < 0.3 * Math.min(lens[v], lens[x.read]) && pv.fwd === expected.fwd;
          if (consistent) continue;
          const allowed = allowedAt(t, (x.start + x.end) / 2);
          if (o.err > allowed) continue;
          // the part of x that overlaps v is the candidate repeat
          const oo = o.a === x.read ? o : flip(o, lens[o.a], lens[o.b]);
          const R = region(oo, lens[x.read], lens[v]);
          const s = x.fwd ? x.start + R.aS : x.start + lens[x.read] - R.aE;
          const e = x.fwd ? x.start + R.aE : x.start + lens[x.read] - R.aS;
          regions.push({ s: s, e: e, err: o.err, alt: v, read: x.read, altIn: pv ? 'same contig, other place' : 'not in this contig' });
        }
      }
      regions.sort((p, q) => p.s - q.s);
      const merged = [];
      for (const r of regions) {
        const last = merged[merged.length - 1];
        if (last && r.s <= last.e) { last.e = Math.max(last.e, r.e); last.n++; last.minErr = Math.min(last.minErr, r.err); }
        else merged.push({ s: r.s, e: r.e, n: 1, minErr: r.err, ex: r });
      }
      const splitAt = [];
      for (const m of merged) {
        if (m.s <= P.spanMargin || m.e >= t.len - P.spanMargin) { m.status = 'at contig end'; continue; }
        const spanner = t.layout.find(x => x.start <= m.s - P.spanMargin && x.end >= m.e + P.spanMargin);
        if (spanner) { m.status = 'spanned'; m.spanner = spanner.read; continue; }
        // is the contig's own overlap here clearly better than the alternative?
        const own = t.edges.filter(e => e.pos >= m.s - 2000 && e.pos <= m.e + 2000).map(e => e.err);
        const ownErr = own.length ? Math.min.apply(null, own) : 0;
        if (m.minErr > ownErr + P.altDelta) { m.status = 'alternative clearly worse'; continue; }
        m.status = 'split'; splitAt.push(m);
      }
      repeats.push({ tig: t.id, regions: merged });
      if (!splitAt.length) { t.regions = merged; finalTigs.push(t); continue; }
      // cut into pieces: before, repeat, after. Each read goes to the piece
      // that holds its midpoint; odd-numbered pieces are the repeat copies.
      const bounds = [];
      for (const m of splitAt) bounds.push(m.s, m.e);
      const pieces = [];
      for (let x = 0; x <= bounds.length; x++) pieces.push({ layout: [], repeat: x % 2 === 1 });
      for (const r of t.layout) {
        const mid = (r.start + r.end) / 2;
        let pi = 0; while (pi < bounds.length && mid >= bounds[pi]) pi++;
        pieces[pi].layout.push(Object.assign({}, r));
      }
      for (const p of pieces) {
        if (!p.layout.length) continue;
        const nt = { id: 1000 + finalTigs.length, layout: p.layout, edges: [], repeat: p.repeat, from: t.id, circular: false };
        const shift = normalise(nt);
        nt.regions = merged.map(m => Object.assign({}, m, { s: m.s - shift, e: m.e - shift })).filter(m => m.e > 0 && m.s < nt.len).map(m => Object.assign(m, { s: Math.max(0, m.s), e: Math.min(nt.len, m.e) }));
        nt.profile = t.profile; finalTigs.push(nt);
      }
    }
    finalTigs.forEach((t, i) => { t.name = 'tig' + String(i + 1).padStart(5, '0'); t.index = i; });
    return {
      cutoff: cutoff, median: med, mad: md, bestErrs: bestErrs,
      allErrs: ovls.map(o => ({ err: o.err, raw: o.errRaw, len: o.len, a: o.a, b: o.b })),
      contained: Array.from(containedIn).filter(x => x >= 0).length,
      suspicious: Array.from(suspicious).reduce((s, x) => s + x, 0), lopsided: Array.from(lopsided).reduce((s, x) => s + x, 0),
      bestEdges: best.map((b, k) => b ? { from: k >> 1, fromEnd: k & 1, to: b.to, toEnd: b.toEnd, err: b.err, len: b.len } : null).filter(Boolean),
      excluded: Array.from(excl2), containedIn: Array.from(containedIn),
      initialTigs: initialTigs, popped: popped, placed: placed.length, unplaced: unplaced, repeats: repeats,
      tigs: finalTigs.map(t => ({ name: t.name, len: t.len, repeat: !!t.repeat, circular: !!t.circular, from: t.from, layout: t.layout, profile: t.profile || [], regions: (t.regions || []).map(m => ({ s: m.s, e: m.e, n: m.n, minErr: m.minErr, status: m.status, spanner: m.spanner })) }))
    };
    function normalise(t) {
      t.layout.sort((p, q) => p.start - q.start);
      const mn = Math.min.apply(null, t.layout.map(x => x.start));
      t.layout.forEach(x => { x.start -= mn; x.end -= mn; });
      if (t.edges) t.edges.forEach(e => { e.pos -= mn; });
      t.len = Math.max.apply(null, t.layout.map(x => x.end));
      return mn;
    }
  }

  // ----------------------------------------------------------- consensus
  // pbdagcon-like: splice a template from the reads along the layout, align
  // every read back to it, and take the majority letter at each position.
  function consensus(reads, tigs, P) {
    const out = [];
    for (const t of tigs) {
      const lay = t.layout.slice().sort((a, b) => a.start - b.start);
      let tpl = '', end = 0;
      for (const x of lay) {
        const s = orient(reads[x.read].seq, x.fwd ? 0 : 1);
        if (x.end <= end) continue;
        const from = Math.max(0, end - x.start);
        tpl += s.slice(from);
        end = x.start + s.length;
      }
      const L = tpl.length;
      const votes = Array.from({ length: L }, () => ({ A: 0, C: 0, G: 0, T: 0, '-': 0 }));
      const ins = new Array(L + 1);
      for (const x of lay) {
        const s = orient(reads[x.read].seq, x.fwd ? 0 : 1);
        const a0 = Math.max(0, x.start), a1 = Math.min(L, x.start + s.length);
        if (a1 - a0 < 100) continue;
        const seg = tpl.slice(a0, a1);
        const sb = s.slice(a0 - x.start, a0 - x.start + (a1 - a0));
        const al = bandAlign(seg, sb, P.bandOvl, true);
        let i = 0, j = 0;
        for (const op of al.ops) {
          if (op === 0) { votes[a0 + i][sb[j]] = (votes[a0 + i][sb[j]] || 0) + 1; i++; j++; }
          else if (op === 1) { votes[a0 + i]['-']++; i++; }
          else { const p = a0 + i; if (!ins[p]) ins[p] = new Map(); ins[p].set(sb[j], (ins[p].get(sb[j]) || 0) + 1); j++; }
        }
      }
      const cs = []; let changed = 0;
      for (let i = 0; i < L; i++) {
        if (ins[i]) { let bi = 0, bc = '', tot = 0; for (const [c, v] of ins[i]) { tot += v; if (v > bi) { bi = v; bc = c; } } const depth = votes[i].A + votes[i].C + votes[i].G + votes[i].T + votes[i]['-']; if (tot * 2 > depth && depth > 0) { cs.push(bc); changed++; } }
        const v = votes[i]; let best = tpl[i], bv = 0;
        for (const ch of ['A', 'C', 'G', 'T', '-']) if (v[ch] > bv) { bv = v[ch]; best = ch; }
        if (best !== tpl[i]) changed++;
        if (best !== '-') cs.push(best);
      }
      out.push({ name: t.name, seq: cs.join(''), templateLen: L, changed: changed, reads: lay.length, repeat: t.repeat, circular: t.circular });
    }
    return out;
  }

  // ---------------------------------------------------------- evaluation
  function nStats(lengths, genomeSize) {
    const s = lengths.slice().sort((a, b) => b - a);
    let acc = 0; const steps = []; let ng50 = 0;
    for (const L of s) { acc += L; steps.push({ len: L, cum: acc }); if (!ng50 && acc >= genomeSize / 2) ng50 = L; }
    const curve = [];
    for (let x = 0; x <= 100; x += 5) {
      let a = 0, v = 0; for (const L of s) { a += L; if (a >= genomeSize * x / 100) { v = L; break; } }
      curve.push([x, v]);
    }
    return { ng50: ng50, steps: steps, curve: curve, total: acc, max: s[0] || 0, n: s.length };
  }

  function evaluate(contigs, records0) {
    if (!records0 || !records0.length) return null;
    // a circular record is searched twice end to end, so contigs that cross its starting point still map
    const records = records0.map(r => ({ seq: r.circular ? r.seq + r.seq : r.seq, circular: r.circular, len: r.seq.length }));
    const k = 15;
    const refIdx = new Map();
    records.forEach((rec, ri) => {
      const km = kmers(rec.seq.toUpperCase(), k);
      for (let i = 0; i < km.n; i++) { const c = km.can[i]; let l = refIdx.get(c); if (!l) { l = []; refIdx.set(c, l); } if (l.length < 4) l.push(ri, km.pos[i], km.isRc[i]); }
    });
    const res = [];
    for (const c of contigs) {
      const km = kmers(c.seq, k);
      const hits = [];
      for (let i = 0; i < km.n; i += 3) {
        const l = refIdx.get(km.can[i]); if (!l || l.length > (records[l[0]].circular ? 6 : 3)) continue;
        const ri = l[0], rp = l[1], rrc = l[2];
        const same = rrc === km.isRc[i];
        hits.push({ ri: ri, rp: rp, cp: km.pos[i], fwd: same });
        if (l.length === 6 && records[ri].circular) hits.pop(), hits.push({ ri: ri, rp: rp, cp: km.pos[i], fwd: same });
      }
      if (hits.length < 5) { res.push({ name: c.name, mapped: false, len: c.seq.length }); continue; }
      const fw = hits.filter(h => h.fwd).length;
      const isF = fw * 2 >= hits.length;
      const hs = hits.filter(h => h.fwd === isF);
      const recCount = new Map(); hs.forEach(h => recCount.set(h.ri, (recCount.get(h.ri) || 0) + 1));
      let ri = 0, bc = -1; for (const [r, ccount] of recCount) if (ccount > bc) { bc = ccount; ri = r; }
      const hr = hs.filter(h => h.ri === ri);
      const diags = hr.map(h => isF ? h.rp - h.cp : h.rp + h.cp);
      const dMed = Math.round(median(diags));
      const main = hr.filter((h, i) => Math.abs(diags[i] - dMed) < 300);
      const other = hr.length - main.length;
      // breakpoints: hits far from the main diagonal, in blocks
      const breakpoints = other > Math.max(5, 0.15 * hr.length) ? 1 : 0;
      const refLen = records[ri].seq.length;
      let rs = isF ? dMed : dMed - c.seq.length;
      rs = Math.max(0, Math.min(refLen - 1, rs));
      const re = Math.min(refLen, rs + c.seq.length);
      let identity = null;
      if (c.seq.length <= 60000) {
        const refSeg = records[ri].seq.slice(rs, re).toUpperCase();
        const q = isF ? c.seq : revcomp(c.seq);
        const al = bandAlign(q, refSeg, 30, false);
        identity = 1 - al.dist / Math.max(1, al.len);
      }
      const L0 = records[ri].len;
      res.push({ name: c.name, mapped: true, rec: ri, refStart: rs % L0, refEnd: records[ri].circular ? (rs % L0) + (re - rs) : re, fwd: isF, len: c.seq.length, identity: identity, breakpoints: breakpoints, hits: main.slice(0, 400).map(h => [h.cp, h.rp]) });
    }
    return res;
  }

  function toGFA(contigs, reads, tigs, ovls, cutoff) {
    const lines = ['H\tVN:Z:1.0'];
    contigs.forEach(c => lines.push('S\t' + c.name + '\t*\tLN:i:' + c.seq.length));
    // links: an overlap between reads at the ends of two different contigs
    const where = new Map();
    tigs.forEach(t => {
      const lay = t.layout.slice().sort((a, b) => a.start - b.start);
      if (!lay.length) return;
      where.set(lay[0].read, { tig: t.name, end: 'start', fwd: lay[0].fwd });
      where.set(lay[lay.length - 1].read, { tig: t.name, end: 'end', fwd: lay[lay.length - 1].fwd });
    });
    const seen = new Set(); const links = [];
    for (const o of ovls) {
      if (o.err > cutoff) continue;
      const A = where.get(o.a), B = where.get(o.b);
      if (!A || !B || A.tig === B.tig) continue;
      const key = [A.tig, B.tig].sort().join('|');
      if (seen.has(key)) continue; seen.add(key);
      const oa = A.end === 'end' ? '+' : '-', ob = B.end === 'start' ? '+' : '-';
      lines.push('L\t' + A.tig + '\t' + oa + '\t' + B.tig + '\t' + ob + '\t' + o.len + 'M');
      links.push({ a: A.tig, b: B.tig, len: o.len });
    }
    return { text: lines.join('\n') + '\n', links: links };
  }

  // -------------------------------------------------------------- exports
  root.CanuLite = {
    makeRng, revcomp, kmers, bandAlign, median, mad, PRESETS,
    simulate, trueOverlap, countKmers, idfFunction, sketchAll, candidatesFromSketches,
    bottomSketches, mashOverlap, correct, seedOverlaps, trim, errorAdjust, bogart, consensus,
    nStats, evaluate, toGFA, flip, region, ovlType
  };
})(typeof self !== 'undefined' ? self : this);
