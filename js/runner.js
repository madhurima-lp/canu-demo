/*
 * Runs canu-lite one stage at a time and packages each stage's results for
 * drawing. Used inside the Web Worker, or on the main page if workers are
 * unavailable (for example when the page is opened straight from disk).
 */
(function (root) {
  'use strict';
  const C = root.CanuLite;

  const STAGES = [
    'Sequencing (simulated reads)',
    'Counting k-mers and tf-idf weights',
    'MinHash sketches: finding candidate overlaps',
    'Second-stage filter: Mash overlap estimates',
    'Read correction',
    'Read trimming',
    'Overlaps for assembly and error adjustment',
    'Bogart: error cutoff and best overlap graph',
    'Bogart: contigs, placement, bubbles and repeat splitting',
    'Consensus, outputs and evaluation'
  ];

  function defaults() {
    return {
      seed: 7, preset: 'pacbio', coverage: 20, meanLen: 3000, sdLen: 1500, minLen: 400,
      chimeraRate: 0.01, hairpinRate: 0.01, bothStrands: true,
      k: 12, sketchSize: 192, minShared: 2, a: 0.9, idfMax: 3, topFrac: 0.005,
      fixedMult: 2, compareFixed: true,
      bottomSize: 900, minSharedB: 3, minOverlap: 500, maxMashErr: 0.45,
      corOutCoverage: 40, minSupport: 4, band: 15, minReadLen: 500,
      kOvl: 14, minSeeds: 4, bandOvl: 10, maxOvlErr: 0.2,
      trimErr: 0.1, minDepth: 2, spanMargin: 100,
      initErr: 0.12, madMult: 6, minCutoff: 0.005, lopsided: 0.5, profileWin: 1000,
      bubbleMinReads: 3, altDelta: 0.01, genomeSize: 0
    };
  }

  function create(post) {
    let S = null;
    function progress(t) { post({ type: 'progress', text: t }); }

    function truthPairs(reads, recs, minOvl) {
      const set = new Set();
      if (!recs) return set;
      for (let i = 0; i < reads.length; i++) for (let j = i + 1; j < reads.length; j++) {
        if (C.trueOverlap(reads[i].truth, reads[j].truth, recs) >= minOvl) set.add(i * 100000 + j);
      }
      return set;
    }
    function score(pairs, truth, reads, highCopy) {
      let tp = 0, fp = 0, hcTrue = 0, hcFound = 0;
      const found = new Set();
      for (const p of pairs) { const key = p.a * 100000 + p.b; found.add(key); if (truth.has(key)) tp++; else fp++; }
      for (const key of truth) {
        const a = Math.floor(key / 100000), b = key % 100000;
        if (highCopy && highCopy.has(reads[a].truth.rec) && highCopy.has(reads[b].truth.rec)) { hcTrue++; if (found.has(key)) hcFound++; }
      }
      return {
        found: pairs.length, tp: tp, fp: fp, trueTotal: truth.size,
        sensitivity: truth.size ? tp / truth.size : null, ppv: pairs.length ? tp / pairs.length : null,
        hcSensitivity: hcTrue ? hcFound / hcTrue : null, hcTrue: hcTrue
      };
    }

    const run = [
      // 0: sequencing
      function () {
        let reads, info;
        if (S.userReads) {
          reads = S.userReads.map((r, i) => ({ id: i, name: r.name, seq: r.seq.toUpperCase().replace(/[^ACGT]/g, ''), truth: null }));
          reads = reads.filter(r => r.seq.length >= S.P.minLen); reads.forEach((r, i) => { r.id = i; });
          info = { bases: reads.reduce((s, r) => s + r.seq.length, 0), genomeSize: S.P.genomeSize, model: null };
          S.recs = null;
        } else {
          const sim = C.simulate(S.records, S.P);
          reads = sim.reads; info = sim; S.recs = S.records.map(r => ({ name: r.name, seq: r.seq.toUpperCase(), circular: !!r.circular, copy: r.copy || 1 }));
          S.P.genomeSize = sim.genomeSize;
        }
        S.reads = reads;
        S.P.coverageEst = info.bases / Math.max(1, S.P.genomeSize);
        S.P.C = Math.max(2, Math.round(S.userReads ? S.P.coverageEst : S.P.coverage));
        S.highCopy = new Set((S.records || []).map((r, i) => (r.copy || 1) > 1 ? i : -1).filter(i => i >= 0));
        // coverage tracks per record
        const tracks = [];
        if (S.recs) S.recs.forEach((rec, ri) => {
          const L = rec.seq.length, nb = Math.min(400, L), bs = L / nb, d = new Array(nb).fill(0);
          for (const r of reads) {
            const t = r.truth; if (t.rec !== ri) continue;
            for (let x = 0; x < nb; x++) {
              const c = (x + 0.5) * bs;
              if ((c >= t.start && c < t.end) || (rec.circular && c + L >= t.start && c + L < t.end)) d[x]++;
            }
          }
          tracks.push({ name: rec.name, len: L, depth: d });
        });
        const ex = reads.find(r => r.truth && r.truth.kind === 'normal' && r.truth.strand > 0) || null;
        return {
          n: reads.length, bases: info.bases, genomeSize: S.P.genomeSize, coverage: S.P.coverageEst, C: S.P.C,
          model: info.model, presetKey: S.P.preset,
          reads: reads.map(r => ({ id: r.id, len: r.seq.length, err: r.errRate, truth: r.truth })),
          records: S.recs ? S.recs.map(r => ({ name: r.name, len: r.seq.length, copy: r.copy, circular: r.circular })) : null,
          tracks: tracks, readsN50: C.nStats(reads.map(r => r.seq.length), info.bases).ng50,
          example: ex ? { truth: ex.showTruth, ops: ex.showOps, read: ex.seq.slice(0, 140), err: ex.errRate } : null,
          readsFasta: reads.slice(0, 3000).map(r => '>' + r.name + (r.truth ? ' rec=' + r.truth.rec + ' start=' + r.truth.start + ' strand=' + (r.truth.strand > 0 ? '+' : '-') + ' kind=' + r.truth.kind : '') + '\n' + r.seq).join('\n') + '\n'
        };
      },
      // 1: k-mer counting
      function () {
        const K = C.countKmers(S.reads, S.P.k, S.P.topFrac);
        S.K = K;
        // fixed threshold: a multiple of the typical count of k-mers seen at least twice
        const multi = []; for (const [f, c] of K.spectrum) if (f >= 2) for (let i = 0; i < Math.min(c, 2000); i++) multi.push(f);
        const typical = Math.max(2, C.median(multi));
        S.P.fixedThreshold = Math.max(3, Math.round(typical * S.P.fixedMult));
        const idf = C.idfFunction(K.fmax, K.topCut, S.P.a, S.P.idfMax);
        const curve = []; for (let f = 1; f <= K.fmax; f = Math.max(f + 1, Math.round(f * 1.15))) curve.push([f, idf(f)]);
        curve.push([K.fmax, idf(K.fmax)]);
        const top = Array.from(K.counts.entries()).sort((a, b) => b[1] - a[1]).slice(0, 8).map(([q, f]) => ({ kmer: decode(q, S.P.k), f: f, w: idf(f) }));
        return { k: S.P.k, distinct: K.distinct, fmax: K.fmax, topCut: K.topCut, nTop: K.nTop, spectrum: K.spectrum, curve: curve, fixedThreshold: S.P.fixedThreshold, typical: typical, top: top, a: S.P.a, idfMax: S.P.idfMax, topFrac: S.P.topFrac };
      },
      // 2: MinHash candidates
      function () {
        progress('Building weighted (tf-idf) sketches');
        const skW = C.sketchAll(S.reads, S.K, S.P, 'tfidf');
        const candW = C.candidatesFromSketches(skW, S.P.minShared);
        S.truth = truthPairs(S.reads, S.recs, S.P.minOverlap);
        S.candW = candW;
        const out = { sketchSize: S.P.sketchSize, minShared: S.P.minShared, n: S.reads.length, hasTruth: !!S.recs };
        out.tfidf = score(candW, S.truth, S.reads, S.highCopy);
        out.tfidfPairs = candW.slice(0, 20000).map(p => [p.a, p.b, S.truth.has(p.a * 100000 + p.b) ? 1 : 0, p.shared]);
        if (S.P.compareFixed) {
          progress('Building fixed-threshold sketches for comparison');
          const skF = C.sketchAll(S.reads, S.K, S.P, 'fixed');
          const candF = C.candidatesFromSketches(skF, S.P.minShared);
          out.fixed = score(candF, S.truth, S.reads, S.highCopy);
          out.fixedPairs = candF.slice(0, 20000).map(p => [p.a, p.b, S.truth.has(p.a * 100000 + p.b) ? 1 : 0, p.shared]);
          out.fixedThreshold = S.P.fixedThreshold;
        }
        out.truePairs = Array.from(S.truth).slice(0, 30000).map(k => [Math.floor(k / 100000), k % 100000]);
        out.highCopy = Array.from(S.highCopy);
        // worked example: one truly overlapping pair
        let ex = null;
        for (const p of candW) if (S.truth.has(p.a * 100000 + p.b) || !S.recs) { ex = p; break; }
        if (ex) {
          const A = skW[ex.a], B = skW[ex.b];
          const match = []; for (let i = 0; i < A.length; i++) if (A[i] === B[i] && A[i] < 4294967296) match.push(i);
          const ka = new Set(S.K.perRead[ex.a].can), kb = new Set(S.K.perRead[ex.b].can);
          let inter = 0; for (const x of ka) if (kb.has(x)) inter++;
          out.example = { a: ex.a, b: ex.b, lenA: S.reads[ex.a].seq.length, lenB: S.reads[ex.b].seq.length, slots: A.length, match: match, estJ: match.length / A.length, trueJ: inter / (ka.size + kb.size - inter), kmersA: ka.size, kmersB: kb.size, shared: inter };
        }
        return out;
      },
      // 3: Mash second stage
      function () {
        progress('Bottom sketches');
        const BS = C.bottomSketches(S.reads, S.K, S.P.bottomSize);
        const ovls = [];
        let i = 0;
        for (const p of S.candW) {
          if (++i % 500 === 0) progress('Estimating overlap ' + i + ' of ' + S.candW.length);
          const o = C.mashOverlap(BS[p.a], BS[p.b], S.reads[p.a].seq.length, S.reads[p.b].seq.length, S.P.k, S.P);
          if (!o) continue;
          o.a = p.a; o.b = p.b; ovls.push(o);
        }
        S.mhap = ovls;
        const sc = score(ovls, S.truth, S.reads, S.highCopy);
        let trueLenErr = [];
        if (S.recs) for (const o of ovls) { const tl = C.trueOverlap(S.reads[o.a].truth, S.reads[o.b].truth, S.recs); if (tl > 0) trueLenErr.push([tl, o.len]); }
        return {
          kept: ovls.length, candidates: S.candW.length, score: sc, bottomSize: S.P.bottomSize,
          ovls: ovls.slice(0, 20000).map(o => [o.a, o.b, o.len, o.err, S.truth.has(o.a * 100000 + o.b) ? 1 : 0, o.ori]),
          lenCompare: trueLenErr.slice(0, 3000),
          readErr: S.reads.map(r => r.errRate || 0)
        };
      },
      // 4: correction
      function () {
        const res = C.correct(S.reads, S.mhap, S.P, progress);
        S.corrected = res.corrected;
        // accuracy before/after against the true sequence, on a sample
        const acc = [];
        if (S.recs) {
          const sample = res.corrected.filter((c, i) => i % Math.max(1, Math.floor(res.corrected.length / 40)) === 0).slice(0, 40);
          for (const c of sample) {
            const t = c.truth; const rec = S.recs[t.rec]; if (!rec || t.kind !== 'normal') continue;
            const full = rec.circular ? rec.seq + rec.seq : rec.seq; const ref = full.slice(Math.max(0, t.start), Math.min(full.length, t.end));
            const q = t.strand > 0 ? c.seq : C.revcomp(c.seq);
            if (Math.abs(ref.length - q.length) > 0.3 * ref.length) continue;
            const al = C.bandAlign(q, ref, 120, false);
            acc.push({ before: S.reads[c.parent].errRate, after: al.dist / Math.max(1, al.len) });
          }
        }
        const ex = res.example;
        let exOut = null;
        if (ex.read >= 0) {
          // choose a window with interesting disagreement
          const L = ex.len; let wS = Math.max(0, Math.floor(L / 2) - 30);
          const rows = ex.pile.slice(0, 14).map(p => {
            const m = new Map(); for (const [pos, ch] of p.row) if (pos >= wS - 1 && pos < wS + 60) { const key = Math.ceil(pos); const prev = m.get(pos); m.set(pos, prev ? prev + ch : ch); }
            return { other: p.other, err: p.err, cells: Array.from(m.entries()) };
          });
          const t = S.reads[ex.read].truth;
          let truthWin = null;
          if (S.recs && t && t.kind === 'normal') {
            const rec = S.recs[t.rec]; const sc = (t.end - t.start) / L;
            const g0 = t.strand > 0 ? t.start + Math.round(wS * sc) : t.end - Math.round((wS + 60) * sc);
            truthWin = rec.seq.slice(Math.max(0, g0 - 3), g0 + 66);
            if (t.strand < 0) truthWin = C.revcomp(truthWin);
          }
          exOut = { read: ex.read, len: L, window: wS, original: ex.original.slice(wS, wS + 60), majority: ex.majority.slice(wS, wS + 60), rows: rows, cover: ex.cover.filter((x, i) => i % Math.max(1, Math.floor(L / 300)) === 0), pieces: ex.consensus, evidence: ex.evidence, truth: truthWin };
        }
        const kept = res.evStats.map(e => e.kept), offered = res.evStats.map(e => e.offered);
        return {
          corrected: res.corrected.length, input: S.reads.length, chosen: res.chosen, splits: res.splits, C: S.P.C,
          bases: res.corrected.reduce((s, c) => s + c.seq.length, 0), acc: acc, example: exOut,
          meanOffered: avg(offered), meanKept: avg(kept), minSupport: S.P.minSupport,
          pieces: res.corrected.map(c => ({ parent: c.parent, from: c.from, to: c.to, len: c.seq.length }))
        };
      },
      // 5: trimming
      function () {
        progress('Overlapping corrected reads');
        const ovl = C.seedOverlaps(S.corrected, S.P, progress, false);
        const res = C.trim(S.corrected, ovl, S.P);
        S.trimmed = res.trimmed;
        // detection accuracy against truth
        let chimTrue = 0, chimHit = 0, hairTrue = 0, hairHit = 0, falseFlags = 0;
        res.info.forEach(inf => {
          const parent = S.corrected[inf.id].parent; const k = S.reads[parent].truth ? S.reads[parent].truth.kind : null;
          if (k === 'chimera') { chimTrue++; if (inf.chimera != null || inf.trimE - inf.trimS < 0.8 * inf.len) chimHit++; }
          if (k === 'hairpin') { hairTrue++; if (inf.hairpin != null || inf.trimE - inf.trimS < 0.8 * inf.len) hairHit++; }
          if (k === 'normal' && (inf.chimera != null || inf.hairpin != null)) falseFlags++;
          inf.kind = k;
        });
        const interesting = res.info.filter(x => x.chimera != null || x.hairpin != null || (x.kind && x.kind !== 'normal'));
        const normal = res.info.filter(x => !(x.chimera != null || x.hairpin != null || (x.kind && x.kind !== 'normal')));
        const show = interesting.slice(0, 8).concat(normal.slice(0, Math.max(4, 12 - interesting.length)));
        return {
          input: S.corrected.length, output: res.trimmed.length, overlaps: ovl.length, chimeras: res.chimeras, hairpins: res.hairpins,
          removed: res.removed, dropped: res.dropped, minDepth: S.P.minDepth, trimErr: S.P.trimErr,
          show: show, truthStats: S.recs ? { chimTrue: chimTrue, chimHit: chimHit, hairTrue: hairTrue, hairHit: hairHit, falseFlags: falseFlags } : null
        };
      },
      // 6: overlaps for assembly + overlap error adjustment
      function () {
        progress('Overlapping trimmed reads (with alignment)');
        const ovl = C.seedOverlaps(S.trimmed, S.P, progress, true);
        progress('Error adjustment: voting on every letter');
        const adj = C.errorAdjust(S.trimmed, ovl);
        S.ovl = ovl;
        let truthFlag = null;
        if (S.recs) truthFlag = ovl.map(o => C.trueOverlap(S.trimmed[o.a].truth, S.trimmed[o.b].truth, S.recs) > 0.5 * o.len ? 1 : 0);
        return { overlaps: ovl.length, flaggedLetters: adj.flaggedLetters, reads: S.trimmed.length, list: ovl.slice(0, 20000).map((o, i) => [o.errRaw, o.err, o.len, truthFlag ? truthFlag[i] : -1]) };
      },
      // 7: Bogart part 1
      function () {
        progress('Building the best overlap graph');
        const B = C.bogart(S.trimmed, S.ovl, S.P);
        S.B = B;
        return {
          cutoff: B.cutoff, median: B.median, mad: B.mad, madMult: S.P.madMult, bestErrs: B.bestErrs,
          allErrs: B.allErrs.map(x => x.err), contained: B.contained, suspicious: B.suspicious, lopsided: B.lopsided,
          bestEdges: B.bestEdges, excluded: B.excluded, containedIn: B.containedIn, initialTigs: B.initialTigs,
          reads: S.trimmed.map(r => ({ len: r.seq.length, truth: r.truth })), records: S.recs ? S.recs.map(r => ({ name: r.name, len: r.seq.length })) : null
        };
      },
      // 8: Bogart part 2
      function () {
        const B = S.B;
        return {
          tigs: B.tigs.map(t => ({ name: t.name, len: t.len, repeat: t.repeat, circular: t.circular, profile: t.profile, regions: t.regions, layout: t.layout.map(x => ({ read: x.read, start: x.start, end: x.end, fwd: x.fwd, kind: x.kind, truth: S.trimmed[x.read].truth })) })),
          repeats: B.repeats.map(r => ({ tig: r.tig, regions: r.regions.map(m => ({ s: m.s, e: m.e, n: m.n, minErr: m.minErr, status: m.status, spanner: m.spanner })) })), placed: B.placed, unplaced: B.unplaced.slice(0, 200), unplacedN: B.unplaced.length, popped: B.popped,
          initialTigs: B.initialTigs.length, cutoff: B.cutoff
        };
      },
      // 9: consensus + evaluation
      function () {
        progress('Computing consensus for each contig');
        const cons = C.consensus(S.trimmed, S.B.tigs, S.P);
        const gfa = C.toGFA(cons, S.trimmed, S.B.tigs, S.ovl, S.B.cutoff);
        const gs = S.P.genomeSize || cons.reduce((s, c) => s + c.seq.length, 0);
        const ns = C.nStats(cons.map(c => c.seq.length), gs);
        progress('Comparing contigs with the reference');
        const ev = S.recs ? C.evaluate(cons, S.recs) : null;
        return {
          contigs: cons.map(c => ({ name: c.name, len: c.seq.length, reads: c.reads, changed: c.changed, repeat: c.repeat, circular: c.circular })),
          fasta: cons.map(c => '>' + c.name + ' len=' + c.seq.length + ' reads=' + c.reads + (c.repeat ? ' suggestRepeat=yes' : '') + (c.circular ? ' suggestCircular=yes' : '') + '\n' + wrap(c.seq)).join('\n') + '\n',
          gfa: gfa.text, links: gfa.links, nstats: ns, genomeSize: gs, eval: ev,
          records: S.recs ? S.recs.map(r => ({ name: r.name, len: r.seq.length })) : null,
          unassembled: S.B.unplaced.length
        };
      }
    ];

    return {
      stages: STAGES,
      init: function (msg) {
        S = { P: Object.assign(defaults(), msg.params || {}), records: msg.records || null, userReads: msg.reads || null, done: -1 };
        post({ type: 'ready', stages: STAGES });
      },
      step: function (n) {
        if (!S) throw new Error('Not initialised');
        if (n !== S.done + 1) throw new Error('Run the steps in order');
        const t0 = Date.now();
        const data = run[n]();
        S.done = n;
        post({ type: 'result', step: n, data: data, ms: Date.now() - t0 });
      }
    };
  }

  function avg(a) { return a.length ? a.reduce((s, x) => s + x, 0) / a.length : 0; }
  function wrap(s) { return s.replace(/(.{80})/g, '$1\n').replace(/\n$/, ''); }
  function decode(q, k) { let s = ''; for (let i = k - 1; i >= 0; i--) s += 'ACGT'[(q >>> (2 * i)) & 3]; return s; }

  root.CanuRunner = { create: create, defaults: defaults, STAGES: STAGES };
})(typeof self !== 'undefined' ? self : this);
