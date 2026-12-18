/*
 * A small made-up genome for the lab: one "chromosome" with a repeated
 * element in three copies (nearly identical, 4% different, 12% different)
 * and a small "plasmid" present in three copies per cell, like the anthrax
 * plasmid test in the Canu paper. Real plasmids are circular; here it is a
 * straight piece to keep the demo simple.
 */
(function (root) {
  'use strict';
  function makeDemoGenome(seed) {
    const C = root.CanuLite;
    const r = C.makeRng(seed || 11);
    const pick = gc => { const x = r(); return x < gc / 2 ? 'G' : x < gc ? 'C' : x < gc + (1 - gc) / 2 ? 'A' : 'T'; };
    const rand = (n, gc) => { let s = ''; for (let i = 0; i < n; i++) s += pick(gc); return s; };
    const mutate = (s, rate) => s.split('').map(c => r() < rate ? 'ACGT'[(r() * 4) | 0] : c).join('');
    const rep = rand(2500, 0.38);
    const copies = [rep, mutate(rep, 0.04), mutate(rep, 0.12)];
    const parts = []; const notes = [];
    let pos = 0;
    const seg = n => { const s = rand(n, 0.42); parts.push(s); pos += s.length; };
    seg(3500);
    copies.forEach((c, i) => { notes.push({ start: pos, end: pos + c.length, label: 'repeat copy ' + (i + 1) + (i === 0 ? ' (original)' : i === 1 ? ' (4% different)' : ' (12% different)') }); parts.push(c.toLowerCase()); pos += c.length; seg(i === 2 ? 3000 : 3200); });
    const chrom = parts.join('');
    const plasmid = rand(8000, 0.35);
    return {
      records: [
        { name: 'demo_chromosome', seq: chrom, circular: false, copy: 1, notes: notes },
        { name: 'demo_plasmid', seq: plasmid, circular: false, copy: 3, notes: [] }
      ]
    };
  }
  root.CanuDemo = { makeDemoGenome: makeDemoGenome };
})(typeof self !== 'undefined' ? self : this);
