/*
 * Reading FASTA (and small FASTQ) input in the browser.
 * - pasted text or small files are parsed directly
 * - large files (a whole Drosophila or human chromosome, even a whole genome)
 *   are streamed once to build an index, then only the chosen region is read
 * - .gz files are decompressed on the fly with the browser's DecompressionStream
 */
(function (root) {
  'use strict';

  function parseText(text) {
    const recs = [];
    const lines = text.split(/\r?\n/);
    let i = 0;
    while (i < lines.length && !lines[i].trim()) i++;
    if (i < lines.length && lines[i][0] === '@') {
      // FASTQ: 4 lines per record
      for (; i + 1 < lines.length; i += 4) {
        if (!lines[i] || lines[i][0] !== '@') { i -= 3; continue; }
        recs.push({ name: lines[i].slice(1).trim().split(/\s+/)[0] || ('read' + recs.length), seq: lines[i + 1].trim() });
      }
      return recs;
    }
    let cur = null, parts = [];
    for (; i < lines.length; i++) {
      const l = lines[i];
      if (!l) continue;
      if (l[0] === '>') {
        if (cur) { cur.seq = parts.join(''); recs.push(cur); }
        cur = { name: l.slice(1).trim().split(/\s+/)[0] || ('seq' + (recs.length + 1)), desc: l.slice(1).trim() };
        parts = [];
      } else if (l[0] !== ';') {
        if (!cur) cur = { name: 'pasted_sequence', desc: '' };
        parts.push(l.replace(/[^A-Za-z]/g, ''));
      }
    }
    if (cur) { cur.seq = parts.join(''); recs.push(cur); }
    return recs;
  }

  function textStream(file, counter) {
    let s = file.stream();
    if (counter) s = s.pipeThrough(new TransformStream({ transform(chunk, ctl) { counter.bytes += chunk.byteLength; ctl.enqueue(chunk); } }));
    if (/\.gz$/i.test(file.name)) {
      if (typeof DecompressionStream === 'undefined') throw new Error('This browser cannot unpack .gz files. Unzip the file first (for example with 7-Zip or "gunzip").');
      s = s.pipeThrough(new DecompressionStream('gzip'));
    }
    return s.pipeThrough(new TextDecoderStream()).getReader();
  }

  // One pass over the file: names, lengths, and where each sequence starts.
  async function indexFile(file, onProgress, maxRecords) {
    maxRecords = maxRecords || 200000;
    const gz = /\.gz$/i.test(file.name);
    const counter = { bytes: 0 };
    const reader = textStream(file, counter);
    const recs = [];
    let cur = null, carry = '', pos = 0, totalSeq = 0, more = 0, fastq = false, lastReport = 0;
    function line(l) {
      const len = l.length + 1;
      if (l.charCodeAt(0) === 62) { // '>'
        if (recs.length >= maxRecords) { more++; cur = null; pos += len; return; }
        const head = l.slice(1).replace(/\r$/, '').trim();
        cur = { name: head.split(/\s+/)[0] || ('seq' + (recs.length + 1)), desc: head, len: 0, offset: pos + len, lineWidth: 0, eol: l.endsWith('\r') ? 2 : 1, uniform: true, shortSeen: false };
        recs.push(cur);
      } else if (cur) {
        const w = l.endsWith('\r') ? l.length - 1 : l.length;
        if (w > 0) {
          if (!cur.lineWidth) cur.lineWidth = w;
          else if (cur.shortSeen) cur.uniform = false;
          if (w !== cur.lineWidth) cur.shortSeen = true;
          cur.len += w; totalSeq += w;
        }
      } else if (pos === 0 && l[0] === '@') fastq = true;
      pos += len;
    }
    for (;;) {
      const r = await reader.read();
      if (r.done) break;
      const text = carry + r.value;
      let start = 0, nl;
      while ((nl = text.indexOf('\n', start)) >= 0) { line(text.slice(start, nl)); start = nl + 1; }
      carry = text.slice(start);
      if (fastq) { reader.cancel(); throw new Error('This looks like a FASTQ file. Large FASTQ files are not supported here; paste a few hundred reads instead, or convert to FASTA.'); }
      if (onProgress && counter.bytes - lastReport > 4e6) { lastReport = counter.bytes; onProgress(counter.bytes / file.size, recs.length, totalSeq); }
    }
    if (carry) line(carry);
    recs.forEach(r => { delete r.shortSeen; });
    return { file: file, gz: gz, records: recs, moreRecords: more, totalSeq: totalSeq };
  }

  // Read letters [start, start+len) of one record.
  async function extract(index, recIdx, start, len, onProgress) {
    const rec = index.records[recIdx];
    start = Math.max(0, Math.min(start, rec.len - 1));
    len = Math.max(1, Math.min(len, rec.len - start));
    if (!index.gz && rec.uniform && rec.lineWidth) {
      const lw = rec.lineWidth, eol = rec.eol;
      const b0 = rec.offset + Math.floor(start / lw) * (lw + eol) + (start % lw);
      const blen = len + (Math.ceil(len / lw) + 2) * eol + lw;
      const text = await index.file.slice(b0, b0 + blen).text();
      return text.replace(/[\r\n]/g, '').slice(0, len);
    }
    // compressed or irregular file: stream again up to the region
    const counter = { bytes: 0 };
    const reader = textStream(index.file, counter);
    let carry = '', inRec = false, seen = 0, out = [], got = 0, recNo = -1, lastReport = 0;
    outer: for (;;) {
      const r = await reader.read();
      if (r.done) break;
      const text = carry + r.value;
      let s = 0, nl;
      while ((nl = text.indexOf('\n', s)) >= 0) {
        let l = text.slice(s, nl); s = nl + 1;
        if (l.charCodeAt(0) === 62) { recNo++; if (inRec) break outer; inRec = recNo === recIdx; continue; }
        if (!inRec) continue;
        if (l.endsWith('\r')) l = l.slice(0, -1);
        const e = seen + l.length;
        if (e > start) { const piece = l.slice(Math.max(0, start - seen), Math.min(l.length, start + len - seen)); out.push(piece); got += piece.length; }
        seen = e;
        if (got >= len) break outer;
      }
      carry = text.slice(s);
      if (onProgress && counter.bytes - lastReport > 4e6) { lastReport = counter.bytes; onProgress(counter.bytes / index.file.size); }
    }
    try { reader.cancel(); } catch (e) { /* ignore */ }
    return out.join('');
  }

  // Collect whole records (for files that hold reads, not a genome).
  async function collectRecords(file, maxBases, onProgress) {
    if (file.size < 40e6 && !/\.gz$/i.test(file.name)) {
      const recs = parseText(await file.text());
      const out = []; let b = 0; for (const r of recs) { if (b >= maxBases) break; out.push(r); b += r.seq.length; }
      return out;
    }
    const reader = textStream(file, null);
    const out = []; let cur = null, parts = [], b = 0, carry = '';
    outer: for (;;) {
      const r = await reader.read();
      if (r.done) break;
      const text = carry + r.value;
      let s = 0, nl;
      while ((nl = text.indexOf('\n', s)) >= 0) {
        const l = text.slice(s, nl).replace(/\r$/, ''); s = nl + 1;
        if (l[0] === '>') { if (cur) { cur.seq = parts.join(''); out.push(cur); b += cur.seq.length; if (b >= maxBases) break outer; } cur = { name: l.slice(1).trim().split(/\s+/)[0] }; parts = []; }
        else if (cur) parts.push(l);
      }
      carry = text.slice(s);
    }
    try { reader.cancel(); } catch (e) { /* ignore */ }
    if (cur && b < maxBases && parts.length) { cur.seq = parts.join(''); out.push(cur); }
    return out;
  }

  function composition(seq) {
    let gc = 0, n = 0, low = 0, acgt = 0;
    for (let i = 0; i < seq.length; i++) {
      const c = seq.charCodeAt(i);
      if (c >= 97) low++;
      const u = c & 0xDF;
      if (u === 71 || u === 67) { gc++; acgt++; } else if (u === 65 || u === 84) acgt++; else n++;
    }
    return { len: seq.length, gc: acgt ? gc / acgt : 0, nFrac: seq.length ? n / seq.length : 0, lowerFrac: seq.length ? low / seq.length : 0 };
  }

  root.Fasta = { parseText: parseText, indexFile: indexFile, extract: extract, collectRecords: collectRecords, composition: composition };
})(typeof self !== 'undefined' ? self : this);
