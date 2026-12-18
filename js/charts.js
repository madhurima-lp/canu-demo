/* Small canvas chart helpers with hover tooltips. Colours come from CSS variables. */
(function (root) {
  'use strict';
  const tipEl = () => document.getElementById('tip');
  function css(name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim() || '#888'; }
  function alpha(hex, a) {
    const h = hex.replace('#', '');
    if (h.length !== 6) return hex;
    const r = parseInt(h.slice(0, 2), 16), g = parseInt(h.slice(2, 4), 16), b = parseInt(h.slice(4, 6), 16);
    return 'rgba(' + r + ',' + g + ',' + b + ',' + a + ')';
  }

  function make(parent, height) {
    const wrap = document.createElement('div');
    wrap.style.position = 'relative';
    const cv = document.createElement('canvas');
    wrap.appendChild(cv); parent.appendChild(wrap);
    const W = Math.max(280, parent.clientWidth || 600), H = height;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    cv.style.height = H + 'px';
    const ctx = cv.getContext('2d');
    ctx.scale(dpr, dpr);
    ctx.font = '12px ' + css('--sans');
    ctx.textBaseline = 'middle';
    const c = { el: cv, ctx: ctx, W: W, H: H, hits: [] };
    c.hit = function (x, y, w, h, html) { c.hits.push({ x: x, y: y, w: w, h: h, html: html }); };
    cv.addEventListener('mousemove', function (e) {
      const r = cv.getBoundingClientRect();
      const x = e.clientX - r.left, y = e.clientY - r.top;
      let found = null;
      for (let i = c.hits.length - 1; i >= 0; i--) { const h = c.hits[i]; if (x >= h.x - 3 && x <= h.x + h.w + 3 && y >= h.y - 3 && y <= h.y + h.h + 3) { found = h; break; } }
      const t = tipEl();
      if (!found) { t.style.display = 'none'; return; }
      t.innerHTML = found.html; t.style.display = 'block';
      const tw = t.offsetWidth, th = t.offsetHeight;
      let left = e.clientX + 14, top = e.clientY + 14;
      if (left + tw > window.innerWidth - 8) left = e.clientX - tw - 14;
      if (top + th > window.innerHeight - 8) top = e.clientY - th - 14;
      t.style.left = left + 'px'; t.style.top = top + 'px';
    });
    cv.addEventListener('mouseleave', function () { tipEl().style.display = 'none'; });
    return c;
  }

  function linear(d0, d1, r0, r1) { const s = d1 === d0 ? 0 : (r1 - r0) / (d1 - d0); const f = v => r0 + (v - d0) * s; f.d = [d0, d1]; f.r = [r0, r1]; return f; }
  function log(d0, d1, r0, r1) { const l0 = Math.log10(Math.max(d0, 1e-9)), l1 = Math.log10(Math.max(d1, 1e-9)); const f = v => r0 + (Math.log10(Math.max(v, d0)) - l0) / Math.max(1e-9, l1 - l0) * (r1 - r0); f.d = [d0, d1]; f.r = [r0, r1]; f.log = true; return f; }
  function ticks(min, max, n) {
    if (max <= min) return [min];
    const span = max - min, step0 = span / Math.max(1, n), mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const err = step0 / mag;
    const step = (err >= 7 ? 10 : err >= 3 ? 5 : err >= 1.5 ? 2 : 1) * mag;
    const out = []; for (let v = Math.ceil(min / step) * step; v <= max + step * 1e-9; v += step) out.push(+v.toFixed(10));
    return out;
  }
  function logTicks(min, max) { const out = []; for (let p = Math.floor(Math.log10(Math.max(min, 1e-9))); p <= Math.ceil(Math.log10(max)); p++) { const v = Math.pow(10, p); if (v >= min * 0.999 && v <= max * 1.001) out.push(v); } return out; }
  function fmt(v) {
    const a = Math.abs(v);
    if (a >= 1e6) return (v / 1e6).toFixed(a >= 1e7 ? 0 : 1) + 'M';
    if (a >= 1e4) return (v / 1e3).toFixed(0) + 'k';
    if (a >= 1000) return (v / 1e3).toFixed(1) + 'k';
    if (a === 0) return '0';
    if (a < 0.01) return v.toExponential(0);
    if (a < 1) return +v.toFixed(3) + '';
    return +v.toFixed(1) + '';
  }
  function pct(v, d) { return (v * 100).toFixed(d == null ? 1 : d) + '%'; }

  // box: {l, t, r, b} plot area inside the canvas
  function axes(c, box, xs, ys, o) {
    o = o || {};
    const ctx = c.ctx;
    ctx.save();
    ctx.strokeStyle = css('--grid'); ctx.lineWidth = 1; ctx.fillStyle = css('--text-secondary'); ctx.font = '11px ' + css('--sans');
    const yt = ys.log ? logTicks(ys.d[0], ys.d[1]) : ticks(ys.d[0], ys.d[1], o.yTicks || 4);
    ctx.textAlign = 'right';
    for (const v of yt) { const y = Math.round(ys(v)) + 0.5; if (!o.noYGrid) { ctx.beginPath(); ctx.moveTo(box.l, y); ctx.lineTo(box.r, y); ctx.stroke(); } ctx.fillText(o.yFmt ? o.yFmt(v) : fmt(v), box.l - 6, y); }
    const xt = o.xTickValues || (xs.log ? logTicks(xs.d[0], xs.d[1]) : ticks(xs.d[0], xs.d[1], o.xTicks || 6));
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    for (const v of xt) { const x = xs(v); if (x < box.l - 1 || x > box.r + 1) continue; ctx.fillText(o.xFmt ? o.xFmt(v) : fmt(v), x, box.b + 5); }
    ctx.strokeStyle = css('--axis'); ctx.beginPath(); ctx.moveTo(box.l, box.b + 0.5); ctx.lineTo(box.r, box.b + 0.5); ctx.stroke();
    if (o.xLabel) { ctx.fillStyle = css('--text-secondary'); ctx.fillText(o.xLabel, (box.l + box.r) / 2, box.b + 20); }
    if (o.yLabel) { ctx.save(); ctx.translate(12, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(o.yLabel, 0, 0); ctx.restore(); }
    ctx.restore();
  }

  function roundTop(ctx, x, y, w, h, r) {
    r = Math.min(r, w / 2, Math.abs(h));
    ctx.beginPath();
    ctx.moveTo(x, y + h); ctx.lineTo(x, y + r); ctx.quadraticCurveTo(x, y, x + r, y);
    ctx.lineTo(x + w - r, y); ctx.quadraticCurveTo(x + w, y, x + w, y + r); ctx.lineTo(x + w, y + h); ctx.closePath();
  }

  // Histogram with one or more series side by side.
  // opts: {bins:[edges...], series:[{name, color, values:[...]}], logY, xLabel, yLabel, markers:[{x, label, color, dash}], band:{x0,x1,label}, height, xFmt, binLabel}
  function histogram(parent, o) {
    const c = make(parent, o.height || 220);
    const box = { l: 52, t: 14, r: c.W - 14, b: c.H - 38 };
    const edges = o.bins, nb = edges.length - 1;
    const counts = o.series.map(s => { const a = new Array(nb).fill(0); for (const v of s.values) { let i = 0; if (v < edges[0]) continue; while (i < nb - 1 && v >= edges[i + 1]) i++; if (v <= edges[nb]) a[i]++; } return a; });
    let ymax = 1; counts.forEach(a => a.forEach(v => { if (v > ymax) ymax = v; }));
    const xs = linear(edges[0], edges[nb], box.l, box.r);
    const ys = o.logY ? log(0.8, ymax * 1.3, box.b, box.t) : linear(0, ymax * 1.08, box.b, box.t);
    axes(c, box, xs, ys, { xLabel: o.xLabel, yLabel: o.yLabel, xFmt: o.xFmt });
    const ctx = c.ctx;
    if (o.band) { ctx.fillStyle = alpha(css('--series-4'), 0.16); ctx.fillRect(xs(o.band.x0), box.t, xs(o.band.x1) - xs(o.band.x0), box.b - box.t); }
    const ns = o.series.length;
    for (let i = 0; i < nb; i++) {
      const x0 = xs(edges[i]), x1 = xs(edges[i + 1]);
      const bw = Math.max(1, (x1 - x0 - 2) / (o.stack ? 1 : ns));
      let base = 0;
      for (let s = 0; s < ns; s++) {
        const v = counts[s][i]; if (!v) continue;
        const yb = o.stack ? (o.logY ? box.b : ys(base)) : box.b;
        const top = o.stack ? ys(base + v) : ys(v);
        const x = o.stack ? x0 + 1 : x0 + 1 + s * bw;
        ctx.fillStyle = o.series[s].color;
        roundTop(ctx, x, top, bw, yb - top, bw > 6 ? 3 : 0); ctx.fill();
        if (o.stack) base += v;
      }
      const tot = counts.map(a => a[i]);
      const label = o.binLabel ? o.binLabel(edges[i], edges[i + 1]) : (fmt(edges[i]) + ' to ' + fmt(edges[i + 1]));
      c.hit(x0, box.t, x1 - x0, box.b - box.t, '<b>' + label + '</b><br>' + o.series.map((s, k) => s.name + ': ' + tot[k]).join('<br>'));
    }
    drawMarkers(c, box, xs, o.markers);
    return c;
  }
  function drawMarkers(c, box, xs, markers) {
    if (!markers) return;
    const ctx = c.ctx;
    markers.forEach((m, i) => {
      const x = Math.round(xs(m.x)) + 0.5;
      if (x < box.l || x > box.r) return;
      ctx.save(); ctx.strokeStyle = m.color || css('--text-primary'); ctx.lineWidth = 2; if (m.dash) ctx.setLineDash([5, 4]);
      ctx.beginPath(); ctx.moveTo(x, box.t); ctx.lineTo(x, box.b); ctx.stroke(); ctx.restore();
      ctx.save(); ctx.fillStyle = css('--text-primary'); ctx.font = '11px ' + css('--sans'); ctx.textBaseline = 'top';
      const tw = ctx.measureText(m.label).width;
      const right = x + 4 + tw < box.r;
      ctx.textAlign = right ? 'left' : 'right';
      const lx = right ? x + 4 : x - 4, ly = box.t + 2 + (i % 3) * 14;
      ctx.fillStyle = alpha(css('--surface-1').length === 7 ? css('--surface-1') : '#ffffff', 0.85);
      ctx.fillRect(right ? lx - 1 : lx - tw - 1, ly - 1, tw + 2, 13);
      ctx.fillStyle = css('--text-primary');
      ctx.fillText(m.label, lx, ly); ctx.restore();
    });
  }

  // Line chart for one or two series of [x, y] points.
  function lines(parent, o) {
    const c = make(parent, o.height || 200);
    const box = { l: 52, t: 14, r: c.W - 14, b: c.H - 38 };
    let xmin = Infinity, xmax = -Infinity, ymin = o.yMin != null ? o.yMin : Infinity, ymax = -Infinity;
    o.series.forEach(s => s.points.forEach(([x, y]) => { xmin = Math.min(xmin, x); xmax = Math.max(xmax, x); if (o.yMin == null) ymin = Math.min(ymin, y); ymax = Math.max(ymax, y); }));
    if (o.yMax != null) ymax = o.yMax;
    const xs = (o.logX ? log : linear)(xmin, xmax, box.l, box.r);
    const ys = linear(ymin, ymax * 1.05 || 1, box.b, box.t);
    axes(c, box, xs, ys, { xLabel: o.xLabel, yLabel: o.yLabel, yFmt: o.yFmt });
    const ctx = c.ctx;
    o.series.forEach(s => {
      ctx.strokeStyle = s.color; ctx.lineWidth = 2; ctx.lineJoin = 'round'; if (s.dash) ctx.setLineDash([5, 4]); else ctx.setLineDash([]);
      ctx.beginPath(); s.points.forEach(([x, y], i) => { const px = xs(x), py = ys(y); if (i) ctx.lineTo(px, py); else ctx.moveTo(px, py); }); ctx.stroke();
      if (s.dots) s.points.forEach(([x, y]) => { ctx.fillStyle = s.color; ctx.beginPath(); ctx.arc(xs(x), ys(y), 4, 0, 7); ctx.fill(); });
    });
    ctx.setLineDash([]);
    // crosshair hits: one per point of first series
    const s0 = o.series[0];
    s0.points.forEach(([x, y], i) => {
      const px = xs(x), nx = i + 1 < s0.points.length ? xs(s0.points[i + 1][0]) : box.r;
      const w = Math.max(4, (nx - px));
      c.hit(px - w / 2, box.t, w, box.b - box.t, o.tip ? o.tip(x, y, i) : (fmt(x) + ': ' + fmt(y)));
    });
    drawMarkers(c, box, xs, o.markers);
    return c;
  }

  function legend(parent, items) {
    const d = document.createElement('div'); d.className = 'legend';
    d.innerHTML = items.map(it => '<span><i' + (it.line ? ' class="line"' : '') + ' style="background:' + it.color + '"></i>' + it.label + '</span>').join('');
    parent.appendChild(d); return d;
  }

  root.Charts = { css: css, alpha: alpha, make: make, linear: linear, log: log, ticks: ticks, axes: axes, histogram: histogram, lines: lines, legend: legend, fmt: fmt, pct: pct, roundTop: roundTop, drawMarkers: drawMarkers };
})(window);
