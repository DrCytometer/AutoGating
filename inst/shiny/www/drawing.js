// drawing.js
//
// Drawing plot of the Setup page. The server sends the events of one
// population on two channels in display units (message "ag-draw") with the
// limits, ticks and labels of the axes, the shapes drawn so far and the
// gates already on this plot. The browser draws the density and lets the
// user add polygons, rectangles and quadrants, and move them.
//
// Reported to the server, in display units, as inputs of the plot's module:
//   draw_shape   { kind, vertices | lower, upper | centre } a new shape;
//                a side of a rectangle on the edge of the plot is null (open)
//   draw_edit    { id, ... } a shape after it was moved
//   draw_delete  { id }
//   draw_axis    { axis, value } a channel chosen from an axis label
//
// Polygon: click each corner; double-click, Enter or a click on the first
// corner closes it, Escape cancels, Backspace removes the last corner.
// Rectangle: drag. Quadrant: click where the lines cross. Select: drag a
// corner or the inside of a shape; Delete removes the selected one.

(function () {
  'use strict';

  const SIZE = 560;
  const MARGIN = { left: 74, right: 14, top: 30, bottom: 60 };
  const LABEL_PX = 28, BIN_PX = 2, GRAB_PX = 8, SNAP_PX = 6;
  const plots = {};

  const plotWidth = SIZE - MARGIN.left - MARGIN.right;
  const plotHeight = SIZE - MARGIN.top - MARGIN.bottom;

  function toPx(p, pt) {
    const lx = p.data.x.limits, ly = p.data.y.limits;
    return [MARGIN.left + (pt[0] - lx[0]) / (lx[1] - lx[0]) * plotWidth,
            MARGIN.top + (1 - (pt[1] - ly[0]) / (ly[1] - ly[0])) * plotHeight];
  }

  function fromPx(p, px) {
    const lx = p.data.x.limits, ly = p.data.y.limits;
    const cx = Math.max(MARGIN.left, Math.min(MARGIN.left + plotWidth, px[0]));
    const cy = Math.max(MARGIN.top, Math.min(MARGIN.top + plotHeight, px[1]));
    return [lx[0] + (cx - MARGIN.left) / plotWidth * (lx[1] - lx[0]),
            ly[0] + (1 - (cy - MARGIN.top) / plotHeight) * (ly[1] - ly[0])];
  }

  // A point within SNAP_PX of the edge of the plot is put on the edge.
  function snap(p, px) {
    const q = px.slice();
    if (q[0] < MARGIN.left + SNAP_PX) q[0] = MARGIN.left;
    if (q[0] > MARGIN.left + plotWidth - SNAP_PX) q[0] = MARGIN.left + plotWidth;
    if (q[1] < MARGIN.top + SNAP_PX) q[1] = MARGIN.top;
    if (q[1] > MARGIN.top + plotHeight - SNAP_PX) q[1] = MARGIN.top + plotHeight;
    return fromPx(p, q);
  }

  function inPlot(px) {
    return px[0] >= MARGIN.left && px[0] <= MARGIN.left + plotWidth && px[1] >= MARGIN.top && px[1] <= MARGIN.top + plotHeight;
  }

  function turbo(t) {
    const r = 0.13572138 + t * (4.61539260 + t * (-42.66032258 + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943))));
    const g = 0.09140261 + t * (2.19418839 + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604))));
    const b = 0.10667330 + t * (12.64194608 + t * (-60.58204836 + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973))));
    const c = (v) => Math.max(0, Math.min(255, Math.round(255 * v)));
    return [c(r), c(g), c(b)];
  }

  // The density of the events as an image, made once per message.
  function densityImage(p) {
    const nx = Math.floor(plotWidth / BIN_PX), ny = Math.floor(plotHeight / BIN_PX);
    const counts = new Float32Array(nx * ny);
    const xs = p.data.x.values, ys = p.data.y.values, lx = p.data.x.limits, ly = p.data.y.limits;
    let most = 0;
    for (let i = 0; i < xs.length; i++) {
      const u = Math.max(0, Math.min(0.99999, (xs[i] - lx[0]) / (lx[1] - lx[0])));
      const v = Math.max(0, Math.min(0.99999, (ys[i] - ly[0]) / (ly[1] - ly[0])));
      const k = (ny - 1 - Math.floor(v * ny)) * nx + Math.floor(u * nx);
      counts[k] += 1;
      if (counts[k] > most) most = counts[k];
    }
    const img = new ImageData(nx, ny), norm = Math.log(1 + Math.max(1, most));
    for (let k = 0; k < counts.length; k++) {
      if (!counts[k]) continue;
      const rgb = turbo(0.12 + 0.88 * Math.log(1 + counts[k]) / norm);
      img.data[4 * k] = rgb[0]; img.data[4 * k + 1] = rgb[1]; img.data[4 * k + 2] = rgb[2]; img.data[4 * k + 3] = 255;
    }
    const c = document.createElement('canvas');
    c.width = nx; c.height = ny;
    c.getContext('2d').putImageData(img, 0, 0);
    return c;
  }

  // Corners of a shape that can be dragged, in display units.
  function outline(p, s) {
    if (s.kind === 'polygon') return s.vertices;
    if (s.kind === 'quadrant') return [s.centre];
    const lx = p.data.x.limits, ly = p.data.y.limits;
    const x0 = s.lower[0] === null ? lx[0] : s.lower[0], x1 = s.upper[0] === null ? lx[1] : s.upper[0];
    const y0 = s.lower[1] === null ? ly[0] : s.lower[1], y1 = s.upper[1] === null ? ly[1] : s.upper[1];
    return [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
  }

  function label(ctx, text, x, y, align) {
    ctx.font = '600 12px "DM Sans", sans-serif';
    ctx.textAlign = align || 'center';
    ctx.textBaseline = 'middle';
    const w = ctx.measureText(text).width, x0 = align === 'left' ? x : align === 'right' ? x - w : x - w / 2;
    ctx.fillStyle = 'rgba(255,255,255,0.85)';
    ctx.fillRect(x0 - 3, y - 8, w + 6, 16);
    ctx.fillStyle = '#0f1923';
    ctx.fillText(text, x, y);
  }

  function path(ctx, pts, close) {
    ctx.beginPath();
    pts.forEach((q, i) => (i ? ctx.lineTo(q[0], q[1]) : ctx.moveTo(q[0], q[1])));
    if (close) ctx.closePath();
  }

  function drawShape(p, ctx, s, selected) {
    ctx.strokeStyle = selected ? '#d6336c' : '#111111';
    ctx.lineWidth = selected ? 2.2 : 1.6;
    if (s.kind === 'quadrant') {
      const c = toPx(p, s.centre), r = MARGIN.left + plotWidth, b = MARGIN.top + plotHeight;
      path(ctx, [[c[0], MARGIN.top], [c[0], b]]); ctx.stroke();
      path(ctx, [[MARGIN.left, c[1]], [r, c[1]]]); ctx.stroke();
      const at = { 'x-y-': [MARGIN.left + 6, b - 14, 'left'], 'x+y-': [r - 6, b - 14, 'right'],
                   'x-y+': [MARGIN.left + 6, MARGIN.top + 14, 'left'], 'x+y+': [r - 6, MARGIN.top + 14, 'right'] };
      for (const region of Object.keys(at)) {
        const text = (s.names || {})[region];
        if (text) label(ctx, text, at[region][0], at[region][1], at[region][2]);
      }
    } else {
      const pts = outline(p, s).map((q) => toPx(p, q));
      path(ctx, pts, true);
      ctx.stroke();
      if (s.name) label(ctx, s.name, pts.reduce((a, q) => a + q[0], 0) / pts.length, pts.reduce((a, q) => a + q[1], 0) / pts.length);
    }
    if (p.tool === 'select') {
      ctx.fillStyle = selected ? '#d6336c' : '#ffffff';
      for (const q of outline(p, s)) {
        const c = toPx(p, q);
        ctx.fillRect(c[0] - 3.5, c[1] - 3.5, 7, 7);
        ctx.strokeRect(c[0] - 3.5, c[1] - 3.5, 7, 7);
      }
    }
  }

  function tickLabel(ctx, text, x, y, align) {
    const m = /^(-?)10\^(-?\d+)$/.exec(text);
    ctx.textBaseline = 'middle';
    if (!m) { ctx.textAlign = align; ctx.fillText(text, x, y); return; }
    const base = (m[1] ? '\u2212' : '') + '10';
    ctx.font = '12px "DM Sans", sans-serif';
    const wb = ctx.measureText(base).width;
    ctx.font = '9px "DM Sans", sans-serif';
    const total = wb + ctx.measureText(m[2]).width;
    const x0 = align === 'right' ? x - total : x - total / 2;
    ctx.textAlign = 'left';
    ctx.fillText(m[2], x0 + wb, y - 5);
    ctx.font = '12px "DM Sans", sans-serif';
    ctx.fillText(base, x0, y);
  }

  function render(id) {
    const p = plots[id];
    if (!p || !p.data) return;
    const ctx = p.ctx, r = MARGIN.left + plotWidth, b = MARGIN.top + plotHeight;
    ctx.setTransform(p.ratio, 0, 0, p.ratio, 0, 0);
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, SIZE, SIZE);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(p.image, MARGIN.left, MARGIN.top, plotWidth, plotHeight);

    ctx.save();
    ctx.beginPath();
    ctx.rect(MARGIN.left, MARGIN.top, plotWidth, plotHeight);
    ctx.clip();
    ctx.setLineDash([5, 4]);
    ctx.strokeStyle = '#5b7387';
    ctx.lineWidth = 1.3;
    for (const g of p.data.gates || []) { path(ctx, g.outline.map((q) => toPx(p, q)), true); ctx.stroke(); }
    ctx.setLineDash([]);
    for (const s of p.shapes) drawShape(p, ctx, s, s.id === p.selected);
    ctx.strokeStyle = '#d6336c';
    ctx.lineWidth = 1.8;
    if (p.points.length) {
      const pts = p.points.map((q) => toPx(p, q));
      if (p.cursor) pts.push(p.cursor);
      path(ctx, pts);
      ctx.stroke();
      ctx.fillStyle = '#d6336c';
      for (const q of p.points) { const c = toPx(p, q); ctx.fillRect(c[0] - 3, c[1] - 3, 6, 6); }
    }
    if (p.box) ctx.strokeRect(Math.min(p.box[0][0], p.box[1][0]), Math.min(p.box[0][1], p.box[1][1]),
                              Math.abs(p.box[1][0] - p.box[0][0]), Math.abs(p.box[1][1] - p.box[0][1]));
    if (p.tool === 'quadrant' && p.cursor && inPlot(p.cursor)) {
      ctx.setLineDash([2, 3]);
      path(ctx, [[p.cursor[0], MARGIN.top], [p.cursor[0], b]]); ctx.stroke();
      path(ctx, [[MARGIN.left, p.cursor[1]], [r, p.cursor[1]]]); ctx.stroke();
      ctx.setLineDash([]);
    }
    ctx.restore();

    ctx.strokeStyle = '#1f2d3d';
    ctx.fillStyle = '#1f2d3d';
    ctx.lineWidth = 1;
    ctx.strokeRect(MARGIN.left + 0.5, MARGIN.top + 0.5, plotWidth, plotHeight);
    const ticks = (axis, isX) => {
      const at = (v) => (isX ? toPx(p, [v, p.data.y.limits[0]])[0] : toPx(p, [p.data.x.limits[0], v])[1]);
      ctx.beginPath();
      for (const v of axis.minor) {
        const q = at(v);
        if (isX) { ctx.moveTo(q, b); ctx.lineTo(q, b + 3); } else { ctx.moveTo(MARGIN.left, q); ctx.lineTo(MARGIN.left - 3, q); }
      }
      for (const v of axis.breaks) {
        const q = at(v);
        if (isX) { ctx.moveTo(q, b); ctx.lineTo(q, b + 6); } else { ctx.moveTo(MARGIN.left, q); ctx.lineTo(MARGIN.left - 6, q); }
      }
      ctx.stroke();
      ctx.font = '12px "DM Sans", sans-serif';
      axis.breaks.forEach((v, i) => {
        if (isX) tickLabel(ctx, axis.labels[i], at(v), b + 16, 'center'); else tickLabel(ctx, axis.labels[i], MARGIN.left - 9, at(v), 'right');
      });
    };
    ticks(p.data.x, true);
    ticks(p.data.y, false);

    ctx.font = '600 13px "DM Sans", sans-serif';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'bottom';
    ctx.fillText(p.data.x.label + ' \u25be', MARGIN.left + plotWidth / 2, SIZE - 8);
    ctx.save();
    ctx.translate(15, MARGIN.top + plotHeight / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textBaseline = 'middle';
    ctx.fillText(p.data.y.label + ' \u25be', 0, 0);
    ctx.restore();
    ctx.textAlign = 'left';
    ctx.textBaseline = 'alphabetic';
    ctx.font = '12px "DM Sans", sans-serif';
    ctx.fillText(p.data.title, MARGIN.left, MARGIN.top - 10);
  }

  function send(p, name, value) {
    if (window.Shiny) Shiny.setInputValue(p.data.input + name, value, { priority: 'event' });
  }

  function geometry(s) {
    if (s.kind === 'polygon') return { vertices: s.vertices };
    if (s.kind === 'quadrant') return { centre: s.centre };
    return { lower: s.lower, upper: s.upper };
  }

  // A rectangle from two corners; sides on the edge of the plot are open.
  function rectangle(p, a, b) {
    const lim = [p.data.x.limits, p.data.y.limits];
    const lower = [0, 1].map((k) => { const v = Math.min(a[k], b[k]); return v <= lim[k][0] + 1e-9 ? null : v; });
    const upper = [0, 1].map((k) => { const v = Math.max(a[k], b[k]); return v >= lim[k][1] - 1e-9 ? null : v; });
    return { lower, upper };
  }

  function closePolygon(p) {
    const pts = p.points;
    p.points = [];
    if (pts.length >= 3) send(p, 'draw_shape', { kind: 'polygon', vertices: pts });
  }

  function inside(q, pts) {
    let hit = false;
    for (let i = 0, j = pts.length - 1; i < pts.length; j = i++) {
      const a = pts[i], b = pts[j];
      if ((a[1] > q[1]) !== (b[1] > q[1]) && q[0] < (b[0] - a[0]) * (q[1] - a[1]) / (b[1] - a[1]) + a[0]) hit = !hit;
    }
    return hit;
  }

  // The shape under a point: { shape, corner } or { shape, move: true }.
  function find(p, px) {
    for (let i = p.shapes.length - 1; i >= 0; i--) {
      const pts = outline(p, p.shapes[i]).map((q) => toPx(p, q));
      const k = pts.findIndex((q) => Math.hypot(q[0] - px[0], q[1] - px[1]) <= GRAB_PX);
      if (k >= 0) return { shape: p.shapes[i], corner: k };
    }
    for (let i = p.shapes.length - 1; i >= 0; i--) {
      const s = p.shapes[i], pts = outline(p, s).map((q) => toPx(p, q));
      if (s.kind !== 'quadrant' && inside(px, pts)) return { shape: s, move: true };
      if (s.kind === 'quadrant' && (Math.abs(pts[0][0] - px[0]) <= 4 || Math.abs(pts[0][1] - px[1]) <= 4)) return { shape: s, corner: 0 };
    }
    return null;
  }

  function dragTo(p, px) {
    const d = p.drag, s = d.shape;
    if (s.kind === 'quadrant') { s.centre = fromPx(p, px); return; }
    if (d.move) {
      const pts = d.start.map((q) => toPx(p, q));
      let dx = px[0] - d.from[0], dy = px[1] - d.from[1];
      dx = Math.max(MARGIN.left - Math.min(...pts.map((q) => q[0])), Math.min(MARGIN.left + plotWidth - Math.max(...pts.map((q) => q[0])), dx));
      dy = Math.max(MARGIN.top - Math.min(...pts.map((q) => q[1])), Math.min(MARGIN.top + plotHeight - Math.max(...pts.map((q) => q[1])), dy));
      const moved = pts.map((q) => fromPx(p, [q[0] + dx, q[1] + dy]));
      if (s.kind === 'polygon') s.vertices = moved; else Object.assign(s, rectangle(p, moved[0], moved[2]));
      return;
    }
    if (s.kind === 'polygon') s.vertices[d.corner] = snap(p, px);
    else Object.assign(s, rectangle(p, d.start[(d.corner + 2) % 4], snap(p, px)));
  }

  // The list of channels opened by a click on an axis label.
  let menu = null;
  function closeMenu() { if (menu) { const m = menu; menu = null; m.remove(); } }
  function openMenu(p, axis, ev) {
    closeMenu();
    const current = p.data[axis].name, sel = document.createElement('select');
    sel.className = 'ag-axis-menu';
    sel.size = Math.min(14, p.data.choices.length);
    for (const c of p.data.choices) {
      const o = document.createElement('option');
      o.value = c.value;
      o.textContent = c.label;
      o.selected = c.value === current;
      sel.appendChild(o);
    }
    sel.style.position = 'fixed';
    sel.style.left = Math.max(4, Math.min(ev.clientX - 90, window.innerWidth - 240)) + 'px';
    sel.style.top = Math.max(4, Math.min(ev.clientY - 20, window.innerHeight - 280)) + 'px';
    sel.style.zIndex = 2000;
    const choose = () => {
      const value = sel.value;
      closeMenu();
      if (value && value !== current) send(p, 'draw_axis', { axis, value });
    };
    sel.addEventListener('click', choose);
    sel.addEventListener('keydown', (e) => { if (e.key === 'Enter') choose(); if (e.key === 'Escape') closeMenu(); });
    sel.addEventListener('blur', () => window.setTimeout(closeMenu, 150));
    document.body.appendChild(sel);
    menu = sel;
    sel.focus();
  }

  function setTool(p, tool) {
    p.tool = tool;
    p.points = [];
    p.box = null;
    p.canvas.style.cursor = tool === 'select' ? 'default' : 'crosshair';
    for (const button of p.element.querySelectorAll('[data-tool]'))
      button.setAttribute('aria-pressed', button.dataset.tool === tool ? 'true' : 'false');
    render(p.id);
  }

  function attach(id) {
    const element = document.getElementById(id);
    if (!element) return null;
    const canvas = element.querySelector('canvas'), ratio = window.devicePixelRatio || 1;
    canvas.width = canvas.height = Math.round(SIZE * ratio);
    canvas.style.width = SIZE + 'px';
    const p = { id, element, canvas, ctx: canvas.getContext('2d'), ratio, data: null, image: null, shapes: [], points: [],
                box: null, drag: null, cursor: null, selected: null, tool: 'polygon' };
    plots[id] = p;
    const position = (ev) => {
      const r = canvas.getBoundingClientRect();
      return [(ev.clientX - r.left) * SIZE / r.width, (ev.clientY - r.top) * SIZE / r.height];
    };
    for (const button of element.querySelectorAll('[data-tool]'))
      button.addEventListener('click', () => setTool(p, button.dataset.tool));

    canvas.addEventListener('pointerdown', (ev) => {
      if (!p.data || ev.button !== 0) return;
      const px = position(ev);
      canvas.focus({ preventScroll: true });
      if (px[1] > SIZE - LABEL_PX) { openMenu(p, 'x', ev); ev.preventDefault(); return; }
      if (px[0] < LABEL_PX) { openMenu(p, 'y', ev); ev.preventDefault(); return; }
      if (!inPlot(px)) return;
      canvas.setPointerCapture(ev.pointerId);
      if (p.tool === 'rectangle') p.box = [px, px];
      if (p.tool === 'select') {
        const hit = find(p, px);
        p.selected = hit ? hit.shape.id : null;
        if (hit) p.drag = Object.assign(hit, { from: px, start: outline(p, hit.shape).map((q) => q.slice()), moved: false });
        render(id);
      }
    });
    canvas.addEventListener('pointermove', (ev) => {
      if (!p.data) return;
      const px = position(ev);
      p.cursor = px;
      if (p.box) p.box[1] = [Math.max(MARGIN.left, Math.min(MARGIN.left + plotWidth, px[0])),
                             Math.max(MARGIN.top, Math.min(MARGIN.top + plotHeight, px[1]))];
      if (p.drag && Math.hypot(px[0] - p.drag.from[0], px[1] - p.drag.from[1]) > 2) p.drag.moved = true;
      if (p.drag && p.drag.moved) dragTo(p, px);
      if (p.box || p.drag || p.points.length || p.tool === 'quadrant') window.requestAnimationFrame(() => render(id));
    });
    canvas.addEventListener('pointerup', (ev) => {
      if (!p.data) return;
      const px = position(ev);
      if (p.box) {
        const a = p.box[0], b = p.box[1];
        p.box = null;
        if (Math.abs(a[0] - b[0]) > 5 && Math.abs(a[1] - b[1]) > 5)
          send(p, 'draw_shape', Object.assign({ kind: 'rectangle' }, rectangle(p, snap(p, a), snap(p, b))));
      } else if (p.drag) {
        const d = p.drag;
        p.drag = null;
        if (d.moved) send(p, 'draw_edit', Object.assign({ id: d.shape.id }, geometry(d.shape)));
      } else if (p.tool === 'polygon' && inPlot(px)) {
        const first = p.points.length ? toPx(p, p.points[0]) : null;
        const last = p.points.length ? toPx(p, p.points[p.points.length - 1]) : null;
        if (p.points.length >= 3 && (Math.hypot(first[0] - px[0], first[1] - px[1]) <= GRAB_PX)) closePolygon(p);
        else if (!last || Math.hypot(last[0] - px[0], last[1] - px[1]) > 3) p.points.push(snap(p, px));
      } else if (p.tool === 'quadrant' && inPlot(px)) {
        send(p, 'draw_shape', { kind: 'quadrant', centre: fromPx(p, px) });
      }
      render(id);
    });
    canvas.addEventListener('dblclick', () => { if (p.tool === 'polygon' && p.points.length >= 3) { closePolygon(p); render(id); } });
    canvas.addEventListener('pointerleave', () => { p.cursor = null; render(id); });
    canvas.addEventListener('keydown', (ev) => {
      if (ev.key === 'Escape') { p.points = []; p.box = null; }
      else if (ev.key === 'Enter' && p.points.length >= 3) closePolygon(p);
      else if (ev.key === 'Backspace' && p.points.length) p.points.pop();
      else if ((ev.key === 'Delete' || ev.key === 'Backspace') && p.selected !== null) { send(p, 'draw_delete', { id: p.selected }); p.selected = null; }
      else return;
      ev.preventDefault();
      render(id);
    });
    setTool(p, 'polygon');
    return p;
  }

  if (window.Shiny) {
    Shiny.addCustomMessageHandler('ag-draw', (msg) => {
      const p = plots[msg.id] || attach(msg.id);
      if (!p) return;
      p.data = msg;
      p.points = [];
      p.image = densityImage(p);
      render(msg.id);
    });
    Shiny.addCustomMessageHandler('ag-draw-shapes', (msg) => {
      const p = plots[msg.id] || attach(msg.id);
      if (!p) return;
      p.shapes = msg.shapes;
      if (!p.shapes.some((s) => s.id === p.selected)) p.selected = null;
      render(msg.id);
    });
  }
})();
