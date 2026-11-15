/**
 * Generic canvas heatmap (no domain knowledge: PAE and the AlphaMissense position x substitution map both use it).
 * Mirrored on the plugin side by heatmap_png() / ramp_rgb() in plugins/ufv_core.py: the ramp -> RGB maths and the
 * pixel -> cell mapping are identical, so both render the same pixels (tests/py/test_pae.py compares them).
 *
 *   UFVHeatmap.render(canvas, { rows, cols, value(i, j), ramp, nanColor?, overlay? })
 *     value(i, j) -> number in [0, 1] (ramp position) or null / NaN (drawn in nanColor); i, j are 0-based.
 *     ramp        -> array of '#rrggbb' stops, evenly spaced over [0, 1].
 *     overlay     -> optional. Either an array [{ i, j, color }] of cell outlines (1 px, inside the cell; rasterised into the
 *                    pixels, so heatmap_png() draws the identical pixels), or a (ctx, geom) callback drawn on top of the canvas;
 *                    geom = { width, height, cellAt(x, y), box(i, j) }.
 *   -> { onPick(cb), onBrush(cb), cellAt(x, y), redraw(), destroy() }
 *      onPick(cb): cb({ i, j }) on click; onBrush(cb): cb({ i0, i1, j0, j1 }) (inclusive, ordered) after a drag.
 */
const UFVHeatmap = (() => {
    'use strict';

    function hexToRgb(hex) {
        const h = String(hex).replace('#', '');
        return [parseInt(h.slice(0, 2), 16), parseInt(h.slice(2, 4), 16), parseInt(h.slice(4, 6), 16)];
    }

    /** Linear interpolation along evenly spaced hex stops; t clamped to [0, 1]; channels rounded half up. */
    function rampRgb(stops, t) {
        const n = stops.length;
        if (n === 1) return hexToRgb(stops[0]);
        t = Math.min(1, Math.max(0, t));
        const x = t * (n - 1);
        let k = Math.floor(x);
        if (k > n - 2) k = n - 2;
        const f = x - k;
        const a = hexToRgb(stops[k]), b = hexToRgb(stops[k + 1]);
        return [0, 1, 2].map(c => Math.floor(a[c] + (b[c] - a[c]) * f + 0.5));
    }

    /** RGBA pixels (Uint8ClampedArray, width x height) of the matrix: pixel (x, y) shows cell (floor(y*rows/h), floor(x*cols/w)). */
    function rasterize(opts, width, height = width) {
        const { rows, cols, value, ramp } = opts;
        const nan = hexToRgb(opts.nanColor || '#ffffff');
        const px = new Uint8ClampedArray(width * height * 4);
        for (let y = 0; y < height; y++) {
            const i = Math.floor(y * rows / height);
            for (let x = 0; x < width; x++) {
                const j = Math.floor(x * cols / width);
                const v = value(i, j);
                const c = (v === null || v === undefined || Number.isNaN(v)) ? nan : rampRgb(ramp, v);
                const o = (y * width + x) * 4;
                px[o] = c[0]; px[o + 1] = c[1]; px[o + 2] = c[2]; px[o + 3] = 255;
            }
        }
        if (Array.isArray(opts.overlay)) {
            // overlay [{i, j, color}]: a 1 px outline just inside the pixel box of cell (i, j) (pixels whose cell it is);
            // a box too small for an interior is filled; a cell without pixels is skipped (same rule as heatmap_png).
            for (const ov of opts.overlay) {
                if (!Number.isInteger(ov.i) || !Number.isInteger(ov.j) || ov.i < 0 || ov.i >= rows || ov.j < 0 || ov.j >= cols) continue;
                const c = hexToRgb(ov.color || '#000000');
                const x0 = Math.floor((ov.j * width + cols - 1) / cols), x1 = Math.floor(((ov.j + 1) * width + cols - 1) / cols) - 1;
                const y0 = Math.floor((ov.i * height + rows - 1) / rows), y1 = Math.floor(((ov.i + 1) * height + rows - 1) / rows) - 1;
                for (let y = Math.max(0, y0); y <= Math.min(height - 1, y1); y++) {
                    for (let x = Math.max(0, x0); x <= Math.min(width - 1, x1); x++) {
                        if (x !== x0 && x !== x1 && y !== y0 && y !== y1) continue;
                        const o = (y * width + x) * 4;
                        px[o] = c[0]; px[o + 1] = c[1]; px[o + 2] = c[2];
                    }
                }
            }
        }
        return px;
    }

    function render(canvas, opts) {
        const { rows, cols } = opts;
        const ctx = canvas.getContext('2d');
        const W = canvas.width, H = canvas.height;
        let pickCb = null, brushCb = null, drag = null;
        const cellAt = (x, y) => ({
            i: Math.min(rows - 1, Math.max(0, Math.floor(y * rows / H))),
            j: Math.min(cols - 1, Math.max(0, Math.floor(x * cols / W))),
        });
        const box = (i, j) => ({ x: j * W / cols, y: i * H / rows, w: W / cols, h: H / rows });
        const redraw = () => {
            ctx.putImageData(new ImageData(rasterize(opts, W, H), W, H), 0, 0);
            if (typeof opts.overlay === 'function') opts.overlay(ctx, { width: W, height: H, cellAt, box });
            if (drag && drag.moved) {
                ctx.save(); ctx.strokeStyle = '#ffffff'; ctx.lineWidth = 1; ctx.setLineDash([4, 3]);
                ctx.strokeRect(Math.min(drag.x0, drag.x1), Math.min(drag.y0, drag.y1), Math.abs(drag.x1 - drag.x0), Math.abs(drag.y1 - drag.y0));
                ctx.restore();
            }
        };
        const pos = (ev) => {
            const r = canvas.getBoundingClientRect();
            return { x: (ev.clientX - r.left) * W / (r.width || W), y: (ev.clientY - r.top) * H / (r.height || H) };
        };
        const onDown = (ev) => { const p = pos(ev); drag = { x0: p.x, y0: p.y, x1: p.x, y1: p.y, moved: false }; };
        const onMove = (ev) => {
            if (!drag) return;
            const p = pos(ev); drag.x1 = p.x; drag.y1 = p.y;
            if (!drag.moved && Math.hypot(drag.x1 - drag.x0, drag.y1 - drag.y0) > 4) drag.moved = true;
            if (drag.moved && brushCb) redraw();
        };
        const onUp = (ev) => {
            if (!drag) return;
            const d = drag; drag = null;
            const p = pos(ev);
            if (d.moved && brushCb) {
                const a = cellAt(d.x0, d.y0), b = cellAt(p.x, p.y);
                redraw();
                brushCb({ i0: Math.min(a.i, b.i), i1: Math.max(a.i, b.i), j0: Math.min(a.j, b.j), j1: Math.max(a.j, b.j) });
            } else if (pickCb) {
                pickCb(cellAt(p.x, p.y));
            }
        };
        canvas.addEventListener('mousedown', onDown);
        canvas.addEventListener('mousemove', onMove);
        canvas.addEventListener('mouseup', onUp);
        canvas.addEventListener('mouseleave', () => { if (drag) { drag = null; redraw(); } });
        redraw();
        return {
            onPick(cb) { pickCb = cb; }, onBrush(cb) { brushCb = cb; }, cellAt, redraw,
            destroy() { canvas.removeEventListener('mousedown', onDown); canvas.removeEventListener('mousemove', onMove); canvas.removeEventListener('mouseup', onUp); pickCb = brushCb = null; },
        };
    }

    return { hexToRgb, rampRgb, rasterize, render };
})();
