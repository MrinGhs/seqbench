/**
 * Small DOM / formatting / export helpers shared by every panel.
 * No framework, no dependencies.
 */

export const $ = (sel, root = document) => root.querySelector(sel);
export const $$ = (sel, root = document) => [...root.querySelectorAll(sel)];

/** Escape text for safe insertion into innerHTML. */
export function h(s) {
  return String(s ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

/** Fixed-decimal number, or an em dash when not finite. */
export function num(v, dp = 1) {
  return Number.isFinite(v) ? v.toFixed(dp) : '—';
}

/** Thousands-separated integer. */
export function int(v) {
  return Number.isFinite(v) ? Math.round(v).toLocaleString('en-US') : '—';
}

/** Parse "18-25" into [18, 25]; tolerant of spaces and a single value. */
export function parseRange(text, fallback = [0, 0]) {
  // An empty or blank field means "unset", not zero. Number('') is 0 and 0 is
  // finite, so without this guard clearing a range field silently produced
  // [0, 0] - a window nothing can satisfy - while a field containing nonsense
  // correctly fell back to the default. Blank must behave like nonsense, not
  // like a deliberate zero.
  const raw = String(text ?? '').trim();
  if (raw === '') return fallback;
  const m = raw.match(/(-?[\d.]+)\s*[-–to]+\s*(-?[\d.]+)/i);
  if (m) return [Number(m[1]), Number(m[2])];
  const single = Number(raw);
  return Number.isFinite(single) ? [single, single] : fallback;
}

/** Replace a container's contents with raw HTML. */
export function setHTML(target, html) {
  const node = typeof target === 'string' ? $(target) : target;
  if (node) node.innerHTML = html;
  return node;
}

/** Render a message block. */
export function message(kind, text) {
  const cls = kind === 'error' ? 'errmsg' : kind === 'warn' ? 'warnmsg' : 'note';
  return `<div class="${cls}">${text}</div>`;
}

export function empty(text) {
  return `<div class="empty">${h(text)}</div>`;
}

/**
 * Build a sortable data table.
 * @param {{key: string, label: string, align?: "num", fmt?: (v:any,row:any)=>string, cls?: string}[]} columns
 * @param {Object[]} rows
 * @param {{maxHeight?: string, emptyText?: string}} [opts]
 */
export function table(columns, rows, opts = {}) {
  if (!rows || rows.length === 0) return empty(opts.emptyText || 'No results.');
  const head = columns
    .map((c) => `<th class="${c.align === 'num' ? 'num' : ''}">${h(c.label)}</th>`)
    .join('');
  const body = rows
    .map((row) => {
      const tds = columns
        .map((c) => {
          const raw = row[c.key];
          const val = c.fmt ? c.fmt(raw, row) : h(raw ?? '');
          const cls = [c.align === 'num' ? 'num' : '', c.cls || ''].filter(Boolean).join(' ');
          return `<td class="${cls}">${val}</td>`;
        })
        .join('');
      return `<tr>${tds}</tr>`;
    })
    .join('');
  const style = opts.maxHeight ? ` style="max-height:${opts.maxHeight}"` : '';
  return `<div class="table-wrap"${style}><table class="data"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table></div>`;
}

/** Stat tiles. */
export function tiles(items) {
  return items
    .map(
      (t) =>
        `<div class="tile"><div class="k">${h(t.k)}</div><div class="v">${t.v}${t.u ? ` <span class="u">${h(t.u)}</span>` : ''}</div></div>`
    )
    .join('');
}

/* ------------------------------------------------------------- exports */

/** Trigger a client-side download; nothing leaves the browser. */
export function download(filename, text, mime = 'text/plain') {
  const blob = new Blob([text], { type: `${mime};charset=utf-8` });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

/** RFC 4180 CSV from an array of objects. */
export function toCsv(columns, rows) {
  const esc = (v) => {
    const s = v === null || v === undefined ? '' : String(v);
    return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const header = columns.map((c) => esc(c.label ?? c.key)).join(',');
  const body = rows.map((r) => columns.map((c) => esc(c.get ? c.get(r) : r[c.key])).join(',')).join('\r\n');
  return `${header}\r\n${body}\r\n`;
}

/* ------------------------------------------------------------- tooltip */

const tip = () => document.getElementById('tooltip');

export function showTip(evt, html) {
  const t = tip();
  if (!t) return;
  t.innerHTML = html;
  t.classList.add('on');
  const pad = 14;
  const r = t.getBoundingClientRect();
  let x = evt.clientX + pad;
  let y = evt.clientY + pad;
  if (x + r.width > window.innerWidth - 8) x = evt.clientX - r.width - pad;
  if (y + r.height > window.innerHeight - 8) y = evt.clientY - r.height - pad;
  t.style.left = `${Math.max(4, x)}px`;
  t.style.top = `${Math.max(4, y)}px`;
}

export function hideTip() {
  tip()?.classList.remove('on');
}

/**
 * Attach hover tooltips to every element in `root` carrying data-tip.
 * @param {Element} root
 */
export function bindTips(root) {
  root.querySelectorAll('[data-tip]').forEach((node) => {
    node.addEventListener('mousemove', (e) => showTip(e, node.getAttribute('data-tip')));
    node.addEventListener('mouseleave', hideTip);
  });
}

/* --------------------------------------------------------- sequence view */

/**
 * Numbered sequence block with optional highlighted ranges.
 * @param {string} seq
 * @param {Object} [opts]
 * @param {number} [opts.width=60]
 * @param {{start:number,end:number,cls?:string,label?:string}[]} [opts.highlights] 1-based inclusive
 */
export function sequenceView(seq, opts = {}) {
  const { width = 60, highlights = [] } = opts;
  if (!seq) return '';
  const marks = new Array(seq.length).fill(null);
  for (const hl of highlights) {
    for (let i = Math.max(1, hl.start); i <= Math.min(seq.length, hl.end); i++) {
      marks[i - 1] = hl.cls || 'hit';
    }
  }
  const padTo = String(seq.length).length;
  const lines = [];
  for (let i = 0; i < seq.length; i += width) {
    const chunk = seq.slice(i, i + width);
    let out = '';
    let open = null;
    for (let j = 0; j < chunk.length; j++) {
      const cls = marks[i + j];
      if (cls !== open) {
        if (open) out += '</span>';
        if (cls) out += `<span class="${cls}">`;
        open = cls;
      }
      out += chunk[j];
    }
    if (open) out += '</span>';
    const start = String(i + 1).padStart(padTo, ' ');
    const end = String(Math.min(i + width, seq.length)).padStart(padTo, ' ');
    lines.push(`<span class="pos">${start}</span>  ${out}  <span class="pos">${end}</span>`);
  }
  return lines.join('\n');
}

/* ------------------------------------------------------------------ svg */

export const SVG_NS = 'http://www.w3.org/2000/svg';

/** Nicely rounded axis ticks covering [0, max]. */
export function niceTicks(max, count = 5) {
  if (!(max > 0)) return [0];
  const raw = max / count;
  const mag = 10 ** Math.floor(Math.log10(raw));
  const norm = raw / mag;
  const step = (norm <= 1 ? 1 : norm <= 2 ? 2 : norm <= 5 ? 5 : 10) * mag;
  const ticks = [];
  for (let t = 0; t <= max + step * 0.5; t += step) ticks.push(t);
  return ticks;
}

/** Read a CSS custom property from :root. */
export function cssVar(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}
