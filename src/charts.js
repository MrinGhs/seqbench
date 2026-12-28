/**
 * Figure rendering. Every figure is inline SVG built here, so it can be
 * copied straight out of the page into a manuscript at any resolution.
 *
 * Colour roles come from CSS custom properties, so figures follow the page
 * theme and stay legible in both light and dark mode.
 */
import { h, niceTicks, num, int } from './ui.js';

const PAD = { top: 26, right: 16, bottom: 28, left: 46 };

function svgOpen(width, height, extra = '') {
  return `<svg class="chart" viewBox="0 0 ${width} ${height}" preserveAspectRatio="xMidYMid meet" role="img" ${extra}>`;
}

/**
 * GC content and GC skew across sliding windows.
 * Two measures of different scale are NOT put on two y-axes: GC skew is drawn
 * as its own small panel beneath the GC-content panel, sharing the x-axis.
 * @param {{start:number,mid:number,gc:number,skew:number}[]} windows
 * @param {number} seqLength
 */
export function gcChart(windows, seqLength) {
  if (!windows.length) return '';
  const W = 860;
  const Hgc = 150;
  const Hsk = 80;
  const gap = 34;
  const H = PAD.top + Hgc + gap + Hsk + PAD.bottom;
  const plotW = W - PAD.left - PAD.right;

  const xOf = (pos) => PAD.left + (pos / seqLength) * plotW;
  const gcTop = PAD.top;
  const gcBot = PAD.top + Hgc;
  const skTop = gcBot + gap;
  const skBot = skTop + Hsk;

  const yGc = (v) => gcBot - (v / 100) * Hgc;
  const ySk = (v) => (skTop + skBot) / 2 - (v / 1) * (Hsk / 2);

  let s = svgOpen(W, H, 'aria-label="GC content and GC skew along the sequence"');

  // GC panel gridlines at 0/25/50/75/100 %
  for (const t of [0, 25, 50, 75, 100]) {
    s += `<line class="gridline" x1="${PAD.left}" y1="${yGc(t)}" x2="${W - PAD.right}" y2="${yGc(t)}"/>`;
    s += `<text class="ylab" x="${PAD.left - 7}" y="${yGc(t) + 3.5}" text-anchor="end">${t}</text>`;
  }
  s += `<text class="ylab" x="2" y="${gcTop - 11}" text-anchor="start" style="font-weight:600">GC %</text>`;

  const gcPath = windows.map((w, i) => `${i === 0 ? 'M' : 'L'}${xOf(w.mid).toFixed(2)},${yGc(w.gc).toFixed(2)}`).join(' ');
  s += `<path d="${gcPath}" fill="none" stroke="var(--series-1)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>`;

  // 50 % reference
  s += `<line x1="${PAD.left}" y1="${yGc(50)}" x2="${W - PAD.right}" y2="${yGc(50)}" stroke="var(--axis)" stroke-width="1" stroke-dasharray="3 3"/>`;

  // Skew panel
  s += `<line class="axisline" x1="${PAD.left}" y1="${ySk(0)}" x2="${W - PAD.right}" y2="${ySk(0)}"/>`;
  for (const t of [-1, 1]) {
    s += `<text class="ylab" x="${PAD.left - 7}" y="${ySk(t) + 3.5}" text-anchor="end">${t}</text>`;
  }
  s += `<text class="ylab" x="${PAD.left - 7}" y="${ySk(0) + 3.5}" text-anchor="end">0</text>`;
  s += `<text class="ylab" x="2" y="${skTop - 12}" text-anchor="start" style="font-weight:600">GC skew</text>`;
  const skPath = windows.map((w, i) => `${i === 0 ? 'M' : 'L'}${xOf(w.mid).toFixed(2)},${ySk(w.skew).toFixed(2)}`).join(' ');
  s += `<path d="${skPath}" fill="none" stroke="var(--series-2)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>`;

  // x axis
  s += `<line class="axisline" x1="${PAD.left}" y1="${skBot}" x2="${W - PAD.right}" y2="${skBot}"/>`;
  for (const t of niceTicks(seqLength, 6)) {
    if (t > seqLength) continue;
    s += `<line class="axisline" x1="${xOf(t)}" y1="${skBot}" x2="${xOf(t)}" y2="${skBot + 4}"/>`;
    s += `<text class="xlab" x="${xOf(t)}" y="${skBot + 16}" text-anchor="middle">${int(t)}</text>`;
  }
  s += `<text class="xlab" x="${PAD.left + plotW / 2}" y="${H - 2}" text-anchor="middle">position (nt)</text>`;

  // hover targets: one transparent column per window
  const colW = Math.max(2, plotW / windows.length);
  for (const w of windows) {
    const tip = `window centred on <b>${int(w.mid)}</b><br>GC ${num(w.gc, 1)} %<br>skew ${num(w.skew, 3)}`;
    s += `<rect x="${(xOf(w.mid) - colW / 2).toFixed(2)}" y="${gcTop}" width="${colW.toFixed(2)}" height="${skBot - gcTop}" fill="transparent" data-tip="${h(tip)}"><title>position ${int(w.mid)}: GC ${num(w.gc, 1)} %</title></rect>`;
  }

  s += '</svg>';
  return s;
}

/**
 * Six-frame map: stop codons as ticks, starts as notches, ORFs as bars.
 * @param {{frame:string,stops:number[],starts:number[]}[]} fm
 * @param {Array} orfs
 * @param {number} seqLength
 */
export function frameMapChart(fm, orfs, seqLength) {
  const W = 860;
  const rowH = 26;
  const H = PAD.top + fm.length * rowH + 34;
  const plotW = W - PAD.left - PAD.right;
  const xOf = (pos) => PAD.left + ((pos - 1) / Math.max(1, seqLength - 1)) * plotW;

  let s = svgOpen(W, H, 'aria-label="Six-frame map of start codons, stop codons and open reading frames"');

  fm.forEach((row, i) => {
    const yTop = PAD.top + i * rowH;
    const yMid = yTop + rowH / 2;
    s += `<text class="ylab" x="${PAD.left - 8}" y="${yMid + 3.5}" text-anchor="end" style="font-family:var(--mono)">${h(row.frame)}</text>`;
    s += `<line class="gridline" x1="${PAD.left}" y1="${yMid}" x2="${W - PAD.right}" y2="${yMid}"/>`;

    // ORF bars for this frame, 4px rounded ends
    const frameOrfs = orfs.filter((o) => `${o.strand}${o.frame}` === row.frame);
    for (const o of frameOrfs) {
      const x1 = xOf(o.start);
      const x2 = xOf(o.end);
      const colour = o.strand === '+' ? 'var(--series-1)' : 'var(--series-3)';
      const tip = `<b>${h(o.strand)}${o.frame} ORF</b><br>${int(o.start)}–${int(o.end)} (${int(o.length)} nt)<br>${int(o.aaLength)} aa, start ${h(o.startCodon)}${o.hasStop ? '' : '<br>runs off sequence end'}`;
      s += `<rect x="${x1.toFixed(2)}" y="${(yMid - 6).toFixed(2)}" width="${Math.max(2, x2 - x1).toFixed(2)}" height="12" rx="4" fill="${colour}" fill-opacity="0.85" stroke="var(--surface-1)" stroke-width="2" data-tip="${h(tip)}"><title>${h(o.strand)}${o.frame} ORF ${int(o.start)}-${int(o.end)}, ${int(o.aaLength)} aa</title></rect>`;
    }

    // stop codons
    for (const p of row.stops) {
      s += `<line x1="${xOf(p).toFixed(2)}" y1="${yMid - 8}" x2="${xOf(p).toFixed(2)}" y2="${yMid + 8}" stroke="var(--series-8)" stroke-width="1" stroke-opacity="0.75"/>`;
    }
    // start codons
    for (const p of row.starts) {
      s += `<circle cx="${xOf(p).toFixed(2)}" cy="${yMid}" r="2" fill="var(--series-6)"/>`;
    }
  });

  const axisY = PAD.top + fm.length * rowH + 6;
  s += `<line class="axisline" x1="${PAD.left}" y1="${axisY}" x2="${W - PAD.right}" y2="${axisY}"/>`;
  for (const t of niceTicks(seqLength, 6)) {
    if (t > seqLength || t < 1) continue;
    s += `<line class="axisline" x1="${xOf(t)}" y1="${axisY}" x2="${xOf(t)}" y2="${axisY + 4}"/>`;
    s += `<text class="xlab" x="${xOf(t)}" y="${axisY + 16}" text-anchor="middle">${int(t)}</text>`;
  }
  s += '</svg>';
  return s;
}

/**
 * Restriction site map. Linear sequences get a ruler; circular ones a circle.
 * @param {{enzyme:string,count:number,sites:{position:number}[]}[]} mapped
 * @param {number} seqLength
 * @param {boolean} circular
 */
export function restrictionMapChart(mapped, seqLength, circular) {
  const labelled = mapped.filter((m) => m.count > 0 && m.count <= 4).slice(0, 28);
  if (!labelled.length) return '';
  return circular
    ? circularMap(labelled, seqLength)
    : linearMap(labelled, seqLength);
}

function linearMap(mapped, seqLength) {
  const W = 860;
  const laneH = 15;
  const top = 42;
  const H = top + mapped.length * laneH + 34;
  const plotW = W - PAD.left - PAD.right - 70;
  const xOf = (pos) => PAD.left + 70 + ((pos - 1) / Math.max(1, seqLength - 1)) * plotW;

  let s = svgOpen(W, H, 'aria-label="Linear restriction map"');
  // backbone
  s += `<rect x="${PAD.left + 70}" y="${top - 26}" width="${plotW}" height="6" rx="3" fill="var(--axis)"/>`;
  for (const t of niceTicks(seqLength, 6)) {
    if (t > seqLength || t < 1) continue;
    s += `<text class="xlab" x="${xOf(t)}" y="${top - 32}" text-anchor="middle">${int(t)}</text>`;
  }

  mapped.forEach((m, i) => {
    const y = top + i * laneH + laneH / 2;
    s += `<text class="ylab" x="${PAD.left + 62}" y="${y + 3.5}" text-anchor="end" style="font-family:var(--mono)">${h(m.enzyme)}</text>`;
    s += `<line class="gridline" x1="${PAD.left + 70}" y1="${y}" x2="${W - PAD.right}" y2="${y}"/>`;
    for (const site of m.sites) {
      const tip = `<b>${h(m.enzyme)}</b> ${h(m.site)}<br>site at ${int(site.position)}<br>cuts top strand after ${int(site.cutTop)}<br>${h(m.overhang)}`;
      s += `<circle cx="${xOf(site.position).toFixed(2)}" cy="${y}" r="4" fill="var(--series-1)" stroke="var(--surface-1)" stroke-width="2" data-tip="${h(tip)}"><title>${h(m.enzyme)} at ${int(site.position)}</title></circle>`;
    }
  });
  s += '</svg>';
  return s;
}

function circularMap(mapped, seqLength) {
  const S = 560;
  const cx = S / 2;
  const cy = S / 2;
  const r = S / 2 - 150;
  const angleOf = (pos) => (2 * Math.PI * ((pos - 1) / seqLength)) - Math.PI / 2;

  // Built into a buffer first: the viewBox is cropped to what is actually
  // drawn, because a square box around a circle with side labels leaves about
  // a third of its height empty, and that empty band is carried all the way
  // into the printed figure.
  let s = `<circle cx="${cx}" cy="${cy}" r="${r}" fill="none" stroke="var(--axis)" stroke-width="6"/>`;
  s += `<text x="${cx}" y="${cy - 4}" text-anchor="middle" style="fill:var(--text-primary);font-size:15px;font-weight:600">${int(seqLength)} bp</text>`;
  s += `<text x="${cx}" y="${cy + 13}" text-anchor="middle">circular</text>`;

  // position ticks every 10 % of the molecule
  for (let f = 0; f < 10; f++) {
    const pos = Math.round((f / 10) * seqLength) + 1;
    const a = angleOf(pos);
    s += `<line x1="${cx + Math.cos(a) * (r - 7)}" y1="${cy + Math.sin(a) * (r - 7)}" x2="${cx + Math.cos(a) * (r + 7)}" y2="${cy + Math.sin(a) * (r + 7)}" class="axisline"/>`;
    s += `<text x="${cx + Math.cos(a) * (r - 18)}" y="${cy + Math.sin(a) * (r - 18) + 3}" text-anchor="middle">${int(pos - 1)}</text>`;
  }

  // Collect the sites first. Sites at nearby positions put their labels at
  // nearby angles, and drawn at those angles the labels overprint each other -
  // illegibly so for a polylinker, where a dozen enzymes cut within a few dozen
  // bases. Labels are therefore laid out in two columns, one per side, spaced
  // so that none overlaps, with a leader line back to its tick.
  const LABEL_H = 12;
  const items = [];
  for (const m of mapped) {
    for (const site of m.sites) {
      const a = angleOf(site.position);
      items.push({
        a,
        text: `${m.enzyme} ${int(site.position)}`,
        tip: `<b>${h(m.enzyme)}</b> ${h(m.site)}<br>site at ${int(site.position)}`,
        right: Math.cos(a) >= 0,
        idealY: cy + Math.sin(a) * (r + 26)
      });
    }
  }

  // Space one column apart: sort by preferred height, push down to keep a
  // minimum gap, then pull back up if the column has run past the bottom. Two
  // passes converge because each only ever moves a label away from its
  // neighbour, and the final clamp keeps the column on the canvas.
  const layout = (group) => {
    group.sort((p, q) => p.idealY - q.idealY);
    let y = -Infinity;
    for (const it of group) {
      it.y = Math.max(it.idealY, y + LABEL_H);
      y = it.y;
    }
    let limit = S - 6;
    for (let i = group.length - 1; i >= 0; i--) {
      group[i].y = Math.min(group[i].y, limit);
      limit = group[i].y - LABEL_H;
    }
    for (const it of group) it.y = Math.max(it.y, 10);
    return group;
  };

  const right = layout(items.filter((i) => i.right));
  const left = layout(items.filter((i) => !i.right));

  for (const [group, isRight] of [[right, true], [left, false]]) {
    const colX = isRight ? cx + r + 34 : cx - r - 34;
    for (const it of group) {
      const tickX1 = cx + Math.cos(it.a) * (r + 3);
      const tickY1 = cy + Math.sin(it.a) * (r + 3);
      const tickX2 = cx + Math.cos(it.a) * (r + 15);
      const tickY2 = cy + Math.sin(it.a) * (r + 15);
      const elbowX = isRight ? colX - 6 : colX + 6;
      s += `<line x1="${tickX1.toFixed(1)}" y1="${tickY1.toFixed(1)}" x2="${tickX2.toFixed(1)}" y2="${tickY2.toFixed(1)}" stroke="var(--series-1)" stroke-width="2" data-tip="${h(it.tip)}"/>`;
      s += `<polyline points="${tickX2.toFixed(1)},${tickY2.toFixed(1)} ${elbowX.toFixed(1)},${it.y.toFixed(1)} ${colX.toFixed(1)},${it.y.toFixed(1)}" fill="none" stroke="var(--axis)" stroke-width="1"/>`;
      s += `<text x="${colX.toFixed(1)}" y="${(it.y + 3).toFixed(1)}" text-anchor="${isRight ? 'start' : 'end'}" style="font-family:var(--mono);fill:var(--text-primary);font-size:9.5px" data-tip="${h(it.tip)}">${h(it.text)}</text>`;
    }
  }
  const used = [cy - r - 10, cy + r + 10, ...items.map((i) => i.y - 7), ...items.map((i) => i.y + 7)];
  const top = Math.max(0, Math.floor(Math.min(...used)) - 4);
  const bottom = Math.min(S, Math.ceil(Math.max(...used)) + 4);
  return `<svg class="chart" viewBox="0 ${top} ${S} ${bottom - top}" ` +
    `preserveAspectRatio="xMidYMid meet" role="img" aria-label="Circular restriction map">` +
    s + '</svg>';
}

/**
 * Simulated agarose gel: log-scale migration, one lane of fragments plus a
 * ladder. Band intensity is proportional to mass (length x molarity), which is
 * what ethidium staining reports.
 * @param {{length:number}[]} fragments
 */
export function gelChart(fragments) {
  if (!fragments.length) return '';
  const LADDER = [10000, 8000, 6000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 750, 500, 250, 100];
  const W = 336;  // left margin sized for a five-digit ladder label
  const H = 400;
  const top = 34;
  const bot = H - 24;
  const maxBp = Math.max(10000, ...fragments.map((f) => f.length));
  const minBp = 80;
  const yOf = (bp) => {
    const t = (Math.log10(maxBp) - Math.log10(Math.max(minBp, bp))) / (Math.log10(maxBp) - Math.log10(minBp));
    return top + t * (bot - top);
  };

  let s = svgOpen(W, H, 'aria-label="Simulated agarose gel of the virtual digest"');
  s += `<rect x="0" y="0" width="${W}" height="${H}" fill="var(--surface-2)" rx="6"/>`;
  s += `<text x="94" y="20" text-anchor="middle" style="fill:var(--text-primary);font-weight:600">ladder</text>`;
  s += `<text x="226" y="20" text-anchor="middle" style="fill:var(--text-primary);font-weight:600">digest</text>`;

  // ladder lane
  for (const bp of LADDER) {
    const y = yOf(bp);
    s += `<rect x="60" y="${(y - 1.5).toFixed(1)}" width="68" height="3" rx="1.5" fill="var(--text-secondary)" fill-opacity="0.55"/>`;
    s += `<text x="54" y="${(y + 3).toFixed(1)}" text-anchor="end">${int(bp)}</text>`;
  }

  // sample lane; co-migrating fragments are merged
  const bins = new Map();
  for (const f of fragments) {
    const key = Math.round(Math.log10(Math.max(minBp, f.length)) * 120); // ~0.8 % resolution
    const e = bins.get(key) || { length: f.length, n: 0, mass: 0 };
    e.n += 1;
    e.mass += f.length;
    e.length = Math.max(e.length, f.length);
    bins.set(key, e);
  }
  const maxMass = Math.max(...[...bins.values()].map((b) => b.mass));
  for (const b of bins.values()) {
    const y = yOf(b.length);
    const opacity = 0.35 + 0.6 * (b.mass / maxMass);
    const tip = `<b>${int(b.length)} bp</b>${b.n > 1 ? `<br>${b.n} co-migrating fragments` : ''}<br>relative mass ${num((b.mass / maxMass) * 100, 0)} %`;
    s += `<rect x="186" y="${(y - 2.5).toFixed(1)}" width="80" height="5" rx="2" fill="var(--series-1)" fill-opacity="${opacity.toFixed(2)}" data-tip="${h(tip)}"><title>${int(b.length)} bp</title></rect>`;
    s += `<text x="274" y="${(y + 3).toFixed(1)}" style="font-family:var(--mono)">${int(b.length)}</text>`;
  }
  s += `<text x="${W / 2}" y="${H - 6}" text-anchor="middle">log-scale migration; band opacity ∝ mass</text>`;
  s += '</svg>';
  return s;
}

/**
 * RSCU bar chart, grouped by amino acid.
 * @param {{codon:string,aa:string,rscu:number,count:number}[]} rows
 */
export function rscuChart(rows) {
  const used = rows.filter((r) => r.aa !== '*' && r.synonymousFamilySize > 1);
  if (!used.length) return '';
  const W = 900;
  const H = 260;
  const left = 40;
  const bottom = H - 54;
  const topY = 18;
  const barW = Math.max(3, (W - left - 14) / used.length - 2);
  const maxR = Math.max(2, ...used.map((r) => r.rscu));
  const yOf = (v) => bottom - (v / maxR) * (bottom - topY);

  let s = svgOpen(W, H, 'aria-label="Relative synonymous codon usage by codon"');
  for (const t of niceTicks(maxR, 4)) {
    s += `<line class="gridline" x1="${left}" y1="${yOf(t)}" x2="${W - 14}" y2="${yOf(t)}"/>`;
    s += `<text class="ylab" x="${left - 6}" y="${yOf(t) + 3.5}" text-anchor="end">${num(t, 1)}</text>`;
  }
  s += `<line x1="${left}" y1="${yOf(1)}" x2="${W - 14}" y2="${yOf(1)}" stroke="var(--axis)" stroke-width="1" stroke-dasharray="4 3"/>`;
  s += `<text class="ylab" x="${left - 6}" y="${topY - 7}" text-anchor="end" style="font-weight:600">RSCU</text>`;

  used.forEach((r, i) => {
    const x = left + i * (barW + 2);
    const y = yOf(r.rscu);
    const colour = r.rscu >= 1 ? 'var(--series-1)' : 'var(--series-2)';
    const tip = `<b>${h(r.codon)}</b> (${h(r.aa3)})<br>RSCU ${num(r.rscu, 2)}<br>${int(r.count)} occurrences<br>${num(r.fractionOfAa * 100, 1)} % of ${h(r.aa3)} codons`;
    s += `<rect x="${x.toFixed(2)}" y="${y.toFixed(2)}" width="${barW.toFixed(2)}" height="${Math.max(0.5, bottom - y).toFixed(2)}" rx="${Math.min(4, barW / 2).toFixed(1)}" fill="${colour}" stroke="var(--surface-1)" stroke-width="1" data-tip="${h(tip)}"><title>${h(r.codon)} RSCU ${num(r.rscu, 2)}</title></rect>`;
  });

  // amino-acid group labels under the first codon of each family
  let lastAa = null;
  used.forEach((r, i) => {
    if (r.aa !== lastAa) {
      const x = left + i * (barW + 2);
      s += `<text x="${(x + barW / 2).toFixed(1)}" y="${bottom + 13}" text-anchor="middle" style="font-family:var(--mono);fill:var(--text-primary)">${h(r.aa)}</text>`;
      lastAa = r.aa;
    }
  });
  s += `<line class="axisline" x1="${left}" y1="${bottom}" x2="${W - 14}" y2="${bottom}"/>`;
  s += `<text x="${(left + W - 14) / 2}" y="${H - 6}" text-anchor="middle">codons grouped by amino acid (single-letter code)</text>`;
  s += '</svg>';
  return s;
}

/** Horizontal bar list, used for base and amino-acid composition. */
export function compositionBars(items, opts = {}) {
  const { unit = '%', colour = 'var(--series-1)' } = opts;
  if (!items.length) return '';
  const max = Math.max(...items.map((i) => i.percent));
  return `<table class="data"><thead><tr><th>${h(opts.labelHead || 'Residue')}</th><th class="num">Count</th><th class="num">%</th><th style="width:44%">Proportion</th></tr></thead><tbody>${items
    .map((i) => {
      const w = max > 0 ? (i.percent / max) * 100 : 0;
      return `<tr><td class="mono">${h(i.label)}</td><td class="num">${int(i.count)}</td><td class="num">${num(i.percent, 1)}</td><td><div style="background:${colour};height:9px;border-radius:4px;width:${w.toFixed(1)}%" data-tip="${h(`<b>${i.label}</b><br>${int(i.count)} (${num(i.percent, 2)} ${unit})`)}"></div></td></tr>`;
    })
    .join('')}</tbody></table>`;
}
