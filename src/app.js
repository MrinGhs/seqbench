/**
 * SeqEnclave application controller.
 *
 * Holds the parsed records and the analysis options, wires the panels, and
 * calls into the analysis modules. No network requests are made at any point:
 * sequences entered here never leave the browser.
 */
import { parseFasta, toFasta, guessSequenceType, invalidCharacters } from './fasta.js';
import {
  clean, reverseComplement, transcribe, backTranscribe, compositionSummary,
  gcWindows, gcContent, molecularWeight, extinctionCoefficient
} from './sequence.js';
import { tmAll, tmNearestNeighbour } from './thermo.js';
import {
  GENETIC_CODES, sixFrames, translate, proteinMolecularWeight,
  isoelectricPoint, gravy, aaComposition
} from './translate.js';
import { findOrfs, frameMap } from './orf.js';
import { ENZYMES, mapEnzymes, digest } from './restriction.js';
import { designPrimers, evaluatePrimer, explainNoPairs } from './primer.js';
import { align, formatAlignment, identityMatrixForSet } from './align.js';
import { MATRICES } from './matrices.js';
import { findMotifs, PRESET_MOTIFS, cpgIslands } from './motif.js';
import { codonUsage, codonCounts, relativeAdaptiveness, cai, ncDetails, ECOLI_HIGH_EXPRESSION } from './codon.js';
import { EXAMPLES } from './examples.js';
import {
  $, $$, h, num, int, parseRange, setHTML, message, empty, table, tiles,
  download, toCsv, bindTips, sequenceView
} from './ui.js';
import { gcChart, frameMapChart, restrictionMapChart, gelChart, rscuChart, compositionBars } from './charts.js';

export const VERSION = '1.1.0';

/* ------------------------------------------------------------------ state */

const state = {
  records: [],
  activeIndex: 0,
  type: 'auto',
  topology: 'linear',
  code: '1',
  conditions: { primerConc: 500, na: 50, mg: 1.5, dntp: 0.2 },
  results: { orfs: [], restriction: [], digest: null, primers: null, motifs: null, codon: null, alignment: null }
};

const activeRecord = () => state.records[state.activeIndex] || null;
const activeSeq = () => (activeRecord() ? clean(activeRecord().seq) : '');

function effectiveType() {
  if (state.type !== 'auto') return state.type;
  const r = activeRecord();
  return r ? guessSequenceType(r.seq) : 'dna';
}

/** Sequence as DNA for nucleotide analyses (RNA is back-transcribed). */
const dnaSeq = () => backTranscribe(activeSeq());
const isNucleotide = () => effectiveType() === 'dna' || effectiveType() === 'rna';

/* ------------------------------------------------------------- bootstrap */

function init() {
  $('#versionLabel').textContent = `v${VERSION}`;

  // genetic codes
  $('#codeSelect').innerHTML = Object.values(GENETIC_CODES)
    .map((c) => `<option value="${c.id}">${c.id}. ${h(c.name)}</option>`)
    .join('');

  // examples
  $('#exampleSelect').innerHTML =
    '<option value="">— choose an example —</option>' +
    EXAMPLES.map((e) => `<option value="${h(e.id)}">${h(e.label)}</option>`).join('');

  // scoring matrices
  $('#alnMatrix').innerHTML = Object.entries(MATRICES)
    .map(([k, v]) => `<option value="${h(k)}">${h(v.name)}</option>`)
    .join('');

  // motif presets
  $('#motifPreset').innerHTML =
    '<option value="">— none —</option>' +
    PRESET_MOTIFS.map((p, i) => `<option value="${i}">${h(p.label)}</option>`).join('');

  wireTabs();
  wireSidebar();
  wirePanels();
  renderMethods();

  // start with the first example so the page is never empty
  loadExample(EXAMPLES[0].id);
}

function wireTabs() {
  $('#tabBar').addEventListener('click', (e) => {
    const btn = e.target.closest('button[data-panel]');
    if (!btn) return;
    $$('#tabBar button').forEach((b) => b.setAttribute('aria-selected', String(b === btn)));
    $$('.panel').forEach((p) => p.classList.toggle('active', p.id === `panel-${btn.dataset.panel}`));
  });
}

function wireSidebar() {
  $('#btnAnalyse').addEventListener('click', () => readInput());
  $('#seqInput').addEventListener('keydown', (e) => {
    if ((e.metaKey || e.ctrlKey) && e.key === 'Enter') readInput();
  });
  $('#btnClear').addEventListener('click', () => {
    $('#seqInput').value = '';
    state.records = [];
    renderAll();
  });
  $('#btnLoadFile').addEventListener('click', () => $('#fileInput').click());
  $('#fileInput').addEventListener('change', async (e) => {
    const file = e.target.files?.[0];
    if (!file) return;
    $('#seqInput').value = await file.text();
    readInput();
    e.target.value = '';
  });
  $('#exampleSelect').addEventListener('change', (e) => {
    if (e.target.value) loadExample(e.target.value);
  });
  $('#recordSelect').addEventListener('change', (e) => {
    state.activeIndex = Number(e.target.value);
    renderAll();
  });
  $('#typeSelect').addEventListener('change', (e) => { state.type = e.target.value; renderAll(); });
  $('#topologySelect').addEventListener('change', (e) => { state.topology = e.target.value; renderAll(); });
  $('#codeSelect').addEventListener('change', (e) => { state.code = e.target.value; renderAll(); });

  for (const [id, key] of [['#optPrimerConc', 'primerConc'], ['#optNa', 'na'], ['#optMg', 'mg'], ['#optDntp', 'dntp']]) {
    $(id).addEventListener('change', (e) => {
      state.conditions[key] = Number(e.target.value);
      renderOverview();
      renderOligoCheck();
    });
  }

  $('#themeToggle').addEventListener('click', () => {
    const cur = document.documentElement.getAttribute('data-theme');
    document.documentElement.setAttribute('data-theme', cur === 'dark' ? 'light' : 'dark');
  });

  $('#btnReport').addEventListener('click', exportReport);
}

function loadExample(id) {
  const ex = EXAMPLES.find((e) => e.id === id);
  if (!ex) return;
  $('#seqInput').value = ex.fasta;
  $('#typeSelect').value = ex.type === 'protein' ? 'protein' : 'auto';
  $('#topologySelect').value = ex.topology;
  state.type = $('#typeSelect').value;
  state.topology = ex.topology;
  readInput();
  if (ex.id === 'pair-demo') {
    const recs = state.records;
    if (recs.length >= 2) {
      $('#alnA').value = `>${recs[0].header}\n${recs[0].seq}`;
      $('#alnB').value = `>${recs[1].header}\n${recs[1].seq}`;
    }
  }
}

function readInput() {
  const text = $('#seqInput').value;
  const records = parseFasta(text).filter((r) => r.seq.length > 0);
  state.records = records;
  state.activeIndex = 0;
  state.results = { orfs: [], restriction: [], digest: null, primers: null, motifs: null, codon: null, alignment: state.results.alignment };

  $('#recordSelect').innerHTML = records
    .map((r, i) => `<option value="${i}">${h(r.id)} (${int(r.seq.length)} ${guessSequenceType(r.seq) === 'protein' ? 'aa' : 'nt'})</option>`)
    .join('');

  renderAll();
}

/* -------------------------------------------------------------- renderers */

function renderAll() {
  renderInputStatus();
  renderOverview();
  renderOrf();
  renderTranslation();
  renderRestriction();
  renderPrimerDefaults();
  renderMotif();
  renderCodon();
  bindTips(document);
}

function renderInputStatus() {
  const r = activeRecord();
  if (!r) return setHTML('#inputStatus', message('warn', 'No sequence loaded. Paste FASTA above and press <b>Analyse</b>.'));
  const type = effectiveType();
  const bad = invalidCharacters(r.seq, type === 'protein' ? 'protein' : type);
  let html = `<p class="cite" style="margin:4px 0 0">Detected: <b>${h(type)}</b> · ${int(r.seq.length)} ${type === 'protein' ? 'residues' : 'nt'} · ${state.records.length} record${state.records.length === 1 ? '' : 's'} loaded.</p>`;
  if (bad.length) {
    html += message(
      'warn',
      `Unrecognised character${bad.length > 1 ? 's' : ''}: ${bad
        .map((b) => `<span class="mono">${h(b.char)}</span>×${b.count} (first at ${b.positions[0]})`)
        .join(', ')}. These are skipped by composition and translation.`
    );
  }
  setHTML('#inputStatus', html);
}

/* ------------------------------------------------------------- OVERVIEW */

function renderOverview() {
  const r = activeRecord();
  if (!r) {
    setHTML('#ovTiles', '');
    setHTML('#ovStatus', empty('Load a sequence to begin.'));
    setHTML('#ovComposition', '');
    setHTML('#ovPhysical', '');
    setHTML('#gcChart', '');
    setHTML('#gcTable', '');
    setHTML('#ovSeqView', '');
    return;
  }
  setHTML('#ovStatus', '');
  const type = effectiveType();

  if (type === 'protein') return renderOverviewProtein(r);

  const seq = dnaSeq();
  const summary = compositionSummary(seq, type === 'rna' ? 'rna' : 'dna');

  setHTML('#ovTiles', tiles([
    { k: 'Length', v: int(summary.length), u: 'nt' },
    { k: 'GC content', v: num(summary.gc, 1), u: '%' },
    { k: 'GC3', v: num(summary.gcPositions.gc3, 1), u: '%' },
    { k: 'Ambiguous', v: int(summary.ambiguousCount), u: 'nt' },
    { k: 'ss mass', v: num(summary.molecularWeightSS / 1000, 1), u: 'kDa' },
    { k: 'Topology', v: state.topology === 'circular' ? 'circular' : 'linear', u: '' }
  ]));

  const order = ['A', 'C', 'G', 'T', 'U'];
  const counts = summary.counts;
  const keys = [...order.filter((k) => counts[k]), ...Object.keys(counts).filter((k) => !order.includes(k)).sort()];
  const items = keys.map((k) => ({ label: k, count: counts[k], percent: (counts[k] / summary.length) * 100 }));
  setHTML('#ovComposition',
    compositionBars(items, { labelHead: 'Base' }) +
    `<p class="cite" style="margin-top:10px">GC1 ${num(summary.gcPositions.gc1, 1)} % · GC2 ${num(summary.gcPositions.gc2, 1)} % · GC3 ${num(summary.gcPositions.gc3, 1)} %. GC % excludes ambiguity codes from the denominator (EMBOSS <code>geecee</code> convention).</p>`);

  // The nearest-neighbour model is parameterised for oligonucleotide duplexes.
  // Reporting it for a long sequence would be a precise-looking wrong number.
  const NN_MAX_NT = 50;
  const t = tmAll(seq, state.conditions);
  const tmRow = seq.length <= NN_MAX_NT
    ? {
        nn: `${num(t.nearestNeighbour, 1)} °C`,
        gc: `${num(t.gcFormula, 1)} °C`,
        note: 'The nearest-neighbour model is the appropriate one at this length; the GC formula is shown for comparison.'
      }
    : {
        nn: `<span class="muted">not applicable (&gt; ${NN_MAX_NT} nt)</span>`,
        gc: `${num(t.gcFormula, 1)} °C`,
        note: `The nearest-neighbour model is parameterised for oligonucleotide duplexes and is not reported above ${NN_MAX_NT} nt; the salt-adjusted GC formula applies here. For a specific oligo, use the T<sub>m</sub> calculator on the Primers tab.`
      };

  const ext = summary.extinction260;
  const ugPerOd = ext > 0 ? (summary.molecularWeightSS / ext) * 1e3 : NaN;
  setHTML('#ovPhysical', table(
    // values here are markup built above, never user input, so pass them through
    [{ key: 'k', label: 'Property' }, { key: 'v', label: 'Value', align: 'num', fmt: (v) => v }],
    [
      { k: "Molecular weight, single-stranded (5'-OH)", v: `${int(summary.molecularWeightSS)} g/mol` },
      { k: "Molecular weight, double-stranded (5'-OH)", v: `${int(summary.molecularWeightDS)} g/mol` },
      { k: 'ε₂₆₀ (additive model)', v: `${int(ext)} L·mol⁻¹·cm⁻¹` },
      { k: '1 A₂₆₀ unit ≈', v: `${num(ugPerOd, 1)} µg/mL` },
      { k: 'Tm, nearest neighbour', v: tmRow.nn },
      { k: 'Tm, GC formula', v: tmRow.gc }
    ]
  ) + `<p class="cite" style="margin-top:8px">T<sub>m</sub> at ${int(state.conditions.primerConc)} nM oligo, ${num(state.conditions.na, 0)} mM Na⁺, ${num(state.conditions.mg, 2)} mM Mg²⁺, ${num(state.conditions.dntp, 2)} mM dNTPs. ${tmRow.note}</p>`);

  drawGc();
  setHTML('#ovSeqView', sequenceView(activeSeq()));
}

function renderOverviewProtein(r) {
  const p = clean(r.seq);
  setHTML('#ovTiles', tiles([
    { k: 'Length', v: int(p.replace(/\*/g, '').length), u: 'aa' },
    { k: 'Mass', v: num(proteinMolecularWeight(p) / 1000, 2), u: 'kDa' },
    { k: 'Theoretical pI', v: num(isoelectricPoint(p), 2), u: '' },
    { k: 'GRAVY', v: num(gravy(p), 3), u: '' }
  ]));
  const comp = aaComposition(p);
  setHTML('#ovComposition', compositionBars(comp.map((c) => ({ label: `${c.aa} ${c.name}`, count: c.count, percent: c.percent })), { labelHead: 'Residue' }));
  setHTML('#ovPhysical', message('note', 'This record is a protein: nucleotide analyses (ORFs, restriction mapping, primers, codon usage) are not applicable. Pairwise alignment and motif search accept it directly — use BLOSUM62 and PROSITE syntax respectively.'));
  setHTML('#gcChart', '');
  setHTML('#gcTable', '');
  setHTML('#ovSeqView', sequenceView(p));
}

function drawGc() {
  if (!isNucleotide()) return;
  const seq = dnaSeq();
  const w = Math.max(10, Number($('#gcWindow').value) || 100);
  const step = Math.max(1, Number($('#gcStep').value) || 10);
  const windows = gcWindows(seq, w, step);
  if (!windows.length) {
    setHTML('#gcChart', empty(`Sequence is shorter than the ${w} nt window.`));
    setHTML('#gcTable', '');
    return;
  }
  setHTML('#gcChart', gcChart(windows, seq.length));
  const minW = windows.reduce((a, b) => (b.gc < a.gc ? b : a));
  const maxW = windows.reduce((a, b) => (b.gc > a.gc ? b : a));
  setHTML('#gcTable',
    `<p class="cite" style="margin-top:10px">${windows.length} windows of ${w} nt at ${step} nt steps. Lowest GC ${num(minW.gc, 1)} % at ${int(minW.start)}–${int(minW.start + w - 1)}; highest ${num(maxW.gc, 1)} % at ${int(maxW.start)}–${int(maxW.start + w - 1)}. ` +
    `<button class="small ghost" id="btnGcCsv">Download window table (CSV)</button></p>`);
  $('#btnGcCsv')?.addEventListener('click', () => {
    download(`${activeRecord().id}_gc_w${w}_s${step}.csv`, toCsv(
      [{ key: 'start', label: 'window_start' }, { key: 'end', label: 'window_end' }, { key: 'gc', label: 'gc_percent' }, { key: 'skew', label: 'gc_skew' }],
      windows.map((x) => ({ start: x.start, end: x.start + w - 1, gc: x.gc.toFixed(3), skew: x.skew.toFixed(4) }))
    ), 'text/csv');
  });
  bindTips($('#gcChart'));
}

/* ------------------------------------------------------------------ ORF */

function renderOrf() {
  if (!activeRecord() || !isNucleotide()) {
    setHTML('#orfMap', empty('Load a nucleotide sequence.'));
    setHTML('#orfTable', '');
    return;
  }
  runOrf();
}

function runOrf() {
  const seq = dnaSeq();
  if (!seq) return;
  const opts = {
    minAa: Math.max(1, Number($('#orfMinAa').value) || 30),
    code: state.code,
    bothStrands: $('#orfBothStrands').checked,
    requireStart: $('#orfRequireStart').checked,
    altStarts: $('#orfAltStarts').checked
  };
  const orfs = findOrfs(seq, opts);
  state.results.orfs = orfs;

  const fm = frameMap(seq, state.code, opts.altStarts).filter((f) => opts.bothStrands || f.frame.startsWith('+'));
  setHTML('#orfMap',
    frameMapChart(fm, orfs, seq.length) +
    `<div class="legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>ORF, forward strand</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>ORF, reverse strand</span>
      <span class="item"><span class="swatch" style="background:var(--series-8)"></span>stop codon</span>
      <span class="item"><span class="swatch" style="background:var(--series-6);border-radius:50%"></span>start codon</span>
    </div>`);

  const cols = [
    { key: 'strand', label: 'Strand' },
    { key: 'frame', label: 'Frame', align: 'num' },
    { key: 'start', label: 'Start', align: 'num', fmt: (v) => int(v) },
    { key: 'end', label: 'End', align: 'num', fmt: (v) => int(v) },
    { key: 'length', label: 'nt', align: 'num', fmt: (v) => int(v) },
    { key: 'aaLength', label: 'aa', align: 'num', fmt: (v) => int(v) },
    { key: 'startCodon', label: 'Start codon', cls: 'mono' },
    { key: 'hasStop', label: 'Terminated', fmt: (v) => (v ? '<span class="badge pass">yes</span>' : '<span class="badge warn">runs off end</span>') },
    { key: 'protein', label: 'Protein (N-terminus)', cls: 'mono', fmt: (v) => h(v.slice(0, 32)) + (v.length > 32 ? '…' : '') }
  ];
  setHTML('#orfTable',
    `<p class="cite">${orfs.length} ORF${orfs.length === 1 ? '' : 's'} ≥ ${opts.minAa} aa with genetic code ${state.code}` +
    `${opts.altStarts ? ', alternative initiation codons allowed' : ', ATG starts only'}. Coordinates are 1-based and inclusive, given on the forward strand for both strands.</p>` +
    table(cols, orfs, { emptyText: 'No ORFs met the criteria. Lower the minimum length, or allow alternative start codons.' }));
  bindTips($('#orfMap'));
  bindTips($('#orfTable'));
  refreshCodonSource();
}

/* ---------------------------------------------------------- TRANSLATION */

function renderTranslation() {
  const r = activeRecord();
  if (!r) return setHTML('#trFrames', empty('Load a sequence.'));

  if (effectiveType() === 'protein') {
    setHTML('#trFrames', message('note', 'The active record is already a protein; its properties are shown below.'));
    $('#trFrameSelect').innerHTML = `<option value="input">Input protein (${int(clean(r.seq).length)} aa)</option>`;
    renderProteinProps(clean(r.seq));
    return;
  }

  const seq = dnaSeq();
  const frames = sixFrames(seq, state.code);
  setHTML('#trFrames',
    frames.map((f) => {
      const stops = (f.protein.match(/\*/g) || []).length;
      return `<h3 style="margin-bottom:4px">Frame ${h(f.frame)} <span class="badge">${int(f.protein.length)} aa</span> <span class="badge">${stops} stop${stops === 1 ? '' : 's'}</span></h3>` +
        `<pre class="seqview">${sequenceView(f.protein, { width: 60 })}</pre>`;
    }).join(''));

  $('#trFrameSelect').innerHTML = frames
    .map((f, i) => `<option value="${i}">Frame ${h(f.frame)} — ${int(f.protein.length)} aa</option>`)
    .join('');
  renderProteinProps(frames[0].protein);
  $('#trFrameSelect').onchange = (e) => {
    const idx = e.target.value;
    renderProteinProps(idx === 'input' ? clean(r.seq) : frames[Number(idx)].protein);
  };
}

function renderProteinProps(protein) {
  const p = protein.replace(/\*/g, '');
  setHTML('#trTiles', tiles([
    { k: 'Residues', v: int(p.length), u: 'aa' },
    { k: 'Mass', v: num(proteinMolecularWeight(p) / 1000, 2), u: 'kDa' },
    { k: 'Theoretical pI', v: num(isoelectricPoint(p), 2), u: '' },
    { k: 'GRAVY', v: num(gravy(p), 3), u: '' },
    { k: 'Terminators', v: int((protein.match(/\*/g) || []).length), u: '' }
  ]));
  const comp = aaComposition(p);
  setHTML('#trComposition',
    compositionBars(comp.map((c) => ({ label: `${c.aa} ${c.name}`, count: c.count, percent: c.percent })), { labelHead: 'Residue' }) +
    `<p class="cite" style="margin-top:8px">Mass from average isotopic residue masses plus one water. pI by bisection on net charge using Lehninger pK<sub>a</sub> values. GRAVY per Kyte &amp; Doolittle (1982).</p>`);
  bindTips($('#trComposition'));
}

/* ---------------------------------------------------------- RESTRICTION */

function renderRestriction() {
  if (!activeRecord() || !isNucleotide()) {
    setHTML('#reSummary', empty('Load a nucleotide sequence.'));
    setHTML('#reMap', '');
    setHTML('#reTable', '');
    return;
  }
  runRestriction();
}

function runRestriction() {
  const seq = dnaSeq();
  const maxCutsRaw = $('#reMaxCuts').value;
  const maxCuts = maxCutsRaw === '' ? null : Number(maxCutsRaw);
  const circular = state.topology === 'circular';
  let mapped = mapEnzymes(seq, { circular, maxCuts, includeNonCutters: $('#reNonCutters').checked });
  if ($('#reBlunt').checked) mapped = mapped.filter((m) => m.overhang === 'blunt');
  state.results.restriction = mapped;

  const cutters = mapped.filter((m) => m.count > 0);
  const unique = cutters.filter((m) => m.count === 1);
  setHTML('#reSummary',
    `<p class="cite" style="margin-top:10px">${ENZYMES.length} enzymes screened against ${int(seq.length)} ${circular ? 'bp (circular)' : 'nt (linear)'}: ` +
    `<b>${unique.length}</b> cut exactly once, <b>${cutters.length}</b> cut at least once. ` +
    `Non-palindromic sites are searched on both strands; degenerate and spacer sites are matched in full.</p>`);

  setHTML('#reMap',
    restrictionMapChart(mapped, seq.length, circular) ||
    empty('No enzymes to map under the current filter.'));

  const cols = [
    { key: 'enzyme', label: 'Enzyme', cls: 'mono', fmt: (v) => `<a href="#" data-enz="${h(v)}" style="color:var(--series-1);text-decoration:none">${h(v)}</a>` },
    { key: 'site', label: 'Recognition site', cls: 'mono' },
    { key: 'overhang', label: 'Ends' },
    { key: 'palindromic', label: 'Palindromic', fmt: (v) => (v ? 'yes' : 'no') },
    { key: 'count', label: 'Sites', align: 'num', fmt: (v) => int(v) },
    { key: 'sites', label: 'Positions', cls: 'mono', fmt: (v) => (v.length ? v.slice(0, 12).map((s) => int(s.position)).join(', ') + (v.length > 12 ? ` … (+${v.length - 12})` : '') : '—') }
  ];
  setHTML('#reTable', table(cols, mapped, { emptyText: 'No enzymes matched the filter.' }));

  $$('#reTable a[data-enz]').forEach((a) => {
    a.addEventListener('click', (e) => {
      e.preventDefault();
      const field = $('#digestEnzymes');
      const have = field.value.split(',').map((s) => s.trim()).filter(Boolean);
      if (!have.includes(a.dataset.enz)) have.push(a.dataset.enz);
      field.value = have.join(', ');
      runDigest();
    });
  });
  bindTips($('#reMap'));
}

function runDigest() {
  const names = $('#digestEnzymes').value.split(',').map((s) => s.trim()).filter(Boolean);
  const known = names.filter((n) => ENZYMES.some((e) => e.name.toLowerCase() === n.toLowerCase()));
  const unknown = names.filter((n) => !known.some((k) => k.toLowerCase() === n.toLowerCase()));
  const canonical = known.map((n) => ENZYMES.find((e) => e.name.toLowerCase() === n.toLowerCase()).name);

  if (!canonical.length) {
    setHTML('#digestTable', empty('Name one or more enzymes, or click an enzyme in the table above.'));
    setHTML('#digestGel', '');
    return;
  }
  const seq = dnaSeq();
  const res = digest(seq, canonical, state.topology === 'circular');
  state.results.digest = { enzymes: canonical, ...res };

  const sorted = [...res.fragments].sort((a, b) => b.length - a.length);
  setHTML('#digestTable',
    (unknown.length ? message('warn', `Not in the enzyme set, ignored: ${unknown.map((u) => `<span class="mono">${h(u)}</span>`).join(', ')}`) : '') +
    `<p class="cite">${res.fragments.length} fragment${res.fragments.length === 1 ? '' : 's'} from ${canonical.length} enzyme${canonical.length === 1 ? '' : 's'} (${h(canonical.join(' + '))}), ${res.cuts.length} cut site${res.cuts.length === 1 ? '' : 's'}.</p>` +
    table([
      { key: 'length', label: 'Length (bp)', align: 'num', fmt: (v) => int(v) },
      { key: 'start', label: 'From', align: 'num', fmt: (v) => int(v) },
      { key: 'end', label: 'To', align: 'num', fmt: (v) => int(v) },
      { key: 'pct', label: '% of molecule', align: 'num', fmt: (v) => num(v, 1) }
    ], sorted.map((f) => ({ ...f, pct: (f.length / seq.length) * 100 })), { maxHeight: '300px' }));
  setHTML('#digestGel', gelChart(sorted));
  bindTips($('#digestGel'));
}

/* --------------------------------------------------------------- PRIMER */

function renderPrimerDefaults() {
  const seq = dnaSeq();
  if (!seq) return;
  $('#pTargetStart').max = seq.length;
  $('#pTargetEnd').max = seq.length;
}

function runPrimerDesign() {
  const seq = dnaSeq();
  if (!seq) return setHTML('#primerStatus', message('warn', 'Load a nucleotide sequence first.'));
  if (!isNucleotide()) return setHTML('#primerStatus', message('warn', 'Primer design needs a nucleotide sequence.'));

  const [minLen, maxLen] = parseRange($('#pLen').value, [18, 25]);
  const [minTm, maxTm] = parseRange($('#pTm').value, [57, 63]);
  const [minGc, maxGc] = parseRange($('#pGc').value, [40, 60]);
  const [minProduct, maxProduct] = parseRange($('#pProduct').value, [100, 1000]);
  // Both fields blank means "search the whole sequence", which is the default
  // and the only sensible starting point for someone who does not yet know
  // which region they want.
  const rawStart = $('#pTargetStart').value.trim();
  const rawEnd = $('#pTargetEnd').value.trim();
  const hasTarget = rawStart !== '' && rawEnd !== '' && Number(rawEnd) > Number(rawStart);
  const targetStart = hasTarget ? Math.max(1, Math.min(seq.length, Number(rawStart))) : null;
  const requestedEnd = hasTarget ? Number(rawEnd) : null;
  const targetEnd = hasTarget ? Math.max(targetStart, Math.min(seq.length, requestedEnd)) : null;

  // Silently acting on an impossible setting is how a search returns nothing
  // for a reason the user cannot see. Say what was adjusted, and why.
  const notes = [];
  if (hasTarget && requestedEnd > seq.length) {
    notes.push(`target end ${int(requestedEnd)} is beyond the sequence ` +
      `(${int(seq.length)} nt); using ${int(seq.length)}`);
  }
  if (minLen < 15 || maxLen > 40) {
    notes.push(`primer length ${int(minLen)}–${int(maxLen)} nt is outside the usual ` +
      '15–40 nt; the nearest-neighbour model and these filters assume ordinary oligos');
  }
  if (maxTm <= minTm && minTm === maxTm) {
    notes.push(`the T<sub>m</sub> window is a single value (${num(minTm, 1)} °C); ` +
      'almost nothing will match it');
  }
  if (maxTm < 20) {
    notes.push(`the T<sub>m</sub> window tops out at ${num(maxTm, 1)} °C, far below ` +
      'any usable primer; clear the field to restore 57–63 °C');
  }

  setHTML('#primerStatus', message('note', 'Searching…'));

  const t0 = performance.now();
  const res = designPrimers(seq, {
    ...(hasTarget ? { targetStart, targetEnd } : {}),
    minLen, maxLen, minTm, maxTm, optTm: (minTm + maxTm) / 2,
    minGc, maxGc,
    minProduct, maxProduct,
    maxTmDiff: Number($('#pTmDiff').value) || 2,
    maxPolyX: Number($('#pPolyX').value) || 4,
    gcClamp: $('#pGcClamp').checked,
    maxPairs: Number($('#pMaxPairs').value) || 20,
    ...state.conditions
  });
  const ms = performance.now() - t0;
  state.results.primers = res;

  setHTML('#primerStatus',
    res.pairs.length
      ? message('note', `${res.pairs.length} pair${res.pairs.length === 1 ? '' : 's'} from ${res.forwardCandidates.length}×${res.reverseCandidates.length} candidates in ${num(ms, 0)} ms. ${hasTarget ? `Target ${int(targetStart)}–${int(targetEnd)}` : 'Whole sequence searched'}; pairs are ranked by a combined penalty (T<sub>m</sub> deviation, GC, dimers, hairpins, clamp).`)
      : message('warn',
          `No pair satisfied every constraint. ${explainNoPairs(res) ?? ''} ` +
          `${hasTarget ? `Target ${int(targetStart)}–${int(targetEnd)}` : 'Whole sequence'}; product ${int(minProduct)}–${int(maxProduct)} nt; ` +
          `T<sub>m</sub> ${num(minTm, 1)}–${num(maxTm, 1)} °C; length ${int(minLen)}–${int(maxLen)} nt.` +
          (notes.length ? ` Note: ${notes.join('; ')}.` : '')));

  if (notes.length && res.pairs.length) {
    setHTML('#primerStatus',
      $('#primerStatus').innerHTML + message('warn', `Note: ${notes.join('; ')}.`));
  }

  const rows = res.pairs.map((p, i) => ({
    rank: i + 1,
    fseq: p.forward.seq,
    fpos: `${p.forward.start}–${p.forward.end}`,
    ftm: p.forward.tm,
    fgc: p.forward.gc,
    rseq: p.reverse.seq,
    rpos: `${p.reverse.start}–${p.reverse.end}`,
    rtm: p.reverse.tm,
    rgc: p.reverse.gc,
    product: p.productSize,
    tmDiff: p.tmDiff,
    dimer: p.endCrossComp,
    flags: [...p.forward.warnings, ...p.reverse.warnings]
  }));

  setHTML('#primerTable', table([
    { key: 'rank', label: '#', align: 'num' },
    { key: 'fseq', label: 'Forward (5′→3′)', cls: 'mono' },
    { key: 'fpos', label: 'Position', cls: 'mono' },
    { key: 'ftm', label: 'Tm °C', align: 'num', fmt: (v) => num(v, 1) },
    { key: 'fgc', label: 'GC %', align: 'num', fmt: (v) => num(v, 0) },
    { key: 'rseq', label: 'Reverse (5′→3′)', cls: 'mono' },
    { key: 'rpos', label: 'Position', cls: 'mono' },
    { key: 'rtm', label: 'Tm °C', align: 'num', fmt: (v) => num(v, 1) },
    { key: 'rgc', label: 'GC %', align: 'num', fmt: (v) => num(v, 0) },
    { key: 'product', label: 'Product', align: 'num', fmt: (v) => int(v) },
    { key: 'tmDiff', label: 'ΔTm', align: 'num', fmt: (v) => num(v, 1) },
    { key: 'dimer', label: '3′ dimer', align: 'num', fmt: (v) => (v > 2 ? `<span class="badge warn">${v} bp</span>` : `${v} bp`) },
    { key: 'flags', label: 'Notes', fmt: (v) => (v.length ? `<span class="badge warn" title="${h(v.join('; '))}">${v.length} flag${v.length === 1 ? '' : 's'}</span>` : '<span class="badge pass">clean</span>') }
  ], rows, { emptyText: 'No pairs to show.' }));
}

function renderOligoCheck() {
  const oligo = ($('#oligoInput')?.value || '').trim();
  if (!oligo) return setHTML('#oligoResult', '');
  const ev = evaluatePrimer(oligo, state.conditions);
  const t = tmAll(ev.seq, state.conditions);
  setHTML('#oligoResult',
    tiles([
      { k: 'Length', v: int(ev.length), u: 'nt' },
      { k: 'Tm (NN)', v: num(t.nearestNeighbour, 1), u: '°C' },
      { k: 'Tm (Wallace)', v: num(t.wallace, 0), u: '°C' },
      { k: 'Tm (GC formula)', v: num(t.gcFormula, 1), u: '°C' },
      { k: 'GC', v: num(ev.gc, 1), u: '%' },
      { k: 'ΔH°', v: num(t.dH, 1), u: 'kcal/mol' },
      { k: 'ΔS°', v: num(t.dS, 1), u: 'cal/mol·K' }
    ]) +
    `<div style="margin-top:12px">` +
    (ev.warnings.length
      ? `<div class="warnmsg"><b>${ev.warnings.length} issue${ev.warnings.length === 1 ? '' : 's'}:</b><ul style="margin:5px 0 0 16px;padding:0">${ev.warnings.map((w) => `<li>${h(w)}</li>`).join('')}</ul></div>`
      : `<div class="note">No design rule violated: length, T<sub>m</sub>, GC, 3′ clamp, 3′ stability, homopolymer runs, self-dimer and hairpin all within limits.</div>`) +
    `</div>` +
    table([{ key: 'k', label: 'Metric' }, { key: 'v', label: 'Value', align: 'num', fmt: (v) => v }], [
      { k: 'Reverse complement', v: `<span class="mono">${h(reverseComplement(ev.seq))}</span>` },
      { k: '3′ GC clamp', v: ev.gcClamp ? 'present' : 'absent' },
      { k: 'G+C in last 5 nt', v: int(ev.gc3) },
      { k: 'Longest homopolymer', v: int(ev.homopolymer) },
      { k: 'Self-complementarity (max)', v: `${int(ev.selfComp)} bp` },
      { k: "3′ self-dimer", v: `${int(ev.endSelfComp)} bp` },
      { k: 'Hairpin stem (heuristic)', v: `${int(ev.hairpin)} bp` },
      { k: 'ε₂₆₀', v: `${int(extinctionCoefficient(ev.seq))} L·mol⁻¹·cm⁻¹` },
      { k: "Mass (5'-OH)", v: `${int(molecularWeight(ev.seq))} g/mol` }
    ]));
}

/* ------------------------------------------------------------ ALIGNMENT */

function runAlignment() {
  const a = firstSeqOf($('#alnA').value);
  const b = firstSeqOf($('#alnB').value);
  if (!a || !b) return setHTML('#alnStatus', message('warn', 'Both sequences are required.'));

  const matrixKey = $('#alnMatrix').value;
  const mode = $('#alnMode').value;
  const cells = a.length * b.length;
  if (cells > 16e6) {
    return setHTML('#alnStatus', message('error',
      `Alignment matrix would be ${int(a.length)} × ${int(b.length)} = ${int(cells)} cells, beyond what is safe in a browser tab. Align a sub-region instead.`));
  }

  setHTML('#alnStatus', message('note', 'Aligning…'));
  const t0 = performance.now();
  const res = align(a, b, {
    mode,
    matrix: matrixKey,
    gapOpen: Number($('#alnGapOpen').value),
    gapExtend: Number($('#alnGapExtend').value),
    freeEndGaps: $('#alnFreeEnds').checked
  });
  const ms = performance.now() - t0;
  state.results.alignment = { res, nameA: nameOf($('#alnA').value, 'Query'), nameB: nameOf($('#alnB').value, 'Sbjct') };

  setHTML('#alnStatus', message('note',
    `${mode === 'local' ? 'Smith–Waterman' : 'Needleman–Wunsch'} with ${h(MATRICES[matrixKey].name)}, gap open ${num(Number($('#alnGapOpen').value), 1)} / extend ${num(Number($('#alnGapExtend').value), 1)} — ${int(cells)} cells in ${num(ms, 0)} ms.`));

  setHTML('#alnTiles', tiles([
    { k: 'Score', v: num(res.score, 1), u: '' },
    { k: 'Length', v: int(res.alignmentLength), u: 'cols' },
    { k: 'Identity', v: num(res.identityPercent, 1), u: '%' },
    { k: 'Similarity', v: num(res.similarityPercent, 1), u: '%' },
    { k: 'Gaps', v: num(res.gapPercent, 1), u: '%' },
    { k: 'Identities', v: `${int(res.identities)}/${int(res.alignmentLength)}`, u: '' }
  ]));
  $('#alnView').textContent = formatAlignment(res, {
    width: 60,
    nameA: state.results.alignment.nameA,
    nameB: state.results.alignment.nameB
  });
}

function firstSeqOf(text) {
  const recs = parseFasta(text);
  return recs.length ? clean(recs[0].seq) : '';
}
function nameOf(text, fallback) {
  const recs = parseFasta(text);
  return recs.length && recs[0].id !== 'unnamed' ? recs[0].id.slice(0, 14) : fallback;
}

/* ---------------------------------------------------------------- MOTIF */

function renderMotif() {
  setHTML('#motifStatus', '');
  if (!activeRecord()) setHTML('#motifTable', empty('Load a sequence.'));
}

function runMotif() {
  const r = activeRecord();
  if (!r) return setHTML('#motifStatus', message('warn', 'Load a sequence first.'));
  const pattern = $('#motifPattern').value.trim();
  if (!pattern) return setHTML('#motifStatus', message('warn', 'Enter a pattern.'));

  const syntax = $('#motifSyntax').value;
  let out;
  try {
    out = findMotifs(effectiveType() === 'protein' ? clean(r.seq) : dnaSeq(), pattern, {
      syntax,
      bothStrands: $('#motifBoth').checked && effectiveType() !== 'protein',
      overlapping: $('#motifOverlap').checked
    });
  } catch (err) {
    return setHTML('#motifStatus', message('error', `Invalid pattern: ${h(err.message)}`));
  }
  state.results.motifs = { pattern, syntax, ...out };

  setHTML('#motifStatus', message('note',
    `${out.hits.length} hit${out.hits.length === 1 ? '' : 's'} · expanded pattern <code>${h(out.regex)}</code>` +
    (out.degeneracy ? ` · matches ${int(out.degeneracy)} distinct sequence${out.degeneracy === 1 ? '' : 's'}` : '')));

  setHTML('#motifTable', table([
    { key: 'start', label: 'Start', align: 'num', fmt: (v) => int(v) },
    { key: 'end', label: 'End', align: 'num', fmt: (v) => int(v) },
    { key: 'strand', label: 'Strand' },
    { key: 'match', label: 'Match', cls: 'mono' },
    { key: 'context', label: 'Context (±10)', cls: 'mono', fmt: (c) => `${h(c.left)}<span class="hit" style="background:color-mix(in srgb,var(--series-4) 45%,transparent);border-radius:2px">${h(c.match)}</span>${h(c.right)}` }
  ], out.hits, { emptyText: 'No hits.' }));

  if (out.hits.length && effectiveType() !== 'protein') {
    setHTML('#ovSeqView', sequenceView(activeSeq(), {
      highlights: out.hits.filter((x) => x.strand === '+').map((x) => ({ start: x.start, end: x.end, cls: 'hit' }))
    }));
  }
}

function runCpg() {
  const r = activeRecord();
  if (!r || !isNucleotide()) return setHTML('#cpgOut', message('warn', 'Load a nucleotide sequence.'));
  const islands = cpgIslands(dnaSeq(), {
    window: Number($('#cpgWindow').value) || 200,
    step: 10,
    minGc: Number($('#cpgGc').value) || 50,
    minRatio: Number($('#cpgRatio').value) || 0.6
  });
  setHTML('#cpgOut',
    `<p class="cite">${islands.length} island${islands.length === 1 ? '' : 's'} after merging overlapping windows.</p>` +
    table([
      { key: 'start', label: 'Start', align: 'num', fmt: (v) => int(v) },
      { key: 'end', label: 'End', align: 'num', fmt: (v) => int(v) },
      { key: 'length', label: 'Length', align: 'num', fmt: (v) => int(v) },
      { key: 'gc', label: 'GC %', align: 'num', fmt: (v) => num(v, 1) },
      { key: 'obsExp', label: 'CpG obs/exp', align: 'num', fmt: (v) => num(v, 2) }
    ], islands, { emptyText: 'No region met all three criteria.' }));
}

/* ---------------------------------------------------------------- CODON */

/** Populate the "coding sequence to analyse" selector from the current ORFs. */
function refreshCodonSource() {
  const sel = $('#codonSource');
  if (!sel) return;
  const prev = sel.value;
  const orfs = state.results.orfs || [];
  const opts = [`<option value="frame1">Whole record, frame 1 (${int(Math.floor(dnaSeq().length / 3))} codons)</option>`];
  orfs.slice(0, 30).forEach((o, i) => {
    opts.push(`<option value="orf:${i}">ORF ${i + 1}: ${o.strand}${o.frame} ${int(o.start)}–${int(o.end)}, ${int(o.aaLength)} aa</option>`);
  });
  sel.innerHTML = opts.join('');
  sel.value = [...sel.options].some((o) => o.value === prev) ? prev : (orfs.length ? 'orf:0' : 'frame1');
}

/** The sequence the codon panel should analyse, with a label for reporting. */
function codonTarget() {
  const sel = $('#codonSource');
  const choice = sel ? sel.value : 'frame1';
  if (choice.startsWith('orf:')) {
    const orf = state.results.orfs[Number(choice.slice(4))];
    if (orf) return { seq: orf.nt, label: `ORF ${orf.strand}${orf.frame} ${int(orf.start)}–${int(orf.end)}`, isOrf: true };
  }
  return { seq: dnaSeq(), label: 'whole record, frame 1', isOrf: false };
}

function renderCodon() {
  if (!activeRecord() || !isNucleotide()) {
    setHTML('#codonStatus', empty('Load a coding nucleotide sequence.'));
    setHTML('#codonTiles', '');
    setHTML('#rscuChart', '');
    setHTML('#codonTable', '');
    return;
  }
  refreshCodonSource();
}

function runCodon() {
  const target = codonTarget();
  const seq = target.seq;
  if (!seq) return setHTML('#codonStatus', message('warn', 'Load a nucleotide sequence.'));
  const usage = codonUsage(seq, state.code);
  const counts = codonCounts(seq);
  const weights = $('#caiRef').value === 'self'
    ? relativeAdaptiveness(counts, state.code)
    : relativeAdaptiveness(ECOLI_HIGH_EXPRESSION, state.code);
  const caiVal = cai(seq, weights, state.code);
  const nc = ncDetails(seq, state.code);
  state.results.codon = { usage, caiVal, nc, label: target.label };

  const remainder = seq.length % 3;
  const warnings = [];
  if (remainder) warnings.push(`Length ${int(seq.length)} is not a multiple of three; the final ${remainder} nt ${remainder === 1 ? 'base is' : 'bases are'} ignored.`);
  if (!target.isOrf) warnings.push('Reading frame 1 of the whole record, which is only meaningful if the record is itself a coding sequence. Pick an ORF above instead, or run the ORF panel first.');
  if (Number.isFinite(nc.nc) && !nc.reliable) {
    warnings.push(
      `N<sub>c</sub> is an unreliable estimate here: ${nc.imputed.length ? `the ${nc.imputed.join('-, ')}-fold degenerate class${nc.imputed.length > 1 ? 'es were' : ' was'} not estimable and ${nc.imputed.length > 1 ? 'were' : 'was'} imputed from the other classes; ` : ''}${int(nc.nCodons)} codons sit in degenerate families (≥ 100 recommended).`
    );
  }
  if (!Number.isFinite(nc.nc)) warnings.push('N<sub>c</sub> is undefined: no degenerate codon family had an estimable homozygosity.');

  setHTML('#codonStatus',
    (warnings.length ? message('warn', warnings.join('<br>')) : '') +
    message('note', `${int(usage.totalCodons)} unambiguous codons from <b>${h(target.label)}</b>, genetic code ${usage.code.id} (${h(usage.code.name)}).`));

  const gc3seq = seq.split('').filter((_, i) => i % 3 === 2).join('');
  setHTML('#codonTiles', tiles([
    { k: 'Codons', v: int(usage.totalCodons), u: '' },
    { k: 'CAI', v: num(caiVal, 3), u: '' },
    { k: 'Nc', v: Number.isFinite(nc.nc) ? num(nc.nc, 1) : '—', u: nc.reliable ? '' : '(see note)' },
    { k: 'GC3', v: num(gcContent(gc3seq), 1), u: '%' }
  ]));

  setHTML('#rscuChart', rscuChart(usage.rows) +
    `<p class="cite" style="margin-top:8px">Bars above the dashed line (blue) are used more than expected among their synonymous family; bars below (orange), less. CAI uses ${$('#caiRef').value === 'self' ? 'the sequence itself' : 'highly expressed <i>E. coli</i> genes'} as the reference set. N<sub>c</sub> ranges from 20 (one codon per amino acid) to 61 (no bias).</p>`);

  setHTML('#codonTable', table([
    { key: 'codon', label: 'Codon', cls: 'mono' },
    { key: 'aa', label: 'AA', cls: 'mono' },
    { key: 'aa3', label: 'Residue' },
    { key: 'count', label: 'Count', align: 'num', fmt: (v) => int(v) },
    { key: 'per1000', label: 'Per 1000', align: 'num', fmt: (v) => num(v, 1) },
    { key: 'fractionOfAa', label: 'Fraction of AA', align: 'num', fmt: (v) => num(v * 100, 1) },
    { key: 'rscu', label: 'RSCU', align: 'num', fmt: (v) => num(v, 2) }
  ], usage.rows, { maxHeight: '520px' }));
  bindTips($('#rscuChart'));
}

/* -------------------------------------------------------------- METHODS */

const REFERENCES = [
  'Needleman SB, Wunsch CD (1970) A general method applicable to the search for similarities in the amino acid sequence of two proteins. <i>J Mol Biol</i> 48:443–453.',
  'Smith TF, Waterman MS (1981) Identification of common molecular subsequences. <i>J Mol Biol</i> 147:195–197.',
  'Gotoh O (1982) An improved algorithm for matching biological sequences. <i>J Mol Biol</i> 162:705–708.',
  'Henikoff S, Henikoff JG (1992) Amino acid substitution matrices from protein blocks. <i>PNAS</i> 89:10915–10919.',
  'SantaLucia J Jr (1998) A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. <i>PNAS</i> 95:1460–1465.',
  'von Ahsen N, Wittwer CT, Schütz E (2001) Oligonucleotide melting temperatures under PCR conditions. <i>Clin Chem</i> 47:1956–1961.',
  'Wallace RB et al. (1979) Hybridization of synthetic oligodeoxyribonucleotides to ΦX174 DNA. <i>Nucleic Acids Res</i> 6:3543–3557.',
  'Marmur J, Doty P (1962) Determination of the base composition of deoxyribonucleic acid from its thermal denaturation temperature. <i>J Mol Biol</i> 5:109–118.',
  'Sharp PM, Tuohy TM, Mosurski KR (1986) Codon usage in yeast: cluster analysis clearly differentiates highly and lowly expressed genes. <i>Nucleic Acids Res</i> 14:5125–5143.',
  'Sharp PM, Li WH (1987) The codon adaptation index — a measure of directional synonymous codon usage bias. <i>Nucleic Acids Res</i> 15:1281–1295.',
  'Wright F (1990) The “effective number of codons” used in a gene. <i>Gene</i> 87:23–29.',
  'Kyte J, Doolittle RF (1982) A simple method for displaying the hydropathic character of a protein. <i>J Mol Biol</i> 157:105–132.',
  'Gardiner-Garden M, Frommer M (1987) CpG islands in vertebrate genomes. <i>J Mol Biol</i> 196:261–282.',
  'Roberts RJ et al. (2023) REBASE — a database for DNA restriction and modification. <i>Nucleic Acids Res</i> 51:D629–D630.',
  'Cornish-Bowden A (1985) Nomenclature for incompletely specified bases in nucleic acid sequences. <i>Nucleic Acids Res</i> 13:3021–3030.'
];

function renderMethods() {
  setHTML('#methodsText', `
    <p>Sequence analyses were performed in SeqEnclave v${VERSION}, a dependency-free client-side workbench.
    Base composition and GC content were computed excluding IUPAC ambiguity codes from the denominator.
    Oligonucleotide melting temperatures were calculated with the unified nearest-neighbour thermodynamic
    parameters of SantaLucia (1998), with the entropic salt correction of the same work and conversion of
    divalent to monovalent cation equivalents following von Ahsen et al. (2001) ([Na⁺]<sub>eq</sub> =
    [Na⁺] + 120 × √([Mg²⁺] − [dNTP]), concentrations in mmol/L).
    Open reading frames were identified in all six frames using NCBI genetic code tables, with ATG-only
    initiation unless alternative initiators were enabled.
    Restriction sites were mapped against recognition sequences and cut coordinates from REBASE, matching
    degenerate and spacer-containing sites in full and searching non-palindromic sites on both strands.
    Pairwise alignments used Needleman–Wunsch (global) or Smith–Waterman (local) dynamic programming with
    affine gap penalties implemented after Gotoh (1982), scored with EDNAFULL (nucleotide) or BLOSUM62
    (protein). Codon usage statistics comprise RSCU (Sharp, Tuohy &amp; Mosurski 1986), the codon adaptation index
    (Sharp &amp; Li 1987) and the effective number of codons (Wright 1990).
    CpG islands were predicted using the criteria of Gardiner-Garden &amp; Frommer (1987).
    Nucleic acid molecular weights were computed from average in-chain residue masses and are reported for
    the 5&#8242;-OH form delivered by standard phosphoramidite synthesis, as quoted by oligonucleotide suppliers;
    a 5&#8242;-phosphorylated oligonucleotide is heavier by 79.98 g/mol. Extinction coefficients use the additive
    per-base model.
    Protein mass, theoretical pI and GRAVY were computed from average isotopic residue masses, bisection
    on net charge, and the hydropathy scale of Kyte &amp; Doolittle (1982), respectively.
    No sequence data were transmitted to any server at any stage of the analysis.</p>
    <details class="methods"><summary>Reporting a figure or table from SeqEnclave</summary>
    <p>Every table carries a CSV export, and every figure is inline SVG — right-click → “Save image as…”,
    or use <b>Export report</b> in the header for a single self-contained HTML file containing the active
    record, the options used and all current results. State the version number and the parameters
    (genetic code, reaction conditions, window sizes, scoring matrix, gap penalties) in the figure legend.</p>
    </details>`);

  setHTML('#citationBlock', `
    <p>If SeqEnclave contributed to work you are publishing, please cite the software and the primary
    method references for the specific analyses you used:</p>
    <pre class="mono-block">SeqEnclave v${VERSION}: a dependency-free client-side workbench for
molecular biology sequence analysis. doi:10.5281/zenodo.25745276.
Available at https://mringhs.github.io/seqenclave/ (source: https://github.com/MrinGhs/seqenclave).</pre>
    <details class="methods"><summary>BibTeX</summary>
    <pre class="mono-block">@software{seqenclave,
  title   = {SeqEnclave: a dependency-free client-side workbench for
             molecular biology sequence analysis},
  version = {${VERSION}},
  doi     = {10.5281/zenodo.25745276},
  year    = {${new Date().getFullYear()}},
  url     = {https://mringhs.github.io/seqenclave/}
}</pre></details>`);

  setHTML('#referenceList', REFERENCES.map((r) => `<li>${r}</li>`).join(''));

  setHTML('#validationNote', `
    <p class="cite">The analysis modules are covered by a unit-test suite (<code>npm test</code>, Node's
    built-in test runner, no dependencies) that checks published worked examples and algorithmic
    invariants, including: the standard and vertebrate-mitochondrial genetic codes against their NCBI
    definitions; translation of a known coding sequence; nearest-neighbour T<sub>m</sub> monotonicity in
    salt and strand concentration and the Mg²⁺/dNTP conversion; ORF coordinates on both strands;
    EcoRI/BglI/StyI/BbsI site and cut positions and the symmetry of palindromic cut offsets; conservation
    of total length across linear and circular digests; alignment identity, symmetry of score, the
    local ≥ global bound, and affine-gap consolidation; RSCU of 1.0 under uniform synonymous usage; and
    CAI of 1.0 for an all-optimal-codon sequence.</p>`);
}

/* --------------------------------------------------------------- export */

function exportReport() {
  const r = activeRecord();
  if (!r) return;
  const when = new Date().toISOString();
  const parts = [];
  parts.push(`<h1>SeqEnclave report</h1><p><b>Record:</b> ${h(r.header)}<br><b>Length:</b> ${int(r.seq.length)}<br><b>Type:</b> ${h(effectiveType())}<br><b>Topology:</b> ${h(state.topology)}<br><b>Genetic code:</b> ${h(state.code)}<br><b>Conditions:</b> ${int(state.conditions.primerConc)} nM oligo, ${state.conditions.na} mM Na⁺, ${state.conditions.mg} mM Mg²⁺, ${state.conditions.dntp} mM dNTPs<br><b>Generated:</b> ${h(when)} by SeqEnclave v${VERSION}</p>`);

  for (const [id, title] of [
    ['panel-overview', 'Overview'],
    ['panel-orf', 'Open reading frames'],
    ['panel-restriction', 'Restriction analysis'],
    ['panel-primer', 'Primers'],
    ['panel-align', 'Alignment'],
    ['panel-motif', 'Motifs'],
    ['panel-codon', 'Codon usage']
  ]) {
    const node = document.getElementById(id);
    if (!node) continue;
    const clone = node.cloneNode(true);
    clone.querySelectorAll('button, input, select, textarea, .btn-row, label.field, .checkline').forEach((n) => n.remove());
    if (clone.textContent.trim().length < 40) continue;
    parts.push(`<h2>${h(title)}</h2>${clone.innerHTML}`);
  }

  const css = [...document.styleSheets]
    .flatMap((s) => { try { return [...s.cssRules].map((x) => x.cssText); } catch { return []; } })
    .join('\n');

  const html = `<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>SeqEnclave report — ${h(r.id)}</title><style>${css}</style></head>
<body style="padding:24px;max-width:1100px;margin:0 auto">${parts.join('\n')}
<hr><p class="cite">Produced entirely in the browser by SeqEnclave v${VERSION}; no sequence data left this machine.</p>
</body></html>`;
  download(`seqenclave_report_${r.id.replace(/[^\w.-]/g, '_')}.html`, html, 'text/html');
}

/* ----------------------------------------------------------- panel wiring */

function wirePanels() {
  // Overview
  $('#btnGcRedraw').addEventListener('click', drawGc);
  $('#btnRevComp').addEventListener('click', () => {
    const r = activeRecord();
    if (!r) return;
    r.seq = reverseComplement(r.seq);
    r.header = `${r.header} [reverse complement]`;
    renderAll();
  });
  $('#btnTranscribe').addEventListener('click', () => {
    const r = activeRecord();
    if (!r) return;
    r.seq = transcribe(r.seq);
    state.type = 'rna';
    $('#typeSelect').value = 'rna';
    renderAll();
  });
  $('#btnCopySeq').addEventListener('click', async () => {
    const r = activeRecord();
    if (!r) return;
    const text = toFasta([r]);
    try {
      await navigator.clipboard.writeText(text);
      $('#btnCopySeq').textContent = 'Copied ✓';
      setTimeout(() => ($('#btnCopySeq').textContent = 'Copy FASTA'), 1400);
    } catch {
      download(`${r.id}.fasta`, text);
    }
  });

  // ORF
  $('#btnOrf').addEventListener('click', runOrf);
  ['#orfMinAa', '#orfBothStrands', '#orfRequireStart', '#orfAltStarts'].forEach((s) =>
    $(s).addEventListener('change', runOrf));
  $('#btnOrfCsv').addEventListener('click', () => {
    const orfs = state.results.orfs;
    if (!orfs.length) return;
    download(`${activeRecord().id}_orfs.csv`, toCsv([
      { key: 'strand', label: 'strand' }, { key: 'frame', label: 'frame' },
      { key: 'start', label: 'start' }, { key: 'end', label: 'end' },
      { key: 'length', label: 'length_nt' }, { key: 'aaLength', label: 'length_aa' },
      { key: 'startCodon', label: 'start_codon' }, { key: 'hasStop', label: 'terminated' },
      { key: 'protein', label: 'protein' }
    ], orfs), 'text/csv');
  });
  $('#btnOrfFasta').addEventListener('click', () => {
    const orfs = state.results.orfs;
    if (!orfs.length) return;
    const id = activeRecord().id;
    download(`${id}_orf_proteins.fasta`, toFasta(orfs.map((o, i) => ({
      header: `${id}_orf${i + 1} strand=${o.strand} frame=${o.frame} ${o.start}-${o.end} len=${o.aaLength}aa`,
      seq: o.protein
    }))));
  });

  // Restriction
  $('#btnRestriction').addEventListener('click', runRestriction);
  ['#reMaxCuts', '#reBlunt', '#reNonCutters'].forEach((s) => $(s).addEventListener('change', runRestriction));
  $('#btnDigest').addEventListener('click', runDigest);
  $('#digestEnzymes').addEventListener('keydown', (e) => { if (e.key === 'Enter') runDigest(); });
  $('#btnDigestClear').addEventListener('click', () => {
    $('#digestEnzymes').value = '';
    setHTML('#digestTable', '');
    setHTML('#digestGel', '');
  });
  $('#btnReCsv').addEventListener('click', () => {
    const m = state.results.restriction;
    if (!m.length) return;
    download(`${activeRecord().id}_restriction.csv`, toCsv([
      { key: 'enzyme', label: 'enzyme' }, { key: 'site', label: 'recognition_site' },
      { key: 'overhang', label: 'ends' }, { key: 'count', label: 'n_sites' },
      { key: 'positions', label: 'positions', get: (r) => r.sites.map((s) => s.position).join(' ') },
      { key: 'cuts', label: 'top_strand_cuts', get: (r) => r.sites.map((s) => s.cutTop).join(' ') }
    ], m), 'text/csv');
  });

  // Primers
  $('#btnPrimer').addEventListener('click', runPrimerDesign);
  $('#oligoInput').addEventListener('input', renderOligoCheck);
  $('#btnPrimerCsv').addEventListener('click', () => {
    const res = state.results.primers;
    if (!res || !res.pairs.length) return;
    download(`${activeRecord().id}_primers.csv`, toCsv([
      { key: 'rank', label: 'rank', get: (p) => res.pairs.indexOf(p) + 1 },
      { key: 'f', label: 'forward_primer', get: (p) => p.forward.seq },
      { key: 'fs', label: 'forward_start', get: (p) => p.forward.start },
      { key: 'ftm', label: 'forward_tm_c', get: (p) => p.forward.tm.toFixed(2) },
      { key: 'fgc', label: 'forward_gc_pct', get: (p) => p.forward.gc.toFixed(1) },
      { key: 'r', label: 'reverse_primer', get: (p) => p.reverse.seq },
      { key: 're', label: 'reverse_end', get: (p) => p.reverse.end },
      { key: 'rtm', label: 'reverse_tm_c', get: (p) => p.reverse.tm.toFixed(2) },
      { key: 'rgc', label: 'reverse_gc_pct', get: (p) => p.reverse.gc.toFixed(1) },
      { key: 'prod', label: 'product_size_nt', get: (p) => p.productSize },
      { key: 'dtm', label: 'tm_difference_c', get: (p) => p.tmDiff.toFixed(2) },
      { key: 'dimer', label: 'three_prime_cross_dimer_bp', get: (p) => p.endCrossComp }
    ], res.pairs), 'text/csv');
  });

  // Alignment
  $('#btnAlign').addEventListener('click', runAlignment);
  $('#alnMatrix').addEventListener('change', (e) => {
    const m = MATRICES[e.target.value];
    $('#alnGapOpen').value = m.gapOpen;
    $('#alnGapExtend').value = m.gapExtend;
  });
  $('#btnAlignFromRecords').addEventListener('click', () => {
    if (state.records.length < 2) return setHTML('#alnStatus', message('warn', 'Load at least two records in the sidebar first.'));
    $('#alnA').value = `>${state.records[0].header}\n${state.records[0].seq}`;
    $('#alnB').value = `>${state.records[1].header}\n${state.records[1].seq}`;
    runAlignment();
  });
  $('#btnAlnDownload').addEventListener('click', () => {
    const a = state.results.alignment;
    if (!a) return;
    const txt =
      `# SeqEnclave v${VERSION} pairwise alignment\n` +
      `# mode=${a.res.mode} score=${a.res.score.toFixed(2)} identity=${a.res.identityPercent.toFixed(2)}% ` +
      `similarity=${a.res.similarityPercent.toFixed(2)}% gaps=${a.res.gapPercent.toFixed(2)}%\n\n` +
      formatAlignment(a.res, { width: 60, nameA: a.nameA, nameB: a.nameB });
    download('alignment.txt', txt);
  });
  $('#btnIdMatrix').addEventListener('click', () => {
    if (state.records.length < 2) return setHTML('#alnMatrixOut', message('warn', 'Load at least two records.'));
    if (state.records.length > 12) return setHTML('#alnMatrixOut', message('warn', `All-pairs alignment of ${state.records.length} records is ${state.records.length * (state.records.length - 1) / 2} alignments; load 12 or fewer.`));
    const { labels, matrix } = identityMatrixForSet(state.records, { mode: 'global', matrix: $('#alnMatrix').value });
    const head = `<tr><th></th>${labels.map((l) => `<th class="num">${h(l)}</th>`).join('')}</tr>`;
    const body = matrix.map((row, i) =>
      `<tr><th>${h(labels[i])}</th>${row.map((v, j) => {
        const bg = i === j ? 'transparent' : `color-mix(in srgb, var(--series-1) ${Math.round(v * 0.6)}%, transparent)`;
        return `<td class="num" style="background:${bg}">${num(v, 1)}</td>`;
      }).join('')}</tr>`).join('');
    setHTML('#alnMatrixOut', `<div class="table-wrap"><table class="data"><thead>${head}</thead><tbody>${body}</tbody></table></div><p class="cite">Percent identity over the global alignment length.</p>`);
  });

  // Motifs
  $('#btnMotif').addEventListener('click', runMotif);
  $('#motifPattern').addEventListener('keydown', (e) => { if (e.key === 'Enter') runMotif(); });
  $('#motifPreset').addEventListener('change', (e) => {
    const p = PRESET_MOTIFS[Number(e.target.value)];
    if (!p) return;
    $('#motifPattern').value = p.pattern;
    $('#motifSyntax').value = p.syntax;
    runMotif();
  });
  $('#btnMotifCsv').addEventListener('click', () => {
    const m = state.results.motifs;
    if (!m || !m.hits.length) return;
    download(`${activeRecord().id}_motifs.csv`, toCsv([
      { key: 'start', label: 'start' }, { key: 'end', label: 'end' },
      { key: 'strand', label: 'strand' }, { key: 'match', label: 'match' },
      { key: 'ctx', label: 'context', get: (x) => `${x.context.left}|${x.context.match}|${x.context.right}` }
    ], m.hits), 'text/csv');
  });
  $('#btnCpg').addEventListener('click', runCpg);

  // Codon
  $('#btnCodon').addEventListener('click', runCodon);
  $('#caiRef').addEventListener('change', runCodon);
  $('#codonSource').addEventListener('change', runCodon);
  $('#btnCodonCsv').addEventListener('click', () => {
    const c = state.results.codon;
    if (!c) return;
    download(`${activeRecord().id}_codon_usage.csv`, toCsv([
      { key: 'codon', label: 'codon' }, { key: 'aa', label: 'amino_acid' },
      { key: 'count', label: 'count' }, { key: 'per1000', label: 'per_1000', get: (r) => r.per1000.toFixed(2) },
      { key: 'fractionOfAa', label: 'fraction_of_aa', get: (r) => r.fractionOfAa.toFixed(4) },
      { key: 'rscu', label: 'rscu', get: (r) => r.rscu.toFixed(4) }
    ], c.usage.rows), 'text/csv');
  });
}

if (typeof document !== 'undefined') {
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
  else init();
}

export { state, init };
