/**
 * Performance benchmark for the SeqEnclave analysis modules.
 *
 *   node tools/bench.mjs              print the table
 *   node tools/bench.mjs --write      substitute {{TOKENS}} into a local docs/
 *                                     authoring copy, if one is present
 *
 * Runs in Node on the same V8 engine the browser uses, so figures are
 * representative of in-page performance; re-measure on the machine you intend
 * to report before quoting any figure.
 */
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import os from 'node:os';

import { findOrfs } from '../src/orf.js';
import { mapEnzymes, ENZYMES } from '../src/restriction.js';
import { align } from '../src/align.js';
import { designPrimers } from '../src/primer.js';
import { codonUsage, cai, ncDetails, relativeAdaptiveness, ECOLI_HIGH_EXPRESSION } from '../src/codon.js';
import { parseFasta } from '../src/fasta.js';
import { EXAMPLES } from '../src/examples.js';

const here = dirname(fileURLToPath(import.meta.url));

/** Median of `reps` timed runs, after a warm-up, in milliseconds. */
function timeIt(fn, reps = 9) {
  fn(); // warm up
  const times = [];
  for (let i = 0; i < reps; i++) {
    const t0 = performance.now();
    fn();
    times.push(performance.now() - t0);
  }
  times.sort((a, b) => a - b);
  return times[Math.floor(times.length / 2)];
}

const fmt = (ms) => (ms < 10 ? ms.toFixed(1) : String(Math.round(ms)));

const seqOf = (id) => parseFasta(EXAMPLES.find((e) => e.id === id).fasta)[0].seq;

const plasmid = seqOf('plasmid-demo');
const template = seqOf('primer-demo');
const orfSeq = seqOf('orf-demo');
const pair = parseFasta(EXAMPLES.find((e) => e.id === 'pair-demo').fasta);

const weights = relativeAdaptiveness(ECOLI_HIGH_EXPRESSION);

const results = {
  ORF_LEN: plasmid.length,
  ORF_MS: fmt(timeIt(() => findOrfs(plasmid, { minAa: 30 }))),

  RE_LEN: plasmid.length,
  RE_MS: fmt(timeIt(() => mapEnzymes(plasmid, { circular: true, includeNonCutters: true }))),

  ALN_MS: fmt(timeIt(() => align(pair[0].seq, pair[1].seq, { mode: 'global', matrix: 'EDNAFULL' }))),

  PR_LEN: template.length,
  PR_MS: fmt(timeIt(() => designPrimers(template, { targetStart: 400, targetEnd: 700, minProduct: 350, maxProduct: 900 }), 5)),

  COD_LEN: orfSeq.length,
  COD_MS: fmt(timeIt(() => { codonUsage(orfSeq); cai(orfSeq, weights); ncDetails(orfSeq); }))
};

const env = `Node ${process.version} (V8 ${process.versions.v8}) on ${os.cpus()[0]?.model?.trim() || 'unknown CPU'}, ${Math.round(os.totalmem() / 2 ** 30)} GB RAM, ${os.platform()} ${os.arch()}`;

console.log(`\nSeqEnclave benchmark\n${env}\n`);
console.log('| Operation | Input | Time |');
console.log('|---|---|---|');
console.log(`| Six-frame ORF scan | ${results.ORF_LEN} nt | ${results.ORF_MS} ms |`);
console.log(`| Full restriction map, ${ENZYMES.length} enzymes | ${results.RE_LEN} nt circular | ${results.RE_MS} ms |`);
console.log(`| Global alignment (EDNAFULL, affine) | ${pair[0].seq.length} × ${pair[1].seq.length} nt | ${results.ALN_MS} ms |`);
console.log(`| Primer design, full enumeration | ${results.PR_LEN} nt template | ${results.PR_MS} ms |`);
console.log(`| Codon usage, RSCU, CAI, Nc | ${results.COD_LEN} nt | ${results.COD_MS} ms |`);
console.log('');

if (process.argv.includes('--write')) {
  const path = join(here, '..', 'docs', 'manuscript.md');
  if (!existsSync(path)) {
    console.error(`No authoring copy at ${path}; nothing to substitute into.`);
    process.exit(0);
  }
  let md = readFileSync(path, 'utf8');
  for (const [k, v] of Object.entries(results)) md = md.replaceAll(`{{${k}}}`, String(v));
  md = md.replaceAll('{{ALN_DIMS}}', `${pair[0].seq.length} × ${pair[1].seq.length}`);
  md = md.replaceAll('{{BENCH_ENV}}', env);
  writeFileSync(path, md);
  console.log(`Substituted benchmark tokens into ${path}`);
}
