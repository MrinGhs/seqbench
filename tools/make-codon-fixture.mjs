#!/usr/bin/env node
/**
 * Build the codon-usage validation fixture.
 *
 * The fixture previously held one sequence whose N_c was exactly 20.000 - the
 * minimum the statistic can take. Agreeing with another tool at the floor of a
 * scale demonstrates very little, and the manuscript's claim was about four
 * sequences spanning the range. This generates those four deterministically,
 * so the fixture a reviewer downloads is the fixture the claim was measured on.
 *
 * Bias is graded from uniform synonymous usage (N_c -> 61) to a single codon
 * per amino acid (N_c -> 20).
 *
 * Usage: node tools/make-codon-fixture.mjs [--write]
 */
import { writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { GENETIC_CODES } from '../src/translate.js';
import { ncDetails } from '../src/codon.js';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const write = process.argv.includes('--write');

// Synonymous families of the standard code, stops excluded.
const code = GENETIC_CODES['1'].codons;
const families = new Map();
for (const [codon, aa] of Object.entries(code)) {
  if (aa === '*') continue;
  if (!families.has(aa)) families.set(aa, []);
  families.get(aa).push(codon);
}
for (const list of families.values()) list.sort();
const aas = [...families.keys()].sort();

// Deterministic PRNG, so the fixture is byte-identical on every machine.
let state = 20260101;
const rnd = () => {
  state = (Math.imul(state, 1103515245) + 12345) >>> 0;
  return state / 2 ** 32;
};

/**
 * One coding sequence of `codons` codons at the given bias.
 * bias 0: every synonymous codon equally likely. bias 1: always the first.
 */
function buildCds(codons, bias) {
  const parts = ['ATG'];
  for (let i = 1; i < codons - 1; i++) {
    const aa = aas[Math.floor(rnd() * aas.length)];
    const syn = families.get(aa);
    const pick = rnd() < bias ? 0 : Math.floor(rnd() * syn.length);
    parts.push(syn[pick]);
  }
  parts.push('TAA');
  return parts.join('');
}

const specs = [
  ['uniform_synonymous_usage', 0.0, 'synonymous codons chosen uniformly'],
  ['mild_bias', 0.45, 'moderate preference for one codon per family'],
  ['strong_bias', 0.8, 'strong preference for one codon per family'],
  ['near_single_codon', 0.985, 'almost one codon per amino acid']
];

const records = specs.map(([name, bias, note]) => {
  const seq = buildCds(300, bias);
  const nc = ncDetails(seq);
  return { name, bias, note, seq, nc };
});

console.log('record                       bias   N_c (SeqBench)  reliable');
for (const r of records) {
  console.log(
    `${r.name.padEnd(28)} ${r.bias.toFixed(3)}  ${r.nc.nc.toFixed(3).padStart(8)}` +
    `        ${r.nc.reliable}`
  );
}

const fasta = records.map((r) =>
  `>${r.name} SYNTHETIC — ${r.note}; ${r.seq.length / 3} codons\n` +
  (r.seq.match(/.{1,60}/g) ?? []).join('\n')
).join('\n') + '\n';

if (write) {
  const out = join(root, 'docs', 'validation', '04-codon.fasta');
  writeFileSync(out, fasta);
  console.log(`\nwritten: docs/validation/04-codon.fasta (${records.length} records)`);
} else {
  console.log('\n(dry run; pass --write to update the fixture)');
}
