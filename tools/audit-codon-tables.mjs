#!/usr/bin/env node
/**
 * Audit the genetic code tables in src/translate.js against the NCBI tables as
 * distributed in Biopython (Bio/Data/CodonTable.py), which is generated from
 * NCBI's own data.
 *
 * Transcribing NCBI's printed tables by hand is unreliable: two attempts during
 * development introduced errors into the reference rather than finding errors in
 * the code. This tool removes the transcription step.
 *
 * Usage:
 *   node tools/audit-codon-tables.mjs              compare and report
 *   node tools/audit-codon-tables.mjs --fixture    print the pinned fixture
 *
 * Requires network access to raw.githubusercontent.com.
 */
import { GENETIC_CODES } from '../src/translate.js';

const SOURCE =
  'https://raw.githubusercontent.com/biopython/biopython/master/Bio/Data/CodonTable.py';

const fixtureOnly = process.argv.includes('--fixture');

const res = await fetch(SOURCE);
if (!res.ok) {
  console.error(`Could not fetch the reference tables: HTTP ${res.status}`);
  process.exit(2);
}
const text = await res.text();

// Parse the register_ncbi_table(...) calls. Text only - nothing is evaluated.
const reference = {};
for (const call of text.matchAll(/register_ncbi_table\(([\s\S]*?)\n\)/g)) {
  const body = call[1];
  const id = body.match(/\bid=(\d+)/)?.[1];
  if (!id) continue;
  const tableBlock = body.match(/table=\{([\s\S]*?)\n\s*\},/)?.[1] ?? '';
  const codons = {};
  for (const [, codon, aa] of tableBlock.matchAll(/"([ACGTU]{3})":\s*"([A-Z])"/g)) {
    codons[codon.replaceAll('U', 'T')] = aa;
  }
  const codonList = (name) => {
    const block = body.match(new RegExp(`${name}=\\[([\\s\\S]*?)\\]`))?.[1] ?? '';
    return [...new Set([...block.matchAll(/"([ACGTU]{3})"/g)].map((m) => m[1].replaceAll('U', 'T')))];
  };
  reference[id] = {
    codons,
    starts: codonList('start_codons').sort(),
    stops: codonList('stop_codons').sort()
  };
}

const ids = Object.keys(GENETIC_CODES);

if (fixtureOnly) {
  const rows = ids.map((id) => {
    const r = reference[id];
    const full = { ...r.codons };
    for (const stop of r.stops) full[stop] = '*';
    const aa = Object.keys(full).sort().map((c) => full[c]).join('');
    const starts = r.starts.map((c) => `'${c}'`).join(', ');
    return `  ${id}: { aa: '${aa}', starts: [${starts}] }`;
  });
  console.log('const NCBI_CODON_TABLES = Object.freeze({');
  console.log(rows.join(',\n'));
  console.log('});');
  process.exit(0);
}

let problems = 0;
for (const id of ids) {
  const r = reference[id];
  if (!r) {
    console.log(`table ${id}: NOT FOUND in the reference`);
    problems++;
    continue;
  }
  const code = GENETIC_CODES[id];
  const codonIssues = [];
  for (const [codon, aa] of Object.entries(code.codons)) {
    const expected = r.codons[codon] ?? (r.stops.includes(codon) ? '*' : null);
    if (expected === null) codonIssues.push(`${codon} absent from the reference`);
    else if (aa !== expected) codonIssues.push(`${codon}: ours ${aa}, NCBI ${expected}`);
  }
  const ours = [...code.starts].sort();
  const theirs = [...r.starts].sort();
  const startsMatch = JSON.stringify(ours) === JSON.stringify(theirs);

  if (codonIssues.length === 0 && startsMatch) {
    console.log(`table ${id.padEnd(3)} OK  (64 codons, ${theirs.length} initiators)`);
  } else {
    problems++;
    console.log(`table ${id.padEnd(3)} MISMATCH`);
    for (const issue of codonIssues) console.log(`    codon  ${issue}`);
    if (!startsMatch) {
      console.log(`    starts ours: ${ours.join(' ')}`);
      console.log(`           NCBI: ${theirs.join(' ')}`);
      const missing = theirs.filter((c) => !ours.includes(c));
      const extra = ours.filter((c) => !theirs.includes(c));
      if (missing.length) console.log(`           missing: ${missing.join(' ')}`);
      if (extra.length) console.log(`           extra:   ${extra.join(' ')}`);
    }
  }
}

console.log(
  problems === 0
    ? `\nAll ${ids.length} genetic code tables match NCBI.`
    : `\n${problems} table(s) disagree with NCBI.`
);
process.exit(problems === 0 ? 0 : 1);
