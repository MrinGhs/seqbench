#!/usr/bin/env node
/**
 * Audit the restriction enzyme panel against REBASE.
 *
 * Recognition sites and cut offsets are the one part of the panel that no
 * internal check can validate: a mistyped cut offset yields a plausible
 * fragment pattern rather than an error, and the naive-scanner oracle in
 * test/oracles.test.js verifies only where sites are found, not where they are
 * cut. This script compares both against REBASE.
 *
 * REBASE's own host is not reachable from every environment, so the reference
 * used is Biopython's Bio/Restriction/Restriction_Dictionary.py, which is
 * generated directly from the REBASE EMBOSS files with no hand transcription
 * and is served from GitHub.
 *
 * Usage:
 *   node tools/audit-enzymes.mjs            # compare, report, exit non-zero on mismatch
 *   node tools/audit-enzymes.mjs --fixture  # print a fresh fixture for oracles.test.js
 *
 * Requires network access. The offline equivalent is the pinned REBASE_404
 * fixture in test/oracles.test.js, which this script regenerates.
 */
import { ENZYMES } from '../src/restriction.js';

const SOURCE =
  'https://raw.githubusercontent.com/biopython/biopython/master/Bio/Restriction/Restriction_Dictionary.py';

/**
 * Biopython records a cut as (fst5, fst3): the top-strand cut counted from the
 * first base of the recognition site, and the bottom-strand cut counted from
 * its last base. This project counts both from the first base.
 */
const toLocal = (site, fst5, fst3) => ({ cut5: fst5, cut3: site.length + fst3 });

function parse(text) {
  const out = new Map();
  const re = /rest_dict\["([A-Za-z0-9]+)"\] = \{([\s\S]*?)\n\}/g;
  let m;
  while ((m = re.exec(text)) !== null) {
    const [, name, body] = m;
    const field = (k) => {
      const f = new RegExp(`"${k}":\\s*(.+?),\\n`).exec(body);
      return f ? f[1].trim() : null;
    };
    const site = field('site');
    const fst5 = Number(field('fst5'));
    const fst3 = Number(field('fst3'));
    if (!site || !Number.isFinite(fst5) || !Number.isFinite(fst3)) continue;
    out.set(name, { site: site.replace(/"/g, ''), fst5, fst3 });
  }
  return out;
}

const res = await fetch(SOURCE);
if (!res.ok) {
  console.error(`Could not fetch the REBASE reference: HTTP ${res.status}`);
  process.exit(2);
}
const text = await res.text();
const version = /Used REBASE emboss files version (\S+)/.exec(text);
const ref = parse(text);
if (ref.size === 0) {
  console.error('The reference file parsed to zero enzymes; its format has changed.');
  process.exit(2);
}

if (process.argv.includes('--fixture')) {
  const lines = ENZYMES.map((e) => {
    const r = ref.get(e.name);
    if (!r) throw new Error(`${e.name} is not in the REBASE reference`);
    const { cut5, cut3 } = toLocal(r.site, r.fst5, r.fst3);
    return `  ${e.name}: ['${r.site}', ${cut5}, ${cut3}]`;
  });
  console.log(`// REBASE emboss files version ${version ? version[1] : 'unknown'}`);
  console.log(lines.join(',\n'));
  process.exit(0);
}

console.log(`REBASE reference: emboss files version ${version ? version[1] : 'unknown'}`);
console.log(`Enzymes in reference: ${ref.size}`);
console.log(`Enzymes in panel:     ${ENZYMES.length}\n`);

const problems = [];
for (const e of ENZYMES) {
  const r = ref.get(e.name);
  if (!r) { problems.push(`${e.name}: absent from REBASE`); continue; }
  const { cut5, cut3 } = toLocal(r.site, r.fst5, r.fst3);
  if (r.site !== e.site) {
    problems.push(`${e.name}: site ${e.site} but REBASE has ${r.site}`);
  } else if (e.cut5 !== cut5 || e.cut3 !== cut3) {
    problems.push(
      `${e.name} (${e.site}): cut ${e.cut5}/${e.cut3} but REBASE has ${cut5}/${cut3}`
    );
  }
}

if (problems.length === 0) {
  console.log(`All ${ENZYMES.length} enzymes match REBASE: site and both cut offsets.`);
  process.exit(0);
}
console.log(`${problems.length} discrepancies:\n`);
for (const p of problems) console.log(`  ${p}`);
process.exit(1);
