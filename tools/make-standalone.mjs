#!/usr/bin/env node
/**
 * Build a single-file copy of the application that opens from a file:// URL.
 *
 * Browsers refuse to load ES modules across the file:// origin, so the
 * multi-file application cannot simply be double-clicked: the markup renders
 * and nothing runs. Inline scripts are not fetched, so they are exempt. This
 * concatenates the module graph into one inline module, inlines the stylesheet,
 * and emits a single HTML file with no external reference of any kind.
 *
 * The module graph is acyclic, every import is a named import from a sibling
 * file, and no two modules declare the same top-level name, so concatenation in
 * dependency order is sound. Each of those three conditions is checked here
 * rather than assumed: if the code grows a cycle, a default export or a
 * colliding name, this fails instead of emitting a file that is subtly wrong.
 *
 * Usage: node tools/make-standalone.mjs
 */
import { readFileSync, writeFileSync, mkdirSync, readdirSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const srcDir = join(root, 'src');
const version = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8')).version;

/* ------------------------------------------------------- module graph */
const read = (name) => readFileSync(join(srcDir, `${name}.js`), 'utf8');
const importsOf = (text) =>
  [...text.matchAll(/^import[\s\S]*?from\s*'\.\/([a-zA-Z0-9_-]+)\.js';/gm)].map((m) => m[1]);

const order = [];
const state = new Map(); // name -> 'visiting' | 'done'
function visit(name, stack) {
  if (state.get(name) === 'done') return;
  if (state.get(name) === 'visiting') {
    throw new Error(`import cycle: ${[...stack, name].join(' -> ')}`);
  }
  state.set(name, 'visiting');
  for (const dep of importsOf(read(name))) visit(dep, [...stack, name]);
  state.set(name, 'done');
  order.push(name);
}
visit('app', []);

// Anything in src/ that app.js does not reach would be silently dropped.
const all = readdirSync(srcDir).filter((f) => f.endsWith('.js')).map((f) => f.replace(/\.js$/, ''));
const unreached = all.filter((n) => !order.includes(n));
if (unreached.length) {
  throw new Error(`modules not reachable from app.js would be omitted: ${unreached.join(', ')}`);
}

/* --------------------------------------------------- hazard checks */
for (const name of order) {
  const text = read(name);
  const bad = text.match(/^export\s+(default|\*)/m);
  if (bad) throw new Error(`${name}.js uses "${bad[0]}", which concatenation cannot preserve`);
  if (/^import\s[^{]/m.test(text)) {
    throw new Error(`${name}.js has a default or namespace import, which concatenation cannot preserve`);
  }
}

const declared = new Map();
for (const name of order) {
  for (const m of read(name).matchAll(/^(?:export\s+)?(?:const|let|var|function|class)\s+([A-Za-z_$][\w$]*)/gm)) {
    const prev = declared.get(m[1]);
    if (prev) throw new Error(`"${m[1]}" is declared at top level in both ${prev}.js and ${name}.js`);
    declared.set(m[1], name);
  }
}

/* ------------------------------------------------------- transform */
function flatten(name) {
  let text = read(name);
  // Drop sibling imports, single- and multi-line alike.
  text = text.replace(/^import[\s\S]*?from\s*'\.\/[a-zA-Z0-9_-]+\.js';\n/gm, '');
  // "export { A as B };" has to become a real binding; "export { x };" is noise.
  text = text.replace(/^export\s*\{([^}]*)\};\s*$/gm, (_all, inner) =>
    inner.split(',').map((part) => {
      const [from, , to] = part.trim().split(/\s+/);
      return to && to !== from ? `const ${to} = ${from};` : '';
    }).filter(Boolean).join('\n')
  );
  // Remaining "export" keywords just prefix a declaration.
  text = text.replace(/^export\s+(?=(const|let|var|function|class|async)\b)/gm, '');
  return `/* ---- src/${name}.js ---- */\n${text.trim()}\n`;
}

const bundle = order.map(flatten).join('\n');
for (const re of [/^import\s/m, /^export\s/m]) {
  const m = re.exec(bundle);
  if (m) throw new Error(`a module statement survived the transform: ${bundle.slice(m.index, m.index + 60)}`);
}

/* ----------------------------------------------------------- emit */
// A replacement passed to String.replace as a STRING expands $&, $1, $` and $'.
// The bundle contains the literal '$' (motif.js, converting a PROSITE anchor),
// and $' means "everything after the match", so a string replacement spliced
// the rest of the document into the middle of a regular expression and produced
// a 190 kB file that parsed as far as that line and then died. Function
// replacements are handed the text verbatim, with no expansion.
const css = readFileSync(join(root, 'assets', 'style.css'), 'utf8');
let html = readFileSync(join(root, 'index.html'), 'utf8');
html = html.replace(/[ \t]*<link rel="stylesheet" href="assets\/style\.css">\n/,
  () => `<style>\n${css.trim()}\n</style>\n`);
html = html.replace(/[ \t]*<script type="module" src="src\/app\.js"><\/script>\n/,
  () => `<script type="module">\n${bundle.trim()}\n</script>\n`);

// The emitted script must parse. Checking the bundle before it was embedded
// would not have caught the corruption above, because the corruption happened
// during embedding: check what the file actually contains.
const embedded = /<script type="module">\n([\s\S]*?)\n<\/script>/.exec(html)?.[1];
if (!embedded) throw new Error('the inline script could not be located in the emitted HTML');
const probe = join(tmpdir(), `seqenclave-bundle-${process.pid}.mjs`);
writeFileSync(probe, embedded);
try {
  execFileSync(process.execPath, ['--check', probe], { stdio: 'pipe' });
} catch (e) {
  throw new Error(`the inline script does not parse:\n${e.stderr?.toString().slice(0, 400)}`);
} finally {
  rmSync(probe, { force: true });
}
if (!embedded.includes('init()')) {
  throw new Error('the inline script does not reach the end of app.js; it was truncated');
}

// A single file means no external reference survives, not merely that it works.
const external = [...html.matchAll(/(?:src|href)\s*=\s*"([^"]+)"/g)]
  .map((m) => m[1])
  .filter((u) => !/^(#|data:|mailto:|https?:\/\/)/.test(u));
if (external.length) throw new Error(`external references remain: ${external.join(', ')}`);

mkdirSync(join(root, 'dist'), { recursive: true });
const outFile = join(root, 'dist', `seqenclave-standalone-v${version}.html`);
writeFileSync(outFile, html);

const kb = (n) => `${(n / 1024).toFixed(0)} kB`;
console.log(`Wrote dist/seqenclave-standalone-v${version}.html  (${kb(Buffer.byteLength(html))})`);
console.log(`  ${order.length} modules inlined in dependency order:`);
console.log(`  ${order.join(' -> ')}`);
