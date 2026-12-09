// Checks the two-language rules of web/src/lib/i18n.ts over the frontend sources.
//
//   node scripts/i18n-check.mjs                 every .ts / .tsx under src/
//   node scripts/i18n-check.mjs src/pages/Prs.tsx src/lib/labels.ts
//   node scripts/i18n-check.mjs --summary       one line per file with a count
//
// A problem is: Chinese text that is not (inside) the first argument of t(); Chinese on the
// English side; an empty English side; digits or glossary keys that differ between the two
// sides (write `/* i18n: numbers differ */` inside the call where that is on purpose).
// Comments and regular expressions are not text. Exit code 1 when anything is found.
//
// The parser is the one that ships with the bundler (rolldown), so nothing extra is installed.

import { readdirSync, readFileSync, statSync } from "node:fs";
import { dirname, join, relative, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { parseAst } from "rolldown/parseAst";

const WEB = resolve(dirname(fileURLToPath(import.meta.url)), "..");
const CJK = /[㐀-鿿豈-﫿]/;
const args = process.argv.slice(2);
const summary = args.includes("--summary");
const named = args.filter((a) => !a.startsWith("--"));

function walk(dir) {
  return readdirSync(dir).flatMap((name) => {
    const p = join(dir, name);
    if (statSync(p).isDirectory()) return walk(p);
    return /\.tsx?$/.test(name) && !name.endsWith(".d.ts") ? [p] : [];
  });
}

/** The text a node carries itself: a string literal, a fixed part of a template, JSX text. */
function ownText(node) {
  if (node.type === "Literal") return typeof node.value === "string" ? node.value : "";
  if (node.type === "TemplateElement") return node.value?.cooked ?? node.value?.raw ?? "";
  if (node.type === "JSXText") return node.value ?? "";
  return "";
}

function children(node) {
  const out = [];
  for (const key in node) {
    if (key === "type" || key === "start" || key === "end") continue;
    const v = node[key];
    if (Array.isArray(v)) out.push(...v.filter((x) => x && typeof x === "object" && typeof x.type === "string"));
    else if (v && typeof v === "object" && typeof v.type === "string") out.push(v);
  }
  return out;
}

function literalText(node) {
  return ownText(node) + children(node).map(literalText).join("");
}

// Chinese counts in units of ten thousand (万) or a hundred million (亿) compare as plain figures: "16 万" is 160000.
const WAN = { 万: 1e4, 亿: 1e8 };
const expandWan = (s) =>
  s.replace(/(\d+(?:[.,]\d+)*)\s*([万亿])/g, (_, n, unit) => String(Math.round(Number(n.replaceAll(",", "")) * WAN[unit] * 1e6) / 1e6));
const figures = (s) =>
  (expandWan(s).match(/\d+(?:[.,]\d+)*/g) ?? []).map((x) => x.replaceAll(",", "")).sort().join(" ");
const termKeys = (s) => [...s.matchAll(/\[\[([^|\]]+)\|/g)].map((m) => m[1]).sort().join(" ");
const isTCall = (n) => n.type === "CallExpression" && n.callee?.type === "Identifier" && n.callee.name === "t" && n.arguments.length === 2;
const isKeepCall = (n) => n.type === "CallExpression" && n.callee?.type === "Identifier" && n.callee.name === "keep";
const short = (s, n = 60) => JSON.stringify(s.trim().replace(/\s+/g, " ").slice(0, n));

function check(file) {
  const source = readFileSync(file, "utf8");
  const ast = parseAst(source, { lang: file.endsWith(".tsx") ? "tsx" : "ts" });
  const lineStarts = [0];
  for (let i = 0; i < source.length; i++) if (source[i] === "\n") lineStarts.push(i + 1);
  const lineOf = (pos) => {
    let lo = 0;
    let hi = lineStarts.length - 1;
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (lineStarts[mid] <= pos) lo = mid;
      else hi = mid - 1;
    }
    return lo + 1;
  };
  const problems = [];
  const visit = (node, covered) => {
    if (isTCall(node)) {
      const [zh, en] = node.arguments;
      const zhText = literalText(zh);
      const enText = literalText(en);
      const line = lineOf(node.start);
      if (CJK.test(enText)) problems.push([line, `Chinese on the English side: ${short(enText)}`]);
      if (CJK.test(zhText) && !enText.trim()) problems.push([line, `empty English side for ${short(zhText)}`]);
      const optedOut = /i18n: numbers differ/.test(source.slice(node.start, node.end));
      if (figures(zhText) !== figures(enText) && !optedOut)
        problems.push([line, `numbers: zh [${figures(zhText)}] en [${figures(enText)}] in ${short(zhText, 50)}`]);
      if (termKeys(zhText) !== termKeys(enText)) problems.push([line, `glossary keys differ in ${short(zhText, 50)}`]);
      for (const child of children(node)) visit(child, true);
      return;
    }
    if (isKeepCall(node)) return; // deliberately the same in both languages
    if (!covered) {
      const text = ownText(node);
      if (text && CJK.test(text)) problems.push([lineOf(node.start), `Chinese outside t(): ${short(text)}`]);
    }
    for (const child of children(node)) visit(child, covered);
  };
  visit(ast, false);
  return problems;
}

const files = named.length
  ? named.map((f) => resolve(f)).flatMap((f) => (statSync(f).isDirectory() ? walk(f) : [f]))
  : walk(join(WEB, "src"));
let total = 0;
for (const file of files) {
  const problems = check(file);
  total += problems.length;
  const name = relative(WEB, file);
  if (summary) {
    if (problems.length) console.log(`${String(problems.length).padStart(5)}  ${name}`);
  } else {
    for (const [line, what] of problems) console.log(`${name}:${line}: ${what}`);
  }
}
console.log(`${total} problem(s) in ${files.length} file(s)`);
process.exit(total ? 1 : 0);
