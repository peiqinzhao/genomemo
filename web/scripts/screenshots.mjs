// Render every page against the live API with headless Chrome and save screenshots.
// Also fails loudly on console errors, page errors, failed API calls, and any request that
// leaves 127.0.0.1 (the UI must work offline).
//
//   node scripts/screenshots.mjs [baseUrl] [--samples HG005,HG006] [--only overview,findings] [--lang en]
//
// --lang en renders the English version (files get an "-en" suffix) and lists, page by page,
// the Chinese text still visible: a list to read, not a failure, because some text is Chinese
// on purpose (what the owner wrote, a drug's Chinese name shown beside the English one).
//
// Uses the locally installed Google Chrome through playwright-core (no browser download).

import { mkdirSync, existsSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { chromium } from "playwright-core";

const here = dirname(fileURLToPath(import.meta.url));
const args = process.argv.slice(2);
const base = args.find((a) => a.startsWith("http")) ?? "http://127.0.0.1:8765";
const opt = (name, dflt) => {
  const i = args.indexOf(`--${name}`);
  return i >= 0 ? args[i + 1] : dflt;
};
const samples = opt("samples", "HG005,HG006").split(",");
const only = opt("only", "")?.split(",").filter(Boolean) ?? [];
const uiLang = opt("lang", "zh") === "en" ? "en" : "zh";
const langSuffix = uiLang === "en" ? "-en" : "";
const leftovers = [];
const outDir = join(here, "..", "screenshots");
mkdirSync(outDir, { recursive: true });

const CHROME = [
  process.env.CHROME_PATH,
  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
  "/Applications/Chromium.app/Contents/MacOS/Chromium",
  "/usr/bin/google-chrome",
  "/usr/bin/google-chrome-stable",
  "/usr/bin/chromium",
  "/usr/bin/chromium-browser",
  "/snap/bin/chromium",
].find((p) => p && existsSync(p));
if (!CHROME) {
  console.error("No Chrome found; set CHROME_PATH.");
  process.exit(2);
}

const PAGES = [
  { id: "report", path: "/" },
  { id: "overview", path: "/data" },
  { id: "findings", path: "/findings" },
  { id: "findings-review", path: "/findings#tier-review", clip: true },
  { id: "findings-carrier", path: "/findings#carrier", clip: true }, // the gene-by-gene carrier screen
  { id: "ancestry", path: "/ancestry" },
  { id: "prs", path: "/prs" },
  { id: "leads", path: "/leads" },
  { id: "leads-weak", path: "/leads#lead-weak", clip: true },
  { id: "leads-sv", path: "/leads#sv-weak", clip: true }, // the structural-variant leads, weak tier opened
  { id: "pgx", path: "/pgx" },
  { id: "traits", path: "/traits", expect4xx: true }, // 404 = table not generated yet, a valid state
  { id: "gene-search", path: "/gene", type: { selector: "input[role=combobox]", text: "BRC" } },
  { id: "gene-brca2", path: "/gene/BRCA2" },
  { id: "gene-cyp2d6", path: "/gene/CYP2D6" },
  { id: "gene-missing", path: "/gene/NOTAGENE1", expect4xx: true },
  { id: "variant-empty", path: "/variant" },
  { id: "variant-rs671", path: "/variant?rsid=rs671" },
  { id: "variant-unknown", path: "/variant?rsid=rs3892097" },
  { id: "variant-hom", path: "/variant?rsid=rs429358" },
  { id: "variant-coord", path: "/variant?chrom=chr2&pos=169487993&ref=C&alt=T" },
  { id: "variant-bad", path: "/variant?chrom=chr1&pos=1000&ref=A&alt=G", expect4xx: true },
  { id: "variants", path: "/variants" },
  { id: "variants-plp", path: "/variants?impact=HIGH,MODERATE&clinvar=P,LP,P/LP" },
  { id: "chat", path: "/chat" }, // the page only; no question is sent, so nothing leaves the machine
  { id: "chat-ask", path: "/chat?q=" + encodeURIComponent("我喝酒会脸红吗？") },
  { id: "notebook", path: "/notebook" },
  { id: "notebook-entry", path: null }, // the newest saved entry, looked up below; skipped when there is none
];

// Notebook entries live under data/ (git-ignored): a fresh clone has none.
const entries = await fetch(`${base}/api/notebook`).then((r) => (r.ok ? r.json() : [])).catch(() => []);
const entryPage = PAGES.find((p) => p.id === "notebook-entry");
if (entries.length) entryPage.path = `/notebook/${entries[0].slug}`;
else PAGES.splice(PAGES.indexOf(entryPage), 1);

const browser = await chromium.launch({ executablePath: CHROME, headless: true, args: ["--disable-gpu"] });
const problems = [];

async function shoot({ sample, page: p, width = 1360, scheme = "light", suffix = "", media = "screen" }) {
  const ctx = await browser.newContext({ viewport: { width, height: 900 }, colorScheme: scheme, deviceScaleFactor: 1, locale: "zh-CN" });
  // The page reads its language from this key when it loads (web/src/lib/i18n.ts).
  await ctx.addInitScript((l) => {
    try {
      localStorage.setItem("lg-lang", l);
    } catch {
      /* storage unavailable */
    }
  }, uiLang);
  suffix = `${langSuffix}${suffix}`;
  const page = await ctx.newPage();
  if (media !== "screen") await page.emulateMedia({ media });
  const tag = `${sample} ${p.id}${suffix}`;
  page.on("console", (m) => {
    // The browser logs every 4xx response; those are judged by the response handler below.
    if (m.type() === "error" && !/Failed to load resource: .*status of 4\d\d/.test(m.text())) problems.push(`[console] ${tag}: ${m.text()}`);
  });
  page.on("pageerror", (e) => problems.push(`[pageerror] ${tag}: ${e.message}`));
  page.on("request", (r) => {
    const u = new URL(r.url());
    if (!["127.0.0.1", "localhost"].includes(u.hostname) && !u.protocol.startsWith("data")) problems.push(`[outbound] ${tag}: ${r.url()}`);
  });
  page.on("response", (r) => {
    const u = new URL(r.url());
    // 4xx is expected only on pages that deliberately ask for something missing or invalid.
    const bad = r.status() >= 500 || (r.status() >= 400 && !p.expect4xx);
    if (u.pathname.startsWith("/api/") && bad) problems.push(`[api ${r.status()}] ${tag}: ${u.pathname}${u.search}`);
  });
  const [path, hash] = p.path.split("#");
  const url = `${base}${path}${path.includes("?") ? "&" : "?"}s=${sample}${hash ? `#${hash}` : ""}`;
  await page.goto(url, { waitUntil: "networkidle", timeout: 90000 });
  await page.waitForFunction(() => !document.querySelector(".loading"), null, { timeout: 90000 }).catch(() => problems.push(`[timeout] ${tag}: still loading`));
  if (p.type) {
    await page.fill(p.type.selector, p.type.text);
    await page.waitForSelector(".combo-list li[role=option]", { timeout: 10000 }).catch(() => problems.push(`[combo] ${tag}: no options`));
    await page.waitForTimeout(400);
  }
  await page.waitForTimeout(250);
  const errors = await page.locator(".state-error").count();
  if (errors) problems.push(`[ui-error] ${tag}: ${errors} error state(s): ${(await page.locator(".state-error").first().innerText()).slice(0, 200)}`);
  if (uiLang === "en") {
    const left = await page.evaluate(() => {
      const lines = document.body.innerText.split("\n").map((x) => x.trim()).filter((x) => /[\u3400-\u9fff]/.test(x));
      return { n: lines.length, sample: [...new Set(lines)].slice(0, 6).map((x) => x.slice(0, 70)) };
    });
    if (left.n) leftovers.push(`${tag}: ${left.n} line(s) with Chinese, e.g. ${left.sample.join(" | ")}`);
  }
  const file = join(outDir, `${sample}-${p.id}${suffix}.png`);
  await page.screenshot({ path: file, fullPage: !p.clip });
  const h = await page.evaluate(() => document.documentElement.scrollHeight);
  console.log(`ok  ${tag.padEnd(34)} ${String(h).padStart(6)}px  ${file}`);
  await ctx.close();
}

for (const sample of samples) {
  for (const p of PAGES) {
    if (only.length && !only.includes(p.id)) continue;
    await shoot({ sample, page: p });
  }
}
// Dark mode and half-width laptop views for the first sample.
const s0 = samples[0];
for (const id of ["report", "overview", "findings", "findings-carrier", "leads", "pgx", "traits", "ancestry", "prs", "variant-unknown", "gene-brca2", "notebook-entry"]) {
  if (only.length && !only.includes(id)) continue;
  const p = PAGES.find((x) => x.id === id);
  if (!p) continue;
  await shoot({ sample: s0, page: p, scheme: "dark", suffix: "-dark" });
}
for (const id of ["report", "overview", "findings", "findings-carrier", "leads", "pgx", "traits", "ancestry", "prs", "variant-rs671", "variants"]) {
  if (only.length && !only.includes(id)) continue;
  const p = PAGES.find((x) => x.id === id);
  await shoot({ sample: s0, page: p, width: 720, suffix: "-720" });
}
// The report as it prints (print stylesheet), for the first sample, light and dark.
if (!only.length || only.includes("report")) {
  const p = PAGES.find((x) => x.id === "report");
  await shoot({ sample: s0, page: p, width: 900, media: "print", suffix: "-print" });
  await shoot({ sample: s0, page: p, width: 900, media: "print", scheme: "dark", suffix: "-print-dark" });
}

await browser.close();
if (leftovers.length) {
  console.log(`\nChinese text still visible in the English version (${leftovers.length} page(s)):`);
  for (const l of leftovers) console.log("  " + l);
}
if (problems.length) {
  console.log(`\n${problems.length} problem(s):`);
  for (const x of problems) console.log("  " + x);
  process.exit(1);
}
console.log("\nNo console errors, no outbound requests, no unexpected API errors.");
