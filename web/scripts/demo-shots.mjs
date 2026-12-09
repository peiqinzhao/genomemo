// Demo images for the README, written to docs/screenshots/ (the only screenshots that go to git).
//
//   node scripts/demo-shots.mjs [baseUrl] [--sample HG005] [--lang zh|en]
//
// Chinese images go to docs/screenshots/, English ones to docs/screenshots/en/. The chat image exists in Chinese
// only: a saved conversation is in the language it was held in.
//
// Rules, enforced here because these images are published:
//   - only a public GIAB test sample (HG005, HG006, HG007): never anyone's own genome;
//   - nothing that names WBBC in the picture (its numbers may not be redistributed, see DATA_SOURCES.md);
//   - no guideline text from PharmGKB/ClinPGx (DPWG, FDA label annotations are CC BY-SA 4.0);
//   - no request leaves this machine, and no question is sent to a model.
// A person still has to look at every image before committing it.

import { mkdirSync, existsSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { chromium } from "playwright-core";

const here = dirname(fileURLToPath(import.meta.url));
const args = process.argv.slice(2);
const base = args.find((a) => a.startsWith("http")) ?? "http://127.0.0.1:8765";
const sample = args.includes("--sample") ? args[args.indexOf("--sample") + 1] : "HG005";
const PUBLIC_SAMPLES = ["HG005", "HG006", "HG007"];
if (!PUBLIC_SAMPLES.includes(sample)) {
  console.error(`Demo images are made only from the public GIAB samples (${PUBLIC_SAMPLES.join(", ")}), not from "${sample}".`);
  process.exit(2);
}
const lang = args.includes("--lang") ? args[args.indexOf("--lang") + 1] : "zh";
if (!["zh", "en"].includes(lang)) {
  console.error(`--lang is zh or en, not "${lang}".`);
  process.exit(2);
}
const outDir = join(here, "..", "..", "docs", "screenshots", ...(lang === "en" ? ["en"] : []));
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

const WIDTH = 1280;
const FORBIDDEN = [/WBBC/i, /\bDPWG\b[^。]*[:：]\s*[A-Za-z]/, /label states/i];

// `height`: the top of the page, that many pixels. `selector`: one element. `before`: prepare the page.
const SHOTS = [
  { id: "report", path: "/", height: 860 },
  { id: "traits", path: "/traits", height: 860 },
  { id: "prs", path: "/prs", selector: "#prs-strips" },
  {
    id: "chat",
    path: "/chat",
    height: 860,
    before: async (page) => {
      if (lang !== "zh") return "the saved conversation is in Chinese, so this image is made in Chinese only";
      const rows = await fetch(`${base}/api/chat/conversations?sample=${sample}`).then((r) => (r.ok ? r.json() : []));
      if (!rows.length) return "no saved conversation for this sample";
      await page.selectOption("select:has(option[value='" + rows[0].id + "'])", rows[0].id);
      await page.waitForSelector(".chat-turn, .turn, article", { timeout: 15000 }).catch(() => {});
      await page.waitForTimeout(600);
      await page.evaluate(() => window.scrollTo(0, 0));
      return null;
    },
  },
];

/** Text of every text node that is at least partly inside the top `height` pixels of the page. */
const visibleText = (height) => {
  const out = [];
  const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  const range = document.createRange();
  for (let n = walker.nextNode(); n; n = walker.nextNode()) {
    if (!n.textContent.trim()) continue;
    range.selectNodeContents(n);
    const r = range.getBoundingClientRect();
    if (r.width > 0 && r.height > 0 && r.top + window.scrollY < height && r.bottom + window.scrollY > 0) out.push(n.textContent);
  }
  return out.join(" ");
};

const browser = await chromium.launch({ executablePath: CHROME, headless: true, args: ["--disable-gpu"] });
const problems = [];
for (const shot of SHOTS) {
  const ctx = await browser.newContext({ viewport: { width: WIDTH, height: 900 }, colorScheme: "light", deviceScaleFactor: 1.5, locale: lang === "en" ? "en-US" : "zh-CN" });
  await ctx.addInitScript((l) => localStorage.setItem("lg-lang", l), lang); // the page's own choice wins over the browser's
  const page = await ctx.newPage();
  page.on("request", (r) => {
    const u = new URL(r.url());
    if (!["127.0.0.1", "localhost"].includes(u.hostname) && !u.protocol.startsWith("data")) problems.push(`${shot.id}: outbound request ${r.url()}`);
    if (u.pathname.endsWith("/messages") && r.method() === "POST") problems.push(`${shot.id}: a question was sent to the model`);
  });
  await page.goto(`${base}${shot.path}?s=${sample}`, { waitUntil: "networkidle", timeout: 90000 });
  await page.waitForFunction(() => !document.querySelector(".loading"), null, { timeout: 90000 });
  const skip = shot.before ? await shot.before(page) : null;
  if (skip) {
    console.log(`skip ${shot.id}: ${skip}`);
    await ctx.close();
    continue;
  }
  await page.waitForTimeout(300);
  const file = join(outDir, `${shot.id}.png`);
  let text;
  if (shot.selector) {
    const el = page.locator(shot.selector).first();
    text = await el.innerText();
    // An element taller than the window is captured in pieces, and the bar that stays at the top of the page would
    // be drawn across it: let the bar scroll away for this picture.
    await page.addStyleTag({ content: ".topbar { position: static !important; }" });
    await el.screenshot({ path: file });
  } else {
    text = await page.evaluate(visibleText, shot.height);
    await page.screenshot({ path: file, clip: { x: 0, y: 0, width: WIDTH, height: shot.height } });
  }
  const hit = FORBIDDEN.find((re) => re.test(text));
  if (hit) problems.push(`${shot.id}: the picture shows text matching ${hit}; move or shrink the clip`);
  if (!text.includes(sample)) problems.push(`${shot.id}: the sample name is not visible, so a reader cannot tell it is a public test sample`);
  console.log(`ok  ${shot.id.padEnd(8)} ${file}`);
  await ctx.close();
}
await browser.close();
if (problems.length) {
  console.error("\n" + problems.join("\n"));
  process.exit(1);
}
console.log("\nNo outbound requests, no question sent, nothing forbidden in the pictures. Now look at each image.");
