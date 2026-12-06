// End-to-end check of the chat page in headless Chrome, against the running `genomemo serve`.
//
//   node scripts/chat-e2e.mjs [baseUrl] [--sample HG005]
//
// THIS SPENDS MONEY: it sends two real questions to the Claude API and saves one answer as a
// note (roughly 0.2-0.4 USD with the default model). It is not part of `npm run shots`. Use a
// public test sample: whatever the tools return is sent to the API, as on the page itself.
// Checks: the answer streams with tool calls, the cost shows, the conversation survives a
// reload, a follow-up keeps context, "save as note" produces a notebook entry, and the browser
// itself contacts nothing but 127.0.0.1.

import { existsSync, mkdirSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { chromium } from "playwright-core";

const here = dirname(fileURLToPath(import.meta.url));
const args = process.argv.slice(2);
const base = args.find((a) => a.startsWith("http")) ?? "http://127.0.0.1:8765";
const sample = args.includes("--sample") ? args[args.indexOf("--sample") + 1] : "HG005";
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

const problems = [];
const browser = await chromium.launch({ executablePath: CHROME, headless: true, args: ["--disable-gpu"] });
const ctx = await browser.newContext({ viewport: { width: 1360, height: 900 }, locale: "zh-CN", deviceScaleFactor: 1 });
const page = await ctx.newPage();
page.on("console", (m) => m.type() === "error" && problems.push(`[console] ${m.text()}`));
page.on("pageerror", (e) => problems.push(`[pageerror] ${e.message}`));
page.on("request", (r) => {
  const u = new URL(r.url());
  if (!["127.0.0.1", "localhost"].includes(u.hostname) && !u.protocol.startsWith("data")) problems.push(`[outbound] ${r.url()}`);
});
const shot = (name) => page.screenshot({ path: join(outDir, `${sample}-chat-e2e-${name}.png`), fullPage: true });
const step = (label) => console.log(`ok  ${label}`);

async function ask(text, nth) {
  await page.fill(".chat-compose textarea", text);
  await page.keyboard.press("Enter");
  await page.waitForSelector(".chat-live", { timeout: 15000 });
  await page.waitForSelector(".chat-live .chat-tool, .chat-live .md", { timeout: 120000 });
  if (nth === 1) await shot("streaming");
  await page.waitForFunction((n) => document.querySelectorAll(".chat-foot").length >= n && !document.querySelector(".chat-live"), nth, { timeout: 240000 });
  if (await page.locator(".chat-failure").count()) problems.push(`[chat] question ${nth} failed: ${await page.locator(".chat-failure").innerText()}`);
}

await page.goto(`${base}/chat?s=${sample}`, { waitUntil: "networkidle" });
await page.waitForSelector(".chat-compose textarea", { timeout: 20000 });
// A fresh browser profile has no remembered conversation: this starts a new one.
await ask("我的 CYP2C19 是什么代谢型？对氯吡格雷有影响吗？", 1);
const first = await page.locator(".chat-turn").first();
const answer = await first.locator(".md").last().innerText();
const tools = await first.locator(".chat-tool").count();
const meta = await first.locator(".chat-foot .chat-meta").first().innerText();
if (answer.length < 80) problems.push("[chat] the first answer is suspiciously short");
if (!tools) problems.push("[chat] the first answer used no tool");
if (!/\$\d/.test(meta)) problems.push(`[chat] no cost shown: ${meta}`);
step(`first answer: ${answer.length} chars, ${tools} tool call(s), ${meta}`);
await shot("answer");

await page.reload({ waitUntil: "networkidle" });
await page.waitForSelector(".chat-turn .chat-foot", { timeout: 20000 });
step("conversation restored after reload");

await ask("那这种类型在东亚人里常见吗？", 2);
const second = await page.locator(".chat-turn").nth(1).locator(".md").last().innerText();
if (!/CYP2C19/i.test(second)) problems.push("[chat] the follow-up answer does not mention CYP2C19: context may be lost");
step(`follow-up answer: ${second.length} chars, ${await page.locator(".chat-turn").nth(1).locator(".chat-foot .chat-meta").first().innerText()}`);

await page.locator(".chat-turn").first().getByRole("button", { name: "存为笔记" }).click();
await page.waitForSelector(".chat-note-link", { timeout: 180000 }).catch(() => problems.push("[chat] the note was not saved"));
if (await page.locator(".chat-note-link").count()) {
  await shot("note-saved");
  await page.locator(".chat-note-link").first().click();
  await page.waitForURL(/\/notebook\//, { timeout: 15000 });
  await page.waitForFunction(() => !document.querySelector(".loading"), null, { timeout: 20000 });
  step(`note opened: ${decodeURIComponent(new URL(page.url()).pathname)}`);
  await shot("note");
}

await browser.close();
if (problems.length) {
  console.error(`\n${problems.length} problem(s):\n${problems.join("\n")}`);
  process.exit(1);
}
console.log("\nchat end-to-end check passed");
