import { Marked } from "marked";
import { useMemo } from "react";
import { t } from "../lib/i18n";

// Notebook Markdown -> HTML. Raw HTML is escaped and images are not loaded (they could point
// off-machine); links to other sites open in a new tab without a referrer.

const esc = (s: string) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");

const md = new Marked({
  gfm: true,
  renderer: {
    html({ text }) {
      return esc(text);
    },
    image({ href, text }) {
      return t(
        `<span class="md-img">[图片未加载：${esc(text || "")}${href ? ` · ${esc(href)}` : ""}]</span>`,
        `<span class="md-img">[image not loaded: ${esc(text || "")}${href ? ` · ${esc(href)}` : ""}]</span>`,
      );
    },
    link({ href, title, tokens }) {
      const inner = this.parser.parseInline(tokens);
      const safe = /^(https?:|mailto:|\/|#|\.\.?\/)/i.test(href) ? href : null;
      if (!safe) return inner;
      const external = /^(https?:|mailto:)/i.test(safe);
      const titleAttr = title ? ` title="${esc(title)}"` : "";
      return external
        ? `<a href="${esc(safe)}"${titleAttr} target="_blank" rel="noopener noreferrer" class="ext">${inner}</a>`
        : `<a href="${esc(safe)}"${titleAttr}>${inner}</a>`;
    },
  },
});

/**
 * Star-allele names (ALDH2*2, CYP2C19*17, NUDT15*3) are everywhere in genetics notes, and two of
 * them in one paragraph would otherwise become italics ("ALDH2*2 ... ADH1B*2"). Escape a single
 * `*` written between a letter/digit and a digit/capital, outside code spans and fences.
 */
function protectStarAlleles(src: string): string {
  return src
    .split(/(```[\s\S]*?```|~~~[\s\S]*?~~~|`[^`\n]*`)/)
    .map((part, i) => (i % 2 ? part : part.replace(/(?<=[A-Za-z0-9])\*(?=[0-9A-Z])/g, "\\*")))
    .join("");
}

export default function Markdown({ source }: { source: string }) {
  const html = useMemo(() => md.parse(protectStarAlleles(source), { async: false }) as string, [source]);
  return <div className="md" dangerouslySetInnerHTML={{ __html: html }} />;
}
