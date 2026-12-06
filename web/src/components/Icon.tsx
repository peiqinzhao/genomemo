// Inline SVG icons (no icon font, no network). Stroke icons use currentColor.
import type { ReactNode } from "react";

const PATHS: Record<string, ReactNode> = {
  // tiers: the shape carries severity alongside the wording
  act: (
    <>
      <path d="M12 2.8 22 20.2H2z" fill="currentColor" stroke="currentColor" strokeLinejoin="round" />
      <path d="M12 9v5" stroke="var(--icon-on, #fff)" strokeWidth="2.2" />
      <circle cx="12" cy="17.2" r="1.3" fill="var(--icon-on, #fff)" stroke="none" />
    </>
  ),
  look: (
    <>
      <circle cx="12" cy="12" r="9" />
      <path d="M12 7.5v5.5" strokeWidth="2.2" />
      <circle cx="12" cy="16.4" r="1.2" fill="currentColor" stroke="none" />
    </>
  ),
  carrier: (
    <>
      <circle cx="12" cy="12" r="9" />
      <path d="M12 3a9 9 0 0 0 0 18z" fill="currentColor" />
    </>
  ),
  info: (
    <>
      <circle cx="12" cy="12" r="9" />
      <path d="M12 11v6" strokeWidth="2.2" />
      <circle cx="12" cy="7.6" r="1.2" fill="currentColor" stroke="none" />
    </>
  ),
  review: (
    <>
      <path d="M4 8h13l-3-3M20 16H7l3 3" />
    </>
  ),
  check: (
    <>
      <circle cx="12" cy="12" r="9" strokeDasharray="3.2 2.6" />
      <path d="M9.6 9.4a2.5 2.5 0 1 1 3.2 2.4c-.6.2-.8.6-.8 1.2v.6" />
      <circle cx="12" cy="16.6" r="1.1" fill="currentColor" stroke="none" />
    </>
  ),
  weak: (
    <>
      <circle cx="12" cy="12" r="9" strokeDasharray="0.1 3.4" strokeWidth="2.2" />
      <circle cx="12" cy="12" r="2" fill="currentColor" stroke="none" />
    </>
  ),
  unknown: (
    <>
      <circle cx="12" cy="12" r="9" strokeDasharray="3.2 2.6" />
      <path d="M9.6 9.4a2.5 2.5 0 1 1 3.2 2.4c-.6.2-.8.6-.8 1.2v.6" />
      <circle cx="12" cy="16.6" r="1.1" fill="currentColor" stroke="none" />
    </>
  ),
  equal: (
    <>
      <circle cx="12" cy="12" r="9" />
      <path d="M8 10h8M8 14h8" />
    </>
  ),
  // generic
  alert: (
    <>
      <path d="M12 3.5 21.5 20h-19z" strokeLinejoin="round" />
      <path d="M12 10v4.5" />
      <circle cx="12" cy="17.3" r="1" fill="currentColor" stroke="none" />
    </>
  ),
  help: (
    <>
      <circle cx="12" cy="12" r="9" />
      <path d="M9.6 9.4a2.5 2.5 0 1 1 3.2 2.4c-.6.2-.8.6-.8 1.2v.6" />
      <circle cx="12" cy="16.6" r="1.1" fill="currentColor" stroke="none" />
    </>
  ),
  external: <path d="M14 4h6v6M20 4l-9 9M18 14v5a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V7a1 1 0 0 1 1-1h5" />,
  search: (
    <>
      <circle cx="11" cy="11" r="6.5" />
      <path d="m16 16 4.5 4.5" />
    </>
  ),
  sun: (
    <>
      <circle cx="12" cy="12" r="4" />
      <path d="M12 2.5v2M12 19.5v2M2.5 12h2M19.5 12h2M5.3 5.3l1.4 1.4M17.3 17.3l1.4 1.4M5.3 18.7l1.4-1.4M17.3 6.7l1.4-1.4" />
    </>
  ),
  moon: <path d="M20 14.5A8 8 0 0 1 9.5 4a8 8 0 1 0 10.5 10.5z" />,
  auto: (
    <>
      <circle cx="12" cy="12" r="8.5" />
      <path d="M12 3.5a8.5 8.5 0 0 1 0 17z" fill="currentColor" />
    </>
  ),
  chevron: <path d="m9 6 6 6-6 6" />,
  chevronDown: <path d="m6 9 6 6 6-6" />,
  home: <path d="M4 11 12 4l8 7M6 9.5V20h12V9.5" />,
  report: (
    <>
      <path d="M6.5 3.5h7.5l4 4v13h-11.5z" />
      <path d="M13.5 3.5v4.5h4.5M9.5 12h5M9.5 15.5h5M9.5 8.5h1.5" />
    </>
  ),
  data: (
    <>
      <path d="M4 20.5h16" />
      <path d="M7 17v-5M12 17V6.5M17 17v-8" strokeWidth="2.4" />
    </>
  ),
  printer: (
    <>
      <path d="M7 9V3.5h10V9M7 17.5H4.5v-7A1.5 1.5 0 0 1 6 9h12a1.5 1.5 0 0 1 1.5 1.5v7H17" />
      <path d="M7 14h10v6.5H7z" />
    </>
  ),
  clinic: (
    <>
      <path d="M12 21s-7.5-4.6-7.5-10.4A4.4 4.4 0 0 1 12 8a4.4 4.4 0 0 1 7.5 2.6C19.5 16.4 12 21 12 21z" />
      <path d="M12 11v5M9.5 13.5h5" />
    </>
  ),
  pill: (
    <>
      <rect x="3.5" y="8.5" width="17" height="7" rx="3.5" transform="rotate(-45 12 12)" />
      <path d="m9.5 9.5 5 5" />
    </>
  ),
  trait: (
    <>
      <circle cx="12" cy="8" r="3.5" />
      <path d="M5 20c.8-3.8 3.6-6 7-6s6.2 2.2 7 6" />
    </>
  ),
  gene: (
    <>
      <path d="M8 3c0 6 8 6 8 12s-8 6-8 6M16 3c0 6-8 6-8 12s8 6 8 6" />
      <path d="M9 7.5h6M9 16.5h6" />
    </>
  ),
  locus: (
    <>
      <circle cx="12" cy="10" r="3" />
      <path d="M12 21s-6.5-5.6-6.5-11a6.5 6.5 0 0 1 13 0c0 5.4-6.5 11-6.5 11z" />
    </>
  ),
  table: (
    <>
      <rect x="3.5" y="4.5" width="17" height="15" rx="1.5" />
      <path d="M3.5 9.5h17M3.5 14.5h17M9.5 9.5v10" />
    </>
  ),
  chat: (
    <>
      <path d="M4.5 5.5h15a1.5 1.5 0 0 1 1.5 1.5v9a1.5 1.5 0 0 1-1.5 1.5H11l-4.5 3.5v-3.5h-2A1.5 1.5 0 0 1 3 16V7a1.5 1.5 0 0 1 1.5-1.5z" />
      <path d="M7.5 10h9M7.5 13.5h5.5" />
    </>
  ),
  send: <path d="M4 12 20 4.5 15.5 20l-3.2-6.2zM12.3 13.8 20 4.5" />,
  stop: <rect x="6.5" y="6.5" width="11" height="11" rx="1.5" />,
  book: (
    <>
      <path d="M5 4.5h10.5a3 3 0 0 1 3 3v12H8a3 3 0 0 1-3-3z" />
      <path d="M5 16.5a3 3 0 0 1 3-3h10.5" />
    </>
  ),
  eye: (
    <>
      <path d="M2.5 12S6 5.5 12 5.5 21.5 12 21.5 12 18 18.5 12 18.5 2.5 12 2.5 12z" />
      <circle cx="12" cy="12" r="2.8" />
    </>
  ),
  eyeOff: (
    <>
      <path d="M4 4l16 16M10 6c.6-.2 1.3-.3 2-.3 6 0 9.5 6.3 9.5 6.3a17 17 0 0 1-2.7 3.4M6.6 7.4A16 16 0 0 0 2.5 12S6 18.5 12 18.5c1.4 0 2.6-.3 3.7-.8" />
      <path d="M9.9 9.9a2.8 2.8 0 0 0 4 4" />
    </>
  ),
  refresh: <path d="M19.5 12a7.5 7.5 0 1 1-2.2-5.3M19.5 4v4.5H15" />,
  shield: (
    <>
      <path d="M12 3.5 19 6v5.5c0 4.4-3 7.7-7 9-4-1.3-7-4.6-7-9V6z" />
      <path d="M12 8.5v4.5" />
      <circle cx="12" cy="15.8" r="1" fill="currentColor" stroke="none" />
    </>
  ),
  close: <path d="M6 6l12 12M18 6 6 18" />,
  flask: (
    <>
      <path d="M9.5 3.5h5M10 3.5v6L4.8 18.6A1.3 1.3 0 0 0 6 20.5h12a1.3 1.3 0 0 0 1.2-1.9L14 9.5v-6" />
      <path d="M7.5 14.5h9" />
    </>
  ),
  // a lightbulb: a lead (an idea to follow up), not a finding
  globe: (
    <>
      <circle cx="12" cy="12" r="9" />
      <path d="M3 12h18M12 3c2.8 3 2.8 15 0 18M12 3c-2.8 3-2.8 15 0 18" />
    </>
  ),
  lead: (
    <>
      <path d="M9 17.5h6M10 20.5h4" />
      <path d="M12 3.5a5.8 5.8 0 0 0-3.5 10.4c.6.5 1 1.3 1 2.1v1.5h5V16c0-.8.4-1.6 1-2.1A5.8 5.8 0 0 0 12 3.5z" />
    </>
  ),
  // a bell curve with a marker: one person's place in a population distribution (多基因评分)
  curve: (
    <>
      <path d="M3 19.5h18" />
      <path d="M3.5 19c3-.2 4.2-12.5 8.5-12.5S17.5 18.8 20.5 19" />
      <path d="M15.5 4v15.5" />
    </>
  ),
};

export type IconName = keyof typeof PATHS;

export function Icon({ name, size = 16, className, label }: { name: string; size?: number; className?: string; label?: string }) {
  const body = PATHS[name] ?? PATHS.help;
  return (
    <svg
      className={`icon ${className ?? ""}`}
      width={size}
      height={size}
      viewBox="0 0 24 24"
      fill="none"
      stroke="currentColor"
      strokeWidth="1.8"
      strokeLinecap="round"
      strokeLinejoin="round"
      role={label ? "img" : undefined}
      aria-label={label}
      aria-hidden={label ? undefined : true}
      focusable="false"
    >
      {body}
    </svg>
  );
}
