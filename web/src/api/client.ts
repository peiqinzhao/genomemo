import { useCallback, useEffect, useState } from "react";
import { LANG_HEADERS, t } from "../lib/i18n";

/** An error from the local API, or the API not being reachable at all. */
export class ApiError extends Error {
  readonly status: number;
  readonly detail: string;
  readonly network: boolean;

  constructor(status: number, detail: string, network = false) {
    super(detail);
    this.status = status;
    this.detail = detail;
    this.network = network;
  }

  /** The generic table endpoint answers 404 "No table 'x'" when a module has not run yet. */
  get isMissingTable(): boolean {
    return this.status === 404 && /^No table/i.test(this.detail);
  }
}

function detailOf(body: unknown, fallback: string): string {
  if (body && typeof body === "object" && "detail" in body) {
    const d = (body as { detail: unknown }).detail;
    if (typeof d === "string") return d;
    if (d && typeof d === "object" && "message" in d) return String((d as { message: unknown }).message);
    if (Array.isArray(d)) {
      // FastAPI validation errors: [{loc, msg, type}]
      return d.map((x) => (x && typeof x === "object" && "msg" in x ? String((x as { msg: unknown }).msg) : String(x))).join("; ");
    }
  }
  return fallback;
}

export async function apiGet<T>(path: string, signal?: AbortSignal): Promise<T> {
  let res: Response;
  try {
    res = await fetch(path, { signal, headers: { Accept: "application/json", ...LANG_HEADERS } });
  } catch (e) {
    if ((e as Error).name === "AbortError") throw e;
    throw new ApiError(0, t("无法连接本地 API", "Cannot connect to the local API"), true);
  }
  let body: unknown = null;
  const text = await res.text();
  try {
    body = text ? JSON.parse(text) : null;
  } catch {
    body = null;
  }
  if (!res.ok) throw new ApiError(res.status, detailOf(body, `${res.status} ${res.statusText}`));
  if (body === null && text) throw new ApiError(
      res.status,
      t(
        "API 返回的不是 JSON（可能是前端开发服务器没有代理 /api）",
        "The API did not return JSON (perhaps the frontend development server is not proxying /api)",
      ),
    );
  return body as T;
}

/** POST or DELETE with an optional JSON body; errors are reported the same way as apiGet. */
export async function apiSend<T>(method: "POST" | "DELETE", path: string, payload?: unknown): Promise<T> {
  let res: Response;
  try {
    res = await fetch(path, {
      method,
      headers: { Accept: "application/json", ...LANG_HEADERS, ...(payload === undefined ? {} : { "Content-Type": "application/json" }) },
      body: payload === undefined ? undefined : JSON.stringify(payload),
    });
  } catch {
    throw new ApiError(0, t("无法连接本地 API", "Cannot connect to the local API"), true);
  }
  const text = await res.text();
  let body: unknown = null;
  try {
    body = text ? JSON.parse(text) : null;
  } catch {
    body = null;
  }
  if (!res.ok) throw new ApiError(res.status, detailOf(body, `${res.status} ${res.statusText}`));
  return body as T;
}

/** Forget cached GET responses whose path starts with `prefix`, after something changed them. */
export function forgetCached(prefix: string): void {
  for (const key of [...cache.keys()]) if (key.startsWith(prefix)) cache.delete(key);
}

/** Build a path with query parameters, skipping empty values. */
export function withQuery(path: string, params: Record<string, string | number | boolean | null | undefined>): string {
  const q = new URLSearchParams();
  for (const [k, v] of Object.entries(params)) {
    if (v === null || v === undefined || v === "") continue;
    q.set(k, String(v));
  }
  const s = q.toString();
  return s ? `${path}?${s}` : path;
}

// Successful responses are cached for the session so moving between pages is instant.
// Tables that other modules are still producing can be re-checked with `reload()`.
const cache = new Map<string, unknown>();

interface State<T> {
  path: string | null;
  data?: T;
  error?: ApiError;
}

export interface ApiResult<T> {
  data: T | undefined;
  error: ApiError | undefined;
  loading: boolean;
  reload: () => void;
}

export function useApi<T>(path: string | null): ApiResult<T> {
  const [state, setState] = useState<State<T>>(() =>
    path && cache.has(path) ? { path, data: cache.get(path) as T } : { path: null },
  );
  const [nonce, setNonce] = useState(0);

  useEffect(() => {
    if (!path) {
      setState({ path: null });
      return;
    }
    if (cache.has(path)) {
      setState({ path, data: cache.get(path) as T });
      return;
    }
    const ctl = new AbortController();
    setState((s) => (s.path === path ? s : { path: null }));
    apiGet<T>(path, ctl.signal)
      .then((data) => {
        cache.set(path, data);
        setState({ path, data });
      })
      .catch((e: unknown) => {
        if ((e as Error).name === "AbortError") return;
        setState({ path, error: e instanceof ApiError ? e : new ApiError(0, String(e)) });
      });
    return () => ctl.abort();
  }, [path, nonce]);

  const reload = useCallback(() => {
    if (path) cache.delete(path);
    setState({ path: null });
    setNonce((n) => n + 1);
  }, [path]);

  const current = state.path === path;
  return {
    data: current ? state.data : undefined,
    error: current ? state.error : undefined,
    loading: Boolean(path) && (!current || (state.data === undefined && state.error === undefined)),
    reload,
  };
}
