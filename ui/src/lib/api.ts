// The only door to the engine. In the desktop app calls go through Tauri (one command, `rpc`);
// in a browser (gclab-devserver) the same calls go over HTTP. Method names are the engine's:
// `app.*` for GCLab itself, everything else is a GCLab core method with positional arguments.

export const isDesktop = typeof window !== 'undefined' && '__TAURI_INTERNALS__' in window
/** The browser version (`npm run build:web`): the engine is a WebAssembly module in the page, no server. */
export const isWeb = import.meta.env.MODE === 'web'
export const isMac = typeof navigator !== 'undefined' && navigator.platform.toLowerCase().includes('mac')

export class CoreError extends Error {
  core: unknown
  constructor(message: string, core?: unknown) {
    super(message)
    this.core = core
  }
}

// MARK: Waits — a call that takes longer than a moment says what it is doing

export interface PendingWait { id: number; text: string; since: number }
let waitSeq = 0
const pending = new Map<number, PendingWait>()
const waitListeners = new Set<() => void>()
export const pendingWaits = (): PendingWait[] => [...pending.values()]
export function onWaits(f: () => void): () => void {
  waitListeners.add(f)
  return () => waitListeners.delete(f)
}

/** One engine call. `wait` is the Russian line shown if the call takes longer than 300 ms. */
export async function rpc<T = unknown>(method: string, params: unknown = null, wait?: string): Promise<T> {
  const id = ++waitSeq
  if (wait) {
    pending.set(id, { id, text: wait, since: Date.now() })
    waitListeners.forEach((f) => f())
  }
  try {
    return await raw<T>(method, params)
  } finally {
    if (pending.delete(id)) waitListeners.forEach((f) => f())
  }
}

async function raw<T>(method: string, params: unknown): Promise<T> {
  if (isDesktop) {
    const { invoke } = await import('@tauri-apps/api/core')
    try {
      return await invoke<T>('rpc', { method, params })
    } catch (e: any) {
      throw new CoreError(e?.message ?? String(e), e?.core)
    }
  }
  if (isWeb) {
    const { webCall } = await import('../web/engine')
    return webCall<T>(method, params, CoreError)
  }
  const r = await fetch('/rpc', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ method, params }) })
  if (!r.ok) throw new CoreError(`No connection to the core (HTTP ${r.status})`)
  const v = await r.json()
  if (v.error) throw new CoreError(v.error.message, v.error.core)
  return v.ok as T
}

/** Many small core calls in one round trip; a call that failed gives null at its place. */
export async function batch<T = unknown>(calls: [string, unknown[]][], wait?: string): Promise<(T | null)[]> {
  if (!calls.length) return []
  const out = await rpc<{ ok?: T; error?: string }[]>('app.batch', [calls], wait)
  return out.map((x) => (x.ok === undefined ? null : x.ok))
}

/** Gives the window the app's theme, so the traffic lights match it. */
export function setWindowTheme(theme: 'light' | 'dark') {
  if (!isDesktop) return
  import('@tauri-apps/api/window').then(({ getCurrentWindow }) => getCurrentWindow().setTheme(theme)).catch(() => {})
}

/** The system open dialog (desktop only): paths of the picked files. `extensions` null means any file. */
export async function pickFiles(title: string, extensions: string[] | null, multiple = true): Promise<string[]> {
  if (!isDesktop) return []
  const { open } = await import('@tauri-apps/plugin-dialog')
  const filters = extensions ? [{ name: title, extensions }, { name: 'All files', extensions: ['*'] }] : undefined
  const picked = await open({ multiple, directory: false, title, filters })
  if (!picked) return []
  return Array.isArray(picked) ? picked : [picked]
}

/** The system folder dialog (desktop only). */
export async function pickFolder(title: string, start?: string): Promise<string | null> {
  if (!isDesktop) return null
  const { open } = await import('@tauri-apps/plugin-dialog')
  const picked = await open({ multiple: false, directory: true, title, defaultPath: start, canCreateDirectories: true })
  return typeof picked === 'string' ? picked : null
}

/** Files picked in a browser (the devserver bridge), where there are no paths: the File objects themselves. */
export function pickBrowserFiles(accept: string, multiple = true): Promise<File[]> {
  return new Promise((resolve) => {
    const input = document.createElement('input')
    input.type = 'file'
    input.multiple = multiple
    input.accept = accept
    input.onchange = () => resolve([...(input.files ?? [])])
    input.oncancel = () => resolve([])
    input.click()
  })
}

function download(name: string, blob: Blob) {
  const a = document.createElement('a')
  a.href = URL.createObjectURL(blob)
  a.download = name
  a.click()
  setTimeout(() => URL.revokeObjectURL(a.href), 2000)
}

/** Where to save (desktop only): the save dialog with a suggested name. null — cancelled, or a browser. */
export async function savePath(name: string): Promise<string | null> {
  if (!isDesktop) return null
  const { save } = await import('@tauri-apps/plugin-dialog')
  const ext = name.includes('.') ? name.split('.').pop()! : ''
  return (await save({ defaultPath: name, filters: ext ? [{ name: ext.toUpperCase(), extensions: [ext] }] : undefined })) ?? null
}

/** Saves a text file: the save dialog on the desktop, a download in a browser. true when it was written. */
export async function saveText(name: string, text: string): Promise<boolean> {
  if (isWeb && name.endsWith('.md')) text = (await import('../web/lang')).translateReport(text)
  if (!isDesktop) { download(name, new Blob([text], { type: 'text/plain;charset=utf-8' })); return true }
  const path = await savePath(name)
  if (!path) return false
  await rpc('fs.writeText', [path, text])
  return true
}

/** Saves bytes given as base64 (an image, a SnapGene file). */
export async function saveBytes(name: string, base64: string): Promise<boolean> {
  if (!isDesktop) {
    const bin = atob(base64)
    const buf = new Uint8Array(bin.length)
    for (let i = 0; i < bin.length; i++) buf[i] = bin.charCodeAt(i)
    download(name, new Blob([buf]))
    return true
  }
  const path = await savePath(name)
  if (!path) return false
  await rpc('fs.writeBytes', [path, base64])
  return true
}

export async function copyText(text: string): Promise<boolean> {
  try { await navigator.clipboard.writeText(text); return true } catch {
    const t = document.createElement('textarea')
    t.value = text
    t.style.position = 'fixed'
    t.style.opacity = '0'
    document.body.appendChild(t)
    t.select()
    const ok = document.execCommand('copy')
    t.remove()
    return ok
  }
}

export async function readClipboard(): Promise<string> {
  try { return await navigator.clipboard.readText() } catch { return '' }
}

/** Window menu items (File → Open…, Close file). */
export function onMenu(f: (what: string) => void): () => void {
  if (!isDesktop) return () => {}
  let off: (() => void) | undefined
  let dead = false
  void import('@tauri-apps/api/event').then(({ listen }) => listen<string>('gc-menu', (e) => f(e.payload)).then((u) => (dead ? u() : (off = u))))
  return () => { dead = true; off?.() }
}

/** Bytes of a dropped or picked file as base64, for `doc.importBytes`. */
export async function fileToBase64(file: File): Promise<string> {
  const buf = new Uint8Array(await file.arrayBuffer())
  let s = ''
  for (let i = 0; i < buf.length; i += 0x8000) s += String.fromCharCode(...buf.subarray(i, i + 0x8000))
  return btoa(s)
}
