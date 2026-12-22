// The engine in a browser: the WebAssembly build of `crates/web` in a worker of its own, so a long calculation
// does not freeze the window. The files live in memory: they last while the page is open.

import { Directory, File, Inode, OpenFile, PreopenDirectory, WASI, ConsoleStdout } from '@bjorn3/browser_wasi_shim'

interface Engine { memory: WebAssembly.Memory; gc_alloc(len: number): number; gc_call(ptr: number, len: number): number; gc_free(ptr: number, len: number): void; _initialize?: () => void }

const root = new PreopenDirectory('/', new Map<string, Inode>([['tmp', new Directory(new Map())]]))
let module: Promise<WebAssembly.Module> | null = null
let engine: Engine | null = null

async function unpack(bytes: ArrayBuffer): Promise<WebAssembly.Module> {
  const head = new Uint8Array(bytes, 0, 2)
  const raw = head[0] === 0x1f && head[1] === 0x8b ? await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer() : bytes
  return WebAssembly.compile(raw)
}

async function compile(url: string): Promise<WebAssembly.Module> {
  const r = await fetch(url)
  if (!r.ok) throw new Error(`GCLab core did not load (HTTP ${r.status})`)
  const total = Number(r.headers.get('Content-Length'))
  if (!r.body || !total) return unpack(await r.arrayBuffer())
  // The page shows how much of the engine has come: on a slow line it takes a while.
  const parts: Uint8Array<ArrayBuffer>[] = []
  let got = 0
  const reader = r.body.getReader()
  for (let step = await reader.read(); !step.done; step = await reader.read()) {
    parts.push(step.value as Uint8Array<ArrayBuffer>)
    got += step.value.length
    postMessage({ progress: Math.min(1, got / total) })
  }
  return unpack(await new Blob(parts).arrayBuffer())
}

async function start(url: string): Promise<Engine> {
  module ??= compile(url)
  const wasi = new WASI([], ['HOME=/', 'GCLAB_THREADS=1'], [
    new OpenFile(new File([])),
    ConsoleStdout.lineBuffered((s) => console.log(s)),
    ConsoleStdout.lineBuffered((s) => console.warn(s)),
    root,
  ], { debug: false })
  const instance = await WebAssembly.instantiate(await module, { wasi_snapshot_preview1: wasi.wasiImport })
  wasi.initialize(instance as unknown as { exports: { memory: WebAssembly.Memory; _initialize?: () => unknown } })
  return instance.exports as unknown as Engine
}

const enc = new TextEncoder()
const dec = new TextDecoder()

function call(e: Engine, method: string, params: unknown): string {
  const body = enc.encode(JSON.stringify({ method, params }))
  const ptr = e.gc_alloc(body.length)
  new Uint8Array(e.memory.buffer, ptr, body.length).set(body)
  const out = e.gc_call(ptr, body.length) >>> 0
  const len = new DataView(e.memory.buffer).getUint32(out, true)
  const text = dec.decode(new Uint8Array(e.memory.buffer, out + 4, len))
  e.gc_free(out, len + 4)
  return text
}

let queue: Promise<void> = Promise.resolve()
self.onmessage = (ev: MessageEvent<{ id: number; url: string; method: string; params: unknown; bytes?: ArrayBuffer }>) => {
  if (ev.data.bytes) { module = unpack(ev.data.bytes); return }
  const { id, url, method, params } = ev.data
  queue = queue.then(async () => {
    try {
      engine ??= await start(url)
      postMessage({ id, answer: call(engine, method, params) })
    } catch (e) {
      // A failure inside the core stops this copy of it; the next call starts a fresh one, and the files stay.
      engine = null
      postMessage({ id, answer: JSON.stringify({ error: { message: `${method}: ${e instanceof Error ? e.message : String(e)}` } }) })
    }
  })
}
