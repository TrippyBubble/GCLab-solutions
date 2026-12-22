// The browser version's side of the engine: requests go to the worker, except the NCBI download, which the page
// makes itself (E-utilities allow it) and hands over as a file.

import type { CoreError } from '../lib/api'
import EngineWorker from './worker?worker&inline'

type Answer = { ok?: unknown; error?: { message: string; core?: unknown } }

let worker: Worker | null = null
let seq = 0
const waiting = new Map<number, (a: Answer) => void>()
/** The single-file version (`tools/web-single.mjs`) carries the engine inside the page, so it opens without a server. */
const inside = document.getElementById('gclab-wasm')
const wasmUrl = new URL('gclab.wasm.gz', document.baseURI).href

function theWorker(): Worker {
  if (worker) return worker
  worker = new EngineWorker()
  if (inside) {
    const bytes = Uint8Array.from(atob(inside.textContent!.trim()), (c) => c.charCodeAt(0))
    inside.remove()
    worker.postMessage({ bytes: bytes.buffer }, [bytes.buffer])
  }
  worker.onmessage = (e) => {
    if (e.data.progress !== undefined) { if (window.parent !== window) window.parent.postMessage({ gcProgress: e.data.progress }, location.origin); return }
    const done = waiting.get(e.data.id)
    waiting.delete(e.data.id)
    done?.(JSON.parse(e.data.answer) as Answer)
  }
  return worker
}

function ask(method: string, params: unknown): Promise<Answer> {
  const id = ++seq
  return new Promise((resolve) => {
    waiting.set(id, resolve)
    theWorker().postMessage({ id, url: wasmUrl, method, params })
  })
}

const base64 = (buf: Uint8Array) => {
  let s = ''
  for (let i = 0; i < buf.length; i += 0x8000) s += String.fromCharCode(...buf.subarray(i, i + 0x8000))
  return btoa(s)
}

async function ncbi(accession: string, folder: string): Promise<Answer> {
  const acc = accession.trim()
  if (!/^[A-Za-z]{1,6}_?\d{1,12}(\.\d+)?$/.test(acc)) return { error: { message: 'A number such as L09137, NC_001416.1, MN908947' } }
  const q = new URLSearchParams({ db: 'nuccore', id: acc, rettype: 'gbwithparts', retmode: 'text', tool: 'GCLab' })
  let text: string
  try {
    const r = await fetch(`https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?${q}`)
    if (!r.ok) return { error: { message: 'NCBI answered with an error — check the number' } }
    text = await r.text()
  } catch { return { error: { message: 'NCBI is unavailable' } } }
  if (!text.startsWith('LOCUS')) return { error: { message: 'Record not found' } }
  const definition = (/^DEFINITION\s+(.*)$/m.exec(text)?.[1] ?? '').slice(0, 50)
  const name = `${`${acc} ${definition}`.trim().replace(/[/\\]/g, '-').replace(/:/g, ' ')}.gb`
  return ask('doc.importBytes', [folder, name, base64(new TextEncoder().encode(text))])
}

export async function webCall<T>(method: string, params: unknown, Fail: typeof CoreError): Promise<T> {
  const a = method === 'ncbi.fetch' ? await ncbi(...(params as [string, string])) : await ask(method, params)
  if (a.error) throw new Fail(a.error.message, a.error.core)
  return a.ok as T
}
