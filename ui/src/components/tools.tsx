// Pieces shared by the tool panels: running a core call with its wait and error, a sequence line with a copy
// button, picking another molecule of the project, the bar of groups inside a tab.

import { useEffect, useState, type ReactNode } from 'react'
import { ChevronDown, ChevronRight, Copy, FilePlus2, FolderOpen } from 'lucide-react'
import { copyText, rpc, CoreError } from '../lib/api'
import { createSequence, getState, toast, useApp, type Doc } from '../lib/store'
import type { SeqRecord } from '../lib/types'
import { Notes, Segmented, Select } from './ui'

/** One long-running call at a time for a panel: `run` shows the wait line and keeps the error text. */
export function useRun() {
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const run = async <T,>(f: () => Promise<T>): Promise<T | undefined> => {
    setBusy(true)
    setError(null)
    try { return await f() } catch (e: any) { setError(e instanceof CoreError ? e.message : String(e?.message ?? e)); return undefined } finally { setBusy(false) }
  }
  return { busy, error, run, setError }
}

export function ErrorNote({ error }: { error: string | null }) {
  return error ? <Notes items={[error]} tone="bad" /> : null
}

export function CopyButton({ text, title = 'Скопировать', label }: { text: string; title?: string; label?: string }) {
  return (
    <button className={`pill ghost sm ${label ? '' : 'icon'}`} title={title} onClick={async (e) => { e.stopPropagation(); if (await copyText(text)) toast('Скопировано', 'ok') }}>
      <Copy size={13} />{label}
    </button>
  )
}

/** A sequence in monospace with its copy button; long ones wrap. */
export function SeqLine({ seq, label, extra }: { seq: string; label?: ReactNode; extra?: ReactNode }) {
  return (
    <div className="seqline">
      {label && <span className="muted small" style={{ flex: 'none' }}>{label}</span>}
      <span className="mono small grow">{seq}</span>
      {extra}
      <CopyButton text={seq} />
    </div>
  )
}

export function SeqBox({ seq }: { seq: string }) {
  return <div className="seqbox">{seq}</div>
}

/** "Create file": a record a tool made becomes a new sequence in the project. */
export function CreateButton({ record, name, label = 'Создать файл' }: { record: () => SeqRecord | null; name: string; label?: string }) {
  return (
    <button className="pill sm" title="Новая последовательность в папке проекта" onClick={() => { const r = record(); if (r) void createSequence(r, name) }}>
      <FilePlus2 size={13} />{label}
    </button>
  )
}

/** A new record around bases, with the fields the core expects. */
export function recordOf(bases: string, name: string, circular = false, features: SeqRecord['features'] = []): SeqRecord {
  return { name: name.replace(/\s+/g, '_'), definition: '', accession: '', version: '', molecule: 'DNA', circular, division: 'SYN', date: null, bases, features, headerExtra: [], recordsInFile: 1 }
}

export interface Picked { key: string; name: string; record: SeqRecord }

/** Another molecule: one of the open tabs or any sequence file of the project folder. */
export function MoleculePicker({ value, onChange, exclude, placeholder = 'Выбрать молекулу…', width = 260 }: { value: Picked | null; onChange: (p: Picked | null) => void; exclude?: string; placeholder?: string; width?: number }) {
  const docs = useApp((s) => s.docs)
  const folder = useApp((s) => s.folder)
  const [files, setFiles] = useState<string[]>([])
  useEffect(() => {
    if (!folder) return
    let live = true
    rpc<string[]>('fs.sequences', [folder, 'sequence']).then((f) => live && setFiles(f)).catch(() => {})
    return () => { live = false }
  }, [folder, docs.length])
  const open = docs.filter((d) => d.kind === 'sequence' && d.id !== exclude)
  const openPaths = new Set(docs.map((d) => d.path))
  const rest = files.filter((p) => !openPaths.has(p))
  const items = [
    { id: '', label: placeholder },
    ...open.map((d) => ({ id: `doc:${d.id}`, label: `${d.name} (открыта)` })),
    ...rest.map((p) => ({ id: `file:${p}`, label: p.split(/[\\/]/).pop()!.replace(/\.[^.]+$/, '') })),
  ]
  const pick = async (id: string) => {
    if (!id) return onChange(null)
    if (id.startsWith('doc:')) {
      const d = getState().docs.find((x) => x.id === id.slice(4))
      if (d) onChange({ key: id, name: d.name, record: d.record })
      return
    }
    try {
      const got = await rpc<{ name: string; record?: SeqRecord; error?: string }[]>('doc.records', [[id.slice(5)]], 'Читаю файл')
      const first = got.find((g) => g.record)
      if (first?.record) onChange({ key: id, name: first.name, record: first.record })
      else toast(got[0]?.error ?? 'В файле нет последовательности', 'error')
    } catch (e: any) { toast(e.message, 'error') }
  }
  return <Select value={value?.key ?? ''} onChange={pick} items={items} width={width} />
}

/** The strip of groups under the document header: "Sites | Buffers | Methylation". */
export function GroupBar<T extends string>({ items, value, onChange, children }: { items: { id: T; label: string }[]; value: T; onChange: (v: T) => void; children?: ReactNode }) {
  return (
    <div className="groupbar">
      <Segmented value={value} onChange={onChange} items={items} />
      <span className="grow" />
      {children}
    </div>
  )
}

/** What a tool shows when there is no open molecule. */
export function NeedDoc() {
  return <div className="empty"><div className="big"><FolderOpen size={24} /></div><h3>Откройте последовательность</h3><div>Выберите файл в списке слева или создайте новый.</div></div>
}

/** The record with the selection's bounds in core coordinates: on a circular molecule end may be below start. */
export function selCore(d: Doc): { start: number; end: number } | null {
  if (!d.sel) return null
  const n = d.record.bases.length
  return { start: d.sel.start, end: d.sel.end > n ? d.sel.end - n : d.sel.end }
}

/** A line that opens what is under it: settings, structures, a list of hits. */
export function Expander({ open, onToggle, title, summary, children }: { open: boolean; onToggle: () => void; title: ReactNode; summary?: ReactNode; children: ReactNode }) {
  return (
    <div className="col" style={{ gap: 10 }}>
      <button className="expander" onClick={onToggle}>
        {open ? <ChevronDown size={14} /> : <ChevronRight size={14} />}
        <span className="bold">{title}</span>
        {summary && <span className="small muted ellipsis">{summary}</span>}
      </button>
      {open && children}
    </div>
  )
}

const onceCache = new Map<string, Promise<unknown>>()
/** A lookup the core answers the same way every time (genetic codes, the enzyme list, ladders): asked once. */
export function useOnce<T>(method: string, params: unknown = null): T | null {
  const [value, setValue] = useState<T | null>(null)
  useEffect(() => {
    const key = `${method}:${JSON.stringify(params)}`
    if (!onceCache.has(key)) onceCache.set(key, rpc(method, params))
    let alive = true
    onceCache.get(key)!.then((v) => { if (alive) setValue(v as T) }).catch(() => onceCache.delete(key))
    return () => { alive = false }
  }, [method, JSON.stringify(params)])
  return value
}

export interface GeneticCode { id: number; name: string }
export const useCodes = () => useOnce<GeneticCode[]>('geneticCode.all') ?? []

export interface EnzymeInfo { name: string; site: string; notation: string; overhang: { kind: string; length: number }; common: boolean; unique: boolean; palindromic: boolean; enzyme: import('../lib/types').Enzyme }
export const useEnzymes = () => useOnce<EnzymeInfo[]>('app.enzymes') ?? []

export interface FileItem { id: string; label: string }
/** Open tabs and the sequence files of the project folder, as one list. */
export function useMolecules(exclude: string): FileItem[] {
  const docs = useApp((s) => s.docs)
  const folder = useApp((s) => s.folder)
  const [files, setFiles] = useState<string[]>([])
  useEffect(() => {
    if (!folder) return
    let live = true
    rpc<string[]>('fs.sequences', [folder, 'sequence']).then((f) => live && setFiles(f)).catch(() => {})
    return () => { live = false }
  }, [folder, docs.length])
  const open = docs.filter((x) => x.kind === 'sequence' && x.id !== exclude)
  const openPaths = new Set(docs.map((x) => x.path))
  return [
    ...open.map((x) => ({ id: `doc:${x.id}`, label: `${x.name} (открыта)` })),
    ...files.filter((p) => !openPaths.has(p)).map((p) => ({ id: `file:${p}`, label: p.split(/[\\/]/).pop()!.replace(/\.[^.]+$/, '') })),
  ]
}
const recordCache = new Map<string, SeqRecord>()
/** The record behind an item of that list; files are read once and kept. */
export async function recordOfItem(id: string): Promise<SeqRecord | null> {
  if (id.startsWith('doc:')) return getState().docs.find((x) => x.id === id.slice(4))?.record ?? null
  if (recordCache.has(id)) return recordCache.get(id)!
  const got = await rpc<{ name: string; record?: SeqRecord; error?: string }[]>('doc.records', [[id.slice(5)]], 'Читаю файл')
  const first = got.find((g) => g.record)
  if (!first?.record) throw new Error(got[0]?.error ?? 'В файле нет последовательности')
  recordCache.set(id, first.record)
  return first.record
}

/** A list of the project's molecules with checkboxes: clones, rows of an alignment, parts of an assembly. */
export function PickList({ items, picked, onChange, height = 200 }: { items: FileItem[]; picked: string[]; onChange: (ids: string[]) => void; height?: number }) {
  return (
    <div className="pick-list" style={{ maxHeight: height }}>
      {items.map((m) => {
        const on = picked.includes(m.id)
        return (
          <label key={m.id} className={`pick-row ${on ? 'on' : ''}`}>
            <input type="checkbox" checked={on} onChange={() => onChange(on ? picked.filter((x) => x !== m.id) : [...picked, m.id])} />
            <span className="grow ellipsis">{m.label}</span>
          </label>
        )
      })}
    </div>
  )
}
