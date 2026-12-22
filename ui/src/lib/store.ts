// The app's state in one small store: the project folder, the open documents (tabs) with their edits, undo
// and saving, the current tab and view options. Screens read it with `useApp(selector)`.
// Sequences are never computed here: every change of bases goes through the core (`record.*`, `dna.*`).

import { useState, useSyncExternalStore } from 'react'
import { isWeb, rpc, setWindowTheme } from './api'
import type { Cutter, Cutters, Defaults, Feature, FileNode, Opened, Orf, SeqRecord, TmConditions } from './types'

export type TabId = 'map' | 'restriction' | 'primers' | 'crispr' | 'genes' | 'assembly' | 'sequencing' | 'analysis' | 'project'
export type MapMode = 'map' | 'line' | 'sequence'
/** Which enzymes the map and the sequence show (the "enzymes on the map" setting). */
export type EnzymeDisplay = 'unique6' | 'unique' | 'twice' | 'common' | 'chosen' | 'none'

/** A selection on the forward strand, [start, end); end may run past n on a circular molecule. start = end is a caret. */
export interface Sel { start: number; end: number }
interface Snap { name: string; record: SeqRecord; sel: Sel | null }

export interface Doc {
  id: string
  kind: 'sequence' | 'text' | 'table' | 'trace' | 'other'
  path: string
  name: string
  /** `genbank` files take edits in place; others get a GenBank copy beside on the first edit. */
  source: string
  note: string | null
  records: SeqRecord[]
  index: number
  record: SeqRecord
  undo: Snap[]
  redo: Snap[]
  dirty: boolean
  saveError: string | null
  modified: number | null
  sel: Sel | null
  /** id of the feature picked in the list or on the map */
  feature: string | null
  /** the cut picked on the map (an enzyme's label): drawn with its real shape while the caret stays at its top cut */
  cut?: CutPick | null
  cutters?: Cutters
  orfs?: Orf[]
  /** CDS translations: feature id → [[middle base index, amino acid], …] */
  translations?: Record<string, [number, string][]>
  /** GC content of the whole molecule, % (from the core) */
  gc?: number
  analyzing: boolean
}

/** One cut of one site: `top` and `bottom` are where the two strands are cut (bases before the cut, unwrapped as the
 *  core gives them), `site`/`length` the recognition site it belongs to. */
export interface CutPick { enzyme: string; top: number; bottom: number; site: number; length: number }

export interface Toast { id: number; text: string; kind: '' | 'error' | 'ok' }
export interface View { orfs: boolean; complement: boolean; translation: boolean; enzymes: EnzymeDisplay; mapMode: MapMode; inspector: boolean }
export type SheetKind = null | { kind: 'newSequence'; folder: string } | { kind: 'ncbi'; folder: string } | { kind: 'settings' } | { kind: 'about' } | { kind: 'conditions' } | { kind: 'enzymeSets' }

export interface AppState {
  folder: string | null
  tree: FileNode[]
  side: boolean
  docs: Doc[]
  doc: string | null
  tab: TabId
  /** the group picked inside each tab */
  groups: Record<string, string>
  theme: 'light' | 'dark'
  defaults: Defaults | null
  version: { app: string; core: string; enzymes: string } | null
  toasts: Toast[]
  view: View
  /** The user's own set: enzymes ticked in the enzyme list */
  chosen: string[]
  /** named enzyme sets; `chosen` is always the enzymes of the active one */
  enzymeSets: EnzymeSet[]
  activeSet: string
  /** reaction conditions every Tm in the app is computed with */
  tm: TmConditions | null
  orf: Record<string, any> | null
  /** how the protein search of «Annotation from the database» picks seeds (a global setting) */
  proteinSeeding: ProteinSeeding
  sheet: SheetKind
  /** bumps when the find bar should open */
  findRequest: number
  /** bumps when "primers for the selection" is asked: the primer tab designs a pair for the selection */
  designRequest: number
  /** bumps when a calculation rule (policy.set) changes: views that ask the core again re-run */
  policyEpoch: number
}

const stored = <T,>(key: string, fallback: T): T => {
  try { const v = localStorage.getItem(key); return v === null ? fallback : (JSON.parse(v) as T) } catch { return fallback }
}
const keep = (key: string, v: unknown) => localStorage.setItem(key, JSON.stringify(v))

// The page that shows the browser version in a frame passes its own theme (`?theme=dark`, then messages).
const pageTheme = isWeb ? new URLSearchParams(location.search).get('theme') : null
const initialTheme = pageTheme === 'dark' || pageTheme === 'light' ? pageTheme : stored<'light' | 'dark' | null>('gc.theme', null) ?? (matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light')

export interface EnzymeSet { id: string; name: string; enzymes: string[] }
// The single «My set» of earlier versions becomes the first named set.
const initialSets: EnzymeSet[] = (() => {
  const sets = stored<EnzymeSet[] | null>('gc.enzymeSets', null)
  if (sets?.length) return sets
  return [{ id: 'my', name: 'My set', enzymes: stored('gc.chosen', ['EcoRI', 'BamHI', 'HindIII', 'XhoI', 'NdeI', 'NcoI', 'XbaI', 'SalI', 'PstI', 'NotI']) }]
})()
const initialActive: string = (() => { const a = stored('gc.activeSet', initialSets[0].id); return initialSets.some((x) => x.id === a) ? a : initialSets[0].id })()

const phone = isWeb && innerWidth < 820 // on a phone the map needs the whole width, so the panels beside it start closed
let state: AppState = {
  folder: null,
  tree: [],
  side: phone ? false : stored('gc.side', true),
  docs: [],
  doc: null,
  tab: isWeb ? 'map' : stored<TabId>('gc.tab', 'map'),
  groups: stored('gc.groups', {}),
  theme: initialTheme,
  defaults: null,
  version: null,
  toasts: [],
  view: { orfs: false, complement: true, translation: true, enzymes: 'unique6', mapMode: 'map', inspector: true, ...stored<Partial<View>>('gc.view', {}), ...(phone ? { inspector: false } : {}) },
  chosen: initialSets.find((x) => x.id === initialActive)?.enzymes ?? initialSets[0].enzymes,
  enzymeSets: initialSets,
  activeSet: initialActive,
  tm: null,
  orf: null,
  proteinSeeding: stored<ProteinSeeding>('gc.proteinSeeding', 'balanced'),
  sheet: null,
  findRequest: 0,
  designRequest: 0,
  policyEpoch: 0,
}
const listeners = new Set<() => void>()

export function getState(): AppState { return state }
export function setState(patch: Partial<AppState> | ((s: AppState) => Partial<AppState>)) {
  state = { ...state, ...(typeof patch === 'function' ? patch(state) : patch) }
  listeners.forEach((f) => f())
}
export function useApp<T>(sel: (s: AppState) => T): T {
  return useSyncExternalStore((f) => { listeners.add(f); return () => listeners.delete(f) }, () => sel(state))
}

export const currentDoc = (s: AppState): Doc | null => s.docs.find((d) => d.id === s.doc) ?? null
/** The open sequence, if the current tab holds one. */
export const currentSeq = (s: AppState): Doc | null => { const d = currentDoc(s); return d && d.kind === 'sequence' ? d : null }
const docById = (id: string) => state.docs.find((d) => d.id === id)

export function patchDoc(id: string, patch: Partial<Doc>) {
  setState((s) => ({ docs: s.docs.map((d) => (d.id === id ? { ...d, ...patch } : d)) }))
}

export function setTab(tab: TabId) { keep('gc.tab', tab); setState({ tab }) }
export function setGroup(tab: string, group: string) {
  const groups = { ...state.groups, [tab]: group }
  keep('gc.groups', groups)
  setState({ groups })
}
export function setView(patch: Partial<View>) {
  const view = { ...state.view, ...patch }
  keep('gc.view', view)
  setState({ view })
}
/** Changes the enzymes of the active set. */
export function setChosen(chosen: string[]) {
  const enzymeSets = state.enzymeSets.map((x) => (x.id === state.activeSet ? { ...x, enzymes: chosen } : x))
  keep('gc.enzymeSets', enzymeSets)
  keep('gc.chosen', chosen)
  setState({ chosen, enzymeSets })
}
export function setEnzymeSets(enzymeSets: EnzymeSet[], activeSet = state.activeSet) {
  if (!enzymeSets.length) return
  const active = enzymeSets.find((x) => x.id === activeSet) ?? enzymeSets[0]
  keep('gc.enzymeSets', enzymeSets)
  keep('gc.activeSet', active.id)
  keep('gc.chosen', active.enzymes)
  setState({ enzymeSets, activeSet: active.id, chosen: active.enzymes })
}
export function setSide(side: boolean) { keep('gc.side', side); setState({ side }) }
export function setTm(tm: TmConditions) { keep('gc.tm', tm); setState({ tm }) }
/** Sets the core's calculation rules, keeps them for the next start and lets open views ask the core again. */
export async function setPolicy(next: Record<string, unknown>) {
  await rpc('policy.set', [next])
  localStorage.setItem('gc.policy', JSON.stringify(next))
  setState({ policyEpoch: state.policyEpoch + 1 })
}
export type ProteinSeeding = 'balanced' | 'fast' | 'exact'

export function setProteinSeeding(proteinSeeding: ProteinSeeding) {
  keep('gc.proteinSeeding', proteinSeeding)
  setState({ proteinSeeding })
}

export function setOrf(orf: Record<string, any>) {
  keep('gc.orf', orf)
  setState({ orf })
  for (const d of state.docs) if (d.kind === 'sequence') scheduleAnalysis(d.id, 0)
}

export function setTheme(theme: 'light' | 'dark') {
  keep('gc.theme', theme)
  document.documentElement.dataset.theme = theme
  setWindowTheme(theme)
  setState({ theme })
}

export function setSel(sel: Sel | null, feature: string | null = null) {
  const d = currentDoc(state)
  if (d && (d.sel !== sel || d.feature !== feature || d.cut)) patchDoc(d.id, { sel, feature, cut: null })
}

/** Picks one cut of an enzyme: the caret goes to its top cut and the maps draw that cut's shape, the others dimmed. */
export function setCut(cut: CutPick) {
  const d = currentDoc(state)
  if (!d) return
  const n = d.record.bases.length || 1
  const at = ((cut.top % n) + n) % n
  patchDoc(d.id, { sel: { start: at, end: at }, feature: null, cut })
}

/** The picked cut while it still holds: the caret is still at its top cut (any other selection drops it). */
export function activeCut(d: Doc): CutPick | null {
  const c = d.cut
  if (!c || !d.sel || d.sel.start !== d.sel.end) return null
  const n = d.record.bases.length || 1
  return d.sel.start === ((c.top % n) + n) % n ? c : null
}

let toastSeq = 0
/** The last error shown, with its time: goes into a bug report (components/report.tsx). */
export let lastError: { text: string; at: string } | null = null
export function toast(text: string, kind: Toast['kind'] = '') {
  if (kind === 'error') lastError = { text, at: new Date().toISOString() }
  const id = ++toastSeq
  setState((s) => ({ toasts: [...s.toasts, { id, text, kind }] }))
  setTimeout(() => setState((s) => ({ toasts: s.toasts.filter((t) => t.id !== id) })), kind === 'error' ? 7000 : 3500)
}
export const fail = (e: any) => toast(e?.message ?? String(e), 'error')

// MARK: Start

export async function boot() {
  document.documentElement.dataset.theme = state.theme
  setWindowTheme(state.theme)
  const [defaults, version, home] = await Promise.all([
    rpc<Defaults>('app.defaults'),
    rpc<AppState['version']>('app.version'),
    rpc<string>('fs.defaultFolder'),
  ])
  setState({ defaults, version, tm: { ...defaults.tm, ...stored<Partial<TmConditions>>('gc.tm', {}) }, orf: { ...defaults.orf, ...stored('gc.orf', {}) }, folder: (isWeb ? null : stored<string | null>('gc.folder', null)) ?? home })
  const saved = stored<Record<string, unknown> | null>('gc.policy', null)
  if (saved) await rpc('policy.set', [saved]).catch(() => localStorage.removeItem('gc.policy'))
  await refreshTree()
  if (isWeb) {
    // The browser version starts with a plasmid on the map: there is no earlier work to come back to.
    const first = state.tree.find((f) => f.name.startsWith('pBR322')) ?? state.tree.find((f) => f.kind === 'sequence')
    if (first) await openPath(first.path)
    window.addEventListener('message', (e) => { if (e.origin === location.origin && (e.data?.gcTheme === 'dark' || e.data?.gcTheme === 'light')) setTheme(e.data.gcTheme); if (e.origin === location.origin && e.data?.gcLang) void import('../web/lang').then((m) => m.setLang(e.data.gcLang, false)) })
    if (window.parent !== window) window.parent.postMessage({ gcReady: true }, location.origin)
  }
  window.addEventListener('focus', () => { void refreshTree(); for (const d of state.docs) void reloadIfChanged(d.id) })
}

// MARK: Project folder

export async function refreshTree() {
  if (!state.folder) return
  try {
    const t = await rpc<{ children: FileNode[] }>('fs.tree', [state.folder])
    setState({ tree: t.children })
  } catch (e) { fail(e) }
}

export async function setFolder(folder: string) {
  keep('gc.folder', folder)
  setState({ folder, tree: [] })
  await refreshTree()
}

export function kindOfPath(path: string): Doc['kind'] {
  const ext = path.includes('.') ? path.split('.').pop()!.toLowerCase() : ''
  if (SEQ_EXT.includes(ext)) return 'sequence'
  if (TRACE_EXT.includes(ext)) return 'trace'
  if (['csv', 'tsv', 'tab'].includes(ext)) return 'table'
  if (['txt', 'md', 'markdown', 'log', 'json', 'xml', 'yaml', 'yml'].includes(ext)) return 'text'
  return 'other'
}
/** The same lists as the engine's `files.rs`. */
export const TRACE_EXT = ['ab1', 'abi', 'scf']
export const SEQ_EXT = ['gb', 'gbk', 'genbank', 'gbff', 'ape', 'fa', 'fasta', 'fna', 'ffn', 'faa', 'fas', 'seq', 'dna', 'embl', 'emb', 'gff', 'gff3']
const baseName = (path: string) => path.split(/[\\/]/).pop() ?? path
const stem = (path: string) => baseName(path).replace(/\.[^.]+$/, '')

// MARK: Documents

let docSeq = 0
const blank: SeqRecord = { name: '', definition: '', accession: '', version: '', molecule: 'DNA', circular: false, division: '', date: null, bases: '', features: [], headerExtra: [], recordsInFile: 1 }

/** Opens a file in a tab (or shows its tab if it is open already). */
export async function openPath(path: string) {
  const have = state.docs.find((d) => d.path === path)
  if (have) { setState({ doc: have.id }); return }
  const kind = kindOfPath(path)
  const id = `d${++docSeq}`
  const base: Doc = { id, kind, path, name: stem(path), source: '', note: null, records: [], index: 0, record: blank, undo: [], redo: [], dirty: false, saveError: null, modified: null, sel: null, feature: null, analyzing: false }
  if (kind !== 'sequence') { setState((s) => ({ docs: [...s.docs, base], doc: id })); return }
  try {
    const o = await rpc<Opened>('doc.open', [path], 'Opening the file')
    const doc: Doc = { ...base, name: o.name, source: o.source, note: o.note, records: o.records, record: o.records[0], modified: o.modified }
    setState((s) => ({ docs: [...s.docs, doc], doc: id }))
    scheduleAnalysis(id, 0)
  } catch (e) { fail(e) }
}

export function closeDoc(id: string) {
  const d = docById(id)
  if (d?.dirty) void saveNow(id)
  setState((s) => {
    const i = s.docs.findIndex((x) => x.id === id)
    const docs = s.docs.filter((x) => x.id !== id)
    const next = s.doc === id ? (docs[Math.min(i, docs.length - 1)]?.id ?? null) : s.doc
    return { docs, doc: next }
  })
  bags.forEach((_, k) => { if (k.startsWith(id + ':')) bags.delete(k) })
}

/** After a rename, a move or a trash in the tree: tabs follow their files. */
export function relocateDocs(from: string, to: string | null) {
  setState((s) => {
    const docs = s.docs.flatMap((d) => {
      if (d.path !== from && !d.path.startsWith(from + '/') && !d.path.startsWith(from + '\\')) return [d]
      if (to === null) return []
      const path = to + d.path.slice(from.length)
      return [{ ...d, path, name: d.kind === 'sequence' && d.records.length ? d.name : stem(path) }]
    })
    return { docs, doc: docs.some((d) => d.id === s.doc) ? s.doc : (docs[docs.length - 1]?.id ?? null) }
  })
}

export function showRecord(id: string, index: number) {
  const d = docById(id)
  if (!d || !d.records[index]) return
  const records = d.records.map((r, i) => (i === d.index ? d.record : r))
  patchDoc(id, { records, index, record: records[index], sel: null, feature: null, undo: [], redo: [] })
  scheduleAnalysis(id, 0)
}

// MARK: Analysis (enzyme sites, ORFs, CDS translations — all from the core)

const analysisTimers = new Map<string, ReturnType<typeof setTimeout>>()
const analysisRev = new Map<string, number>()
function scheduleAnalysis(id: string, delay = 150) {
  clearTimeout(analysisTimers.get(id))
  analysisTimers.set(id, setTimeout(() => void analyze(id), delay))
}

async function analyze(id: string) {
  const d = docById(id)
  if (!d || !state.orf) return
  const rev = (analysisRev.get(id) ?? 0) + 1
  analysisRev.set(id, rev)
  const rec = d.record
  if (!rec.bases.length) { patchDoc(id, { cutters: undefined, orfs: [], translations: {}, analyzing: false }); return }
  patchDoc(id, { analyzing: true })
  try {
    const [cutters, orfs, translations, gc] = await Promise.all([
      rpc<Cutters>('app.cutters', [rec, 400], 'Finding enzyme sites'),
      rpc<Orf[]>('orf.find', [rec, state.orf], 'Finding open reading frames'),
      rpc<Record<string, [number, string][]>>('app.translations', [rec]),
      rpc<number>('dna.gcPercent', [rec.bases]),
    ])
    if (analysisRev.get(id) !== rev) return
    patchDoc(id, { cutters, orfs, translations, gc, analyzing: false })
  } catch (e) {
    if (analysisRev.get(id) === rev) patchDoc(id, { analyzing: false })
    fail(e)
  }
}

// MARK: Edits, undo, saving

const UNDO_LIMIT = 60
const saveTimers = new Map<string, ReturnType<typeof setTimeout>>()

/** One edit: the old record goes to the undo stack, the file is saved a moment later. */
export function edit(id: string, name: string, record: SeqRecord, sel?: Sel | null, feature?: string | null) {
  const d = docById(id)
  if (!d) return
  const undo = [...d.undo, { name, record: d.record, sel: d.sel }].slice(-UNDO_LIMIT)
  patchDoc(id, { record, undo, redo: [], dirty: true, sel: sel === undefined ? d.sel : sel, feature: feature === undefined ? d.feature : feature })
  changed(id)
}

function changed(id: string) {
  scheduleAnalysis(id)
  clearTimeout(saveTimers.get(id))
  saveTimers.set(id, setTimeout(() => void saveNow(id), 700))
}

export function undo(id: string) {
  const d = docById(id)
  const last = d?.undo[d.undo.length - 1]
  if (!d || !last) return
  patchDoc(id, { record: last.record, sel: last.sel, feature: null, undo: d.undo.slice(0, -1), redo: [...d.redo, { name: last.name, record: d.record, sel: d.sel }], dirty: true })
  changed(id)
  toast(`Undone: ${last.name}`)
}

export function redo(id: string) {
  const d = docById(id)
  const next = d?.redo[d.redo.length - 1]
  if (!d || !next) return
  patchDoc(id, { record: next.record, sel: next.sel, feature: null, redo: d.redo.slice(0, -1), undo: [...d.undo, { name: next.name, record: d.record, sel: d.sel }], dirty: true })
  changed(id)
  toast(`Redone: ${next.name}`)
}

/** GenBank is written in place; FASTA, SnapGene and the rest go to a GenBank copy beside (made once). */
export async function saveNow(id: string) {
  clearTimeout(saveTimers.get(id))
  saveTimers.delete(id)
  const d = docById(id)
  if (!d || d.kind !== 'sequence' || !d.dirty) return
  const records = d.records.map((r, i) => (i === d.index ? d.record : r))
  const saved = d.record
  try {
    const r = await rpc<{ path: string; redirected: boolean; modified: number | null }>('doc.save', [d.path, records, d.index])
    const now = docById(id)
    if (!now) return
    const patch: Partial<Doc> = { saveError: null, modified: r.modified, records, dirty: now.record !== saved }
    if (r.redirected) {
      // edits of a FASTA or SnapGene file now live in a new GenBank file: the tab moves to it
      Object.assign(patch, { path: r.path, name: stem(r.path), source: 'genbank', note: null, records: [now.record], index: 0 })
      toast(`Edits saved to a GenBank copy: ${baseName(r.path)}`, 'ok')
    }
    patchDoc(id, patch)
    if (r.redirected) void refreshTree()
  } catch (e: any) {
    patchDoc(id, { saveError: `Could not save: ${e?.message ?? e}` })
  }
}

/** The file was changed by another program: read it again if there are no unsaved edits here. */
async function reloadIfChanged(id: string) {
  const d = docById(id)
  if (!d || d.kind !== 'sequence' || d.dirty || saveTimers.has(id)) return
  try {
    const m = await rpc<number | null>('fs.modified', [d.path])
    if (m === null || m === d.modified) return
    const o = await rpc<Opened>('doc.open', [d.path])
    const index = Math.min(d.index, o.records.length - 1)
    patchDoc(id, { records: o.records, index, record: o.records[index], modified: o.modified, undo: [], redo: [], sel: null, feature: null })
    scheduleAnalysis(id, 0)
  } catch { /* the file may be gone; the tree refresh closes the tab */ }
}

// MARK: Editing operations (the sequence document)

const upper = (s: string) => s.toUpperCase().replace(/[^A-Z]/g, '')

/** Edits of one document run one after another: every edit asks the core, and a fast typist's next key must
 *  see the record the previous key produced. */
const queues = new Map<string, Promise<unknown>>()
function inOrder<T>(id: string, f: () => Promise<T>): Promise<T> {
  const next = (queues.get(id) ?? Promise.resolve()).then(f, f)
  queues.set(id, next.catch(() => {}))
  return next
}

/** Inserts at the caret or replaces the selection. */
export function insertBases(id: string, raw: string) { return inOrder(id, () => insertBasesNow(id, raw)) }
async function insertBasesNow(id: string, raw: string) {
  const d = docById(id)
  if (!d) return
  const bases = await rpc<string>('dna.clean', [raw])
  if (!bases) { toast('No nucleotides (A, C, G, T and IUPAC codes)'); return }
  const n = d.record.bases.length
  const sel = d.sel ?? { start: n, end: n }
  try {
    let r: SeqRecord
    let at: number
    if (sel.end <= n) {
      r = await rpc<SeqRecord>('record.replace', [d.record, sel.start, sel.end, bases])
      at = sel.start + bases.length
    } else {
      // a selection across the origin: the tail and the head go, the new bases land at the end
      r = await rpc<SeqRecord>('record.replace', [d.record, sel.start, n, bases])
      r = await rpc<SeqRecord>('record.replace', [r, 0, sel.end - n, ''])
      at = r.bases.length
    }
    edit(id, sel.start === sel.end ? 'Insertion' : 'Replacement', r, { start: at, end: at }, null)
  } catch (e) { fail(e) }
}

export function deleteSelection(id: string) { return inOrder(id, () => deleteSelectionNow(id)) }
async function deleteSelectionNow(id: string) {
  const d = docById(id)
  if (!d?.sel || d.sel.start === d.sel.end) return
  const n = d.record.bases.length
  const sel = d.sel
  try {
    let r: SeqRecord
    let at: number
    if (sel.end <= n) {
      r = await rpc<SeqRecord>('record.replace', [d.record, sel.start, sel.end, ''])
      at = sel.start
    } else {
      r = await rpc<SeqRecord>('record.replace', [d.record, sel.start, n, ''])
      r = await rpc<SeqRecord>('record.replace', [r, 0, sel.end - n, ''])
      at = Math.min(sel.start - (sel.end - n), r.bases.length)
    }
    edit(id, 'Deletion', r, { start: at, end: at }, null)
  } catch (e) { fail(e) }
}

/** Backspace: the selection, or the base before the caret. */
export function deleteBackward(id: string) { return inOrder(id, () => deleteBackwardNow(id)) }
async function deleteBackwardNow(id: string) {
  const d = docById(id)
  if (!d?.sel) return
  if (d.sel.start !== d.sel.end) return deleteSelectionNow(id)
  if (d.sel.start <= 0) return
  patchDoc(id, { sel: { start: d.sel.start - 1, end: d.sel.start } })
  return deleteSelectionNow(id)
}

/** Reverse complement of the selected stretch; features wholly inside it are mirrored. */
export function reverseComplementSelection(id: string) { return inOrder(id, () => reverseComplementSelectionNow(id)) }
async function reverseComplementSelectionNow(id: string) {
  const d = docById(id)
  if (!d?.sel) return
  const { start: a, end: b } = d.sel
  if (b <= a || b > d.record.bases.length) { toast('Select a region that does not cross the origin'); return }
  try {
    const rc = await rpc<string>('dna.reverseComplement', [d.record.bases.slice(a, b)])
    const features = d.record.features.map((f) => {
      if (!f.segments.every((s) => s.start >= a && s.end <= b)) return f
      return { ...f, segments: f.segments.map((s) => ({ start: a + b - s.end, end: a + b - s.start, strand: -s.strand })) }
    })
    edit(id, 'Reverse complement of the region', { ...d.record, bases: d.record.bases.slice(0, a) + rc + d.record.bases.slice(b), features })
  } catch (e) { fail(e) }
}

export function reverseComplementAll(id: string) { return inOrder(id, () => reverseComplementAllNow(id)) }
async function reverseComplementAllNow(id: string) {
  const d = docById(id)
  if (!d) return
  try { edit(id, 'Reverse complement of the molecule', await rpc<SeqRecord>('record.reverseComplemented', [d.record]), null, null) } catch (e) { fail(e) }
}

export function setOrigin(id: string, pos: number) { return inOrder(id, () => setOriginNow(id, pos)) }
async function setOriginNow(id: string, pos: number) {
  const d = docById(id)
  if (!d || !d.record.circular || pos <= 0 || pos >= d.record.bases.length) return
  try { edit(id, 'New origin', await rpc<SeqRecord>('record.setOrigin', [d.record, pos]), { start: 0, end: 0 }, null) } catch (e) { fail(e) }
}

export function setCircular(id: string, circular: boolean) {
  const d = docById(id)
  if (d) edit(id, circular ? 'Circular molecule' : 'Linear molecule', { ...d.record, circular })
}

export function renameRecord(id: string, name: string, definition: string) {
  const d = docById(id)
  if (d) edit(id, 'Name', { ...d.record, name, definition })
}

/** A new feature over the selection (or over an explicit stretch). */
export async function addFeature(id: string, type: string, name: string, strand: number, notes = '', span?: Sel): Promise<Feature | null> {
  const d = docById(id)
  const sel = span ?? d?.sel
  if (!d || !sel || sel.start === sel.end) return null
  const n = d.record.bases.length
  try {
    const [r0, f0] = await rpc<[SeqRecord, Feature]>('record.addFeature', [d.record, type, name, sel.start, sel.end > n ? sel.end - n : sel.end, strand])
    let r = r0
    let f = f0
    if (notes.trim()) {
      f = { ...f0, qualifiers: [...f0.qualifiers.filter((q) => q.key !== 'note'), { key: 'note', value: notes.trim() }] }
      r = { ...r0, features: r0.features.map((x) => (x.id === f0.id ? f : x)) }
    }
    edit(id, 'New feature', r, undefined, f.id)
    return f
  } catch (e) { fail(e); return null }
}

export function updateFeature(id: string, f: Feature) {
  const d = docById(id)
  if (d) edit(id, 'Feature change', { ...d.record, features: d.record.features.map((x) => (x.id === f.id ? f : x)) })
}

export function removeFeature(id: string, fid: string) {
  const d = docById(id)
  if (d) edit(id, 'Feature deletion', { ...d.record, features: d.record.features.filter((x) => x.id !== fid) }, undefined, null)
}

/** Features found by a tool (annotation, gene finder, ORFs) added to the record in one undoable step. */
export function addFeatures(id: string, feats: Feature[], name = 'New features') {
  const d = docById(id)
  if (!d || !feats.length) return
  edit(id, name, { ...d.record, features: [...d.record.features, ...feats] })
  toast(`Features added: ${feats.length}`, 'ok')
}

/** A record made by a tool becomes a new file in the project folder and opens in a tab. */
export async function createSequence(record: SeqRecord, name: string) {
  const cur = currentDoc(state)
  const folder = cur ? cur.path.replace(/[\\/][^\\/]*$/, '') : state.folder
  if (!folder) return
  try {
    const path = await rpc<string>('doc.create', [folder, name, record])
    await refreshTree()
    await openPath(path)
    toast(`File created: “${baseName(path)}”`, 'ok')
  } catch (e) { fail(e) }
}

/** The selected bases, read across the origin when the selection wraps. */
export function selectedBases(d: Doc): string {
  if (!d.sel || d.sel.start === d.sel.end) return ''
  const b = d.record.bases
  return d.sel.end <= b.length ? b.slice(d.sel.start, d.sel.end) : b.slice(d.sel.start) + b.slice(0, d.sel.end - b.length)
}
export { upper as upperBases }

// MARK: What a tool panel remembers while its document is open

const bags = new Map<string, unknown>()
/** State of a panel kept per document, so results survive a switch to another tab and back. */
export function usePanel<T extends object>(docId: string | null, key: string, init: () => T): [T, (patch: Partial<T>) => void] {
  const k = `${docId ?? '-'}:${key}`
  const [, bump] = useState(0)
  if (!bags.has(k)) bags.set(k, init())
  const value = bags.get(k) as T
  const set = (patch: Partial<T>) => { bags.set(k, { ...(bags.get(k) as T), ...patch }); bump((x) => x + 1) }
  return [value, set]
}

// MARK: Which enzymes the map and the sequence show

/** The site picker: isoschizomers are not repeated (one enzyme per site), except in the user's own set;
 *  enzymes that cut only methylated DNA are shown only when picked by hand.
 *  It reads nothing of the document but its cutters, and the parameter type says so: a caller may then memoize the
 *  result on `d.cutters` alone, which stays the same object when only the selection changes. */
export function shownEnzymes(d: Pick<Doc, 'cutters'>, display: EnzymeDisplay, chosen: string[]): Cutter[] {
  if (display === 'none' || !d.cutters) return []
  return d.cutters.enzymes.filter((e) => {
    if (e.count <= 0 || e.omitted) return false
    if (display === 'chosen') return chosen.includes(e.name)
    if (!e.unique) return false
    switch (display) {
      case 'unique6': return e.count === 1 && e.site.replace(/N/g, '').length >= 6 && !e.methyl
      case 'unique': return e.count === 1 && !e.methyl
      case 'twice': return e.count <= 2 && !e.methyl
      case 'common': return e.count <= 2 && e.common
    }
  })
}
export const ENZYME_DISPLAYS: { id: EnzymeDisplay; label: string }[] = [
  { id: 'unique6', label: 'Unique (6+ cutters)' },
  { id: 'unique', label: 'All unique' },
  { id: 'twice', label: 'Cutting 1–2 times' },
  { id: 'common', label: 'Popular (1–2 times)' },
  { id: 'chosen', label: 'My set' },
  { id: 'none', label: 'Hide' },
]
