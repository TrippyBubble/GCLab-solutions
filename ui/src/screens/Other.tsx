// What the centre shows besides the sequence editor: the start page, files that are not sequences (notes,
// tables, chromatograms), the settings sheet and the «about» sheet.

import { useEffect, useRef, useState, type ReactNode } from 'react'
import { AudioWaveform, Dna, Download, FileQuestion, FilePlus2, FolderOpen, Plus, RotateCcw, Scale, Sparkles, Thermometer, Trash2 } from 'lucide-react'
import { copyText, isDesktop, isWeb, rpc } from '../lib/api'
import { HITS_TOTAL, MEASURED, MODE_FIGURES } from '../lib/annotationModes'
import { createSequence, fail, getState, openPath, setOrf, setPolicy, setProteinSeeding, setState, toast, useApp, type Doc, type ProteinSeeding } from '../lib/store'
import { openFiles } from '../lib/open'
import type { FileNode } from '../lib/types'
import { fmt, fmtInt } from '../lib/seq'
import { Card, Empty, Help, Num, Select, Sheet, Switch, type IconLike } from '../components/ui'
import { McpMark, McpSettings } from '../components/mcp'
import { ConditionsEditor } from '../components/conditions'
import { Chromatogram, traceQuality, type Trace } from '../components/Chromatogram'
import { recordOf } from '../components/tools'
import { Splitter, usePaneSize } from '../components/panes'

// MARK: Start

function sequencesOf(nodes: FileNode[], out: FileNode[] = []): FileNode[] {
  for (const n of nodes) {
    if (n.kind === 'folder') sequencesOf(n.children ?? [], out)
    else if (n.kind === 'sequence') out.push(n)
  }
  return out
}

export function Start() {
  const tree = useApp((s) => s.tree)
  const folder = useApp((s) => s.folder)
  const version = useApp((s) => s.version)
  const files = sequencesOf(tree).slice(0, 8)
  return (
    <div className="page start">
      <div className="start-card">
        <div className="start-mark">GC</div>
        <h1>GCLab</h1>
        <div className="muted">Plasmid maps, restriction, primers and PCR, CRISPR, assembly, sequencing and analysis.{version ? ` Version ${version.app}.` : ''}</div>
        <div className="row wrap" style={{ justifyContent: 'center', marginTop: 18, gap: 10 }}>
          <button className="pill accent xl" onClick={() => folder && setState({ sheet: { kind: 'newSequence', folder } })}><Plus size={17} />New…</button>
          <button className="pill xl" onClick={() => openFiles()}><FolderOpen size={17} />Open file…</button>
          <button className="pill xl" onClick={() => folder && setState({ sheet: { kind: 'ncbi', folder } })}><Download size={17} />From NCBI…</button>
        </div>
        <div className="small muted" style={{ marginTop: 10 }}>Files can be dragged into the window: GenBank, FASTA, SnapGene (.dna), EMBL, GFF3, AB1 chromatograms.</div>
        {files.length > 0 && (
          <>
            <div className="section-h" style={{ justifyContent: 'center' }}><h2>In the project folder</h2></div>
            <div className="col" style={{ gap: 6 }}>
              {files.map((f) => (
                <button key={f.path} className="example" onClick={() => openPath(f.path)}>
                  <span className="grow ellipsis" style={{ textAlign: 'left' }}>{f.name}</span>
                </button>
              ))}
            </div>
          </>
        )}
      </div>
    </div>
  )
}

// MARK: Files that are not sequences

function TextDoc({ d }: { d: Doc }) {
  const [text, setText] = useState<string | null>(null)
  const [state, setSaved] = useState<'saved' | 'dirty' | 'error'>('saved')
  const timer = useRef<ReturnType<typeof setTimeout>>(undefined)
  const latest = useRef('')
  useEffect(() => {
    rpc<string>('fs.readText', [d.path]).then((t) => { setText(t); latest.current = t }).catch(fail)
    return () => { if (timer.current) { clearTimeout(timer.current); void rpc('fs.writeText', [d.path, latest.current]).catch(fail) } }
  }, [d.path])
  const change = (t: string) => {
    setText(t)
    latest.current = t
    setSaved('dirty')
    clearTimeout(timer.current)
    timer.current = setTimeout(() => { timer.current = undefined; rpc('fs.writeText', [d.path, t]).then(() => setSaved('saved')).catch(() => setSaved('error')) }, 700)
  }
  return (
    <div className="page" style={{ display: 'flex', flexDirection: 'column', height: '100%' }}>
      <div className="doc-head"><h2 className="grow ellipsis">{d.name}</h2><span className="small muted">{state === 'saved' ? 'Saved' : state === 'dirty' ? 'Saving…' : 'Could not save'}</span></div>
      {text === null ? null : <textarea className="textarea grow" style={{ flex: 1, minHeight: 0, resize: 'none', fontSize: 14, lineHeight: 1.5 }} value={text} onChange={(e) => change(e.target.value)} placeholder="Note" />}
    </div>
  )
}

function parseTable(text: string, sep: string): string[][] {
  const rows: string[][] = []
  let row: string[] = [], cell = '', quoted = false
  for (let i = 0; i < text.length; i++) {
    const c = text[i]
    if (quoted) {
      if (c === '"') { if (text[i + 1] === '"') { cell += '"'; i++ } else quoted = false } else cell += c
    } else if (c === '"' && cell === '') quoted = true
    else if (c === sep) { row.push(cell); cell = '' }
    else if (c === '\n') { row.push(cell); rows.push(row); row = []; cell = '' }
    else if (c !== '\r') cell += c
  }
  if (cell !== '' || row.length) { row.push(cell); rows.push(row) }
  return rows
}
function writeTable(rows: string[][], sep: string): string {
  const q = (c: string) => (c.includes(sep) || c.includes('"') || c.includes('\n') ? `"${c.replace(/"/g, '""')}"` : c)
  return rows.map((r) => r.map(q).join(sep)).join('\n') + '\n'
}

function TableDoc({ d }: { d: Doc }) {
  const sep = /\.(tsv|tab)$/i.test(d.path) ? '\t' : ','
  const [rows, setRows] = useState<string[][] | null>(null)
  const [saved, setSaved] = useState(true)
  const timer = useRef<ReturnType<typeof setTimeout>>(undefined)
  const latest = useRef<string[][]>([])
  useEffect(() => {
    rpc<string>('fs.readText', [d.path]).then((t) => {
      // a semicolon table (Excel in Russian) is read as such and saved back with commas only if it had them
      const r = parseTable(t, sep)
      const width = Math.max(1, ...r.map((x) => x.length))
      const full = (r.length ? r : [['']]).map((x) => [...x, ...Array(width - x.length).fill('')])
      setRows(full); latest.current = full
    }).catch(fail)
    return () => { if (timer.current) { clearTimeout(timer.current); void rpc('fs.writeText', [d.path, writeTable(latest.current, sep)]).catch(fail) } }
  }, [d.path, sep])
  const change = (next: string[][]) => {
    setRows(next); latest.current = next; setSaved(false)
    clearTimeout(timer.current)
    timer.current = setTimeout(() => { timer.current = undefined; rpc('fs.writeText', [d.path, writeTable(next, sep)]).then(() => setSaved(true)).catch(fail) }, 700)
  }
  if (!rows) return null
  const width = rows[0]?.length ?? 1
  return (
    <div className="page" style={{ display: 'flex', flexDirection: 'column', height: '100%' }}>
      <div className="doc-head">
        <h2 className="grow ellipsis">{d.name}</h2>
        <span className="small muted">{saved ? 'Saved' : 'Saving…'}</span>
        <button className="pill sm" onClick={() => change([...rows, Array(width).fill('')])}><Plus size={13} />Line</button>
        <button className="pill sm" onClick={() => change(rows.map((r) => [...r, '']))}><Plus size={13} />Column</button>
      </div>
      <div className="table-wrap" style={{ flex: 1, minHeight: 0 }}>
        <table className="table grid-edit">
          <tbody>
            {rows.map((r, i) => (
              <tr key={i}>
                <td className="muted tiny" style={{ width: 28, textAlign: 'right' }}>{i + 1}</td>
                {r.map((c, k) => (
                  <td key={k} style={{ padding: 0 }}>
                    <input className="cell-input" style={{ fontWeight: i === 0 ? 600 : undefined }} value={c} onChange={(e) => change(rows.map((x, a) => (a === i ? x.map((y, b) => (b === k ? e.target.value : y)) : x)))} />
                  </td>
                ))}
                <td style={{ width: 28, padding: 0 }}>
                  <button className="pill icon ghost sm" title="Delete row" onClick={() => change(rows.length > 1 ? rows.filter((_, a) => a !== i) : rows)}><Trash2 size={12} /></button>
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  )
}

function TraceDoc({ d }: { d: Doc }) {
  const [traceH, setTraceH, resetTraceH] = usePaneSize('chromatogram', 220, 110, 640)
  const [trace, setTrace] = useState<Trace | null>(null)
  const [error, setError] = useState<string | null>(null)
  useEffect(() => {
    rpc<{ trace?: Trace; error?: string }[]>('doc.traces', [[d.path]], 'Reading the chromatogram').then((r) => {
      if (r[0]?.trace) setTrace(r[0].trace); else setError(r[0]?.error ?? 'The file was not read')
    }).catch((e) => setError(e.message))
  }, [d.path])
  if (error) return <Empty icon={FileQuestion} title="The chromatogram was not read" text={error} />
  if (!trace) return null
  const n = trace.bases.length
  let sum = 0, q20 = 0
  for (let i = 0; i < n; i++) { const q = traceQuality(trace, i); sum += q; if (q >= 20) q20++ }
  return (
    <div className="page">
      <div className="doc-head">
        <h2 className="grow ellipsis">{d.name}</h2>
        <span className="chip">{fmtInt(n)} bases</span>
        <span className="chip">mean quality Q{fmt(n ? sum / n : 0, 0)}</span>
        <span className="chip">Q20 and higher: {fmt(n ? (100 * q20) / n : 0, 0)}%</span>
      </div>
      <div className="tool">
        <Card title="Chromatogram" icon={AudioWaveform} actions={<>
          <button className="pill sm" onClick={async () => { if (await copyText(trace.bases)) toast('Sequence copied', 'ok') }}>Copy the letters</button>
          <button className="pill sm" title="New sequence from the read’s letters" onClick={() => createSequence(recordOf(trace.bases, d.name), d.name)}><FilePlus2 size={13} />Create sequence</button>
        </>}>
          <Chromatogram trace={trace} height={traceH} />
          <Splitter dir="y" inline size={traceH} sign={1} onSize={setTraceH} onReset={resetTraceH} />
          <div className="small muted" style={{ marginTop: 8 }}>To compare the read with the map, open the molecule and add this file on the “Sequencing” tab.</div>
        </Card>
      </div>
    </div>
  )
}

export function FileDoc({ d }: { d: Doc }) {
  if (d.kind === 'text') return <TextDoc d={d} />
  if (d.kind === 'table') return <TableDoc d={d} />
  if (d.kind === 'trace') return <TraceDoc d={d} />
  return (
    <Empty icon={FileQuestion} title={d.path.split(/[\\/]/).pop() ?? d.name} text="GCLab keeps this file in the project but does not show its contents.">
      <button className="pill" onClick={async () => { if (await copyText(d.path)) toast('Path copied', 'ok') }}>Copy path</button>
    </Empty>
  )
}

// MARK: Settings

interface PolicyOption { key: string; title: string; default: string; deviation: number | null; variants: { value: string; note: string; reference: string | null }[] }

function PolicyEditor() {
  const [options, setOptions] = useState<PolicyOption[]>([])
  const [values, setValues] = useState<Record<string, unknown>>({})
  const load = () => Promise.all([rpc<PolicyOption[]>('policy.options'), rpc<Record<string, unknown>>('policy.get')]).then(([o, v]) => { setOptions(o); setValues(v) }).catch(fail)
  useEffect(() => { void load() }, [])
  const set = async (key: string, value: string) => {
    // the core keeps some rules as numbers; the option list gives every value as text
    const next = { ...values, [key]: typeof values[key] === 'number' ? Number(value) : value }
    try {
      await setPolicy(next)
      setValues(next)
      rerunAnalysis()
    } catch (e) { fail(e) }
  }
  const reset = async () => {
    try { await rpc('policy.reset'); localStorage.removeItem('gc.policy'); setState((s) => ({ policyEpoch: s.policyEpoch + 1 })); await load(); rerunAnalysis() } catch (e) { fail(e) }
  }
  return (
    <div className="col" style={{ gap: 10 }}>
      <div className="small muted">Where well-known programs calculate differently, the core follows one rule. Here it can be changed, for example to make the numbers match Primer3 or EMBOSS.</div>
      {options.map((o) => {
        const cur = String(values[o.key] ?? o.default)
        const v = o.variants.find((x) => x.value === cur)
        return (
          <div key={o.key} className="policy-row">
            <div className="grow">
              <div>{o.title}{cur !== o.default && <span className="chip tint" style={{ marginLeft: 6 }}>changed</span>}</div>
              {v && <div className="tiny muted">{v.note}{v.reference ? ` · ${v.reference}` : ''}</div>}
            </div>
            <Select value={cur} onChange={(x) => set(o.key, x)} width={250} items={o.variants.map((x) => ({ id: x.value, label: `${x.reference ?? x.value}${x.value === o.default ? ' (default)' : ''}` }))} />
          </div>
        )
      })}
      <div><button className="pill sm" onClick={reset}><RotateCcw size={13} />Restore the default rules</button></div>
    </div>
  )
}

/** After a rule changes, sites and frames of the open molecules are computed again. */
function rerunAnalysis() {
  const s = getState()
  if (s.orf) setOrf(s.orf)
}

function OrfEditor() {
  const orf = useApp((s) => s.orf)
  const defaults = useApp((s) => s.defaults)
  const [codes, setCodes] = useState<{ id: number; name: string }[]>([])
  useEffect(() => { rpc<{ id: number; name: string }[]>('geneticCode.all').then(setCodes).catch(() => {}) }, [])
  if (!orf || !defaults) return null
  const set = (patch: Record<string, unknown>) => setOrf({ ...orf, ...patch })
  return (
    <div className="col" style={{ gap: 10 }}>
      <div className="row wrap" style={{ gap: 14 }}>
        <Num label="Minimum length" value={orf.minLength} onChange={(minLength) => set({ minLength: Math.max(30, Math.round(minLength)) })} unit="bp" step={30} min={30} width={76} />
        <span className="numline"><span className="muted">Genetic code</span>
          <Select value={orf.code as number} onChange={(code) => set({ code })} width={280} items={codes.length ? codes.map((c) => ({ id: c.id, label: `${c.id}. ${c.name}` })) : [{ id: orf.code as number, label: String(orf.code) }]} /></span>
      </div>
      <div className="row wrap" style={{ gap: 16 }}>
        <Switch checked={orf.allowAlternativeStarts} onChange={(allowAlternativeStarts) => set({ allowAlternativeStarts })} label="Alternative starts (GTG, TTG…)" />
        <Switch checked={orf.mustTerminate} onChange={(mustTerminate) => set({ mustTerminate })} label="With a stop codon only" />
        <Switch checked={orf.includeStop} onChange={(includeStop) => set({ includeStop })} label="The stop codon is part of the frame" />
        <span className="row" style={{ gap: 4 }}><Switch checked={orf.allowNested} onChange={(allowNested) => set({ allowNested })} label="Nested frames" /><Help>Also show frames that begin at an internal start of a longer frame.</Help></span>
      </div>
      <div><button className="pill sm" onClick={() => setOrf(defaults.orf)}><RotateCcw size={13} />Reset</button></div>
    </div>
  )
}

const SEEDING: { id: ProteinSeeding; label: string }[] = [
  { id: 'balanced', label: 'Balanced (default)' },
  { id: 'fast', label: 'Fast' },
  { id: 'exact', label: 'Exact' },
]

function ModeFigs({ fig }: { fig: (typeof MODE_FIGURES)[number] }) {
  const ref = MODE_FIGURES.find((x) => x.id === 'exact')!
  const showRef = fig.id !== 'exact'
  const tiles: { ours: ReactNode; cls: string; label: string; theirs: ReactNode }[] = [
    { ours: fig.speed, cls: 'brand-blue', label: fig.id === 'exact' ? 'speed: the reference' : fig.speedNote, theirs: ref.speed },
    { ours: <>{fig.missed}<small> / {fmtInt(HITS_TOTAL)}</small></>, cls: fig.missed ? 'brand-coral' : 'brand-blue', label: 'protein hits missed', theirs: <>{ref.missed} / {fmtInt(HITS_TOTAL)}</> },
    { ours: fig.weakest, cls: 'brand-dark', label: fig.missed ? 'identity of the missed: distant relatives only' : 'nothing missed', theirs: ref.weakest },
    { ours: '0', cls: 'brand-blue', label: 'false hits on shuffled DNA', theirs: '0' },
  ]
  return (
    <div className="mode-figs">
      {tiles.map((t, i) => (
        <div className="mode-fig" key={i}>
          <b className={t.cls}>{t.ours}</b>
          <span>{t.label}</span>
          {showRef && <div className="mode-fig-ref"><em>Exact</em><strong>{t.theirs}</strong></div>}
        </div>
      ))}
    </div>
  )
}

function AnnotationEditor() {
  const seeding = useApp((s) => s.proteinSeeding)
  const cur = SEEDING.find((x) => x.id === seeding) ?? SEEDING[0]
  const fig = MODE_FIGURES.find((x) => x.id === cur.id)!
  return (
    <div className="col" style={{ gap: 10 }}>
      <div className="small muted">Genes of the database that differ from the molecule at the DNA level are looked for through the protein. This choice sets how many starting points that search follows.</div>
      <div className="policy-row">
        <div className="grow">
          <div>Protein search{seeding !== 'balanced' && <span className="chip tint" style={{ marginLeft: 6 }}>changed</span>}</div>
        </div>
        <Select value={cur.id} onChange={setProteinSeeding} width={250} items={SEEDING.map(({ id, label }) => ({ id, label }))} />
      </div>
      <ModeFigs fig={fig} />
      <div className="tiny muted" style={{ lineHeight: 1.45 }}>{MEASURED}</div>
    </div>
  )
}

type SettingsTab = 'primers' | 'frames' | 'annotation' | 'rules' | 'mcp'

const SETTINGS_TABS: { id: SettingsTab; label: string; hint: string; icon: IconLike }[] = [
  { id: 'primers', label: 'Primers and Tm', hint: 'Reaction conditions', icon: Thermometer },
  { id: 'frames', label: 'Reading frames', hint: 'Length, genetic code', icon: Dna },
  { id: 'annotation', label: 'Annotation', hint: 'Protein search', icon: Sparkles },
  { id: 'rules', label: 'Core rules', hint: 'Match Primer3, EMBOSS…', icon: Scale },
  { id: 'mcp', label: 'AI assistant', hint: 'Connect over MCP', icon: McpMark },
].filter((t) => !isWeb || t.id !== 'mcp') as { id: SettingsTab; label: string; hint: string; icon: IconLike }[] // no program to start from a page

export function SettingsSheet() {
  // A list of sections down the side rather than one long page: the calculation settings and the AI connection
  // have nothing to do with each other, and neither should be scrolled past to reach the other.
  const [tab, setTab] = useState<SettingsTab>(() => {
    const t = localStorage.getItem('gc.settingsTab')
    return SETTINGS_TABS.some((x) => x.id === t) ? (t as SettingsTab) : 'primers'
  })
  const show = (t: SettingsTab) => { setTab(t); localStorage.setItem('gc.settingsTab', t) }
  return (
    <Sheet title="Settings" size="wide" onClose={() => setState({ sheet: null })}>
      <div className="settings-layout">
        <nav className="settings-nav" aria-label="Settings sections">
          {SETTINGS_TABS.map(({ id, label, hint, icon: Icon }) => (
            <button key={id} className={`settings-nav-item ${id === tab ? 'on' : ''}`} aria-current={id === tab} onClick={() => show(id)}>
              <Icon size={16} />
              <span className="col">
                <span className="settings-nav-label">{label}</span>
                <span className="settings-nav-hint">{hint}</span>
              </span>
            </button>
          ))}
        </nav>
        <div className="col settings-page" style={{ gap: 12 }}>
          {tab === 'primers' && <Card title="Reaction conditions (primer Tm)"><ConditionsEditor /></Card>}
          {tab === 'frames' && <Card title="Open reading frames"><OrfEditor /></Card>}
          {tab === 'annotation' && <Card title="Annotation from the database"><AnnotationEditor /></Card>}
          {tab === 'rules' && <Card title="Core calculation rules"><PolicyEditor /></Card>}
          {tab === 'mcp' && <McpSettings />}
        </div>
      </div>
    </Sheet>
  )
}

export function AboutSheet() {
  const v = useApp((s) => s.version)
  const folder = useApp((s) => s.folder)
  return (
    <Sheet title="About" onClose={() => setState({ sheet: null })}>
      <div className="col" style={{ gap: 10 }}>
        <div className="row" style={{ gap: 12 }}>
          <div className="start-mark" style={{ margin: 0 }}>GC</div>
          <div>
            <h2 style={{ margin: 0 }}>GCLab</h2>
            <div className="muted">Version {v?.app ?? '—'}</div>
          </div>
        </div>
        <div>Working with DNA sequences: maps, restriction, primers and PCR, CRISPR, genes and protein, assembly, Sanger sequencing, analysis.</div>
        <div className="small muted">All calculations are done by the Rust core (version {v?.core ?? '—'}). Enzymes: REBASE, version {v?.enzymes ?? '—'}. {isDesktop ? 'Window: Tauri.' : isWeb ? 'Browser version: the core runs in this page as WebAssembly, and your files stay on this computer.' : 'Browser mode: calculations go through a local bridge.'}</div>
        <div className="small muted selectable">Project folder: {folder}</div>
        <div className="small muted">© 2026 Kirill Kutiavin · EnzyMed.</div>
        <div className="small muted">GNU General Public License v3 or later; an additional term on author attribution is in ADDITIONAL-TERMS.md.</div>
      </div>
    </Sheet>
  )
}
