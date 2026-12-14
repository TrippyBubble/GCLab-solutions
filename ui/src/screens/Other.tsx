// What the centre shows besides the sequence editor: the start page, files that are not sequences (notes,
// tables, chromatograms), the settings sheet and the «about» sheet.

import { useEffect, useRef, useState } from 'react'
import { AudioWaveform, Download, FileQuestion, FilePlus2, FolderOpen, Plus, RotateCcw, Trash2 } from 'lucide-react'
import { copyText, isDesktop, rpc } from '../lib/api'
import { createSequence, fail, getState, openPath, setOrf, setState, toast, useApp, type Doc } from '../lib/store'
import { openFiles } from '../lib/open'
import type { FileNode } from '../lib/types'
import { fmt, fmtInt } from '../lib/seq'
import { Card, Empty, Help, Num, Select, Sheet, Switch } from '../components/ui'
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
        <div className="muted">Карты плазмид, рестрикция, праймеры и ПЦР, CRISPR, сборка, секвенирование и анализ.{version ? ` Версия ${version.app}.` : ''}</div>
        <div className="row wrap" style={{ justifyContent: 'center', marginTop: 18, gap: 10 }}>
          <button className="pill accent xl" onClick={() => folder && setState({ sheet: { kind: 'newSequence', folder } })}><Plus size={17} />Создать…</button>
          <button className="pill xl" onClick={() => openFiles()}><FolderOpen size={17} />Открыть файл…</button>
          <button className="pill xl" onClick={() => folder && setState({ sheet: { kind: 'ncbi', folder } })}><Download size={17} />Из NCBI…</button>
        </div>
        <div className="small muted" style={{ marginTop: 10 }}>Файлы можно перетащить в окно: GenBank, FASTA, SnapGene (.dna), EMBL, GFF3, хроматограммы AB1.</div>
        {files.length > 0 && (
          <>
            <div className="section-h" style={{ justifyContent: 'center' }}><h2>В папке проекта</h2></div>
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
    return () => { if (timer.current) { clearTimeout(timer.current); void rpc('fs.writeText', [d.path, latest.current]).catch(() => {}) } }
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
      <div className="doc-head"><h2 className="grow ellipsis">{d.name}</h2><span className="small muted">{state === 'saved' ? 'Сохранено' : state === 'dirty' ? 'Сохраняю…' : 'Не удалось сохранить'}</span></div>
      {text === null ? null : <textarea className="textarea grow" style={{ flex: 1, minHeight: 0, resize: 'none', fontSize: 14, lineHeight: 1.5 }} value={text} onChange={(e) => change(e.target.value)} placeholder="Заметка" />}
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
    return () => { if (timer.current) { clearTimeout(timer.current); void rpc('fs.writeText', [d.path, writeTable(latest.current, sep)]).catch(() => {}) } }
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
        <span className="small muted">{saved ? 'Сохранено' : 'Сохраняю…'}</span>
        <button className="pill sm" onClick={() => change([...rows, Array(width).fill('')])}><Plus size={13} />Строка</button>
        <button className="pill sm" onClick={() => change(rows.map((r) => [...r, '']))}><Plus size={13} />Столбец</button>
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
                  <button className="pill icon ghost sm" title="Удалить строку" onClick={() => change(rows.length > 1 ? rows.filter((_, a) => a !== i) : rows)}><Trash2 size={12} /></button>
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
    rpc<{ trace?: Trace; error?: string }[]>('doc.traces', [[d.path]], 'Читаю хроматограмму').then((r) => {
      if (r[0]?.trace) setTrace(r[0].trace); else setError(r[0]?.error ?? 'Файл не прочитан')
    }).catch((e) => setError(e.message))
  }, [d.path])
  if (error) return <Empty icon={FileQuestion} title="Хроматограмма не прочитана" text={error} />
  if (!trace) return null
  const n = trace.bases.length
  let sum = 0, q20 = 0
  for (let i = 0; i < n; i++) { const q = traceQuality(trace, i); sum += q; if (q >= 20) q20++ }
  return (
    <div className="page">
      <div className="doc-head">
        <h2 className="grow ellipsis">{d.name}</h2>
        <span className="chip">{fmtInt(n)} оснований</span>
        <span className="chip">среднее качество Q{fmt(n ? sum / n : 0, 0)}</span>
        <span className="chip">Q20 и выше: {fmt(n ? (100 * q20) / n : 0, 0)}%</span>
      </div>
      <div className="tool">
        <Card title="Хроматограмма" icon={AudioWaveform} actions={<>
          <button className="pill sm" onClick={async () => { if (await copyText(trace.bases)) toast('Последовательность скопирована', 'ok') }}>Скопировать буквы</button>
          <button className="pill sm" title="Новая последовательность из букв прочтения" onClick={() => createSequence(recordOf(trace.bases, d.name), d.name)}><FilePlus2 size={13} />Создать последовательность</button>
        </>}>
          <Chromatogram trace={trace} height={traceH} />
          <Splitter dir="y" inline size={traceH} sign={1} onSize={setTraceH} onReset={resetTraceH} />
          <div className="small muted" style={{ marginTop: 8 }}>Чтобы сравнить прочтение с картой, откройте молекулу и добавьте этот файл на вкладке «Секвенирование».</div>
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
    <Empty icon={FileQuestion} title={d.path.split(/[\\/]/).pop() ?? d.name} text="GCLab хранит этот файл в проекте, но не показывает его содержимое.">
      <button className="pill" onClick={async () => { if (await copyText(d.path)) toast('Путь скопирован', 'ok') }}>Скопировать путь</button>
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
      await rpc('policy.set', [next])
      localStorage.setItem('gc.policy', JSON.stringify(next))
      setValues(next)
      rerunAnalysis()
    } catch (e) { fail(e) }
  }
  const reset = async () => {
    try { await rpc('policy.reset'); localStorage.removeItem('gc.policy'); await load(); rerunAnalysis() } catch (e) { fail(e) }
  }
  return (
    <div className="col" style={{ gap: 10 }}>
      <div className="small muted">Там, где известные программы считают по-разному, ядро следует одному правилу. Здесь его можно сменить, например чтобы числа совпали с Primer3 или EMBOSS.</div>
      {options.map((o) => {
        const cur = String(values[o.key] ?? o.default)
        const v = o.variants.find((x) => x.value === cur)
        return (
          <div key={o.key} className="policy-row">
            <div className="grow">
              <div>{o.title}{cur !== o.default && <span className="chip tint" style={{ marginLeft: 6 }}>изменено</span>}</div>
              {v && <div className="tiny muted">{v.note}{v.reference ? ` · ${v.reference}` : ''}</div>}
            </div>
            <Select value={cur} onChange={(x) => set(o.key, x)} width={250} items={o.variants.map((x) => ({ id: x.value, label: `${x.reference ?? x.value}${x.value === o.default ? ' (по умолчанию)' : ''}` }))} />
          </div>
        )
      })}
      <div><button className="pill sm" onClick={reset}><RotateCcw size={13} />Вернуть правила по умолчанию</button></div>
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
        <Num label="Наименьшая длина" value={orf.minLength} onChange={(minLength) => set({ minLength: Math.max(30, Math.round(minLength)) })} unit="п.н." step={30} min={30} width={76} />
        <span className="numline"><span className="muted">Генетический код</span>
          <Select value={orf.code as number} onChange={(code) => set({ code })} width={280} items={codes.length ? codes.map((c) => ({ id: c.id, label: `${c.id}. ${c.name}` })) : [{ id: orf.code as number, label: String(orf.code) }]} /></span>
      </div>
      <div className="row wrap" style={{ gap: 16 }}>
        <Switch checked={orf.allowAlternativeStarts} onChange={(allowAlternativeStarts) => set({ allowAlternativeStarts })} label="Альтернативные старты (GTG, TTG…)" />
        <Switch checked={orf.mustTerminate} onChange={(mustTerminate) => set({ mustTerminate })} label="Только со стоп-кодоном" />
        <Switch checked={orf.includeStop} onChange={(includeStop) => set({ includeStop })} label="Стоп-кодон входит в рамку" />
        <span className="row" style={{ gap: 4 }}><Switch checked={orf.allowNested} onChange={(allowNested) => set({ allowNested })} label="Вложенные рамки" /><Help>Показывать и рамки, которые начинаются с внутреннего старта более длинной рамки.</Help></span>
      </div>
      <div><button className="pill sm" onClick={() => setOrf(defaults.orf)}><RotateCcw size={13} />Сбросить</button></div>
    </div>
  )
}

export function SettingsSheet() {
  return (
    <Sheet title="Настройки расчётов" size="wide" onClose={() => setState({ sheet: null })}>
      <div className="col" style={{ gap: 12 }}>
        <Card title="Условия реакции (Tm праймеров)"><ConditionsEditor /></Card>
        <Card title="Открытые рамки считывания"><OrfEditor /></Card>
        <Card title="Правила расчётов ядра"><PolicyEditor /></Card>
      </div>
    </Sheet>
  )
}

export function AboutSheet() {
  const v = useApp((s) => s.version)
  const folder = useApp((s) => s.folder)
  return (
    <Sheet title="О программе" onClose={() => setState({ sheet: null })}>
      <div className="col" style={{ gap: 10 }}>
        <div className="row" style={{ gap: 12 }}>
          <div className="start-mark" style={{ margin: 0 }}>GC</div>
          <div>
            <h2 style={{ margin: 0 }}>GCLab</h2>
            <div className="muted">Версия {v?.app ?? '—'}</div>
          </div>
        </div>
        <div>Работа с последовательностями ДНК: карты, рестрикция, праймеры и ПЦР, CRISPR, гены и белок, сборка, секвенирование по Сэнгеру, анализ.</div>
        <div className="small muted">Все расчёты выполняет ядро на Rust (версия {v?.core ?? '—'}). Ферменты: REBASE, версия {v?.enzymes ?? '—'}. {isDesktop ? 'Окно: Tauri.' : 'Режим браузера: расчёты идут через локальный мост.'}</div>
        <div className="small muted selectable">Папка проекта: {folder}</div>
        <div className="small muted">© 2026 Kirill Kutiavin · EnzyMed. На основе GCLab (Kirill Kutiavin).</div>
        <div className="small muted">GNU General Public License v3 или новее; дополнительное условие об указании авторства — ADDITIONAL-TERMS.md.</div>
      </div>
    </Sheet>
  )
}
