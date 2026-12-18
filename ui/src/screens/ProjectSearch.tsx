// Project search: one query across every file in the project folder — an overview of the contents, a nucleotide or an
// amino-acid motif, the annealing sites of a primer and the products of a pair. Walking the folder and the limits on
// it live in the engine, the searches themselves in the core.

import { useEffect, useState } from 'react'
import { FileSearch, FolderOpen, Search, SlidersHorizontal } from 'lucide-react'
import { rpc } from '../lib/api'
import { openPath, setSel, setState, showRecord, useApp, getState } from '../lib/store'
import type { Doc } from '../lib/store'
import { fmt, fmtInt, plural, rangeText } from '../lib/seq'
import { Card, Chip, Empty, Field, Notes, Num, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, useCodes, useRun } from '../components/tools'
import { conditionsLine } from '../components/conditions'

type Mode = 'index' | 'motif' | 'amino' | 'primer' | 'pair'
const MODES: { id: Mode; label: string }[] = [
  { id: 'index', label: 'Overview' },
  { id: 'motif', label: 'Motif' },
  { id: 'amino', label: 'Amino acids' },
  { id: 'primer', label: 'Primer' },
  { id: 'pair', label: 'Pair' },
]

interface Info { file: string; ordinal: number; recordsInFile: number; name: string; length: number; circular: boolean; featureCount: number }
interface Hit { start: number; length: number; strand: number; mismatches: number; frame: number }
interface Site { start: number; end: number; strand: number; footprint: number; annealed: number; mismatches: number; boundStart: number; boundEnd: number }
interface Binding { site: Site; tail: number; tm: number | null; shift: number | null; dG37: number | null; exact: boolean }
interface Product { length: number; swapped: boolean; wholeCircle: boolean; forward: Binding; reverse: Binding }
interface Group { record: Info; total: number; hits?: Hit[]; sites?: Binding[]; products?: Product[] }
interface Result { groups: Group[]; records: number; files: number; skipped: { file: string; text: string }[]; limits: string[]; leftOut: number; index?: Info[]; totalLength?: number }
interface Settings { recursive: boolean; allRecords: boolean; maxEntries: number; maxFiles: number; maxFileBytes: number; maxTotalBytes: number; maxRecordLength: number; maxHitsPerRecord: number }

const fileName = (p: string) => p.split(/[\\/]/).pop() ?? p
/** Opens the file the hit is in, shows the right record and selects the place. */
async function show(info: Info, start: number, end: number) {
  await openPath(info.file)
  const d = getState().docs.find((x) => x.path === info.file)
  if (!d) return
  if (info.ordinal !== d.index && info.ordinal < d.records.length) showRecord(d.id, info.ordinal)
  setState({ tab: 'map' })
  setTimeout(() => setSel({ start, end }), 50)
}

export function ProjectSearch({ d }: { d: Doc | null }) {
  const folder = useApp((s) => s.folder)
  const tm = useApp((s) => s.tm)!
  const codes = useCodes()
  const mode = useApp((s) => (s.groups.project as Mode) ?? 'index')
  const [settings, setSettings] = useState<Settings | null>(null)
  const [show_, setShow] = useState(false)
  const [q, setQ] = useState({ motif: '', mismatches: 0, both: true, amino: '', code: 1, primer: '', min3: 15, primerMismatches: 2, forward: '', reverse: '', maxLength: 20000 })
  const [result, setResult] = useState<Result | null>(null)
  const { busy, error, run, setError } = useRun()
  useEffect(() => { if (!settings) rpc<Settings>('search.defaults').then(setSettings).catch(() => {}) }, [settings])
  useEffect(() => { setResult(null) }, [mode, folder])
  const go = () => run(async () => {
    if (!folder || !settings) return
    const s = settings
    let out: Result
    if (mode === 'index') out = await rpc<Result>('search.scan', [folder, s], 'Reading the folder')
    else if (mode === 'motif') {
      if (!q.motif.trim()) { setError('Enter a motif: DNA letters, IUPAC codes allowed (N, R, Y…).'); return }
      out = await rpc<Result>('search.motif', [folder, s, q.motif, q.mismatches, q.both], 'Searching for the motif')
    } else if (mode === 'amino') {
      if (!q.amino.trim()) { setError('Enter amino acids in one-letter code, X allowed.'); return }
      out = await rpc<Result>('search.amino', [folder, s, q.amino, q.code, q.both], 'Searching for the amino acids')
    } else if (mode === 'primer') {
      if (!q.primer.trim()) { setError('Enter a primer 5′→3′.'); return }
      out = await rpc<Result>('search.primer', [folder, s, q.primer, q.min3, q.primerMismatches, tm], 'Searching for binding sites')
    } else {
      if (!q.forward.trim() || !q.reverse.trim()) { setError('Both primers of the pair are needed.'); return }
      out = await rpc<Result>('search.pair', [folder, s, q.forward, q.reverse, q.min3, q.primerMismatches, q.maxLength, tm], 'Searching for products')
    }
    setResult(out)
  })
  const reset = async () => setSettings(await rpc<Settings>('search.defaults'))
  const total = result ? result.groups.reduce((t, g) => t + g.total, 0) : 0
  const tsv = () => {
    if (!result) return ''
    if (mode === 'index' && result.index) return ['File\tRecord\tLength\tTopology\tFeatures', ...result.index.map((i) => `${fileName(i.file)}\t${i.name}\t${i.length}\t${i.circular ? 'circular' : 'linear'}\t${i.featureCount}`)].join('\n')
    const out: string[] = []
    if (mode === 'motif' || mode === 'amino') {
      out.push('File\tRecord\tStart\tEnd\tStrand\tMismatches')
      for (const g of result.groups) for (const h of g.hits ?? []) out.push(`${fileName(g.record.file)}\t${g.record.name}\t${h.start + 1}\t${h.start + h.length}\t${h.strand > 0 ? '+' : '−'}\t${h.mismatches}`)
    } else if (mode === 'primer') {
      out.push('File\tRecord\tStart\tEnd\tStrand\tMismatches\tTm\tdG37')
      for (const g of result.groups) for (const b of g.sites ?? []) out.push(`${fileName(g.record.file)}\t${g.record.name}\t${b.site.start + 1}\t${b.site.end}\t${b.site.strand > 0 ? '+' : '−'}\t${b.site.mismatches}\t${b.tm === null ? '' : fmt(b.tm, 1)}\t${b.dG37 === null ? '' : fmt(b.dG37, 1)}`)
    } else {
      out.push('File\tRecord\tProduct length\tStart\tEnd\tForward Tm\tReverse Tm')
      for (const g of result.groups) for (const p of g.products ?? []) out.push(`${fileName(g.record.file)}\t${g.record.name}\t${p.length}\t${p.forward.site.start + 1}\t${p.reverse.site.end}\t${p.forward.tm === null ? '' : fmt(p.forward.tm, 1)}\t${p.reverse.tm === null ? '' : fmt(p.reverse.tm, 1)}`)
    }
    return out.join('\n')
  }
  if (!folder) return <Empty icon={FolderOpen} title="No project folder chosen" text="The search runs over the files of the project folder. Choose it in the list on the left." />
  return (
    <>
      <GroupBar items={MODES} value={mode} onChange={(m) => setState((s) => ({ groups: { ...s.groups, project: m } }))} />
      <div className="tool">
        <Card title="Project search" icon={FileSearch} actions={<>
          <button className="pill sm" onClick={() => setShow(!show_)}><SlidersHorizontal size={13} />Limits</button>
          <button className="pill accent sm" disabled={busy} onClick={go}><Search size={13} />{mode === 'index' ? 'Read the folder' : 'Search'}</button>
        </>}>
          <div className="row wrap">
            <Chip tone="accent" title={folder}>folder: {fileName(folder)}</Chip>
            {d && <Chip>open: {d.name}</Chip>}
          </div>
          {mode === 'index' && <div className="small muted">What is in the folder: every record of every file with its length, topology and number of features. Subfolders are included unless turned off in the limits.</div>}
          {mode === 'motif' && (
            <div className="row wrap">
              <Field label="Motif, 5′→3′"><input className="input mono" style={{ width: 300 }} value={q.motif} onChange={(e) => setQ({ ...q, motif: e.target.value })} placeholder="e.g. GAATTC or GGNCC" /></Field>
              <Num label="Mismatches, up to" value={q.mismatches} onChange={(mismatches) => setQ({ ...q, mismatches })} min={0} max={5} width={60} />
              <Switch checked={q.both} onChange={(both) => setQ({ ...q, both })} label="Both strands" />
            </div>
          )}
          {mode === 'amino' && (
            <div className="row wrap">
              <Field label="Amino acids"><input className="input mono" style={{ width: 300 }} value={q.amino} onChange={(e) => setQ({ ...q, amino: e.target.value })} placeholder="e.g. MKVLT or MXXLT" /></Field>
              <Field label="Code"><Select value={q.code} onChange={(code) => setQ({ ...q, code: Number(code) })} items={codes.map((c) => ({ id: c.id, label: `${c.id}. ${c.name}` }))} width={240} /></Field>
              <Switch checked={q.both} onChange={(both) => setQ({ ...q, both })} label="Both strands" />
            </div>
          )}
          {(mode === 'primer' || mode === 'pair') && (
            <>
              <div className="row wrap">
                {mode === 'primer'
                  ? <Field label="Primer, 5′→3′"><input className="input mono" style={{ width: 340 }} value={q.primer} onChange={(e) => setQ({ ...q, primer: e.target.value })} /></Field>
                  : <>
                    <Field label="Forward, 5′→3′"><input className="input mono" style={{ width: 280 }} value={q.forward} onChange={(e) => setQ({ ...q, forward: e.target.value })} /></Field>
                    <Field label="Reverse, 5′→3′"><input className="input mono" style={{ width: 280 }} value={q.reverse} onChange={(e) => setQ({ ...q, reverse: e.target.value })} /></Field>
                  </>}
              </div>
              <div className="row wrap">
                <Num label="Match from the 3′ end" value={q.min3} onChange={(min3) => setQ({ ...q, min3 })} unit="nt" min={6} width={60} />
                <Num label="Mismatches, up to" value={q.primerMismatches} onChange={(primerMismatches) => setQ({ ...q, primerMismatches })} min={0} max={8} width={60} />
                {mode === 'pair' && <Num label="Product no longer than" value={q.maxLength} onChange={(maxLength) => setQ({ ...q, maxLength })} unit="bp" step={1000} min={100} width={90} />}
                <span className="tiny muted">Tm under the shared conditions: {conditionsLine(tm)}</span>
              </div>
            </>
          )}
          {show_ && settings && (
            <Expander open onToggle={() => setShow(false)} title="Walk limits">
              <div className="row wrap">
                <Switch checked={settings.recursive} onChange={(recursive) => setSettings({ ...settings, recursive })} label="Include subfolders" />
                <Switch checked={settings.allRecords} onChange={(allRecords) => setSettings({ ...settings, allRecords })} label="All records of a file" title="Off: only the first record of a multi-record file is taken" />
              </div>
              <div className="row wrap">
                <Num label="Files, up to" value={settings.maxFiles} onChange={(maxFiles) => setSettings({ ...settings, maxFiles })} step={100} min={1} width={80} />
                <Num label="Records in the folder, up to" value={settings.maxEntries} onChange={(maxEntries) => setSettings({ ...settings, maxEntries })} step={1000} min={1} width={90} />
                <Num label="File no larger than" value={Math.round(settings.maxFileBytes / 1048576)} onChange={(v) => setSettings({ ...settings, maxFileBytes: v * 1048576 })} unit="MB" min={1} width={70} />
                <Num label="Total no larger than" value={Math.round(settings.maxTotalBytes / 1048576)} onChange={(v) => setSettings({ ...settings, maxTotalBytes: v * 1048576 })} unit="MB" min={1} step={64} width={70} />
                <Num label="Record no longer than" value={settings.maxRecordLength} onChange={(maxRecordLength) => setSettings({ ...settings, maxRecordLength })} unit="nt" step={100000} min={1000} width={110} />
                <Num label="Hits per record" value={settings.maxHitsPerRecord} onChange={(maxHitsPerRecord) => setSettings({ ...settings, maxHitsPerRecord })} step={100} min={1} width={80} />
                <span className="grow" />
                <button className="pill sm" onClick={reset}>Reset</button>
              </div>
              <div className="tiny muted">Limits keep a search in a big folder from dragging on or eating memory. What did not fit is listed under the result.</div>
            </Expander>
          )}
          <ErrorNote error={error} />
          {busy && <Wait text={mode === 'index' ? 'Reading the folder' : 'Searching'} inline />}
        </Card>
        {!result && !busy && <Empty icon={FileSearch} title="No search yet" text="One query runs over all files in the folder: an overview, a motif, amino acids, primer binding sites or the products of a pair." />}
        {result && (
          <>
            <Card title="What was found" icon={FileSearch} result actions={<CopyButton text={tsv()} title="Result as a table" label="Table" />}>
              <div className="stats">
                <Stat label="Files" value={fmtInt(result.files)} />
                <Stat label="Records" value={fmtInt(result.records)} />
                {mode === 'index'
                  ? <Stat label="Total bases" value={fmtInt(result.totalLength ?? 0)} />
                  : <>
                    <Stat label="Records with hits" value={fmtInt(result.groups.length)} tone={result.groups.length ? 'ok' : undefined} />
                    <Stat label="Hits" value={fmtInt(total)} />
                  </>}
                {result.skipped.length > 0 && <Stat label="Files skipped" value={fmtInt(result.skipped.length)} tone="warn" />}
              </div>
              <Notes items={[...result.limits, result.leftOut > 0 ? `records not looked through: ${result.leftOut}` : null]} />
            </Card>
            {mode === 'index' && result.index && (
              <Card title="Folder contents" icon={FolderOpen}>
                {result.index.map((i, k) => (
                  <div key={k} className="frag-row">
                    <span className="bold ellipsis" style={{ width: 220 }}>{i.name}</span>
                    <span className="small muted ellipsis grow" title={i.file}>{fileName(i.file)}{i.recordsInFile > 1 ? ` · record ${i.ordinal + 1} of ${i.recordsInFile}` : ''}</span>
                    <Chip>{fmtInt(i.length)} bp</Chip>
                    <Chip>{i.circular ? 'circular' : 'linear'}</Chip>
                    <Chip>{plural(i.featureCount, 'feature', 'features', 'features')}</Chip>
                    <button className="pill sm" onClick={() => show(i, 0, Math.min(1, i.length))}>Open</button>
                  </div>
                ))}
              </Card>
            )}
            {mode !== 'index' && result.groups.length === 0 && <Empty icon={Search} title="Nothing found" text="Try another query or loosen the conditions: more mismatches, both strands, a shorter match from the 3′ end." />}
            {result.groups.map((g, k) => (
              <Card key={k} title={g.record.name} icon={FileSearch} actions={<Chip>{plural(g.total, 'hit', 'hits', 'hits')}</Chip>}>
                <div className="small muted ellipsis" title={g.record.file}>
                  {fileName(g.record.file)}{g.record.recordsInFile > 1 ? ` · record ${g.record.ordinal + 1} of ${g.record.recordsInFile}` : ''} · {fmtInt(g.record.length)} bp · {g.record.circular ? 'circular' : 'linear'}
                </div>
                {(g.hits ?? []).map((h, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone={h.strand > 0 ? 'accent' : undefined}>{h.strand > 0 ? 'forward' : 'reverse'}</Chip>
                    <span className="mono small num" style={{ width: 150 }}>{rangeText(h.start, (h.start + h.length) % Math.max(g.record.length, 1), g.record.length)}</span>
                    <span className="small muted" style={{ width: 90 }}>{h.length} nt</span>
                    {h.mismatches > 0 && <Chip tone="warn">{plural(h.mismatches, 'mismatch', 'mismatches', 'mismatches')}</Chip>}
                    {mode === 'amino' && <Chip>frame {h.frame + 1}</Chip>}
                    <span className="grow" />
                    <button className="pill sm" onClick={() => show(g.record, h.start, Math.min(h.start + h.length, g.record.length))}>Open</button>
                  </div>
                ))}
                {(g.sites ?? []).map((b, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone={b.site.strand > 0 ? 'accent' : undefined}>{b.site.strand > 0 ? 'forward' : 'reverse'}</Chip>
                    <span className="mono small num" style={{ width: 150 }}>{rangeText(b.site.start, b.site.end, g.record.length)}</span>
                    <span className="small" style={{ width: 110 }}>Tm {b.tm === null ? '—' : `${fmt(b.tm, 1)} °C`}</span>
                    <span className="small muted" style={{ width: 120 }}>ΔG₃₇ {b.dG37 === null ? '—' : fmt(b.dG37, 1)}</span>
                    {b.site.mismatches > 0 && <Chip tone="warn">{plural(b.site.mismatches, 'mismatch', 'mismatches', 'mismatches')}</Chip>}
                    {b.tail > 0 && <Chip tone="warn">tail {b.tail} nt</Chip>}
                    {b.shift !== null && <Chip tone="warn" title="Tm drop from mismatches in the duplex">{fmt(b.shift, 1)} °C</Chip>}
                    <span className="grow" />
                    <button className="pill sm" onClick={() => show(g.record, b.site.start, Math.min(b.site.end, g.record.length))}>Open</button>
                  </div>
                ))}
                {(g.products ?? []).map((p, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone="accent">{fmtInt(p.length)} bp</Chip>
                    <span className="mono small num" style={{ width: 150 }}>{rangeText(p.forward.site.start, p.reverse.site.end, g.record.length)}</span>
                    <span className="small" style={{ width: 170 }}>Tm {p.forward.tm === null ? '—' : fmt(p.forward.tm, 1)} / {p.reverse.tm === null ? '—' : fmt(p.reverse.tm, 1)} °C</span>
                    {p.swapped && <Chip tone="warn" title="The primers swapped places: the reverse one gives the product as the forward">reversed</Chip>}
                    {p.wholeCircle && <Chip tone="warn">around the whole ring</Chip>}
                    {(p.forward.site.mismatches > 0 || p.reverse.site.mismatches > 0) && <Chip tone="warn">mismatches {p.forward.site.mismatches}/{p.reverse.site.mismatches}</Chip>}
                    <span className="grow" />
                    <button className="pill sm" onClick={() => show(g.record, p.forward.site.start, Math.min(p.forward.site.start + p.length, g.record.length))}>Open</button>
                  </div>
                ))}
                {g.total > ((g.hits ?? g.sites ?? g.products ?? []).length) && (
                  <div className="tiny muted">Shown {(g.hits ?? g.sites ?? g.products ?? []).length} of {fmtInt(g.total)}: the hit limit per record.</div>
                )}
              </Card>
            ))}
            {result.skipped.length > 0 && (
              <Card title={`Files skipped: ${fmtInt(result.skipped.length)}`} icon={FolderOpen}>
                {result.skipped.slice(0, 50).map((s, i) => (
                  <div key={i} className="frag-row">
                    <span className="small ellipsis" style={{ width: 300 }} title={s.file}>{fileName(s.file)}</span>
                    <span className="small muted grow">{s.text}</span>
                  </div>
                ))}
                {result.skipped.length > 50 && <div className="tiny muted">Showing the first 50.</div>}
              </Card>
            )}
          </>
        )}
      </div>
    </>
  )
}
