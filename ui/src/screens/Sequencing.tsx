// Sequencing tab: Sanger reads on the open molecule (alignment, discrepancies, chromatogram, a summary over all the
// reads) and the sequencing plan — the primers with which the molecule is read in full from both strands.

import { useEffect, useMemo, useState } from 'react'
import { ArrowLeft, ArrowRight, AudioWaveform, BadgeCheck, CheckSquare, Copy, FileDown, FolderOpen, ListChecks, Plus, Route, Tag, Trash2, X } from 'lucide-react'
import { copyText, fileToBase64, isDesktop, pickBrowserFiles, pickFiles, rpc, saveText } from '../lib/api'
import { addFeature, fail, setGroup, setSel, toast, updateFeature, useApp, usePanel, type Doc } from '../lib/store'
import type { FileNode, PrimerSite } from '../lib/types'
import { fmt, fmtInt, newId, plural, rangeText, text, withQualifier } from '../lib/seq'
import { Card, Chip, Empty, Help, Notes, Num, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, GroupBar, useRun } from '../components/tools'
import { Chromatogram, traceHasSignal, type Trace } from '../components/Chromatogram'
import { Splitter, usePaneSize } from '../components/panes'

type Group = 'reads' | 'plan'
const GROUPS: { id: Group; label: string }[] = [{ id: 'reads', label: 'Reads' }, { id: 'plan', label: 'Plan' }]

export function SequencingTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.sequencing as Group) ?? 'reads')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('sequencing', g)} />
      {group === 'reads' ? <ReadsPanel d={d} /> : <PlanPanel d={d} />}
    </>
  )
}

function tracesOf(nodes: FileNode[], out: FileNode[] = []): FileNode[] {
  for (const n of nodes) {
    if (n.kind === 'folder') tracesOf(n.children ?? [], out)
    else if (n.kind === 'trace') out.push(n)
  }
  return out
}

// MARK: Reads

interface Difference { kind: string; position: number; reference: number[]; read: number[]; readIndex: number; quality: number | null; doubtful: boolean }
interface Alignment { strand: number; start: number; length: number; readStart: number; readEnd: number; matches: number; differences: Difference[]; columns: { reference: number; read: number }[] }
interface Read { key: string; path: string | null; trace: Trace; alignment: Alignment | null }
interface Finding { kind: string; position: number; reference: number[]; read: number[]; reads: number; strands: number[]; quality: number | null; doubtful: boolean; reliable: boolean; confidence: string; depth: number; unconfirmed: boolean }
interface Segment { start: number; length: number; depth?: number; forward?: number; reverse?: number }
interface Report { moleculeLength: number; reads: number; aligned: number; covered: number; gaps: Segment[]; bothStrands: number; findings: Finding[]; clean: boolean; minReads: number }

const identity = (a: Alignment) => (a.columns.length ? (a.matches / a.columns.length) * 100 : 0)
const diffText = (b: number[]) => (b.length ? text(b) : '—')

function ReadsPanel({ d }: { d: Doc }) {
  const tree = useApp((s) => s.tree)
  const [traceH, setTraceH, resetTraceH] = usePaneSize('chromatogram', 200, 110, 640)
  const [p, setP] = usePanel(d.id, 'sanger', () => ({
    reads: [] as Read[], picked: null as string | null, focus: null as number | null, trim: true, majorityOnly: false, consensus: false, note: null as string | null,
  }))
  const { busy, error, run, setError } = useRun()
  const [report, setReport] = useState<Report | null>(null)
  const nearby = useMemo(() => tracesOf(tree), [tree])
  const unused = nearby.filter((f) => !p.reads.some((r) => r.path === f.path))
  const n = d.record.bases.length
  const current = p.reads.find((r) => r.key === p.picked) ?? p.reads[0] ?? null
  // The summary over all reads: the core adds up coverage, gaps and confirmed differences.
  useEffect(() => {
    let alive = true
    if (!p.reads.length) { setReport(null); return }
    rpc<Report>('consensus.report', [p.reads.map((r) => ({ name: r.trace.name, trace: r.trace, alignment: r.alignment })), d.record, { minReads: p.majorityOnly ? 1 : 2 }])
      .then((x) => alive && setReport(x)).catch(() => alive && setReport(null))
    return () => { alive = false }
  }, [p.reads, p.majorityOnly, d.record])
  const align = (trace: Trace, trim: boolean) => rpc<Alignment | null>('sanger.alignOnce', [trace, d.record, trim ? 20 : null])
  const addPaths = (paths: string[]) => run(async () => {
    if (!paths.length) return
    const got = await rpc<{ name: string; path: string; trace?: Trace; error?: string }[]>('doc.traces', [paths], 'Reading the reads')
    const reads: Read[] = []
    for (const g of got) {
      if (!g.trace) continue
      reads.push({ key: newId(), path: g.path, trace: g.trace, alignment: await align(g.trace, p.trim) })
    }
    if (!reads.length) { setError('The chosen files have no reads. An .ab1 from the sequencer or text with a sequence of at least 30 nt is needed.'); return }
    setP({ reads: [...p.reads, ...reads], picked: p.picked ?? reads[0].key })
  })
  // In the browser the file never reaches the disk: its bytes go to the core as base64.
  const addBrowserFiles = () => run(async () => {
    const files = await pickBrowserFiles('.ab1,.abi,.scf,.fa,.fasta,.seq,.txt')
    const reads: Read[] = []
    for (const f of files) {
      const base64 = await fileToBase64(f)
      let trace: Trace | null = await rpc<Trace | null>('abif.parse', [base64]).catch(() => null)
      if (!trace) {
        const raw = await f.text()
        const bases = await rpc<string>('dna.clean', [raw.split('\n').filter((l) => !l.startsWith('>')).join('')])
        if (bases.length < 30) continue
        trace = { name: f.name.replace(/\.[^.]+$/, ''), bases, qualities: '', peaks: [], channels: [] }
      }
      reads.push({ key: newId(), path: null, trace, alignment: await align(trace, p.trim) })
    }
    if (!reads.length) { setError('The chosen files have no reads. An .ab1 from the sequencer or text with a sequence of at least 30 nt is needed.'); return }
    setP({ reads: [...p.reads, ...reads], picked: p.picked ?? reads[0].key })
  })
  const addFiles = () => (isDesktop
    ? pickFiles('Sequencer files (.ab1), FASTA or text with a read', null).then((paths) => addPaths(paths)).catch(fail)
    : addBrowserFiles())
  const realign = (trim: boolean) => run(async () => {
    const reads: Read[] = []
    for (const r of p.reads) reads.push({ ...r, alignment: await align(r.trace, trim) })
    setP({ trim, reads })
  })
  const saveReport = () => run(async () => {
    if (!report) return
    const now = new Date()
    const md = await rpc<string>('consensus.markdown', [report, d.record, p.reads.map((r) => ({ name: r.trace.name, trace: r.trace, alignment: r.alignment })), [now.getFullYear(), now.getMonth() + 1, now.getDate()]])
    if (await saveText(`Check ${d.record.name}.md`, md)) toast('Report saved', 'ok')
  })
  const show = (start: number, length: number) => setSel({ start, end: Math.min(start + Math.max(length, 1), n) })
  const reliable = report ? report.findings.filter((f) => f.reliable).length : 0
  const pending = report ? report.findings.filter((f) => f.unconfirmed).length : 0
  return (
    <div className="tool">
      <Card title="Sanger reads" icon={AudioWaveform} actions={<>
        {p.reads.length > 0 && <button className="pill sm" onClick={() => setP({ consensus: !p.consensus })}><ListChecks size={13} />{p.consensus ? 'Read by read' : 'Summary of all'}</button>}
        <button className="pill accent sm" onClick={addFiles}><Plus size={13} />Add reads…</button>
      </>}>
        <div className="row wrap" style={{ gap: 10 }}>
          {unused.length > 0 && <button className="pill sm" title={unused.slice(0, 12).map((f) => f.name).join('\n')} onClick={() => addPaths(unused.map((f) => f.path))}><FolderOpen size={13} />From the folder ({unused.length})</button>}
          {p.reads.length > 0 && <>
            <button className="pill sm" onClick={() => setP({ reads: [], picked: null, focus: null })}><Trash2 size={13} />Clear</button>
            <Switch checked={p.trim} onChange={(t) => realign(t)} label="Trim the ends" title="Align only the region with Phred quality ≥ 20" />
            <Switch checked={p.majorityOnly} onChange={(majorityOnly) => setP({ majorityOnly })} label="One read is enough" title="A discrepancy is trusted when most reads over that place see it. Off: at least two more reads are needed." />
            <span className="grow" />
            <Chip>{plural(p.reads.length, 'read', 'reads', 'reads')}</Chip>
            {report && (reliable > 0 || pending === 0) && <Chip tone={reliable === 0 ? 'ok' : 'bad'}>{reliable === 0 ? 'no discrepancies' : plural(reliable, 'discrepancy', 'discrepancies', 'discrepancies')}</Chip>}
            {pending > 0 && <Chip tone="warn">not confirmed: {pending}</Chip>}
            {report && <Chip tone="accent">covered {fmt(report.covered, 1)}%</Chip>}
          </>}
        </div>
        <ErrorNote error={error} />
        {busy && <Wait text="Aligning the reads" inline />}
      </Card>
      {p.reads.length === 0 && !busy && (
        <Empty icon={AudioWaveform} title="No reads added" text="Add .ab1 files from the sequencer: they are aligned to this molecule, and discrepancies show in the list and on the map.">
          <button className="pill accent" onClick={addFiles}>Add reads…</button>
          {nearby.length > 0 && <button className="pill" onClick={() => addPaths(nearby.map((f) => f.path))}>Take {nearby.length} from the folder</button>}
        </Empty>
      )}
      {p.reads.length > 0 && !p.consensus && (
        <>
          <CoverageStrip d={d} reads={p.reads} current={current} />
          {p.reads.map((r) => (
            <div key={r.key} className={`assay ${current?.key === r.key ? 'on' : ''}`} style={{ flexDirection: 'row', alignItems: 'center', gap: 12 }} onClick={() => setP({ picked: r.key, focus: null })}>
              <AudioWaveform size={16} className={r.alignment ? 'accent-text' : 'danger-text'} />
              <div className="col grow" style={{ gap: 2, minWidth: 100 }}>
                <b className="small ellipsis">{r.trace.name}</b>
                <span className="tiny muted">{fmtInt(r.trace.bases.length)} nt{traceHasSignal(r.trace) ? ' · chromatogram' : ''}</span>
              </div>
              {r.alignment ? <>
                <Chip tone={r.alignment.strand > 0 ? 'accent' : 'warn'}>{r.alignment.strand > 0 ? <ArrowRight size={12} /> : <ArrowLeft size={12} />}{r.alignment.strand > 0 ? 'forward' : 'reverse'}</Chip>
                <Stat label="Region" value={rangeText(r.alignment.start, (r.alignment.start + r.alignment.length) % Math.max(n, 1), n)} />
                <Stat label="Identity" value={fmt(identity(r.alignment), 1)} unit="%" />
                <Chip tone={r.alignment.differences.filter((x) => !x.doubtful).length === 0 ? 'ok' : 'bad'}>
                  {r.alignment.differences.filter((x) => !x.doubtful).length === 0 ? 'matches' : plural(r.alignment.differences.filter((x) => !x.doubtful).length, 'discrepancy', 'discrepancies', 'discrepancies')}
                </Chip>
              </> : <Chip tone="bad">not aligned</Chip>}
              <button className="pill ghost icon sm" title="Remove read" onClick={(e) => { e.stopPropagation(); setP({ reads: p.reads.filter((x) => x.key !== r.key), picked: null }) }}><X size={13} /></button>
            </div>
          ))}
          {current && !current.alignment && <Empty icon={AudioWaveform} title="The read did not align to this molecule" text="Check that this is the right sequence. Short or very noisy reads cannot be aligned." />}
          {current?.alignment && (
            <Card title="Discrepancies with the molecule" icon={AudioWaveform}>
              {current.alignment.differences.length === 0
                ? <div className="small success-text">The read matches the sequence over the whole region.</div>
                : (
                  <>
                    {current.alignment.differences.length > current.alignment.differences.filter((x) => !x.doubtful).length &&
                      <div className="tiny warm-text">{current.alignment.differences.length - current.alignment.differences.filter((x) => !x.doubtful).length} at places with a poor signal</div>}
                    <div className="col" style={{ gap: 3, maxHeight: 220, overflow: 'auto' }}>
                      {current.alignment.differences.map((x, i) => (
                        <div key={i} className={`frag-row ${p.focus === x.readIndex ? 'on' : ''}`} style={{ cursor: 'pointer' }} onClick={() => setP({ focus: p.focus === x.readIndex ? null : x.readIndex })}>
                          <Chip tone={x.doubtful ? 'warn' : 'bad'}>{x.kind}</Chip>
                          <span className="num" style={{ width: 72, textAlign: 'right' }}>{fmtInt(x.position + 1)}</span>
                          <span className="mono small"><span className="muted">{diffText(x.reference)}</span> → <span className={x.doubtful ? 'warm-text' : 'danger-text'}>{diffText(x.read)}</span></span>
                          {x.quality != null && <span className="small muted">Q{x.quality}</span>}
                          <span className="grow" />
                          <button className="pill sm" onClick={(e) => { e.stopPropagation(); show(x.position, Math.max(x.reference.length, 1)) }}>On the map</button>
                        </div>
                      ))}
                    </div>
                  </>
                )}
              <Chromatogram trace={current.trace} height={traceH} focus={p.focus}
                marks={new Set(current.alignment.differences.map((x) => x.readIndex))}
                range={{ start: current.alignment.readStart, end: current.alignment.readEnd }} />
              <Splitter dir="y" inline size={traceH} sign={1} onSize={setTraceH} onReset={resetTraceH} />
            </Card>
          )}
        </>
      )}
      {p.reads.length > 0 && p.consensus && report && (
        <>
          <Card title={report.clean ? 'Construct confirmed' : 'What the reads showed'} icon={report.clean ? BadgeCheck : ListChecks} result
            actions={<button className="pill sm" onClick={saveReport}><FileDown size={13} />Save report…</button>}>
            <div className="stats">
              <Stat label="Reads" value={`${report.aligned} of ${report.reads}`} />
              <Stat label="Read" value={fmt(report.covered, 1)} unit="%" />
              <Stat label="On both strands" value={fmt(report.bothStrands, 1)} unit="%" />
              <Stat label="Discrepancies" value={report.findings.length} />
            </div>
            {report.clean && <div className="small success-text">The molecule is read in full, no reliable discrepancies.</div>}
            <div className="small muted">A Markdown report: the molecule, what was used, coverage, discrepancies and the conclusion.</div>
          </Card>
          {report.gaps.length > 0 && (
            <Card title={`${plural(report.gaps.length, 'gap', 'gaps', 'gaps')} in coverage`} icon={AudioWaveform}>
              <div className="small muted">These regions are not read by any read: for a full check they need more sequencing.</div>
              {report.gaps.slice(0, 20).map((g, i) => (
                <div key={i} className="frag-row">
                  <span className="num">{rangeText(g.start, g.start + g.length, n)}</span>
                  <span className="small muted grow">{fmtInt(g.length)} bp</span>
                  <button className="pill sm" onClick={() => show(g.start, g.length)}>Select</button>
                </div>
              ))}
            </Card>
          )}
          <Card title="Discrepancies" icon={ListChecks}>
            {report.findings.length === 0
              ? <div className="small success-text">No read differs from the expected sequence.</div>
              : report.findings.map((f, i) => (
                <div key={i} className="frag-row">
                  <Chip tone={f.reliable ? 'bad' : 'warn'}>{f.kind}</Chip>
                  <span className="num" style={{ width: 72, textAlign: 'right' }}>{fmtInt(f.position + 1)}</span>
                  <span className="mono small"><span className="muted">{diffText(f.reference)}</span> → {diffText(f.read)}</span>
                  <span className={`small grow ${f.reliable ? (f.strands.length > 1 ? 'success-text' : 'muted') : 'warm-text'}`}>{f.confidence}</span>
                  <button className="pill sm" onClick={() => show(f.position, Math.max(f.reference.length, 1))}>Select</button>
                </div>
              ))}
          </Card>
        </>
      )}
    </div>
  )
}

/** Where every read lies on the molecule, and its differences as ticks. */
function CoverageStrip({ d, reads, current }: { d: Doc; reads: Read[]; current: Read | null }) {
  const n = Math.max(d.record.bases.length, 1)
  const W = 1000
  const rows = reads.filter((r) => r.alignment)
  const H = 24 + rows.length * 8 + 6
  const x = (p: number) => (W * p) / n
  return (
    <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: Math.min(H, 140) }} role="img" aria-label="Coverage of the molecule by reads">
      <rect x={0} y={10} width={W} height={8} rx={4} fill="var(--muted-bg)" />
      {d.record.features.filter((f) => f.type !== 'source').map((f, i) => {
        const a = Math.min(...f.segments.map((s) => s.start))
        const b = Math.max(...f.segments.map((s) => s.end))
        return <rect key={i} x={x(a)} y={10} width={Math.max(2, x(b) - x(a))} height={8} rx={4} fill="var(--accent)" opacity={0.35} />
      })}
      {rows.map((r, i) => {
        const a = r.alignment!
        const y = 24 + i * 8
        const on = current?.key === r.key
        const end = a.start + a.length
        const spans: [number, number][] = end <= n ? [[a.start, end]] : [[a.start, n], [0, end - n]]
        return (
          <g key={r.key}>
            {spans.map(([s, e], k) => <rect key={k} x={x(s)} y={y} width={Math.max(2, x(e) - x(s))} height={5} rx={2.5} fill={on ? 'var(--accent)' : 'var(--muted)'} opacity={on ? 1 : 0.55} />)}
            {a.differences.map((df, k) => <rect key={`d${k}`} x={x(df.position) - 1} y={y - 1.5} width={3} height={8} fill={df.doubtful ? 'var(--warm)' : 'var(--danger)'} />)}
          </g>
        )
      })}
    </svg>
  )
}

// MARK: Plan

interface PlanPrimer { sequence: number[]; tm: number; penalty: number; site: PrimerSite; readStart: number; readLength: number }
interface PlanProblem { kind: string; strand: number; start: number; length: number; searchStart: number; searchLength: number; rejected: [string, number][] }
interface Plan { moleculeLength: number; circular: boolean; primers: PlanPrimer[]; coverage: Required<Segment>[]; problems: PlanProblem[] }
const GAP_LIMIT = 50
const bothStrands = (s: Required<Segment>) => s.forward > 0 && s.reverse > 0
const depthOf = (s: Required<Segment>) => s.forward + s.reverse
const primerId = (p: PlanPrimer) => `${p.site.strand}|${p.site.start}|${p.site.end}`

function PlanPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const tm = useApp((s) => s.tm)!
  const tree = useApp((s) => s.tree)
  const [p, setP] = usePanel(d.id, 'seqplan', () => ({
    usable: '', leadIn: '', overlap: '', design: structuredClone(defaults.primerDesign) as any, show: false,
    plan: null as Plan | null, used: null as { usableLength: number; leadIn: number; overlap: number } | null, bases: '', picked: null as string | null, note: null as string | null,
  }))
  const { busy, error, run } = useRun()
  const nearby = useMemo(() => tracesOf(tree), [tree])
  const num = (s: string) => (/^-?\d+$/.test(s.trim()) ? Number(s.trim()) : null)
  const usable = num(p.usable), leadIn = num(p.leadIn), overlap = num(p.overlap)
  const ready = usable != null && leadIn != null && overlap != null
  const n = d.record.bases.length
  const fresh = p.plan && p.bases === d.record.bases
  const plan = fresh ? p.plan! : null
  const go = () => run(async () => {
    if (!ready) return
    const settings = { usableLength: usable!, leadIn: leadIn!, overlap: overlap!, design: p.design, conditions: tm }
    const result = await rpc<Plan | null>('sequencing.plan', [d.record, settings], 'Placing primers')
    setP({
      plan: result, used: { usableLength: usable!, leadIn: leadIn!, overlap: overlap! }, bases: d.record.bases, picked: null,
      note: result ? null : 'A plan cannot be built with these settings: the read length must exceed the overlap, and the overlap and offset must not be negative.',
    })
  })
  const fromReads = () => run(async () => {
    if (!nearby.length) return
    const got = await rpc<{ trace?: Trace }[]>('doc.traces', [nearby.map((f) => f.path)], 'Reading the reads')
    const traces = got.map((g) => g.trace).filter(Boolean) as Trace[]
    const st = await rpc<{ usableLengths: number[]; leadIns: number[] }>('sequencing.readStatistics', [traces, 20])
    const median = (v: number[]) => (v.length ? v[Math.floor((v.length - 1) / 2)] : null)
    const u = median(st.usableLengths), l = median(st.leadIns)
    if (u == null || l == null) { setP({ note: `Among ${nearby.length} files there is no read with quality and a good region: set the read length and offset yourself.` }); return }
    setP({ usable: String(u), leadIn: String(l), plan: null, note: `From the reads: used ${st.usableLengths.length} of ${nearby.length}; read length ${u} nt and offset ${l} nt are medians over the good regions. The offset is a lower bound: bases between the primer and the first recorded base are not recorded in the read.` })
  })
  const place = (start: number, length: number) => (length >= n ? rangeText(0, n, n) : rangeText(start, (start + length) % Math.max(n, 1), n))
  const show = (start: number, length: number) => {
    if (!n) return
    if (length >= n) return setSel({ start: 0, end: n })
    const s = ((start % n) + n) % n
    setSel({ start: s, end: s + length <= n ? s + length : s + length - n })
  }
  const covered = plan ? plan.coverage.filter((s) => depthOf(s) > 0).reduce((t, s) => t + s.length, 0) / Math.max(plan.moleculeLength, 1) * 100 : 0
  const both = plan ? plan.coverage.filter(bothStrands).reduce((t, s) => t + s.length, 0) / Math.max(plan.moleculeLength, 1) * 100 : 0
  const gaps = plan ? plan.coverage.filter((s) => !bothStrands(s)) : []
  const titles = useMemo(() => {
    const out = new Map<string, string>()
    let f = 0, r = 0
    for (const x of plan?.primers ?? []) out.set(primerId(x), x.site.strand > 0 ? `F${++f}` : `R${++r}`)
    return out
  }, [plan])
  const changed = plan && p.used && (p.used.usableLength !== usable || p.used.leadIn !== leadIn || p.used.overlap !== overlap)
  const copyAll = async () => {
    if (!plan) return
    const lines = ["Name\tSequence 5'→3'\tTm, °C\tLength, nt\tStrand\tBinding site\tReads"]
    for (const x of plan.primers) {
      lines.push([`${d.record.name} seq ${titles.get(primerId(x)) ?? ''}`, text(x.sequence), fmt(x.tm, 1), x.sequence.length,
        x.site.strand > 0 ? 'forward' : 'reverse', `${x.site.boundStart + 1}..${x.site.boundEnd === 0 ? n : x.site.boundEnd}`,
        x.readLength > 0 ? place(x.readStart, x.readLength) : ''].join('\t'))
    }
    if (await copyText(lines.join('\n'))) toast(`Primers copied: ${plan.primers.length}`, 'ok')
  }
  const addPrimerFeature = async (x: PlanPrimer, title: string) => {
    const span = { start: x.site.boundStart, end: x.site.boundEnd === 0 ? n : x.site.boundEnd }
    const f = await addFeature(d.id, 'primer_bind', `seq ${title}`, x.site.strand, '', span)
    if (f) updateFeature(d.id, withQualifier(f, 'note', `5'-${text(x.sequence)}-3'; sequencing primer, Tm ${fmt(x.tm, 1)} °C`))
  }
  const missing = [[p.usable, 'the read length'], [p.leadIn, 'the offset'], [p.overlap, 'overlap']].filter(([v]) => num(v as string) == null).map(([, t]) => t)
  const set = (patch: any) => setP({ design: { ...p.design, ...patch } })
  return (
    <div className="tool">
      <Card title="Sequencing plan" icon={Route} actions={<>
        {plan && <button className="pill sm" title="All plan primers as a table to the clipboard" onClick={copyAll}><Copy size={13} />Copy</button>}
        <button className="pill accent sm" disabled={busy || !ready || !n} onClick={go}><Route size={13} />{busy ? 'Calculating…' : 'Build plan'}</button>
      </>}>
        <div className="row wrap" style={{ gap: 14 }}>
          <span className="numline"><span className="muted">Read length</span>
            <input className="input num" style={{ width: 76 }} placeholder="not set" value={p.usable} onChange={(e) => setP({ usable: e.target.value })} />
            <span className="muted">nt</span><Help>The expected length of the useful part of a read. There is no default: take it from your reads or set it yourself.</Help>
          </span>
          <span className="numline"><span className="muted">Offset</span>
            <input className="input num" style={{ width: 76 }} placeholder="not set" value={p.leadIn} onChange={(e) => setP({ leadIn: e.target.value })} />
            <span className="muted">nt</span><Help>How many bases right after the 3'-end of the primer do not fall into the useful part of the read.</Help>
          </span>
          <span className="numline"><span className="muted">Overlap</span>
            <input className="input num" style={{ width: 76 }} placeholder="not set" value={p.overlap} onChange={(e) => setP({ overlap: e.target.value })} />
            <span className="muted">nt</span><Help>The smallest overlap of neighbouring reads on one strand. There is no published norm: this is a margin for reads shorter than expected.</Help>
          </span>
          {nearby.length > 0 && <button className="pill sm" title={nearby.slice(0, 12).map((f) => f.name).join('\n')} onClick={fromReads}><AudioWaveform size={13} />From the reads ({nearby.length})</button>}
          <button className="pill sm" onClick={() => setP({ show: !p.show })}><CheckSquare size={13} />Primer</button>
        </div>
        {p.show && (
          <div className="col" style={{ gap: 10 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Target Tm" value={p.design.targetTm} onChange={(targetTm) => set({ targetTm })} unit="°C" step={0.5} />
              <Num label="Tm tolerance, ±" value={p.design.tmTolerance} onChange={(tmTolerance) => set({ tmTolerance })} unit="°C" step={0.5} />
              <Num label="Length from" value={p.design.minLength} onChange={(v) => set({ minLength: Math.round(v) })} unit="nt" min={10} max={40} />
              <Num label="to" value={p.design.maxLength} onChange={(v) => set({ maxLength: Math.round(v) })} unit="nt" min={10} max={40} />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="GC from" value={p.design.gcMin} onChange={(gcMin) => set({ gcMin })} unit="%" />
              <Num label="to" value={p.design.gcMax} onChange={(gcMax) => set({ gcMax })} unit="%" />
              <Num label="Base run, up to" value={p.design.maxPolyX} onChange={(v) => set({ maxPolyX: Math.round(v) })} unit="nt" min={0} />
              <Num label="Shift from the place, up to" value={p.design.shift} onChange={(v) => set({ shift: Math.round(v) })} unit="nt" min={0} help="How many nucleotides a primer may move from the intended place for a better primer." />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Switch checked={p.design.gcClamp} onChange={(gcClamp) => set({ gcClamp })} label="G/C at the 3'-end" />
              <Switch checked={p.design.avoidHairpins} onChange={(avoidHairpins) => set({ avoidHairpins })} label="No hairpins" />
              <span className="grow" />
              <button className="pill sm" onClick={() => setP({ design: structuredClone(defaults.primerDesign) })}>Reset</button>
            </div>
            <div className="small muted">The requirements are the same as for PCR primer design, and the starting values are meant for ordinary PCR, not a sequencing reaction: change them here if needed.</div>
          </div>
        )}
        {missing.length > 0 && <div className="small muted">Set {missing.join(', ')}: there are no defaults for them.{nearby.length ? ' The read length and offset can be taken from the reads in the folder.' : ''}</div>}
        <Notes items={[p.note, changed ? `The settings changed after the calculation: the plan was built with the previous ones — read length ${p.used!.usableLength}, offset ${p.used!.leadIn}, overlap ${p.used!.overlap} nt.` : null]} />
        <ErrorNote error={error} />
        {busy && <Wait text="Placing primers" inline />}
      </Card>
      {!plan && !busy && <Empty icon={Route} title="No plan yet" text="Set the read length, offset and overlap and click “Build plan”. Primers are placed on both strands so that every position is read from two sides." />}
      {plan && (
        <>
          <Card title="Result" icon={Route} result>
            <div className="stats">
              <Stat label="Primers" value={plan.primers.length} help={`Forward ${plan.primers.filter((x) => x.site.strand > 0).length}, reverse ${plan.primers.filter((x) => x.site.strand < 0).length}.`} />
              <Stat label="Read" value={fmt(covered, 1)} unit="%" help="By at least one read." />
              <Stat label="On both strands" value={fmt(both, 1)} unit="%" />
              <Stat label="Step" value={`≤ ${fmtInt(p.used!.usableLength - p.used!.overlap)}`} unit="nt" help="Read length minus the overlap." />
            </div>
            <div className="row wrap" style={{ gap: 8 }}>
              {gaps.length === 0 && plan.problems.length === 0 && <Chip tone="ok">the whole molecule is read on both strands</Chip>}
              {gaps.length === 0 && plan.problems.length > 0 && <Chip tone="warn">{plural(plan.problems.length, 'remark', 'remarks', 'remarks')}</Chip>}
              {gaps.length > 0 && <Chip tone="bad">plan not met: {plural(gaps.length, 'gap', 'gaps', 'gaps')}</Chip>}
              <span className="grow" />
              <span className="tiny muted">{plan.circular ? 'circular' : 'linear'}</span>
            </div>
            <PlanMap plan={plan} picked={p.picked} />
            <div className="row wrap tiny muted" style={{ gap: 14 }}>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--accent)', opacity: 0.6, borderRadius: 2 }} />reads from forward primers</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--warm)', opacity: 0.6, borderRadius: 2 }} />from reverse ones</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 3, height: 10, background: 'var(--text)' }} />primer</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--danger)', opacity: 0.45, borderRadius: 2 }} />read on one strand</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--danger)', borderRadius: 2 }} />not read</span>
            </div>
          </Card>
          {plan.problems.length > 0 && (
            <Card title="Where the plan is not met" icon={Route}>
              {plan.problems.map((x, i) => {
                const causes = [...x.rejected].sort((a, b) => (b[1] - a[1]) || a[0].localeCompare(b[0])).map(([o, c]) => `${o} (${c})`)
                const where = x.length > 0 ? `${place(x.start, x.length)} (${fmtInt(x.length)} bp)` : `junction at position ${fmtInt(x.start + 1)}`
                const line = `${x.strand > 0 ? 'forward primers' : 'reverse primers'}, ${where} — ${causes.length ? `${x.kind}: ${causes.join(', ')}` : x.kind}${x.searchLength > 0 ? `. The primer place was searched for in ${place(x.searchStart, x.searchLength)}` : ''}`
                return (
                  <div key={i} className="row" style={{ gap: 8, alignItems: 'flex-start' }}>
                    <Notes items={[line]} />
                    <button className="pill sm" style={{ flex: 'none' }} onClick={() => show(x.start, x.length)}>Select</button>
                  </div>
                )
              })}
            </Card>
          )}
          {gaps.length > 0 && (
            <Card title={`Not read on both strands: ${plural(gaps.length, 'region', 'region', 'regions')}, total ${fmtInt(gaps.reduce((t, g) => t + g.length, 0))} bp`} icon={Route}>
              {gaps.slice(0, GAP_LIMIT).map((g, i) => {
                const unread = depthOf(g) === 0
                return (
                  <div key={i} className="frag-row">
                    <Chip tone={unread ? 'bad' : 'warn'}>{unread ? 'not read' : 'one strand'}</Chip>
                    <span className="num">{place(g.start, g.length)}</span>
                    <span className="small muted grow">{fmtInt(g.length)} bp · {unread ? 'not read on either strand' : g.forward > 0 ? 'from forward primers only' : 'from reverse primers only'}</span>
                    <button className="pill sm" onClick={() => show(g.start, g.length)}>Select</button>
                  </div>
                )
              })}
              {gaps.length > GAP_LIMIT && <div className="small muted">Showing the first {GAP_LIMIT} regions of {gaps.length}.</div>}
            </Card>
          )}
          {plan.problems.length === 0 && gaps.length === 0 && <div className="small success-text">No remarks: every position is read on both strands, overlaps are not smaller than requested.</div>}
          {plan.primers.length === 0
            ? <div className="small muted">No acceptable primer was found: the reasons are in the remarks above.</div>
            : plan.primers.map((x) => {
              const id = primerId(x)
              const title = titles.get(id) ?? ''
              return (
                <div key={id} className={`assay ${p.picked === id ? 'on' : ''}`} style={{ flexDirection: 'row', alignItems: 'center', gap: 12 }}
                  title={`Design penalty ${fmt(x.penalty, 2)}; the binding site on the molecule is unique`}
                  onClick={() => { setP({ picked: id }); setSel({ start: x.site.boundStart, end: x.site.boundEnd === 0 ? n : x.site.boundEnd }) }}>
                  <Chip tone={x.site.strand > 0 ? 'accent' : 'warn'}>{x.site.strand > 0 ? <ArrowRight size={12} /> : <ArrowLeft size={12} />}{x.site.strand > 0 ? 'forward' : 'reverse'}</Chip>
                  <div className="col grow" style={{ gap: 3, minWidth: 120 }}>
                    <b className="small">{title}</b>
                    <span className="mono small selectable ellipsis">{text(x.sequence)}</span>
                  </div>
                  <Stat label="Tm" value={fmt(x.tm, 1)} unit="°C" help={`${x.sequence.length} nt`} />
                  <Stat label="Annealing" value={rangeText(x.site.boundStart, x.site.boundEnd, n)} />
                  <Stat label="Reads" value={x.readLength > 0 ? place(x.readStart, x.readLength) : '—'} help={`${fmtInt(x.readLength)} bp`} />
                  <CopyButton text={text(x.sequence)} title="Copy the 5'→3'" />
                  <button className="pill sm" title="Add a primer_bind feature" onClick={(e) => { e.stopPropagation(); void addPrimerFeature(x, title) }}><Tag size={13} />To the map</button>
                </div>
              )
            })}
        </>
      )}
    </div>
  )
}

/** Expected coverage: reads from forward primers above the molecule, from reverse ones below. */
function PlanMap({ plan, picked }: { plan: Plan; picked: string | null }) {
  const n = Math.max(plan.moleculeLength, 1)
  const W = 1000, H = 62
  const x = (p: number) => (W * p) / n
  const spans = (start: number, length: number): [number, number][] => {
    if (length <= 0) return []
    if (length >= n) return [[0, n]]
    const s = ((start % n) + n) % n
    const e = s + length
    return e <= n ? [[s, e]] : [[s, n], [0, e - n]]
  }
  const boundLength = (site: PrimerSite) => (site.boundEnd > site.boundStart ? site.boundEnd - site.boundStart : n - site.boundStart + site.boundEnd)
  return (
    <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: H }} role="img" aria-label="Expected plan coverage">
      <rect x={0} y={20} width={W} height={8} rx={4} fill="var(--muted-bg)" />
      {plan.coverage.map((s, i) => (
        <g key={i}>
          {s.forward > 0 && <rect x={x(s.start)} y={6} width={Math.max(0.5, x(s.start + s.length) - x(s.start))} height={7} fill="var(--accent)" opacity={s.forward > 1 ? 0.9 : 0.6} />}
          {s.reverse > 0 && <rect x={x(s.start)} y={35} width={Math.max(0.5, x(s.start + s.length) - x(s.start))} height={7} fill="var(--warm)" opacity={s.reverse > 1 ? 0.9 : 0.6} />}
          {!bothStrands(s) && <rect x={x(s.start)} y={20} width={Math.max(2, x(s.start + s.length) - x(s.start))} height={8} fill="var(--danger)" opacity={depthOf(s) === 0 ? 1 : 0.45} />}
        </g>
      ))}
      {plan.primers.map((pr) => {
        const id = primerId(pr)
        const on = picked === id
        const y = pr.site.strand > 0 ? 6 : 35
        return spans(pr.site.boundStart, boundLength(pr.site)).map(([a, b], k) => (
          <rect key={`${id}:${k}`} x={x(a)} y={y - 3} width={Math.max(on ? 3 : 2, x(b) - x(a))} height={13} fill={on ? 'var(--accent)' : 'var(--text)'} />
        ))
      })}
      <text x={0} y={56} className="chart-text">1</text>
      <text x={W} y={56} textAnchor="end" className="chart-text">{fmtInt(plan.moleculeLength)}</text>
    </svg>
  )
}
