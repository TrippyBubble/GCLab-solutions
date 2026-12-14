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
const GROUPS: { id: Group; label: string }[] = [{ id: 'reads', label: 'Прочтения' }, { id: 'plan', label: 'План' }]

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
    const got = await rpc<{ name: string; path: string; trace?: Trace; error?: string }[]>('doc.traces', [paths], 'Читаю прочтения')
    const reads: Read[] = []
    for (const g of got) {
      if (!g.trace) continue
      reads.push({ key: newId(), path: g.path, trace: g.trace, alignment: await align(g.trace, p.trim) })
    }
    if (!reads.length) { setError('В выбранных файлах нет прочтений. Нужен .ab1 с секвенатора или текст с последовательностью не короче 30 нт.'); return }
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
    if (!reads.length) { setError('В выбранных файлах нет прочтений. Нужен .ab1 с секвенатора или текст с последовательностью не короче 30 нт.'); return }
    setP({ reads: [...p.reads, ...reads], picked: p.picked ?? reads[0].key })
  })
  const addFiles = () => (isDesktop
    ? pickFiles('Файлы секвенатора (.ab1), FASTA или текст с прочтением', null).then((paths) => addPaths(paths)).catch(fail)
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
    if (await saveText(`Проверка ${d.record.name}.md`, md)) toast('Отчёт сохранён', 'ok')
  })
  const show = (start: number, length: number) => setSel({ start, end: Math.min(start + Math.max(length, 1), n) })
  const reliable = report ? report.findings.filter((f) => f.reliable).length : 0
  const pending = report ? report.findings.filter((f) => f.unconfirmed).length : 0
  return (
    <div className="tool">
      <Card title="Прочтения Сэнгера" icon={AudioWaveform} actions={<>
        {p.reads.length > 0 && <button className="pill sm" onClick={() => setP({ consensus: !p.consensus })}><ListChecks size={13} />{p.consensus ? 'По одному риду' : 'Сводка по всем'}</button>}
        <button className="pill accent sm" onClick={addFiles}><Plus size={13} />Добавить риды…</button>
      </>}>
        <div className="row wrap" style={{ gap: 10 }}>
          {unused.length > 0 && <button className="pill sm" title={unused.slice(0, 12).map((f) => f.name).join('\n')} onClick={() => addPaths(unused.map((f) => f.path))}><FolderOpen size={13} />Из папки ({unused.length})</button>}
          {p.reads.length > 0 && <>
            <button className="pill sm" onClick={() => setP({ reads: [], picked: null, focus: null })}><Trash2 size={13} />Очистить</button>
            <Switch checked={p.trim} onChange={(t) => realign(t)} label="Обрезать концы" title="Выравнивать только участок с качеством Phred ≥ 20" />
            <Switch checked={p.majorityOnly} onChange={(majorityOnly) => setP({ majorityOnly })} label="Одного рида достаточно" title="Расхождению верят, когда его видит большинство ридов над этим местом. Выключено: нужно ещё хотя бы два рида." />
            <span className="grow" />
            <Chip>{plural(p.reads.length, 'рид', 'рида', 'ридов')}</Chip>
            {report && (reliable > 0 || pending === 0) && <Chip tone={reliable === 0 ? 'ok' : 'bad'}>{reliable === 0 ? 'расхождений нет' : plural(reliable, 'расхождение', 'расхождения', 'расхождений')}</Chip>}
            {pending > 0 && <Chip tone="warn">не подтверждено: {pending}</Chip>}
            {report && <Chip tone="accent">покрыто {fmt(report.covered, 1)}%</Chip>}
          </>}
        </div>
        <ErrorNote error={error} />
        {busy && <Wait text="Выравниваю прочтения" inline />}
      </Card>
      {p.reads.length === 0 && !busy && (
        <Empty icon={AudioWaveform} title="Риды не добавлены" text="Добавьте файлы .ab1 с секвенатора: они выровняются на эту молекулу, и расхождения будут видны в списке и на карте.">
          <button className="pill accent" onClick={addFiles}>Добавить риды…</button>
          {nearby.length > 0 && <button className="pill" onClick={() => addPaths(nearby.map((f) => f.path))}>Взять {nearby.length} из папки</button>}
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
                <span className="tiny muted">{fmtInt(r.trace.bases.length)} нт{traceHasSignal(r.trace) ? ' · хроматограмма' : ''}</span>
              </div>
              {r.alignment ? <>
                <Chip tone={r.alignment.strand > 0 ? 'accent' : 'warn'}>{r.alignment.strand > 0 ? <ArrowRight size={12} /> : <ArrowLeft size={12} />}{r.alignment.strand > 0 ? 'прямая' : 'обратная'}</Chip>
                <Stat label="Участок" value={rangeText(r.alignment.start, (r.alignment.start + r.alignment.length) % Math.max(n, 1), n)} />
                <Stat label="Совпадение" value={fmt(identity(r.alignment), 1)} unit="%" />
                <Chip tone={r.alignment.differences.filter((x) => !x.doubtful).length === 0 ? 'ok' : 'bad'}>
                  {r.alignment.differences.filter((x) => !x.doubtful).length === 0 ? 'совпадает' : plural(r.alignment.differences.filter((x) => !x.doubtful).length, 'расхождение', 'расхождения', 'расхождений')}
                </Chip>
              </> : <Chip tone="bad">не выровнен</Chip>}
              <button className="pill ghost icon sm" title="Убрать рид" onClick={(e) => { e.stopPropagation(); setP({ reads: p.reads.filter((x) => x.key !== r.key), picked: null }) }}><X size={13} /></button>
            </div>
          ))}
          {current && !current.alignment && <Empty icon={AudioWaveform} title="Рид не лёг на эту молекулу" text="Проверьте, что это та последовательность. Короткие или очень грязные риды выровнять нельзя." />}
          {current?.alignment && (
            <Card title="Расхождения с молекулой" icon={AudioWaveform}>
              {current.alignment.differences.length === 0
                ? <div className="small success-text">Рид совпадает с последовательностью на всём участке.</div>
                : (
                  <>
                    {current.alignment.differences.length > current.alignment.differences.filter((x) => !x.doubtful).length &&
                      <div className="tiny warm-text">{current.alignment.differences.length - current.alignment.differences.filter((x) => !x.doubtful).length} в местах с плохим сигналом</div>}
                    <div className="col" style={{ gap: 3, maxHeight: 220, overflow: 'auto' }}>
                      {current.alignment.differences.map((x, i) => (
                        <div key={i} className={`frag-row ${p.focus === x.readIndex ? 'on' : ''}`} style={{ cursor: 'pointer' }} onClick={() => setP({ focus: p.focus === x.readIndex ? null : x.readIndex })}>
                          <Chip tone={x.doubtful ? 'warn' : 'bad'}>{x.kind}</Chip>
                          <span className="num" style={{ width: 72, textAlign: 'right' }}>{fmtInt(x.position + 1)}</span>
                          <span className="mono small"><span className="muted">{diffText(x.reference)}</span> → <span className={x.doubtful ? 'warm-text' : 'danger-text'}>{diffText(x.read)}</span></span>
                          {x.quality != null && <span className="small muted">Q{x.quality}</span>}
                          <span className="grow" />
                          <button className="pill sm" onClick={(e) => { e.stopPropagation(); show(x.position, Math.max(x.reference.length, 1)) }}>На карте</button>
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
          <Card title={report.clean ? 'Конструкция подтверждена' : 'Что показали риды'} icon={report.clean ? BadgeCheck : ListChecks} result
            actions={<button className="pill sm" onClick={saveReport}><FileDown size={13} />Сохранить отчёт…</button>}>
            <div className="stats">
              <Stat label="Ридов" value={`${report.aligned} из ${report.reads}`} />
              <Stat label="Прочитано" value={fmt(report.covered, 1)} unit="%" />
              <Stat label="С обеих цепей" value={fmt(report.bothStrands, 1)} unit="%" />
              <Stat label="Расхождений" value={report.findings.length} />
            </div>
            {report.clean && <div className="small success-text">Молекула прочитана целиком, надёжных расхождений нет.</div>}
            <div className="small muted">Отчёт в Markdown: молекула, чем проверяли, покрытие, расхождения и вывод.</div>
          </Card>
          {report.gaps.length > 0 && (
            <Card title={`${plural(report.gaps.length, 'пропуск', 'пропуска', 'пропусков')} в покрытии`} icon={AudioWaveform}>
              <div className="small muted">Эти участки не прочитаны ни одним ридом: для полной проверки их нужно досеквенировать.</div>
              {report.gaps.slice(0, 20).map((g, i) => (
                <div key={i} className="frag-row">
                  <span className="num">{rangeText(g.start, g.start + g.length, n)}</span>
                  <span className="small muted grow">{fmtInt(g.length)} п.н.</span>
                  <button className="pill sm" onClick={() => show(g.start, g.length)}>Выделить</button>
                </div>
              ))}
            </Card>
          )}
          <Card title="Расхождения" icon={ListChecks}>
            {report.findings.length === 0
              ? <div className="small success-text">Ни один рид не разошёлся с ожидаемой последовательностью.</div>
              : report.findings.map((f, i) => (
                <div key={i} className="frag-row">
                  <Chip tone={f.reliable ? 'bad' : 'warn'}>{f.kind}</Chip>
                  <span className="num" style={{ width: 72, textAlign: 'right' }}>{fmtInt(f.position + 1)}</span>
                  <span className="mono small"><span className="muted">{diffText(f.reference)}</span> → {diffText(f.read)}</span>
                  <span className={`small grow ${f.reliable ? (f.strands.length > 1 ? 'success-text' : 'muted') : 'warm-text'}`}>{f.confidence}</span>
                  <button className="pill sm" onClick={() => show(f.position, Math.max(f.reference.length, 1))}>Выделить</button>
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
    <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: Math.min(H, 140) }} role="img" aria-label="Покрытие молекулы ридами">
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
    const result = await rpc<Plan | null>('sequencing.plan', [d.record, settings], 'Расставляю праймеры')
    setP({
      plan: result, used: { usableLength: usable!, leadIn: leadIn!, overlap: overlap! }, bases: d.record.bases, picked: null,
      note: result ? null : 'С такими настройками план построить нельзя: длина чтения должна быть больше перекрытия, перекрытие и отступ — не меньше нуля.',
    })
  })
  const fromReads = () => run(async () => {
    if (!nearby.length) return
    const got = await rpc<{ trace?: Trace }[]>('doc.traces', [nearby.map((f) => f.path)], 'Читаю прочтения')
    const traces = got.map((g) => g.trace).filter(Boolean) as Trace[]
    const st = await rpc<{ usableLengths: number[]; leadIns: number[] }>('sequencing.readStatistics', [traces, 20])
    const median = (v: number[]) => (v.length ? v[Math.floor((v.length - 1) / 2)] : null)
    const u = median(st.usableLengths), l = median(st.leadIns)
    if (u == null || l == null) { setP({ note: `Среди ${nearby.length} файлов нет ни одного рида с качеством и хорошим участком: длину чтения и отступ задайте сами.` }); return }
    setP({ usable: String(u), leadIn: String(l), plan: null, note: `Из ридов: учтено ${st.usableLengths.length} из ${nearby.length}; длина чтения ${u} нт и отступ ${l} нт — медианы по хорошим участкам. Отступ — оценка снизу: основания между праймером и первым записанным основанием в риде не записаны.` })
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
    const lines = ["Имя\tПоследовательность 5'→3'\tTm, °C\tДлина, нт\tЦепь\tПосадка\tЧитает"]
    for (const x of plan.primers) {
      lines.push([`${d.record.name} seq ${titles.get(primerId(x)) ?? ''}`, text(x.sequence), fmt(x.tm, 1), x.sequence.length,
        x.site.strand > 0 ? 'прямая' : 'обратная', `${x.site.boundStart + 1}..${x.site.boundEnd === 0 ? n : x.site.boundEnd}`,
        x.readLength > 0 ? place(x.readStart, x.readLength) : ''].join('\t'))
    }
    if (await copyText(lines.join('\n'))) toast(`Праймеры скопированы: ${plan.primers.length}`, 'ok')
  }
  const addPrimerFeature = async (x: PlanPrimer, title: string) => {
    const span = { start: x.site.boundStart, end: x.site.boundEnd === 0 ? n : x.site.boundEnd }
    const f = await addFeature(d.id, 'primer_bind', `seq ${title}`, x.site.strand, '', span)
    if (f) updateFeature(d.id, withQualifier(f, 'note', `5'-${text(x.sequence)}-3'; праймер для секвенирования, Tm ${fmt(x.tm, 1)} °C`))
  }
  const missing = [[p.usable, 'длину чтения'], [p.leadIn, 'отступ'], [p.overlap, 'перекрытие']].filter(([v]) => num(v as string) == null).map(([, t]) => t)
  const set = (patch: any) => setP({ design: { ...p.design, ...patch } })
  return (
    <div className="tool">
      <Card title="План секвенирования" icon={Route} actions={<>
        {plan && <button className="pill sm" title="Все праймеры плана таблицей в буфер обмена" onClick={copyAll}><Copy size={13} />Скопировать</button>}
        <button className="pill accent sm" disabled={busy || !ready || !n} onClick={go}><Route size={13} />{busy ? 'Считаю…' : 'Построить план'}</button>
      </>}>
        <div className="row wrap" style={{ gap: 14 }}>
          <span className="numline"><span className="muted">Длина чтения</span>
            <input className="input num" style={{ width: 76 }} placeholder="не задано" value={p.usable} onChange={(e) => setP({ usable: e.target.value })} />
            <span className="muted">нт</span><Help>Ожидаемая длина полезной части рида. Значения по умолчанию нет: возьмите из своих ридов или задайте сами.</Help>
          </span>
          <span className="numline"><span className="muted">Отступ</span>
            <input className="input num" style={{ width: 76 }} placeholder="не задано" value={p.leadIn} onChange={(e) => setP({ leadIn: e.target.value })} />
            <span className="muted">нт</span><Help>Сколько оснований сразу за 3'-концом праймера не попадает в полезную часть рида.</Help>
          </span>
          <span className="numline"><span className="muted">Перекрытие</span>
            <input className="input num" style={{ width: 76 }} placeholder="не задано" value={p.overlap} onChange={(e) => setP({ overlap: e.target.value })} />
            <span className="muted">нт</span><Help>Наименьшее перекрытие соседних ридов одной цепи. Опубликованной нормы нет: это запас на риды короче ожидаемого.</Help>
          </span>
          {nearby.length > 0 && <button className="pill sm" title={nearby.slice(0, 12).map((f) => f.name).join('\n')} onClick={fromReads}><AudioWaveform size={13} />Из ридов ({nearby.length})</button>}
          <button className="pill sm" onClick={() => setP({ show: !p.show })}><CheckSquare size={13} />Праймер</button>
        </div>
        {p.show && (
          <div className="col" style={{ gap: 10 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Целевая Tm" value={p.design.targetTm} onChange={(targetTm) => set({ targetTm })} unit="°C" step={0.5} />
              <Num label="Допуск Tm, ±" value={p.design.tmTolerance} onChange={(tmTolerance) => set({ tmTolerance })} unit="°C" step={0.5} />
              <Num label="Длина от" value={p.design.minLength} onChange={(v) => set({ minLength: Math.round(v) })} unit="нт" min={10} max={40} />
              <Num label="до" value={p.design.maxLength} onChange={(v) => set({ maxLength: Math.round(v) })} unit="нт" min={10} max={40} />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="GC от" value={p.design.gcMin} onChange={(gcMin) => set({ gcMin })} unit="%" />
              <Num label="до" value={p.design.gcMax} onChange={(gcMax) => set({ gcMax })} unit="%" />
              <Num label="Повтор основания, до" value={p.design.maxPolyX} onChange={(v) => set({ maxPolyX: Math.round(v) })} unit="нт" min={0} />
              <Num label="Сдвиг от места, до" value={p.design.shift} onChange={(v) => set({ shift: Math.round(v) })} unit="нт" min={0} help="На сколько нуклеотидов праймер может отойти от намеченного места ради лучшего праймера." />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Switch checked={p.design.gcClamp} onChange={(gcClamp) => set({ gcClamp })} label="G/C на 3'-конце" />
              <Switch checked={p.design.avoidHairpins} onChange={(avoidHairpins) => set({ avoidHairpins })} label="Без шпилек" />
              <span className="grow" />
              <button className="pill sm" onClick={() => setP({ design: structuredClone(defaults.primerDesign) })}>Сбросить</button>
            </div>
            <div className="small muted">Требования те же, что у подбора праймеров для ПЦР, и исходные значения рассчитаны на обычную ПЦР, а не на реакцию секвенирования: при необходимости поменяйте их здесь.</div>
          </div>
        )}
        {missing.length > 0 && <div className="small muted">Задайте {missing.join(', ')}: значений по умолчанию для них нет.{nearby.length ? ' Длину чтения и отступ можно взять из ридов в папке.' : ''}</div>}
        <Notes items={[p.note, changed ? `Настройки изменены после расчёта: план построен по прежним — длина чтения ${p.used!.usableLength}, отступ ${p.used!.leadIn}, перекрытие ${p.used!.overlap} нт.` : null]} />
        <ErrorNote error={error} />
        {busy && <Wait text="Расставляю праймеры" inline />}
      </Card>
      {!plan && !busy && <Empty icon={Route} title="План не построен" text="Задайте длину чтения, отступ и перекрытие и нажмите «Построить план». Праймеры расставляются по обеим цепям так, чтобы каждая позиция читалась с двух сторон." />}
      {plan && (
        <>
          <Card title="Что получилось" icon={Route} result>
            <div className="stats">
              <Stat label="Праймеров" value={plan.primers.length} help={`Прямых ${plan.primers.filter((x) => x.site.strand > 0).length}, обратных ${plan.primers.filter((x) => x.site.strand < 0).length}.`} />
              <Stat label="Прочитано" value={fmt(covered, 1)} unit="%" help="Хотя бы одним ридом." />
              <Stat label="С обеих цепей" value={fmt(both, 1)} unit="%" />
              <Stat label="Шаг" value={`≤ ${fmtInt(p.used!.usableLength - p.used!.overlap)}`} unit="нт" help="Длина чтения минус перекрытие." />
            </div>
            <div className="row wrap" style={{ gap: 8 }}>
              {gaps.length === 0 && plan.problems.length === 0 && <Chip tone="ok">вся молекула читается с обеих цепей</Chip>}
              {gaps.length === 0 && plan.problems.length > 0 && <Chip tone="warn">{plural(plan.problems.length, 'замечание', 'замечания', 'замечаний')}</Chip>}
              {gaps.length > 0 && <Chip tone="bad">план не выполнен: {plural(gaps.length, 'пропуск', 'пропуска', 'пропусков')}</Chip>}
              <span className="grow" />
              <span className="tiny muted">{plan.circular ? 'кольцевая' : 'линейная'}</span>
            </div>
            <PlanMap plan={plan} picked={p.picked} />
            <div className="row wrap tiny muted" style={{ gap: 14 }}>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--accent)', opacity: 0.6, borderRadius: 2 }} />риды с прямых праймеров</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--warm)', opacity: 0.6, borderRadius: 2 }} />с обратных</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 3, height: 10, background: 'var(--text)' }} />праймер</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--danger)', opacity: 0.45, borderRadius: 2 }} />читается одной цепью</span>
              <span className="row" style={{ gap: 4 }}><i style={{ width: 10, height: 6, background: 'var(--danger)', borderRadius: 2 }} />не читается</span>
            </div>
          </Card>
          {plan.problems.length > 0 && (
            <Card title="Где план не выполнен" icon={Route}>
              {plan.problems.map((x, i) => {
                const causes = [...x.rejected].sort((a, b) => (b[1] - a[1]) || a[0].localeCompare(b[0])).map(([o, c]) => `${o} (${c})`)
                const where = x.length > 0 ? `${place(x.start, x.length)} (${fmtInt(x.length)} п.н.)` : `стык у позиции ${fmtInt(x.start + 1)}`
                const line = `${x.strand > 0 ? 'прямые праймеры' : 'обратные праймеры'}, ${where} — ${causes.length ? `${x.kind}: ${causes.join(', ')}` : x.kind}${x.searchLength > 0 ? `. Место для праймера искали в ${place(x.searchStart, x.searchLength)}` : ''}`
                return (
                  <div key={i} className="row" style={{ gap: 8, alignItems: 'flex-start' }}>
                    <Notes items={[line]} />
                    <button className="pill sm" style={{ flex: 'none' }} onClick={() => show(x.start, x.length)}>Выделить</button>
                  </div>
                )
              })}
            </Card>
          )}
          {gaps.length > 0 && (
            <Card title={`Не читается с обеих цепей: ${plural(gaps.length, 'участок', 'участка', 'участков')}, всего ${fmtInt(gaps.reduce((t, g) => t + g.length, 0))} п.н.`} icon={Route}>
              {gaps.slice(0, GAP_LIMIT).map((g, i) => {
                const unread = depthOf(g) === 0
                return (
                  <div key={i} className="frag-row">
                    <Chip tone={unread ? 'bad' : 'warn'}>{unread ? 'не читается' : 'одна цепь'}</Chip>
                    <span className="num">{place(g.start, g.length)}</span>
                    <span className="small muted grow">{fmtInt(g.length)} п.н. · {unread ? 'не читается ни с одной цепи' : g.forward > 0 ? 'только с прямых праймеров' : 'только с обратных праймеров'}</span>
                    <button className="pill sm" onClick={() => show(g.start, g.length)}>Выделить</button>
                  </div>
                )
              })}
              {gaps.length > GAP_LIMIT && <div className="small muted">Показаны первые {GAP_LIMIT} участков из {gaps.length}.</div>}
            </Card>
          )}
          {plan.problems.length === 0 && gaps.length === 0 && <div className="small success-text">Замечаний нет: каждая позиция читается с обеих цепей, перекрытия не меньше заданного.</div>}
          {plan.primers.length === 0
            ? <div className="small muted">Ни одного приемлемого праймера не нашлось: причины в замечаниях выше.</div>
            : plan.primers.map((x) => {
              const id = primerId(x)
              const title = titles.get(id) ?? ''
              return (
                <div key={id} className={`assay ${p.picked === id ? 'on' : ''}`} style={{ flexDirection: 'row', alignItems: 'center', gap: 12 }}
                  title={`Штраф подбора ${fmt(x.penalty, 2)}; место посадки на молекуле единственное`}
                  onClick={() => { setP({ picked: id }); setSel({ start: x.site.boundStart, end: x.site.boundEnd === 0 ? n : x.site.boundEnd }) }}>
                  <Chip tone={x.site.strand > 0 ? 'accent' : 'warn'}>{x.site.strand > 0 ? <ArrowRight size={12} /> : <ArrowLeft size={12} />}{x.site.strand > 0 ? 'прямая' : 'обратная'}</Chip>
                  <div className="col grow" style={{ gap: 3, minWidth: 120 }}>
                    <b className="small">{title}</b>
                    <span className="mono small selectable ellipsis">{text(x.sequence)}</span>
                  </div>
                  <Stat label="Tm" value={fmt(x.tm, 1)} unit="°C" help={`${x.sequence.length} нт`} />
                  <Stat label="Посадка" value={rangeText(x.site.boundStart, x.site.boundEnd, n)} />
                  <Stat label="Читает" value={x.readLength > 0 ? place(x.readStart, x.readLength) : '—'} help={`${fmtInt(x.readLength)} п.н.`} />
                  <CopyButton text={text(x.sequence)} title="Скопировать последовательность 5'→3'" />
                  <button className="pill sm" title="Добавить признак primer_bind" onClick={(e) => { e.stopPropagation(); void addPrimerFeature(x, title) }}><Tag size={13} />На карту</button>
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
    <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: H }} role="img" aria-label="Ожидаемое покрытие плана">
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
