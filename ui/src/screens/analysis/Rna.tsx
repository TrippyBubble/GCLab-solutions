// RNA folding tab: the secondary structure of a region or of the whole molecule at 37 °C. Computed by the core (Turner
// 2004 for RNA, SantaLucia 2004 for DNA); there are no pseudoknots. Here: the choice of parameter set, the optimal and
// the suboptimal structures, the arc diagram and the dot-bracket notation.

import { Fragment } from 'react'
import { Activity, Copy, SlidersHorizontal, Waves } from 'lucide-react'
import { rpc } from '../../lib/api'
import { setSel, useApp, usePanel, type Doc } from '../../lib/store'
import { fmt, fmtInt, plural } from '../../lib/seq'
import { Card, Chip, Empty, Field, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../../components/ui'
import { CopyButton, ErrorNote, Expander, selCore, useRun } from '../../components/tools'
import { conditionsLine } from '../../components/conditions'
import { foldMemoryText, structureShape, type BasePair } from '../../lib/analysis'

interface Structure { dG37: number; dotBracket: string; pairs: BasePair[] }
interface Folded { alphabet: string; caveats: string[]; length: number; mfe: Structure; parameterSet: string; suboptimal: Structure[]; suboptimalTruncated: boolean }
type Outcome =
  | { folded: { _0: Folded } }
  | { tooLong: { length: number; limit: number } }
  | { cancelled: Record<string, never> }
  | { alphabetMismatch: Record<string, never> }
  | { invalidParameters: { reason?: string } }

type ParamChoice = 'rna' | 'dna' | 'dnaBranched'
const PARAMS: { id: ParamChoice; label: string }[] = [
  { id: 'rna', label: 'РНК, Turner 2004' },
  { id: 'dna', label: 'ДНК, SantaLucia 2004' },
  { id: 'dnaBranched', label: 'ДНК с мультипетлями Turner' },
]

const memory = (length: number) => foldMemoryText(length, fmt)

export function RnaPanel({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)!
  const sel = selCore(d)
  const [p, setP] = usePanel(d.id, 'rna', () => ({
    source: 'molecule' as 'molecule' | 'selection', params: 'rna' as ParamChoice, maxLength: 1000, maxSuboptimal: 100,
    wantSuboptimal: false, energyWindow: 1, show: false, outcome: null as Outcome | null, shown: null as number | null,
    start: 0, bases: '', asRna: true,
  }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  // The selected stretch, taken through the origin on a circular molecule.
  const selBases = sel ? (sel.end >= sel.start ? d.record.bases.slice(sel.start, sel.end) : d.record.bases.slice(sel.start) + d.record.bases.slice(0, sel.end)) : ''
  const useSelection = p.source === 'selection' && !!sel
  const region = useSelection ? sel! : { start: 0, end: n }
  const bases = useSelection ? selBases : d.record.bases
  const go = () => run(async () => {
    // The DNA tables have no multiloop parameters: without them branching is forbidden. the "DNA with multibranch loops" option
    // lends them from Turner 2004 (closing 9.3, −0.9 per helix, 0 per unpaired base).
    const params = p.params === 'rna'
      ? await rpc<any>('rnafold.turner2004')
      : await rpc<any>('rnafold.dnaSantaLucia2004', [tm, p.params === 'dnaBranched' ? { closing: 9.3, perBranch: -0.9, perUnpaired: 0 } : null])
    const options = { maxLength: p.maxLength, maxSuboptimal: p.wantSuboptimal ? p.maxSuboptimal : 0, energyWindow: p.wantSuboptimal ? p.energyWindow : null }
    const outcome = await rpc<Outcome>('rnafold.fold', [bases, params, options], 'Считаю укладку')
    setP({ outcome, shown: null, start: region.start, bases })
  })
  const folded = p.outcome && 'folded' in p.outcome ? p.outcome.folded._0 : null
  const structure = folded ? (p.shown === null ? folded.mfe : folded.suboptimal[p.shown] ?? folded.mfe) : null
  const shape = structure ? structureShape(structure.pairs) : null
  const letters = (p.asRna ? p.bases.replace(/T/gi, 'U') : p.bases).toUpperCase()
  const pairsTsv = () => (structure
    ? ['Первое (молекула)\tВторое (молекула)\tПервое (участок)\tВторое (участок)', ...structure.pairs.map((x) => `${p.start + x.first + 1}\t${p.start + x.second + 1}\t${x.first + 1}\t${x.second + 1}`)].join('\n')
    : '')
  return (
    <div className="tool">
      <Card title="Укладка РНК и ДНК" icon={Waves} actions={<>
        <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Условия</button>
        <button className="pill accent sm" disabled={busy || !bases.length} onClick={go}><Waves size={13} />Свернуть</button>
      </>}>
        <div className="row wrap">
          <Field label="Что сворачиваем">
            <Select<'molecule' | 'selection'> value={p.source} onChange={(source) => setP({ source })} width={260}
              items={[
                { id: 'molecule' as const, label: `вся молекула (${fmtInt(n)} нт)` },
                ...(sel ? [{ id: 'selection' as const, label: `выделенный участок (${fmtInt(selBases.length)} нт)` }] : []),
              ]} />
          </Field>
          <Field label="Параметры"><Select value={p.params} onChange={(params) => setP({ params })} items={PARAMS} width={230} /></Field>
          <span className="grow" />
          <Chip>{fmtInt(bases.length)} нт в расчёт</Chip>
        </div>
        {p.show && (
          <Expander open onToggle={() => setP({ show: false })} title="Условия расчёта">
            <div className="row wrap">
              <Num label="Предел длины" value={p.maxLength} onChange={(maxLength) => setP({ maxLength })} unit="нт" step={100} min={10} width={90} />
              <span className="small muted">память на этой длине: {memory(p.maxLength)}</span>
            </div>
            <div className="row wrap">
              <Switch checked={p.wantSuboptimal} onChange={(wantSuboptimal) => setP({ wantSuboptimal })} label="Искать и субоптимальные структуры" />
              {p.wantSuboptimal && <Num label="Окно над оптимумом" value={p.energyWindow} onChange={(energyWindow) => setP({ energyWindow })} unit="ккал/моль" step={0.5} min={0} width={70} />}
              {p.wantSuboptimal && <Num label="Не больше структур" value={p.maxSuboptimal} onChange={(maxSuboptimal) => setP({ maxSuboptimal })} step={10} min={1} width={70} />}
            </div>
            <div className="tiny muted">
              Время растёт как куб длины, память — как квадрат (24 байта на пару позиций). Число структур в окне растёт с окном
              и длиной экспоненциально: при широком окне список оказывается произвольной частью структур окна.
              Условия ДНК берутся из общих настроек Tm ({conditionsLine(tm)}); из них идёт только поправка на одновалентные катионы.
            </div>
          </Expander>
        )}
        <ErrorNote error={error} />
        {busy && <Wait text="Считаю укладку" inline />}
      </Card>
      {!p.outcome && !busy && <Empty icon={Waves} title="Укладка не посчитана" text="Нажмите «Свернуть»: ядро найдёт структуру с наименьшей свободной энергией при 37 °C, включая разветвлённые; псевдоузлы не рассматриваются." />}
      {p.outcome && 'tooLong' in p.outcome && (
        <Card title="Слишком длинно" icon={Activity}>
          <div className="small">
            Длина {fmtInt(p.outcome.tooLong.length)} нт больше предела {fmtInt(p.outcome.tooLong.limit)} нт.
            Для такой длины понадобилось бы {memory(p.outcome.tooLong.length)} рабочей памяти, и время растёт как куб длины.
            Поднимите предел в «Условиях» или выделите участок поменьше.
          </div>
        </Card>
      )}
      {p.outcome && 'alphabetMismatch' in p.outcome && <Notes items={['в последовательности буквы, которых нет в выбранном наборе параметров']} tone="bad" />}
      {p.outcome && 'invalidParameters' in p.outcome && <Notes items={[`набор параметров не прошёл проверку: ${p.outcome.invalidParameters.reason ?? 'причина не названа'}`]} tone="bad" />}
      {p.outcome && 'cancelled' in p.outcome && <Notes items={['расчёт прерван — результата нет']} />}
      {folded && structure && shape && (
        <>
          <Card title="Чем считали" icon={Activity}>
            <div className="small bold selectable">{folded.parameterSet}</div>
            <div className="stats">
              <Stat label="Алфавит" value={folded.alphabet} />
              <Stat label="Длина" value={fmtInt(folded.length)} unit="нт" />
              <Stat label="Рабочая память" value={memory(folded.length)} />
            </div>
            {folded.caveats.length === 0
              ? <div className="tiny muted">Набор полон: оговорок у него нет.</div>
              : <>
                <div className="tiny muted">Что в расчёте приближённо — оговорки самого набора; с числами других программ результат может не совпасть:</div>
                <Notes items={folded.caveats} tone="muted" />
              </>}
            <div className="tiny muted">Температура только 37 °C, псевдоузлы не рассматриваются. Укладка считается для одной цепи как она записана; T и U для параметров равнозначны.</div>
          </Card>
          <Card title={p.shown === null ? 'Оптимальная структура' : `Субоптимальная структура № ${p.shown + 1}`} icon={Waves} result actions={<>
            <CopyButton text={structure.dotBracket} title="Точечно-скобочная запись" label="Скобки" />
            <CopyButton text={pairsTsv()} title="Таблица пар" label="Пары" />
            <Switch checked={p.asRna} onChange={(asRna) => setP({ asRna })} label="U вместо T" />
          </>}>
            <div className="stats">
              <Stat label="ΔG₃₇" value={fmt(structure.dG37, 1)} unit="ккал/моль" tone={structure.dG37 < 0 ? 'warn' : undefined} />
              <Stat label="Пар" value={fmtInt(structure.pairs.length)} help={folded.length > 0 ? `${fmt((structure.pairs.length * 2 / folded.length) * 100, 0)} % оснований` : undefined} />
              <Stat label="Спиралей" value={fmtInt(shape.helices)} help={shape.longestHelix > 0 ? `самая длинная ${shape.longestHelix} пар` : undefined} />
              <Stat label="Петель шпилек" value={fmtInt(shape.hairpins)} />
              <Stat label="Разветвления" value={shape.branching ? 'есть' : 'нет'} />
            </div>
            {structure.pairs.length === 0
              ? <div className="small muted">Ни одной пары: самая устойчивая укладка — развёрнутая цепь, ΔG₃₇ = 0.</div>
              : <>
                <Arcs pairs={structure.pairs} length={folded.length} />
                <DotBracket bases={letters} dotBracket={structure.dotBracket} offset={p.start} modulus={n} />
                <div className="row wrap">
                  <button className="pill sm" onClick={() => setSel({ start: p.start, end: Math.min(p.start + folded.length, n) })}>Выделить участок</button>
                  <span className="tiny muted">Подписи строк — в координатах молекулы: участок начинается с {fmtInt(p.start + 1)}.</span>
                </div>
              </>}
          </Card>
          {folded.suboptimal.length > 0 && (
            <Card title={`Структуры в окне энергий: ${fmtInt(folded.suboptimal.length)}`} icon={Copy}>
              <div className="small muted">
                Все укладки с ΔG₃₇ не выше оптимума плюс окно, по возрастанию энергии. Разница в несколько десятых ккал/моль меньше
                точности таблиц (0,1) и погрешности модели: такие структуры стоит считать равноправными.
              </div>
              {folded.suboptimalTruncated && <Notes items={[`список обрезан пределом в ${folded.suboptimal.length} ${plural(folded.suboptimal.length, 'структуру', 'структуры', 'структур').split(' ')[1]}: в окне их больше`]} />}
              <Segmented value={p.shown === null ? 'mfe' : String(p.shown)} onChange={(v) => setP({ shown: v === 'mfe' ? null : Number(v) })}
                items={[{ id: 'mfe', label: `оптимум ${fmt(folded.mfe.dG37, 1)}` }, ...folded.suboptimal.slice(0, 12).map((x, i) => ({ id: String(i), label: `№${i + 1} ${fmt(x.dG37, 1)}` }))]} />
              {folded.suboptimal.length > 12 && (
                <Field label="Остальные">
                  <Select value={p.shown === null ? '' : String(p.shown)} onChange={(v) => setP({ shown: v === '' ? null : Number(v) })} width={220}
                    items={[{ id: '', label: 'оптимальная' }, ...folded.suboptimal.map((x, i) => ({ id: String(i), label: `№${i + 1} · ${fmt(x.dG37, 1)} ккал/моль · ${x.pairs.length} пар` }))]} />
                </Field>
              )}
            </Card>
          )}
        </>
      )}
    </div>
  )
}

/** Pairs as arcs over the strand: a quick look at helices and how they nest. */
function Arcs({ pairs, length }: { pairs: BasePair[]; length: number }) {
  const W = 980, H = 150, L = 10, R = 10
  const x = (i: number) => L + ((W - L - R) * i) / Math.max(length - 1, 1)
  const base = H - 18
  const maxSpan = Math.max(...pairs.map((p) => p.second - p.first), 1)
  return (
    <svg className="chart" viewBox={`0 0 ${W} ${H}`} role="img">
      <line x1={L} x2={W - R} y1={base} y2={base} stroke="var(--line)" strokeWidth={2} />
      {pairs.map((p, i) => {
        const a = x(p.first), b = x(p.second)
        const h = (base - 8) * ((p.second - p.first) / maxSpan)
        return <path key={i} d={`M${a.toFixed(1)},${base} Q${((a + b) / 2).toFixed(1)},${(base - h * 1.4).toFixed(1)} ${b.toFixed(1)},${base}`} fill="none" stroke="var(--accent)" strokeWidth={0.9} opacity={0.75} />
      })}
      <text className="chart-text" x={L} y={H - 4} fontSize="10">1</text>
      <text className="chart-text" x={W - R} y={H - 4} fontSize="10" textAnchor="end">{fmtInt(length)}</text>
    </svg>
  )
}

/** The sequence with brackets under it, 60 letters to a line, numbered in the molecule's coordinates. */
function DotBracket({ bases, dotBracket, offset, modulus }: { bases: string; dotBracket: string; offset: number; modulus: number }) {
  const PER = 60
  const lines = Math.ceil(bases.length / PER)
  return (
    <div className="seqbox">
      {Array.from({ length: lines }, (_, i) => {
        const from = i * PER
        const label = modulus > 0 ? ((offset + from) % modulus) + 1 : from + 1
        return (
          <Fragment key={i}>
            <div className="tiny muted">{fmtInt(label)}</div>
            <div>{bases.slice(from, from + PER)}</div>
            <div className="accent-text">{dotBracket.slice(from, from + PER)}</div>
          </Fragment>
        )
      })}
    </div>
  )
}
