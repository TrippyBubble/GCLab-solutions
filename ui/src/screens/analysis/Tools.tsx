// Annotation tab: the search for known elements against the core's database, whole-sequence comparison with another
// sequence, and the calculations done before a reaction (masses, ligation, dilutions, the spectrophotometer).

import { useEffect, useState } from 'react'
import { ArrowLeftRight, Calculator, Check, Equal, Search, SparkleIcon } from 'lucide-react'
import { batch, rpc } from '../../lib/api'
import { addFeatures, setSel, toast, type Doc } from '../../lib/store'
import { usePanel } from '../../lib/store'
import type { Feature } from '../../lib/types'
import { fmt, fmtInt, plural, rangeText, text } from '../../lib/seq'
import { Card, Chip, Field, Help, Notes, Num, Stat, Switch, Wait } from '../../components/ui'
import { ErrorNote, MoleculePicker, useRun, type Picked } from '../../components/tools'
import { copiesText as copiesOf } from '../../lib/analysis'

export function ToolsPanel({ d }: { d: Doc }) {
  return (
    <div className="tool">
      <AnnotationCard d={d} />
      <CompareCard d={d} />
      <CalcCard d={d} />
    </div>
  )
}

// MARK: Known elements

interface Hit { start: number; length: number; strand: number; identity: number; missing: number; gapped: boolean; protein: boolean; element: { name: string; bases: string; synonyms: string[] } }
interface Row { hit: Hit; type: string; exact: boolean }
interface Found { library: number; hits: Row[] }

function AnnotationCard({ d }: { d: Doc }) {
  const [p, setP] = usePanel(d.id, 'annotate', () => ({
    minIdentity: 90, onlyNew: true, rows: null as Row[] | null, library: 0, picked: [] as number[],
  }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  // A hit is «new» when no feature of the record already covers more than half of it. `source` spans the whole
  // molecule in every GenBank file and says nothing about what is where, so it is not counted as markup.
  const marked = d.record.features.filter((f) => f.type !== 'source')
  const shown = (p.rows ?? []).map((r, i) => ({ ...r, key: i })).filter((r) => {
    if (!p.onlyNew) return true
    const a = r.hit.start, b = r.hit.start + r.hit.length
    return !marked.some((f) => f.segments.some((s) => Math.max(0, Math.min(s.end, b) - Math.max(s.start, a)) > r.hit.length / 2))
  })
  const chosen = shown.filter((r) => p.picked.includes(r.key))
  const go = () => run(async () => {
    const defaults = await rpc<any>('app.defaults')
    const found = await rpc<Found>('app.annotationHits', [d.record, { ...defaults.annotation, minIdentity: p.minIdentity }], 'Ищу известные элементы')
    setP({ rows: found.hits, library: found.library, picked: found.hits.map((r, i) => (r.exact ? i : -1)).filter((i) => i >= 0) })
  })
  const add = () => run(async () => {
    if (!chosen.length) return
    const features = await rpc<Feature[]>('annotation.features', [chosen.map((r) => r.hit), n])
    addFeatures(d.id, features, 'Разметка по базе')
    const done = new Set(chosen.map((r) => r.key))
    setP({ picked: [], rows: (p.rows ?? []).filter((_, i) => !done.has(i)) })
    toast(`${plural(features.length, 'Добавлен признак', 'Добавлено признака', 'Добавлено признаков')}`, 'ok')
  })
  const toggle = (key: number) => setP({ picked: p.picked.includes(key) ? p.picked.filter((x) => x !== key) : [...p.picked, key] })
  return (
    <Card title="Разметка по базе" icon={SparkleIcon} actions={
      <button className="pill accent sm" disabled={busy || n < 20} onClick={go}><Search size={13} />Найти элементы</button>
    }>
      <div className="small muted">
        Ядро ищет в молекуле известные элементы: промоторы, терминаторы, ориджины, гены устойчивости, метки.
        База собрана из аннотированных записей GenBank{p.library ? `: ${fmtInt(p.library)} элементов` : ''}.
      </div>
      <div className="row wrap">
        <Num label="Совпадение не ниже" value={p.minIdentity} onChange={(minIdentity) => setP({ minIdentity })} unit="%" min={50} max={100} />
        <Switch checked={p.onlyNew} onChange={(onlyNew) => setP({ onlyNew })} label="Только новые" title="Не показывать то, что уже размечено в этом месте" />
        <span className="grow" />
        {p.rows && <Chip>{plural(shown.length, 'находка', 'находки', 'находок')}</Chip>}
        {p.rows && shown.length < p.rows.length && <Chip tone="warn" title="Уже размечены в этом месте">скрыто {p.rows.length - shown.length}</Chip>}
        {shown.length > 0 && (
          <button className="pill sm" onClick={() => setP({ picked: p.picked.length === shown.length ? [] : shown.map((r) => r.key) })}>
            {p.picked.length === shown.length ? 'Снять все' : 'Выбрать все'}
          </button>
        )}
        {shown.length > 0 && (
          <button className="pill accent sm" disabled={!chosen.length} onClick={add}><Check size={13} />Добавить отмеченные ({chosen.length})</button>
        )}
      </div>
      <ErrorNote error={error} />
      {busy && <Wait text="Ищу известные элементы" inline />}
      {p.rows && !busy && (shown.length === 0
        ? <div className="small muted">{p.rows.length ? 'Всё найденное уже размечено в записи. Снимите «Только новые», чтобы увидеть всё.' : 'Знакомых элементов не нашлось. Попробуйте снизить порог совпадения.'}</div>
        : shown.map((r) => {
          const on = p.picked.includes(r.key)
          const whole = r.hit.element.bases.length
          return (
            <label key={r.key} className={`frag-row ${on ? 'on' : ''}`}>
              <input type="checkbox" checked={on} onChange={() => toggle(r.key)} />
              <span className="bold ellipsis" style={{ width: 190 }}>{r.hit.element.name}</span>
              <Chip>{r.type}</Chip>
              <span className="mono small num" style={{ width: 130 }}>{rangeText(r.hit.start, (r.hit.start + r.hit.length) % Math.max(n, 1), n)}</span>
              <Chip>{r.hit.strand > 0 ? 'прямая' : 'обратная'}</Chip>
              <Chip tone={r.exact ? 'ok' : 'warn'}>{r.exact ? 'точно' : `${fmt(r.hit.identity, 1)}%`}</Chip>
              {r.hit.protein && <Chip tone="warn" title="Найден по белку: ген — гомолог записи базы">по белку</Chip>}
              {r.hit.missing > 0
                ? <Chip tone="warn" title="Легла только часть элемента">кусок {fmt(((whole - r.hit.missing) / Math.max(whole, 1)) * 100, 0)}%</Chip>
                : r.hit.gapped ? <Chip tone="warn" title="Элемент лёг со вставкой или делецией">с пропусками</Chip> : null}
              <span className="grow" />
              <button className="pill sm" onClick={(e) => { e.preventDefault(); setSel({ start: r.hit.start, end: (r.hit.start + r.hit.length) % Math.max(n, 1) }) }}>Показать</button>
            </label>
          )
        }))}
    </Card>
  )
}

// MARK: Compare with another sequence

interface Block { kind: string; a: number; b: number; first: number[]; second: number[] }
interface Pair { blocks: Block[]; matches: number; length: number; flipped: boolean }

function CompareCard({ d }: { d: Doc }) {
  const [p, setP] = usePanel(d.id, 'compare', () => ({ other: null as Picked | null, result: null as Pair | null, note: null as string | null }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  const go = () => run(async () => {
    if (!p.other) return
    const defaults = await rpc<any>('app.defaults')
    const result = await rpc<Pair | null>('compare.align', [d.record.bases, p.other.record.bases, defaults.cloneCompare.maxLength], 'Сравниваю последовательности')
    setP({ result, note: result ? null : `последовательности слишком длинные для полного сравнения (до ${fmtInt(defaults.cloneCompare.maxLength)} п.н. каждая)` })
  })
  const differences = (p.result?.blocks ?? []).filter((b) => b.kind !== 'совпадение')
  const short = (b: number[]) => { const s = text(b); return s.length <= 24 ? s : `${s.slice(0, 12)}…${s.slice(-8)} (${b.length})` }
  return (
    <Card title="Сравнение с другой последовательностью" icon={ArrowLeftRight} actions={
      <button className="pill accent sm" disabled={!p.other || busy} onClick={go}><Equal size={13} />Сравнить</button>
    }>
      <div className="small muted">Выравнивает эту молекулу с выбранной целиком и показывает все отличия: замены, вставки и делеции.</div>
      <div className="row wrap">
        <Field label="С чем"><MoleculePicker value={p.other} onChange={(other) => setP({ other, result: null })} exclude={d.id} width={300} /></Field>
      </div>
      <ErrorNote error={error} />
      <Notes items={[p.note]} />
      {busy && <Wait text="Сравниваю последовательности" inline />}
      {p.result && !busy && (
        <>
          <div className="stats">
            <Stat label="Совпадение" value={fmt(p.result.length ? (p.result.matches / p.result.length) * 100 : 0, 2)} unit="%" />
            <Stat label="Длина выравнивания" value={fmtInt(p.result.length)} unit="п.н." />
            <Stat label="Отличий" value={fmtInt(differences.length)} tone={differences.length ? 'warn' : 'ok'} />
            {p.result.flipped && <Stat label="Вторая молекула" value="обратный комплемент" wide />}
          </div>
          {differences.length === 0
            ? <div className="small success-text">Последовательности совпадают полностью.</div>
            : (
              <>
                {differences.slice(0, 200).map((b, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone={b.kind === 'замена' ? 'warn' : 'bad'}>{b.kind}</Chip>
                    <span className="mono small num" style={{ width: 80 }}>{fmtInt(b.a + 1)}</span>
                    <span className="mono small num muted" style={{ width: 80 }}>{fmtInt(b.b + 1)}</span>
                    <span className="mono small ellipsis grow">
                      <span className="muted">{b.first.length ? short(b.first) : '—'}</span> → {b.second.length ? short(b.second) : '—'}
                    </span>
                    <button className="pill sm" onClick={() => setSel({ start: Math.min(b.a, Math.max(n - 1, 0)), end: Math.min(b.a + Math.max(b.first.length, 1), n) })}>Показать</button>
                  </div>
                ))}
                {differences.length > 200 && <div className="small muted">Показаны первые 200 отличий из {fmtInt(differences.length)}.</div>}
              </>
            )}
        </>
      )}
    </Card>
  )
}

// MARK: Calculators

const keep = (k: string, v: number | boolean) => localStorage.setItem(`gc.calc.${k}`, JSON.stringify(v))
const load = (k: string, fallback: number | boolean) => { try { const v = localStorage.getItem(`gc.calc.${k}`); return v === null ? fallback : JSON.parse(v) } catch { return fallback } }

interface CalcOut { pmol: number; copies: number; insert: number; insertPmol: number; take: number | null; resuspend: number | null; concentration: number; purity: string }

function CalcCard({ d }: { d: Doc }) {
  const n = d.record.bases.length
  const [v, setV] = useState(() => ({
    nanograms: load('ng', 1000) as number, length: load('length', 0) as number, doubleStranded: load('ds', true) as boolean,
    vectorNanograms: load('vectorNg', 50) as number, vectorLength: load('vectorLength', 3000) as number,
    insertLength: load('insertLength', 800) as number, ratio: load('ratio', 3) as number,
    stock: load('stock', 100) as number, final: load('final', 10) as number, volume: load('volume', 20) as number,
    nanomoles: load('nmol', 25) as number, a260: load('a260', 0.2) as number, a280: load('a280', 0.11) as number, dilution: load('dilution', 10) as number,
  }))
  const set = (patch: Partial<typeof v>) => { for (const [k, x] of Object.entries(patch)) keep({ nanograms: 'ng', length: 'length', doubleStranded: 'ds', vectorNanograms: 'vectorNg', vectorLength: 'vectorLength', insertLength: 'insertLength', ratio: 'ratio', stock: 'stock', final: 'final', volume: 'volume', nanomoles: 'nmol', a260: 'a260', a280: 'a280', dilution: 'dilution' }[k] ?? k, x as number); setV({ ...v, ...patch }) }
  const [out, setOut] = useState<CalcOut | null>(null)
  const used = v.length > 0 ? Math.round(v.length) : n
  const factor = v.doubleStranded ? 50 : 33
  // Every number comes from the core, so the interface never computes one of its own.
  useEffect(() => {
    let alive = true
    batch<any>([
      ['labMath.picomoles', [v.nanograms, used, v.doubleStranded]],
      ['labMath.copies', [v.nanograms, used, v.doubleStranded]],
      ['labMath.insertMass', [v.vectorNanograms, Math.round(v.vectorLength), Math.round(v.insertLength), v.ratio]],
      ['labMath.takeVolume', [v.stock, v.final, v.volume]],
      ['labMath.resuspend', [v.nanomoles, v.stock]],
      ['labMath.concentration', [v.a260, factor, v.dilution]],
      ['labMath.purityNote', [v.a280 > 0 ? v.a260 / v.a280 : 0]],
    ]).then(async (r) => {
      if (!alive) return
      const insert = (r[2] as number) ?? 0
      const insertPmol = await rpc<number>('labMath.picomoles', [insert, Math.round(v.insertLength), true])
      if (alive) setOut({ pmol: r[0] as number, copies: r[1] as number, insert, insertPmol, take: r[3] as number | null, resuspend: r[4] as number | null, concentration: r[5] as number, purity: (r[6] as string) ?? '' })
    }).catch(() => {})
    return () => { alive = false }
  }, [JSON.stringify(v), used, factor])
  return (
    <Card title="Расчёты" icon={Calculator}>
      <div className="small bold">Масса ↔ количество</div>
      <div className="row wrap">
        <Num label="Масса" value={v.nanograms} onChange={(nanograms) => set({ nanograms })} unit="нг" step={10} min={0} width={90} />
        <Num label={v.length === 0 ? 'Длина (этой молекулы)' : 'Длина'} value={v.length} onChange={(length) => set({ length })} unit={v.doubleStranded ? 'п.н.' : 'нт'} step={100} min={0} width={90} />
        <Switch checked={v.doubleStranded} onChange={(doubleStranded) => set({ doubleStranded })} label="Двуцепочечная" />
        <span className="grow" />
        <Stat label="Количество" value={fmt(out?.pmol, 3)} unit="пмоль" />
        <Stat label="Молекул" value={copiesOf(out?.copies ?? 0, fmt)} />
      </div>
      {v.length === 0 && <div className="tiny muted">Длина не задана: считаем по открытой молекуле «{d.record.name}», {fmtInt(n)} {v.doubleStranded ? 'п.н.' : 'нт'}.</div>}
      <div className="small bold">Сколько вставки взять к вектору</div>
      <div className="row wrap">
        <Num label="Вектор" value={v.vectorNanograms} onChange={(vectorNanograms) => set({ vectorNanograms })} unit="нг" step={10} min={0} width={80} />
        <Num label="Длина вектора" value={v.vectorLength} onChange={(vectorLength) => set({ vectorLength })} unit="п.н." step={100} min={1} width={90} />
        <Num label="Длина вставки" value={v.insertLength} onChange={(insertLength) => set({ insertLength })} unit="п.н." step={100} min={1} width={90} />
        <Num label="Вставка : вектор" value={v.ratio} onChange={(ratio) => set({ ratio })} step={0.5} min={0.1} width={70} />
        <span className="grow" />
        <Stat label="Вставки" value={fmt(out?.insert, 1)} unit="нг" />
        <Stat label="В пикомолях" value={fmt(out?.insertPmol, 3)} />
      </div>
      <div className="tiny muted">Молярное соотношение {fmt(v.ratio, 1)}:1. Для тупых концов берут 1:1, для липких — 3:1.</div>
      <div className="small bold">Разведение и растворение</div>
      <div className="row wrap">
        <Num label="Исходная" value={v.stock} onChange={(stock) => set({ stock })} unit="мкМ" step={10} min={0} width={80} />
        <Num label="Нужна" value={v.final} onChange={(final) => set({ final })} unit="мкМ" step={1} min={0} width={80} />
        <Num label="Объём" value={v.volume} onChange={(volume) => set({ volume })} unit="мкл" step={5} min={0} width={80} />
        <span className="grow" />
        {out?.take == null
          ? <div className="small danger-text">нужная концентрация выше исходной</div>
          : <>
            <Stat label="Взять" value={fmt(out.take, 2)} unit="мкл" />
            <Stat label="Добавить буфера" value={fmt(v.volume - out.take, 2)} unit="мкл" />
          </>}
      </div>
      <div className="row wrap">
        <Num label="Сухой олигонуклеотид" value={v.nanomoles} onChange={(nanomoles) => set({ nanomoles })} unit="нмоль" step={5} min={0} width={90} />
        <span className="grow" />
        {out?.resuspend != null && <Stat label={`Буфера до ${fmt(v.stock, 0)} мкМ`} value={fmt(out.resuspend, 0)} unit="мкл" />}
      </div>
      <div className="small bold">Концентрация по поглощению</div>
      <div className="row wrap">
        <Num label="A₂₆₀" value={v.a260} onChange={(a260) => set({ a260 })} step={0.05} min={0} width={80} />
        <Num label="A₂₈₀" value={v.a280} onChange={(a280) => set({ a280 })} step={0.05} min={0} width={80} />
        <Num label="Разведение" value={v.dilution} onChange={(dilution) => set({ dilution })} unit="раз" step={1} min={1} width={80} />
        <span className="grow" />
        <Stat label="Концентрация" value={fmt(out?.concentration, 1)} unit="нг/мкл" />
        {v.a280 > 0 && <Stat label="260/280" value={fmt(v.a260 / v.a280, 2)} help={out?.purity} />}
      </div>
      <div className="tiny muted">
        Коэффициент {factor} нг/мкл на единицу A₂₆₀ — для {v.doubleStranded ? 'двуцепочечной' : 'одноцепочечной'} ДНК.
        {out?.purity ? ` Чистота: ${out.purity}` : ''}
        <Help>Все числа считает ядро GCLab (labMath), интерфейс ничего не пересчитывает.</Help>
      </div>
    </Card>
  )
}
