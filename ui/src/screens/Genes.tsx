// Genes and protein tab: open reading frames, bacterial gene prediction, protein properties and codon optimisation.
// Frames, scores, masses and the rewritten sequence are the core's; this file only lays them out.

import { useEffect, useMemo, useState } from 'react'
import { ArrowLeft, ArrowRight, Atom, BadgeCheck, BarChart3, Copy, Droplet, Info, ListFilter, Scissors, Search, ShieldCheck, SlidersHorizontal, Wand2, Waves } from 'lucide-react'
import { copyText, rpc } from '../lib/api'
import { createSequence, edit, fail, selectedBases, setGroup, setOrf, setSel, setView, toast, useApp, usePanel, type Doc } from '../lib/store'
import type { Feature, Orf, SeqRecord } from '../lib/types'
import { featureLength, featureName, fmt, fmtInt, newId, plural, rangeText, text } from '../lib/seq'
import { Card, Chip, Empty, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, recordOf, useCodes, useEnzymes, useOnce, useRun } from '../components/tools'
import { menu } from '../components/dialogs'

type Group = 'orfs' | 'genes' | 'protein' | 'codons'
const GROUPS: { id: Group; label: string }[] = [{ id: 'orfs', label: 'ORF' }, { id: 'genes', label: 'Поиск генов' }, { id: 'protein', label: 'Свойства белка' }, { id: 'codons', label: 'Кодоны' }]

export function GenesTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.genes as Group) ?? 'orfs')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('genes', g)} />
      {group === 'orfs' ? <OrfPanel d={d} /> : group === 'genes' ? <GeneFinderPanel d={d} /> : group === 'protein' ? <ProteinPanel d={d} /> : <CodonPanel d={d} />}
    </>
  )
}

// MARK: Shared pieces

const frameText = (o: Orf) => (o.frame > 0 ? `+${o.frame}` : `${o.frame}`)
function FrameChip({ o }: { o: Orf }) {
  return <Chip tone={o.strand > 0 ? 'accent' : 'warn'}>{o.strand > 0 ? <ArrowRight size={12} /> : <ArrowLeft size={12} />}{frameText(o)}</Chip>
}
const selectOrf = (d: Doc, o: Orf) => setSel({ start: o.start, end: o.end <= o.start ? o.end + d.record.bases.length : o.end })

/** A CDS over a frame: one stretch, or two across the origin; /translation is the core's reading of it. */
async function addCds(d: Doc, o: Orf, prefix: string, code: number, note?: string) {
  const n = d.record.bases.length
  let segments = o.end > o.start ? [{ start: o.start, end: o.end, strand: o.strand }] : [{ start: o.start, end: n, strand: o.strand }, { start: 0, end: o.end, strand: o.strand }]
  if (o.strand < 0) segments = segments.reverse()
  const index = d.record.features.filter((f) => f.type === 'CDS' && featureName(f).startsWith(prefix)).length + 1
  const label = `${prefix.trim()} ${index}`
  const qualifiers = [{ key: 'label', value: label }, { key: 'codon_start', value: '1' }]
  if (code !== 1) qualifiers.push({ key: 'transl_table', value: String(code) })
  if (note) qualifiers.push({ key: 'note', value: note })
  const f: Feature = { id: newId(), type: 'CDS', segments, qualifiers }
  try {
    const tr = await rpc<Record<string, [number, string][]>>('app.translations', [{ ...d.record, features: [f] }])
    const protein = (tr[f.id] ?? []).map((x) => x[1]).filter((a) => a !== '*').join('')
    f.qualifiers = [...qualifiers, { key: 'translation', value: protein }]
    edit(d.id, 'Новый CDS', { ...d.record, features: [...d.record.features, f] }, undefined, f.id)
    toast(`Добавлен CDS «${label}»`, 'ok')
  } catch (e) { fail(e) }
}

function CodeSelect({ value, onChange, width = 240 }: { value: number; onChange: (v: number) => void; width?: number }) {
  const codes = useCodes()
  const items = codes.length ? codes.map((c) => ({ id: c.id, label: `${c.id}. ${c.name}` })) : [{ id: value, label: String(value) }]
  return <Select value={value} onChange={onChange} items={items} width={width} />
}

// MARK: ORF

function OrfPanel({ d }: { d: Doc }) {
  const orf = useApp((s) => s.orf)!
  const onMap = useApp((s) => s.view.orfs)
  const [picked, setPicked] = useState<string | null>(null)
  const orfs = d.orfs ?? []
  const longest = Math.max(1, ...orfs.map((o) => o.length))
  const set = (patch: Record<string, unknown>) => setOrf({ ...orf, ...patch })
  const n = d.record.bases.length
  return (
    <div className="tool">
      <Card title="Открытые рамки считывания" icon={ArrowRight} actions={<Chip tone="accent">{orfs.length} ORF</Chip>}>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="Не короче" value={Math.round(orf.minLength / 3)} onChange={(v) => set({ minLength: Math.max(30, Math.min(6000, Math.round(v) * 3)) })} unit="а.к." step={10} min={10} max={2000} />
          <span className="numline"><span className="muted">Код</span><CodeSelect value={orf.code} onChange={(code) => set({ code })} /></span>
          <Switch checked={orf.allowAlternativeStarts} onChange={(allowAlternativeStarts) => set({ allowAlternativeStarts })} label="Альтернативные старты (GTG, TTG…)" />
          <Switch checked={orf.allowNested} onChange={(allowNested) => set({ allowNested })} label="Вложенные рамки" title="Все старты до одного стоп-кодона" />
          <span className="grow" />
          <Switch checked={onMap} onChange={(orfs) => setView({ orfs })} label="На карте" title="Показывать рамки на карте молекулы" />
        </div>
      </Card>
      {d.analyzing && !d.orfs && <Wait text="Ищу открытые рамки" inline />}
      {!d.analyzing && orfs.length === 0 && <Empty icon={ArrowRight} title="Рамок нет" text="Уменьшите минимальную длину или разрешите альтернативные старты." />}
      {orfs.map((o) => {
        const id = `${o.strand}|${o.start}|${o.end}`
        return (
          <div key={id} className={`assay ${picked === id ? 'on' : ''}`} style={{ flexDirection: 'row', alignItems: 'center', gap: 12 }} onClick={() => { setPicked(id); selectOrf(d, o) }}>
            <span style={{ width: 64 }}><FrameChip o={o} /></span>
            <div className="col grow" style={{ gap: 4, minWidth: 120 }}>
              <span className="num">{rangeText(o.start, o.end, n)}</span>
              <div style={{ height: 4, borderRadius: 2, width: `${Math.max(1, (o.length / longest) * 100)}%`, background: o.strand > 0 ? 'var(--accent)' : 'var(--warm)', opacity: 0.55 }} />
            </div>
            <Stat label="Длина" value={fmtInt(o.length)} unit="п.н." />
            <Stat label="Белок" value={fmtInt(Math.floor(o.length / 3) - (orf.includeStop ? 1 : 0))} unit="а.к." />
            <button className="pill sm" title="Добавить признак CDS с трансляцией" onClick={(e) => { e.stopPropagation(); void addCds(d, o, 'ORF', orf.code) }}>Создать CDS</button>
          </div>
        )
      })}
    </div>
  )
}

// MARK: Gene finder

interface RbsSite { start: number; end: number; paired: number; spacer: number; score: number; strand: number }
interface GeneStart { orf: Orf; startCodon: string; coding: number; rbs: number; score: number; site: RbsSite | null }
interface Gene { best: GeneStart; alternatives: GeneStart[]; inTrainingSet: boolean; overlaps: string[] }
interface Model { order: number; trainingORFs: Orf[]; trainingBases: number }
interface Prediction { model: Model; genes: Gene[]; rejected: Gene[] }
interface Shortfall { moleculeLength: number; trainingORFs: Orf[]; trainingBases: number; requiredBases: number }
interface Outcome { predicted?: { _0: Prediction }; notEnoughData?: { _0: Shortfall } }
const orfId = (o: Orf) => `${o.strand}|${o.start}|${o.end}`

function GeneFinderPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const [p, setP] = usePanel(d.id, 'genes', () => ({
    cfg: structuredClone(defaults.geneFinder) as any, used: structuredClone(defaults.geneFinder) as any, outcome: null as Outcome | null,
    bases: '', circular: false, picked: null as string | null, show: false, rejected: false,
  }))
  const { busy, error, run } = useRun()
  const [since, setSince] = useState(0)
  const cfg = p.cfg
  const used = p.used
  const set = (patch: any) => setP({ cfg: { ...cfg, ...patch } })
  const n = d.record.bases.length
  // The result belongs to the molecule's coordinates: after an edit of the sequence it is no longer shown.
  const fresh = p.outcome && p.bases === d.record.bases && p.circular === d.record.circular
  const prediction = fresh ? p.outcome!.predicted?._0 ?? null : null
  const shortfall = fresh ? p.outcome!.notEnoughData?._0 ?? null : null
  const go = () => run(async () => {
    setSince(Date.now())
    const outcome = await rpc<Outcome>('genes.find', [d.record, cfg])
    setP({ outcome, used: cfg, bases: d.record.bases, circular: d.record.circular, picked: null })
  })
  const place = (o: Orf) => rangeText(o.start, o.end, n) + (o.strand > 0 ? ' (+)' : ' (−)')
  const lookup = useMemo(() => new Map((prediction?.genes ?? []).map((g) => [orfId(g.best.orf), g])), [prediction])
  const copyAll = async () => {
    if (!prediction) return
    const lines = ['№\tНачало\tКонец\tЦепь\tДлина, нт\tСтарт\tОценка, бит (не вероятность)\tКодирующий потенциал, бит\tШД: пар\tШД: до старта, нт\tШД: сила\tПерекрывается с']
    prediction.genes.forEach((g, i) => {
      const o = g.best.orf
      const site = g.best.site
      lines.push([
        i + 1, o.start + 1, o.end === 0 ? n : o.end, o.strand > 0 ? '+' : '-', o.length, g.best.startCodon, fmt(g.best.score, 2), fmt(g.best.coding, 2),
        site ? site.paired : '', site ? site.spacer : '', site ? fmt(g.best.rbs, 2) : '', g.overlaps.map((id) => lookup.get(id)).filter(Boolean).map((x) => place(x!.best.orf)).join('; '),
      ].join('\t'))
    })
    if (await copyText(lines.join('\n'))) toast('Таблица генов скопирована', 'ok')
  }
  const changed = JSON.stringify(used) !== JSON.stringify(cfg)
  const geneRow = (g: Gene, number: number, accepted: boolean) => {
    const o = g.best.orf
    const id = orfId(o)
    const others = g.overlaps.map((x) => lookup.get(x)).filter(Boolean).map((x) => place(x!.best.orf))
    const site = g.best.site
    return (
      <div key={`${accepted ? 'g' : 'r'}${id}`} className={`assay ${p.picked === id ? 'on' : ''}`} style={{ opacity: accepted ? 1 : 0.75 }} onClick={() => { setP({ picked: id }); selectOrf(d, o) }}>
        <div className="row wrap" style={{ gap: 12 }}>
          <span style={{ width: 64 }}><FrameChip o={o} /></span>
          <div className="col grow" style={{ gap: 3, minWidth: 180 }}>
            <div className="row" style={{ gap: 6 }}>{accepted && <span className="small muted bold">№ {number}</span>}<span className="num">{rangeText(o.start, o.end, n)}</span></div>
            <div className="row wrap" style={{ gap: 6 }}>
              <span className="small muted">{fmtInt(o.length)} нт · {fmtInt(Math.floor(o.length / 3) - 1)} а.к. · старт {g.best.startCodon}</span>
              {g.inTrainingSet && <Chip title={used.leaveOneOut ? 'Рамка входила в обучающий набор; оценена моделью, обученной без неё' : 'Рамка входила в обучающий набор и оценена моделью, обученной на ней же: оценка завышена'}>в обучении</Chip>}
              {!accepted && <Chip tone="warn">ниже порога</Chip>}
            </div>
          </div>
          <Stat label="Оценка, бит" value={fmt(g.best.score, 1)} help="Логарифм отношения правдоподобия, а не вероятность." />
          <Stat label="Кодир. потенциал" value={fmt(g.best.coding, 1)} unit="бит" />
          <Stat label="Шайн — Дальгарно" value={site ? fmt(g.best.rbs, 2) : 'не найден'}
            help={<>{site ? `${site.paired} пар подряд · ${site.spacer} нт до старта. ` : 'Перед этим стартом участка нет. '}Сила сигнала: число пар с 3'-концом 16S рРНК, умноженное на множитель расстояния до старта. Это счёт пар, а не энергия дуплекса. В общую оценку входит с весом {fmt(used.rbsWeight, 2)} бит на пару.</>} />
          {g.alternatives.length > 0 && (
            <button className="pill sm" title="Другие старты с тем же стоп-кодоном, по убыванию оценки; выбор выделяет рамку от этого старта"
              onClick={(e) => { e.stopPropagation(); menu(e.currentTarget, g.alternatives.map((s) => ({ label: `${s.startCodon} · ${rangeText(s.orf.start, s.orf.end, n)} · ${fmt(s.score, 1)} бит${s.site ? '' : ' · без участка ШД'}`, onClick: () => { setP({ picked: id }); selectOrf(d, s.orf) } }))) }}>
              Старты: ещё {g.alternatives.length}
            </button>
          )}
          <button className="pill sm" title="Добавить признак CDS с трансляцией по лучшему старту"
            onClick={(e) => { e.stopPropagation(); void addCds(d, o, 'ген ', used.code, `предсказан GCLab: оценка ${fmt(g.best.score, 1)} бит (логарифм отношения правдоподобия, не вероятность), старт ${g.best.startCodon}`) }}>Создать CDS</button>
        </div>
        {others.length > 0
          ? <Notes items={[`Перекрывается больше чем на ${used.maxOverlap} нт с ${plural(others.length, 'геном', 'генами', 'генами')} с более высокой оценкой: ${others.join(', ')}. Перекрытие не разрешается, а только отмечается: чаще всего это «теневая» рамка настоящего гена на другой цепи или в другой фазе.`]} />
          : g.overlaps.length > 0 && <Notes items={[`Перекрывается больше чем на ${used.maxOverlap} нт с ${plural(g.overlaps.length, 'геном', 'генами', 'генами')} с более высокой оценкой.`]} />}
      </div>
    )
  }
  return (
    <div className="tool">
      <Card title="Поиск генов бактерий" icon={Search} actions={<>
        {prediction && prediction.genes.length > 0 && <button className="pill sm" title="Таблица предсказанных генов в буфер обмена" onClick={copyAll}><Copy size={13} />Скопировать</button>}
        <button className="pill accent sm" disabled={busy || !n} onClick={go}><Search size={13} />{busy ? 'Ищу…' : 'Найти гены'}</button>
      </>}>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="Не короче" value={cfg.minLength} onChange={(v) => set({ minLength: Math.max(30, Math.min(6000, Math.round(v))) })} unit="нт" step={30} min={30} max={6000} help="Самая короткая рассматриваемая рамка, вместе со стоп-кодоном." />
          <Num label="Перекрытие до" value={cfg.maxOverlap} onChange={(v) => set({ maxOverlap: Math.max(0, Math.min(600, Math.round(v))) })} unit="нт" step={5} min={0} max={600} help="Перекрытие двух рамок, которое ещё считается обычным для соседних генов. Перекрывающиеся сильнее не берутся в обучение вместе, а среди предсказанных отмечаются." />
          <Num label="Порядок до" value={cfg.maxOrder} onChange={(v) => set({ maxOrder: Math.max(0, Math.min(6, Math.round(v))) })} min={0} max={6} width={52} help="Наибольший порядок марковской модели: сколько предыдущих оснований в контексте. Если данных мало, порядок понижается." />
          <span className="numline"><span className="muted">Код</span><CodeSelect value={cfg.code} onChange={(code) => set({ code })} /></span>
          <button className="pill sm" onClick={() => setP({ show: !p.show })}><ListFilter size={13} />Параметры</button>
        </div>
        {p.show && (
          <div className="col" style={{ gap: 10 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Рамка для обучения от" value={cfg.trainingMinLength} onChange={(v) => set({ trainingMinLength: Math.max(30, Math.round(v)) })} unit="нт" step={30} min={30} width={72} />
              <Num label="Обучающих данных от" value={cfg.minTrainingBases} onChange={(v) => set({ minTrainingBases: Math.max(0, Math.round(v)) })} unit="нт" step={100} min={0} width={72} help="Сколько нуклеотидов длинных рамок нужно, чтобы вообще обучать модель; если меньше, оценок не будет." />
              <Num label="Наблюдений на контекст от" value={cfg.minObservationsPerContext} onChange={(v) => set({ minObservationsPerContext: Math.max(1, Math.round(v)) })} min={1} help="Если данных на один контекст в среднем меньше, порядок модели понижается." />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Пар в участке ШД от" value={cfg.minPaired} onChange={(v) => set({ minPaired: Math.max(1, Math.round(v)) })} min={1} width={52} help={`Самый короткий непрерывный ряд пар с 3'-концом 16S рРНК (${cfg.antiSD}), который считается участком Шайна — Дальгарно.`} />
              <Num label="Вес участка ШД" value={cfg.rbsWeight} onChange={(rbsWeight) => set({ rbsWeight })} unit="бит/пару" step={0.5} help="Задаёт только масштаб и ни по каким данным не подбирался." />
              <Num label="Вес кодир. потенциала" value={cfg.codingWeight} onChange={(codingWeight) => set({ codingWeight })} step={0.1} />
              <Num label="Порог оценки" value={cfg.minScore} onChange={(minScore) => set({ minScore })} unit="бит" step={1} help="Рамка считается предсказанным геном, если её общая оценка больше порога. Ноль: кодирующая модель и фон объясняют рамку одинаково." />
            </div>
            <Switch checked={cfg.leaveOneOut} onChange={(leaveOneOut) => set({ leaveOneOut })} label="Рамку из обучающего набора оценивать моделью, обученной без неё" title="Без этого модель оценивает то, на чём сама обучена, и оценка завышена" />
            <Switch checked={cfg.resolveOverlaps} onChange={(resolveOverlaps) => set({ resolveOverlaps })} label="Разбирать перекрытия и теневые рамки" title="Из перекрывающихся рамок в генах остаётся одна; рамки, на участке которых другая рамка кодирует лучше, уходят в отклонённые. На GC-богатых геномах обучение берёт только рамки с самым GC-богатым третьим положением кодона. Выключено: прежний список всех кандидатов с пометкой перекрытий." />
            <div className="row">
              <span className="small muted grow">Участок Шайна — Дальгарно ищется на расстоянии {cfg.spacerBestMin}–{cfg.spacerBestMax} нт до старта (допуск ±{cfg.spacerTolerance}); старты: {cfg.startCodons?.length ? cfg.startCodons.join(', ') : 'все старты кода'}. Все числа здесь: настройки этого модуля, опубликованных констант среди них нет.</span>
              <button className="pill sm" onClick={() => setP({ cfg: structuredClone(defaults.geneFinder) })}>Сбросить</button>
            </div>
          </div>
        )}
        <div className="notes muted" style={{ flexDirection: 'row', gap: 8 }}>
          <Info size={14} style={{ flex: 'none', marginTop: 2 }} />
          <div>
            <div>Оценка в битах: это логарифм отношения правдоподобия «кодирующая модель / фон», а не вероятность гена и не p-значение. На размеченных геномах она не калибрована.</div>
            <div>Модель: марковская цепь одного фиксированного порядка с периодом 3, а не интерполированная, как в Glimmer. Перекрытия генов не разрешаются, а только отмечаются. На плазмиде обучающих данных мало, и её гены часто взяты из разных организмов: там оценка заметно слабее, чем на целом геноме.</div>
          </div>
        </div>
        <ErrorNote error={error} />
        {busy && <Wait text="Обучаю модель и оцениваю рамки" since={since} inline />}
      </Card>
      {!busy && !prediction && !shortfall && <Empty icon={Search} title="Гены не искались" text="Нажмите «Найти гены». Модель обучается на длинных рамках самой молекулы и оценивает каждую открытую рамку: похожа она на ген или возникла случайно." />}
      {shortfall && (
        <Card title="Мало данных для обучения" icon={Info}>
          <Notes items={[`Обучить модель не на чем: в длинных рамках молекулы нашлось ${plural(shortfall.trainingBases, 'нуклеотид', 'нуклеотида', 'нуклеотидов')}, а нужно не меньше ${shortfall.requiredBases}. Оценка кодирующего потенциала не выполнялась.`]} />
          <div className="small muted">Годных для обучения рамок (не короче {used.trainingMinLength} нт): {shortfall.trainingORFs.length}. Пороги можно снизить в параметрах, но модель, обученная на малом числе рамок, оценивает хуже. Участки Шайна — Дальгарно от обучения не зависят, но без кодирующего потенциала эта панель генов не предсказывает.</div>
          {shortfall.trainingORFs.map((o) => (
            <div key={orfId(o)} className="frag-row">
              <FrameChip o={o} />
              <span className="num">{rangeText(o.start, o.end, n)}</span>
              <span className="small muted grow">{fmtInt(o.length)} нт</span>
              <button className="pill sm" onClick={() => selectOrf(d, o)}>Выделить</button>
            </div>
          ))}
        </Card>
      )}
      {prediction && (
        <>
          <div className="col" style={{ gap: 4 }}>
            <div className="row wrap" style={{ gap: 8 }}>
              <span className="small muted grow">Марковская модель порядка {prediction.model.order} с периодом 3, обучена на {plural(prediction.model.trainingORFs.length, 'рамке', 'рамках', 'рамках')} ({plural(prediction.model.trainingBases, 'нуклеотид', 'нуклеотида', 'нуклеотидов')}). Фон: вся молекула по обеим цепям.</span>
              <Chip tone="accent">{plural(prediction.genes.length, 'ген', 'гена', 'генов')}</Chip>
              {prediction.rejected.length > 0 && <Switch checked={p.rejected} onChange={(rejected) => setP({ rejected })} label={`Отклонённые (${prediction.rejected.length})`} title="Показывать рамки с оценкой не выше порога" />}
            </div>
            {prediction.model.order < used.maxOrder && <div className="small warm-text">Порядок модели понижен с {used.maxOrder} до {prediction.model.order}: обучающих данных для более высокого порядка мало.</div>}
            <Notes items={[
              !used.leaveOneOut ? 'Рамки из обучающего набора оценены моделью, обученной на них же: их оценка завышена.' : null,
              changed ? 'Настройки изменены после поиска: список получен с прежними. Нажмите «Найти гены» ещё раз.' : null,
            ]} />
          </div>
          {prediction.genes.map((g, i) => geneRow(g, i + 1, true))}
          {prediction.genes.length === 0 && !(p.rejected && prediction.rejected.length > 0) && <Empty icon={Search} title="Генов не предсказано" text="Ни одна рамка не набрала оценку выше порога. Уменьшите минимальную длину или посмотрите отклонённые рамки." />}
          {p.rejected && prediction.rejected.length > 0 && (
            <>
              <div className="small muted bold" style={{ marginTop: 6 }}>Рамки с оценкой не выше порога ({fmt(used.minScore, 2)} бит), вероятно случайные</div>
              {prediction.rejected.map((g) => geneRow(g, 0, false))}
            </>
          )}
        </>
      )}
    </div>
  )
}

// MARK: The stretch a protein or codon tool works on: the selection or a CDS-like feature

type Source = 'selection' | string
const isCoding = (f: Feature) => f.type === 'CDS' || f.type === 'gene' || f.type === 'mRNA'
function hasSel(d: Doc) { return !!d.sel && d.sel.start !== d.sel.end }
function selText(d: Doc): string {
  if (!d.sel) return ''
  const n = d.record.bases.length
  const len = d.sel.end - d.sel.start
  return `${fmtInt(d.sel.start + 1)}..${fmtInt(d.sel.end > n ? d.sel.end - n : d.sel.end)} (${fmtInt(len)} п.н.)`
}
/** The picker of the source; falls back to the first CDS when nothing is selected. */
function useSource(d: Doc, key: string): [Source | null, (s: Source) => void, { id: Source; label: string }[]] {
  const [p, setP] = usePanel(d.id, key, () => ({ source: null as Source | null }))
  const feats = d.record.features.filter(isCoding)
  const items: { id: Source; label: string }[] = []
  if (hasSel(d)) items.push({ id: 'selection', label: `выделенный участок (${selText(d)})` })
  for (const f of feats) items.push({ id: f.id, label: `${featureName(f)} · ${f.type} · ${fmtInt(featureLength(f))} нт` })
  const valid = p.source && items.some((x) => x.id === p.source)
  const source = valid ? p.source : (items[0]?.id ?? null)
  return [source, (s) => setP({ source: s }), items]
}
/** The selection as a one-strand CDS feature (two segments across the origin). */
function selectionFeature(d: Doc): Feature | null {
  if (!hasSel(d)) return null
  const n = d.record.bases.length
  const s = d.sel!
  const segments = s.end <= n ? [{ start: s.start, end: s.end, strand: 1 }] : [{ start: s.start, end: n, strand: 1 }, { start: 0, end: s.end - n, strand: 1 }]
  return { id: newId(), type: 'CDS', segments, qualifiers: [] }
}

// MARK: Protein

interface Composition { code: string; letter: number; count: number; fraction: number }
interface Properties {
  length: number; unknown: number; averageMass: number; monoisotopicMass: number; formula: { c: number; h: number; n: number; o: number; s: number; se: number }
  isoelectricPoint: number; chargeAtNeutral: number; negative: number; positive: number; extinctionReduced: number; extinctionOxidized: number
  absorbanceReduced: number; absorbanceOxidized: number; gravy: number; aliphaticIndex: number; composition: Composition[]; sequence: string
}
interface CdsProtein { protein: string; geneticCode: number; codonStart: number; terminated: boolean; internalStops: number; matchesAnnotation: boolean | null; properties: Properties | null }
interface HydroPoint { position: number; value: number }
interface PolicyOption { key: string; default: string; variants: { value: string; note: string; reference: string | null }[] }

function formulaText(f: Properties['formula']): string {
  return ([['C', f.c], ['H', f.h], ['N', f.n], ['O', f.o], ['S', f.s], ['Se', f.se]] as [string, number][]).filter((x) => x[1] > 0).map((x) => `${x[0]}${x[1]}`).join('')
}

function ProteinPanel({ d }: { d: Doc }) {
  const [source, setSource, items] = useSource(d, 'protein.source')
  const codes = useCodes()
  const [cds, setCds] = useState<CdsProtein | null>(null)
  const [error, setError] = useState<string | null>(null)
  const [p, setP] = usePanel(d.id, 'protein', () => ({ window: 9, a280: 1, oxidized: false }))
  const [profile, setProfile] = useState<HydroPoint[]>([])
  const [rule, setRule] = useState(0)
  const selKey = source === 'selection' ? `${d.sel?.start}:${d.sel?.end}` : ''
  useEffect(() => {
    let alive = true
    const f = source === 'selection' ? selectionFeature(d) : d.record.features.find((x) => x.id === source) ?? null
    if (!f) { setCds(null); return }
    rpc<CdsProtein>('protein.cdsProtein', [f, d.record]).then((c) => { if (alive) { setCds(c); setError(null) } }).catch((e) => { if (alive) { setCds(null); setError(String(e?.message ?? e)) } })
    return () => { alive = false }
  }, [source, selKey, d.record, rule])
  const props = cds?.properties ?? null
  useEffect(() => {
    let alive = true
    if (!props) { setProfile([]); return }
    rpc<HydroPoint[]>('protein.hydropathyProfile', [props.sequence, Math.max(1, Math.round(p.window))]).then((h) => { if (alive) setProfile(h) }).catch(() => { if (alive) setProfile([]) })
    return () => { alive = false }
  }, [props?.sequence, p.window, rule])
  const known = props ? props.length - props.unknown : 0
  const absorbance = props ? (p.oxidized ? props.absorbanceOxidized : props.absorbanceReduced) : 0
  const extinction = props ? (p.oxidized ? props.extinctionOxidized : props.extinctionReduced) : 0
  const rare = !!props?.composition.some((c) => (c.code === 'Sec' || c.code === 'Pyl') && c.count > 0)
  return (
    <div className="tool">
      <Card title="Что считаем" icon={Scissors}>
        {items.length > 0
          ? <span className="numline"><span className="muted">Источник</span><Select value={source ?? ''} onChange={setSource} items={items} width={520} /></span>
          : <div className="muted">Выберите признак CDS или выделите участок последовательности.</div>}
        <div className="small muted">Расчёт идёт по одной цепи как записана: отщепление N-концевого Met, модификации и простетические группы не учитываются; pI приблизителен для нативного белка.</div>
        <ErrorNote error={error} />
      </Card>
      {cds && (
        <Card title="Трансляция" icon={ArrowRight} actions={<CopyButton text={cds.protein} label="Белок" title="Скопировать белок" />}>
          <div className="stats">
            <Stat label="Длина" value={fmtInt(cds.protein.length)} unit="а.к." />
            <Stat label="Код" wide value={`${cds.geneticCode}. ${codes.find((c) => c.id === cds.geneticCode)?.name ?? ''}`} />
            <Stat label="Рамка" value={`codon_start ${cds.codonStart}`} />
            <Stat label="Стоп" value={cds.terminated ? 'есть' : 'нет'} tone={cds.terminated ? undefined : 'warn'} />
          </div>
          {cds.matchesAnnotation === true && <div className="row small success-text" style={{ gap: 6 }}><BadgeCheck size={14} />Белок совпал с /translation</div>}
          {cds.matchesAnnotation === null && source !== 'selection' && <div className="small muted">У признака нет /translation: сверять не с чем.</div>}
          <Notes items={[
            cds.matchesAnnotation === false ? 'Белок из CDS не совпал с квалификатором /translation: проверьте рамку, код или /transl_except.' : null,
            cds.internalStops > 0 ? `В рамке ${plural(cds.internalStops, 'внутренний стоп-кодон', 'внутренних стоп-кодона', 'внутренних стоп-кодонов')}: это не целый CDS.` : null,
            !cds.terminated ? 'Рамка не заканчивается стоп-кодоном: возможно, участок обрезан.' : null,
          ]} />
          <div className="seqbox" style={{ maxHeight: 96, overflow: 'auto' }}>{cds.protein}</div>
        </Card>
      )}
      {cds && !props && <Card title="Белок" icon={Atom}><div className="muted">В рамке нет ни одной распознанной аминокислоты: свойства посчитать не из чего.</div></Card>}
      {props && (
        <>
          <Card title="Свойства белка" icon={Atom} result>
            <div className="stats">
              <Stat label="Остатков" value={fmtInt(props.length)} help={props.unknown > 0 ? `Распознано ${fmtInt(known)}.` : undefined} />
              <Stat label="Масса средняя" value={fmt(props.averageMass, 1)} unit="Да" />
              <Stat label="Масса моноизотоп." value={fmt(props.monoisotopicMass, 1)} unit="Да" />
              <Stat label="Формула" wide value={<span className="selectable">{formulaText(props.formula)}</span>} />
              <Stat label="pI" value={fmt(props.isoelectricPoint, 2)} />
              <Stat label="Заряд при pH 7" value={fmt(props.chargeAtNeutral, 2)} />
              <Stat label="Кислых (D+E)" value={fmtInt(props.negative)} />
              <Stat label="Основных (R+K)" value={fmtInt(props.positive)} />
              <Stat label="ε восстановл." value={fmtInt(props.extinctionReduced)} unit="М⁻¹·см⁻¹" />
              <Stat label="ε окисленный" value={fmtInt(props.extinctionOxidized)} unit="М⁻¹·см⁻¹" help="Все цистеины в цистинах." />
              <Stat label="A280 (1 мг/мл), восст." value={fmt(props.absorbanceReduced, 3)} />
              <Stat label="A280 (1 мг/мл), окисл." value={fmt(props.absorbanceOxidized, 3)} />
              <Stat label="GRAVY" value={fmt(props.gravy, 3)} />
              <Stat label="Алифатический индекс" value={fmt(props.aliphaticIndex, 2)} />
            </div>
            <Notes items={[props.unknown > 0 ? `${plural(props.unknown, 'нераспознанный остаток', 'нераспознанных остатка', 'нераспознанных остатков')} (X, B, Z или внутренний стоп): в массу, заряд и индексы они не входят, масса занижена.` : null]} />
            {props.extinctionReduced === 0 && <div className="small muted">ε = 0: в белке нет Trp, Tyr и цистина, по A280 концентрацию не определить.</div>}
          </Card>
          <Card title="Концентрация по A280" icon={Droplet}>
            <div className="small muted">По коэффициенту из расчёта, без поправок. A280 из спектрофотометра (кювета 1 см).</div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="A280" value={p.a280} onChange={(a280) => setP({ a280 })} step={0.05} min={0} />
              <span className="numline"><span className="muted">Форма</span><Segmented value={p.oxidized ? 'ox' : 'red'} onChange={(v) => setP({ oxidized: v === 'ox' })} items={[{ id: 'red', label: 'восстановленный' }, { id: 'ox', label: 'окисленный (цистины)' }]} /></span>
            </div>
            {absorbance > 0 ? (
              <>
                <div className="stats">
                  <Stat label="Концентрация" value={fmt(p.a280 / absorbance, 3)} unit="мг/мл" />
                  <Stat label="Молярная" value={fmt(extinction > 0 ? (p.a280 / extinction) * 1_000_000 : 0, 2)} unit="мкМ" />
                </div>
                <div className="small muted">Для {p.oxidized ? 'окисленного' : 'восстановленного'} белка (ε = {fmtInt(extinction)} М⁻¹·см⁻¹).</div>
              </>
            ) : <Notes items={['Коэффициент экстинкции равен нулю: концентрацию по A280 посчитать нельзя, измерьте иначе (например, BCA).']} />}
          </Card>
          <Card title="Профиль гидропатии (Kyte & Doolittle)" icon={Waves}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Окно" value={p.window} onChange={(v) => setP({ window: Math.max(1, Math.min(99, Math.round(v))) })} unit="а.к." step={2} min={1} max={99} />
              <span className="grow" />
              <span className="small muted">выше нуля гидрофобно</span>
            </div>
            {rare && <RareHydropathy onChange={() => setRule((x) => x + 1)} />}
            {profile.length === 0
              ? <div className="muted">Окно длиннее цепи ({props.length} а.к.): профиль не строится.</div>
              : <HydropathyChart points={profile} length={props.length} />}
          </Card>
          <Card title="Аминокислотный состав" icon={BarChart3}>
            <div className="comp-grid">
              {props.composition.map((c) => (
                <div key={c.code} className="row small" style={{ gap: 6 }}>
                  <span className="mono muted" style={{ width: 64 }}>{c.code} ({String.fromCharCode(c.letter)})</span>
                  <span className="num bold" style={{ width: 36, textAlign: 'right' }}>{fmtInt(c.count)}</span>
                  <span className="num muted">{fmt(c.fraction * 100, 1)}%</span>
                </div>
              ))}
            </div>
            {props.unknown > 0 && <div className="small muted">Доли от распознанных остатков ({fmtInt(known)}); нераспознанных {fmtInt(props.unknown)}.</div>}
          </Card>
        </>
      )}
    </div>
  )
}

/** The rule for U and O in the Kyte–Doolittle scale: the core's policy, changed here as in the settings. */
function RareHydropathy({ onChange }: { onChange: () => void }) {
  const options = useOnce<PolicyOption[]>('policy.options')
  const [values, setValues] = useState<Record<string, unknown> | null>(null)
  useEffect(() => { rpc<Record<string, unknown>>('policy.get').then(setValues).catch(() => {}) }, [])
  const o = options?.find((x) => x.key === 'rareHydropathy')
  if (!o || !values) return null
  const labels: Record<string, string> = { derived: 'значения GCLab: −3,4 и −3,5', substitute: 'как C и K: 2,5 и −3,9', skip: 'не учитывать' }
  const set = async (value: string) => {
    const next = { ...values, rareHydropathy: value }
    try { await rpc('policy.set', [next]); localStorage.setItem('gc.policy', JSON.stringify(next)); setValues(next); onChange() } catch (e) { fail(e) }
  }
  return (
    <div className="col" style={{ gap: 6 }}>
      <span className="numline"><span className="muted">U и O (Sec, Pyl)</span><Select value={String(values.rareHydropathy ?? o.default)} onChange={set} items={o.variants.map((v) => ({ id: v.value, label: labels[v.value] ?? v.value }))} width={300} /></span>
      <div className="small muted">В шкале Кайта–Дулиттла U и O нет. Значения GCLab взяты по близким аминокислотам: селенол Sec при pH 7 ионизирован (pKa 5,24), поэтому U ближе к Asp и Glu; боковая цепь Pyl нейтральный амид, как у Gln и Asn.</div>
    </div>
  )
}

function HydropathyChart({ points, length }: { points: HydroPoint[]; length: number }) {
  const W = 1000, H = 180, padL = 40, padR = 12, padT = 10, padB = 30
  const maxAbs = Math.max(4.5, ...points.map((p) => Math.abs(p.value)))
  const lo = points[0]?.position ?? 0
  const hi = points[points.length - 1]?.position ?? Math.max(1, length - 1)
  const span = Math.max(1, hi - lo)
  const x = (pos: number) => padL + ((pos - lo) / span) * (W - padL - padR)
  const mid = padT + (H - padT - padB) / 2
  const y = (v: number) => mid - (v / maxAbs) * ((H - padT - padB) / 2)
  const path = points.map((p, i) => `${i ? 'L' : 'M'}${x(p.position).toFixed(1)} ${y(p.value).toFixed(1)}`).join(' ')
  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="chart" role="img" aria-label={`Профиль гидропатии, ${points.length} точек`} preserveAspectRatio="none" style={{ width: '100%', height: 180 }}>
      <line x1={padL} x2={W - padR} y1={y(0)} y2={y(0)} stroke="var(--border-strong, var(--border))" strokeDasharray="3 3" vectorEffect="non-scaling-stroke" />
      <path d={path} fill="none" stroke="var(--accent)" strokeWidth={1.8} strokeLinejoin="round" strokeLinecap="round" vectorEffect="non-scaling-stroke" />
      {[maxAbs, 0, -maxAbs].map((v) => <text key={v} x={padL - 6} y={y(v) + 3} textAnchor="end" className="chart-text">{fmt(v, 1)}</text>)}
      {[lo, (lo + hi) / 2, hi].map((pos, i) => <text key={i} x={x(pos)} y={H - padB + 13} textAnchor="middle" className="chart-text">{Math.floor(pos) + 1}</text>)}
      <text x={(padL + W - padR) / 2} y={H - 3} textAnchor="middle" className="chart-text">положение, а.к.</text>
    </svg>
  )
}

// MARK: Codons

interface Usage { id: string; name: string; taxid: number; cdsCount: number; codonCount: number; counts: Record<string, number> }
interface Problem { kind: { site?: { _0: string }; run?: { _0: number }; repeated?: unknown; windowGC?: { _0: number }; totalGC?: { _0: number } }; start: number; length: number }
interface Optimization { bases: number[] | string; protein: string; caiBefore: number | null; caiAfter: number | null; gcBefore: number; gcAfter: number; changed: number; codons: number; removed: Problem[]; problems: Problem[] }
const STYLES = ['Самый частый кодон', 'По частотам организма']

function problemText(p: Problem): string {
  const at = `${fmtInt(p.start + 1)}..${fmtInt(p.start + p.length)}`
  if (p.kind.site) return `участок ${p.kind.site._0} в ${at}`
  if (p.kind.run) return `${p.length} ${String.fromCharCode(p.kind.run._0)} подряд в ${at}`
  if (p.kind.windowGC) return `GC окна ${fmt(p.kind.windowGC._0, 1)}% в ${at}`
  if (p.kind.totalGC) return `GC всей последовательности ${fmt(p.kind.totalGC._0, 1)}%`
  return `повтор ${p.length} п.н. в ${at}`
}

function CodonPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const library = useOnce<[string, Usage[]]>('codon.library')
  const enzymes = useEnzymes()
  const [source, setSource, items] = useSource(d, 'codon.source')
  const base = defaults.codon as any
  const [p, setP] = usePanel(d.id, 'codon', () => ({
    organism: '', code: 0, style: base.style as string, minFraction: base.minFraction as number, useTotal: true, gcLow: base.gcRange?.[0] ?? 30, gcHigh: base.gcRange?.[1] ?? 70,
    useWindow: true, windowSize: base.windowSize as number, windowLow: base.windowGCRange?.[0] ?? 25, windowHigh: base.windowGCRange?.[1] ?? 75, maxRun: base.maxRun as number, maxRepeat: base.maxRepeat as number,
    result: null as Optimization | null, resultOrganism: '', showEnzymes: false, query: '',
  }))
  const [avoid, setAvoidState] = useState<string[]>(() => { try { return JSON.parse(localStorage.getItem('gc.codon.avoid') ?? '[]') } catch { return [] } })
  const setAvoid = (list: string[]) => { localStorage.setItem('gc.codon.avoid', JSON.stringify(list)); setAvoidState(list) }
  const { busy, error, run } = useRun()
  const [input, setInput] = useState<string>('')
  const usages = library?.[1] ?? []
  const usage = usages.find((u) => u.id === p.organism) ?? usages[0] ?? null
  const feature = source && source !== 'selection' ? d.record.features.find((f) => f.id === source) ?? null : null
  // The code follows the CDS's /transl_table until the user picks another.
  const tableOf = feature ? Number(feature.qualifiers.find((q) => q.key === 'transl_table')?.value ?? '') : NaN
  const code = p.code || (Number.isFinite(tableOf) && tableOf > 0 ? tableOf : 1)
  const selKey = source === 'selection' ? `${d.sel?.start}:${d.sel?.end}` : ''
  useEffect(() => {
    let alive = true
    if (source === 'selection') { setInput(selectedBases(d)); return }
    if (!feature) { setInput(''); return }
    rpc<string>('app.featureBases', [d.record, feature]).then((dna) => {
      if (!alive) return
      const frame = Math.max(1, Math.min(3, Number(feature.qualifiers.find((q) => q.key === 'codon_start')?.value ?? '1') || 1))
      setInput(dna.length >= frame - 1 + 3 ? dna.slice(frame - 1) : '')
    }).catch(() => { if (alive) setInput('') })
    return () => { alive = false }
  }, [source, selKey, d.record])
  const go = () => run(async () => {
    if (!usage || !input) return
    const settings = {
      ...base, usage, code, style: p.style, minFraction: p.minFraction,
      gcRange: p.useTotal ? [Math.min(p.gcLow, p.gcHigh), Math.max(p.gcLow, p.gcHigh)] : null,
      windowGCRange: p.useWindow ? [Math.min(p.windowLow, p.windowHigh), Math.max(p.windowLow, p.windowHigh)] : null,
      windowSize: Math.max(0, Math.round(p.windowSize)), maxRun: Math.max(0, Math.round(p.maxRun)), maxRepeat: Math.max(0, Math.round(p.maxRepeat)),
      avoidEnzymes: enzymes.filter((e) => avoid.includes(e.name)).map((e) => e.enzyme),
    }
    setP({ result: null })
    const result = await rpc<Optimization>('codon.optimize', [input, settings], 'Переписываю кодоны')
    setP({ result, resultOrganism: usage.name })
  })
  const choices = useMemo(() => {
    const q = p.query.trim().toLowerCase()
    return enzymes
      .filter((e) => e.common || avoid.includes(e.name))
      .filter((e) => avoid.includes(e.name) || !q || e.name.toLowerCase().includes(q) || e.site.toLowerCase().includes(q))
      .sort((a, b) => (avoid.includes(a.name) === avoid.includes(b.name) ? a.name.localeCompare(b.name, undefined, { numeric: true }) : avoid.includes(a.name) ? -1 : 1))
  }, [enzymes, avoid, p.query])
  const r = p.result
  const removedSites = r ? r.removed.filter((x) => x.kind.site) : []
  const newBases = r ? text(r.bases) : ''
  const makeDocument = () => {
    const record: SeqRecord = { ...recordOf(newBases, `${d.record.name}_опт`), definition: `Кодон-оптимизация под ${p.resultOrganism || usage?.name || ''}`, molecule: d.record.molecule }
    void createSequence(record, record.name)
  }
  if (library && usages.length === 0) return <div className="tool"><Card title="Оптимизация кодонов" icon={Wand2}><Notes items={['Нет таблиц частот кодонов. Оптимизация недоступна.']} /></Card></div>
  return (
    <div className="tool">
      <Card title="Что оптимизируем" icon={Scissors}>
        <div className="small muted">Перезапись ставит на каждое место синонимичный кодон: аминокислотная последовательность не меняется. Лучше брать целый CDS от старта до стопа.</div>
        {items.length > 0
          ? <span className="numline"><span className="muted">Источник</span><Select value={source ?? ''} onChange={setSource} items={items} width={520} /></span>
          : <div className="muted">Выберите CDS или выделите участок последовательности.</div>}
        {input && (
          <div className="row" style={{ gap: 8 }}>
            <Chip>{fmtInt(input.length)} нт</Chip>
            <Chip tone="accent">{fmtInt(Math.floor(input.length / 3))} кодонов</Chip>
            {input.length % 3 !== 0 && <Chip tone="warn">не кратно трём</Chip>}
          </div>
        )}
      </Card>
      <Card title="Настройки оптимизации" icon={SlidersHorizontal} actions={<button className="pill accent sm" disabled={busy || !input || !usage} onClick={go}><Wand2 size={13} />Оптимизировать</button>}>
        {usage && (
          <>
            <div className="row wrap" style={{ gap: 14 }}>
              <span className="numline"><span className="muted">Организм</span><Select value={usage.id} onChange={(organism) => setP({ organism })} items={usages.map((u) => ({ id: u.id, label: u.name }))} width={260} /></span>
              <span className="numline"><span className="muted">Код</span><CodeSelect value={code} onChange={(c) => setP({ code: c })} /></span>
            </div>
            <div className="small muted">{usage.cdsCount > 0 ? `${usage.name} · ${fmtInt(usage.cdsCount)} CDS, ${fmtInt(usage.codonCount)} кодонов` : usage.name}. Источник: {library?.[0]}.</div>
          </>
        )}
        <span className="numline"><span className="muted">Стиль</span><Segmented value={p.style} onChange={(style) => setP({ style })} items={STYLES.map((s) => ({ id: s, label: s }))} /></span>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="Порог частоты кодона" value={p.minFraction} onChange={(minFraction) => setP({ minFraction })} step={0.05} min={0} max={1} help="Кодоны с долей ниже этой не ставятся (у аминокислоты остаётся хотя бы один кодон)." />
          <Num label="Макс. повтор основания" value={p.maxRun} onChange={(maxRun) => setP({ maxRun })} unit="нт" min={0} />
          <Num label="Макс. прямой повтор" value={p.maxRepeat} onChange={(maxRepeat) => setP({ maxRepeat })} unit="нт" min={0} />
          <span className="small muted">При значении 0 не проверяются.</span>
        </div>
        <div className="row wrap" style={{ gap: 14 }}>
          <Switch checked={p.useTotal} onChange={(useTotal) => setP({ useTotal })} label="Держать общий GC в окне" />
          {p.useTotal && <><Num label="GC не ниже" value={p.gcLow} onChange={(gcLow) => setP({ gcLow })} unit="%" min={0} max={100} /><Num label="не выше" value={p.gcHigh} onChange={(gcHigh) => setP({ gcHigh })} unit="%" min={0} max={100} /></>}
        </div>
        <div className="row wrap" style={{ gap: 14 }}>
          <Switch checked={p.useWindow} onChange={(useWindow) => setP({ useWindow })} label="Проверять локальный GC окна" />
          {p.useWindow && <><Num label="Длина окна" value={p.windowSize} onChange={(windowSize) => setP({ windowSize })} unit="нт" min={0} /><Num label="GC окна не ниже" value={p.windowLow} onChange={(windowLow) => setP({ windowLow })} unit="%" min={0} max={100} /><Num label="не выше" value={p.windowHigh} onChange={(windowHigh) => setP({ windowHigh })} unit="%" min={0} max={100} /></>}
        </div>
        <Expander open={p.showEnzymes} onToggle={() => setP({ showEnzymes: !p.showEnzymes })} title="Убрать сайты ферментов" summary={avoid.length ? `выбрано ${avoid.length}: ${avoid.join(', ')}` : 'не выбраны'}>
          <div className="col" style={{ gap: 8 }}>
            <div className="row" style={{ gap: 8 }}>
              <input className="input" style={{ width: 240 }} placeholder="Фермент или сайт" value={p.query} onChange={(e) => setP({ query: e.target.value })} />
              {avoid.length > 0 && <button className="pill ghost sm" onClick={() => setAvoid([])}>Снять все ({avoid.length})</button>}
            </div>
            <div className="pick-list">
              {choices.map((e) => {
                const on = avoid.includes(e.name)
                return (
                  <label key={e.name} className={`pick-row ${on ? 'on' : ''}`}>
                    <input type="checkbox" checked={on} onChange={() => setAvoid(on ? avoid.filter((x) => x !== e.name) : [...avoid, e.name].sort())} />
                    <b style={{ width: 90 }}>{e.name}</b>
                    <span className="mono muted">{e.notation}</span>
                  </label>
                )
              })}
            </div>
          </div>
        </Expander>
        <ErrorNote error={error} />
        {busy && <Wait text="Переписываю кодоны" inline />}
      </Card>
      {r && (
        <Card title={`Результат${p.resultOrganism ? ` · ${p.resultOrganism}` : ''}`} icon={BadgeCheck} result>
          <div className="row success-text bold" style={{ gap: 6 }}><ShieldCheck size={15} />Белок не изменился: {fmtInt(r.protein.length)} а.к.</div>
          <div className="stats">
            <Stat label="CAI до" value={r.caiBefore == null ? '—' : fmt(r.caiBefore, 3)} />
            <Stat label="CAI после" value={r.caiAfter == null ? '—' : fmt(r.caiAfter, 3)} />
            <Stat label="GC до" value={fmt(r.gcBefore, 1)} unit="%" />
            <Stat label="GC после" value={fmt(r.gcAfter, 1)} unit="%" />
            <Stat label="Кодонов изменено" value={`${fmtInt(r.changed)} из ${fmtInt(r.codons)}`} />
          </div>
          {(r.caiBefore == null || r.caiAfter == null) && <div className="small muted">CAI не считается: в последовательности нет кодонов с выбором синонимов.</div>}
          {removedSites.length === 0
            ? <div className="small muted">Сайты рестрикции не снимались (их не было или не выбраны).</div>
            : <div className="col small" style={{ gap: 2 }}><b>{plural(removedSites.length, 'снятый сайт', 'снятых сайта', 'снятых сайтов')}</b>{removedSites.map((x, i) => <span key={i} className="muted num">• {problemText(x)}</span>)}</div>}
          {r.removed.length > 0 && r.removed.length !== removedSites.length && <div className="small muted">Всего снято нарушений: {r.removed.length}.</div>}
          {r.problems.length > 0 && (
            <div className="col" style={{ gap: 6 }}>
              <b className="small">Осталось {r.problems.length}: синонимичных замен не хватило</b>
              <Notes items={r.problems.slice(0, 30).map(problemText)} />
              {r.problems.length > 30 && <div className="small muted">Показаны первые 30 из {r.problems.length}.</div>}
            </div>
          )}
          <div className="row" style={{ gap: 8 }}>
            <b className="small grow">Новая последовательность</b>
            <CopyButton text={newBases} label="Скопировать" />
            <button className="pill accent sm" title="Сохранить оптимизированную последовательность новым файлом рядом" onClick={makeDocument}>Создать документ</button>
          </div>
          <div className="seqbox" style={{ maxHeight: 120, overflow: 'auto' }}>{newBases}</div>
        </Card>
      )}
    </div>
  )
}
