// Primers and PCR tab: design for the selection, the report of each primer with its annealing sites, the pair with
// its PCR products, mutagenesis primers, the reaction conditions; and qPCR assays. Every number is the core's.

import { useEffect, useState } from 'react'
import { ArrowLeft, ArrowRight, BadgeCheck, Copy, FlaskConical, Pencil, Ruler, SlidersHorizontal, Wand2 } from 'lucide-react'
import { copyText, rpc } from '../lib/api'
import { addFeature, createSequence, fail, selectedBases, setGroup, setSel, toast, updateFeature, useApp, usePanel, type Doc } from '../lib/store'
import type { Dimer, PrimerDesignSettings, PrimerPair, PrimerReport, SeqRecord, TmConditions } from '../lib/types'
import { fmt, fmtInt, plural, rangeText, text, withQualifier } from '../lib/seq'
import { Card, Chip, Empty, Help, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, selCore, useRun } from '../components/tools'
import { ConditionsEditor, conditionsLine } from '../components/conditions'
import { DimerDiagram, StructureDiagrams, StylePicker, useStructureStyle } from '../components/structures'

type Group = 'primers' | 'qpcr'
const GROUPS: { id: Group; label: string }[] = [{ id: 'primers', label: 'Праймеры' }, { id: 'qpcr', label: 'qPCR' }]

export function PrimersTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.primers as Group) ?? 'primers')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('primers', g)} />
      {group === 'primers' ? <PrimerPanel d={d} /> : <QpcrPanel d={d} />}
    </>
  )
}

// MARK: Primers

interface Site { start: number; end: number; strand: number; annealed: number; mismatches: number; boundStart: number; boundEnd: number; bound: number; mutation: string | null }
interface PrimerAnswer { sequence: string; report: PrimerReport | null; warnings: string[]; sites: Site[] }
interface ProductRow {
  product: any; id: string; sequence: string; length: number; gc: number; forwardTm: number | null; reverseTm: number | null
  forwardLength: number; reverseLength: number; forwardPrimer: number; reversePrimer: number; canCircle: boolean
}
interface PairAnswer { dimer: { any: Dimer | null; end: Dimer | null }; tmForward: number | null; tmReverse: number | null; products: ProductRow[]; forwardLength: number; reverseLength: number }

const stored = (key: string) => localStorage.getItem(key) ?? ''
const DIMER_LIMIT = -9, END_DIMER_LIMIT = -5

function PrimerPanel({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)!
  const defaults = useApp((s) => s.defaults)!
  const designRequest = useApp((s) => s.designRequest)
  const [forward, setForwardRaw] = useState(() => stored('gc.forward'))
  const [reverse, setReverseRaw] = useState(() => stored('gc.reverse'))
  const setForward = (v: string) => { setForwardRaw(v); localStorage.setItem('gc.forward', v) }
  const setReverse = (v: string) => { setReverseRaw(v); localStorage.setItem('gc.reverse', v) }
  const [design, setDesignRaw] = useState<PrimerDesignSettings>(() => { try { return { ...defaults.primerDesign, ...JSON.parse(stored('gc.primerDesign') || '{}') } } catch { return defaults.primerDesign } })
  const setDesign = (patch: Partial<PrimerDesignSettings>) => { const next = { ...design, ...patch }; setDesignRaw(next); localStorage.setItem('gc.primerDesign', JSON.stringify(next)) }
  const [p, setP] = usePanel(d.id, 'primers', () => ({ fTail: '', rTail: '', issues: [] as string[], showDesign: false, showConditions: false, seen: 0 }))
  const sel = selCore(d)
  const empty = !d.sel || d.sel.start === d.sel.end
  const length = empty ? 0 : d.sel!.end - d.sel!.start

  const designPrimers = async () => {
    const region = selectedBases(d)
    if (!region) return
    try {
      const pair = await rpc<PrimerPair | null>('primerDesign.pair', [region, design, tm], 'Подбираю праймеры')
      if (!pair) { setP({ issues: ['участок слишком короткий'] }); return }
      const tails = await Promise.all([rpc<string>('dna.clean', [p.fTail]), rpc<string>('dna.clean', [p.rTail])])
      setForward(tails[0] + text(pair.forward.sequence))
      setReverse(tails[1] + text(pair.reverse.sequence))
      const issues = [...pair.forward.issues.map((x) => `прямой: ${x}`), ...pair.reverse.issues.map((x) => `обратный: ${x}`)]
      if (pair.tmDifference > pair.limit) issues.push(`разница Tm ${fmt(pair.tmDifference, 1)} °C больше ${fmt(pair.limit, 1)}`)
      if (pair.dimerNote) issues.push(pair.dimerNote)
      setP({ issues })
    } catch (e) { fail(e) }
  }
  // "primers for the selection" from the map's menu designs at once
  useEffect(() => {
    if (designRequest > p.seen) { setP({ seen: designRequest }); if (!empty) void designPrimers() }
  }, [designRequest]) // eslint-disable-line react-hooks/exhaustive-deps

  return (
    <div className="tool">
      <Card title="Подобрать к выделенному участку" icon={Wand2}>
        <div className="row wrap">
          <Chip tone={empty ? 'warn' : 'accent'}>{empty ? 'участок не выделен' : `${rangeText(sel!.start, sel!.end, d.record.bases.length)} (${fmtInt(length)} п.н.)`}</Chip>
          {empty ? <span className="small muted">Выделите участок на карте или в последовательности: праймеры встанут на его края.</span>
            : length < 2 * design.minLength ? <span className="small warm-text">Участок короче двух праймеров.</span> : null}
        </div>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="Целевая Tm" value={design.targetTm} onChange={(targetTm) => setDesign({ targetTm })} unit="°C" step={0.5} />
          <Num label="Длина от" value={design.minLength} onChange={(v) => setDesign({ minLength: Math.max(0, Math.round(v)) })} unit="нт" />
          <Num label="до" value={design.maxLength} onChange={(v) => setDesign({ maxLength: Math.max(0, Math.round(v)) })} unit="нт" />
          <span className="numline"><span className="muted">5'-хвост прямого</span><input className="input mono" style={{ width: 150 }} placeholder="например GAATTC" value={p.fTail} onChange={(e) => setP({ fTail: e.target.value })} /></span>
          <span className="numline"><span className="muted">5'-хвост обратного</span><input className="input mono" style={{ width: 150 }} placeholder="например GGATCC" value={p.rTail} onChange={(e) => setP({ rTail: e.target.value })} /></span>
        </div>
        <Expander open={p.showDesign} onToggle={() => setP({ showDesign: !p.showDesign })} title="Настройки подбора"
          summary={`Tm ±${fmt(design.tmTolerance, 1)} · GC ${fmt(design.gcMin, 0)}–${fmt(design.gcMax, 0)}% · ΔTm ≤ ${fmt(design.maxTmDifference, 1)}${design.gcClamp ? " · G/C на 3'" : ''}${design.shift > 0 ? ` · сдвиг до ${design.shift}` : ''}`}>
          <div className="row wrap" style={{ gap: 14 }}>
            <Num label="Допуск Tm, ±" value={design.tmTolerance} onChange={(tmTolerance) => setDesign({ tmTolerance })} unit="°C" step={0.5} />
            <Num label="Разница Tm пары, до" value={design.maxTmDifference} onChange={(maxTmDifference) => setDesign({ maxTmDifference })} unit="°C" step={0.5} />
            <Num label="GC от" value={design.gcMin} onChange={(gcMin) => setDesign({ gcMin })} unit="%" />
            <Num label="GC до" value={design.gcMax} onChange={(gcMax) => setDesign({ gcMax })} unit="%" />
            <Num label="Повтор основания, до" value={design.maxPolyX} onChange={(v) => setDesign({ maxPolyX: Math.max(0, Math.round(v)) })} unit="нт" />
          </div>
          <div className="row wrap" style={{ gap: 14 }}>
            <Num label="Димер ΔG, не ниже" value={design.dimerDG} onChange={(dimerDG) => setDesign({ dimerDG })} unit="ккал" step={0.5} help="Самый прочный допустимый димер праймера с собой и с парным праймером: ΔG при 37 °C, ккал/моль" />
            <Num label="3'-димер ΔG, не ниже" value={design.endDimerDG} onChange={(endDimerDG) => setDesign({ endDimerDG })} unit="ккал" step={0.5} help="То же для димеров, где спарен 3'-конец: их достраивает полимераза" />
            <Num label="Сдвиг внутрь участка, до" value={design.shift} onChange={(v) => setDesign({ shift: Math.max(0, Math.round(v)) })} unit="нт" help="Праймер может начаться не с самого края выделения: продукт станет короче, зато праймер лучше" />
            <Switch checked={design.gcClamp} onChange={(gcClamp) => setDesign({ gcClamp })} label="G/C на 3'-конце" />
            <Switch checked={design.avoidHairpins} onChange={(avoidHairpins) => setDesign({ avoidHairpins })} label="Без шпилек" title="Отбрасывать кандидатов с устойчивой шпилькой" />
          </div>
          <div className="row">
            <span className="small muted grow">Из всех длин и сдвигов выбирается пара с наименьшим суммарным отклонением от настроек; Tm считается при условиях реакции ниже.</span>
            <button className="pill sm" onClick={() => { setDesignRaw(defaults.primerDesign); localStorage.removeItem('gc.primerDesign') }}>Сбросить настройки</button>
          </div>
        </Expander>
        {p.issues.length > 0 && <Notes items={p.issues.map((x) => `Лучшая пара не укладывается в настройки: ${x}`)} />}
        <div className="row" style={{ justifyContent: 'center' }}>
          <button className="pill accent lg" disabled={empty || length < 2 * design.minLength} onClick={designPrimers}><Wand2 size={15} />Подобрать праймеры</button>
        </div>
      </Card>
      <div className="primer-two">
        <PrimerBlock d={d} title="Прямой праймер" name="F" value={forward} onChange={setForward} tm={tm} />
        <PrimerBlock d={d} title="Обратный праймер" name="R" value={reverse} onChange={setReverse} tm={tm} />
      </div>
      {forward.trim() && reverse.trim() && <PairBlock d={d} forward={forward} reverse={reverse} tm={tm} />}
      <MutagenesisCard d={d} tm={tm} use={(f, r) => { setForward(f); setReverse(r); toast('Пара подставлена в поля праймеров', 'ok') }} />
      <Card title="Условия реакции" icon={SlidersHorizontal}>
        <Expander open={p.showConditions} onToggle={() => setP({ showConditions: !p.showConditions })} title={conditionsLine(tm)}>
          <ConditionsEditor />
        </Expander>
      </Card>
      <div className="small muted">Tm и ΔG считаются по модели ближайших соседей (SantaLucia 1998; поправки на соли Owczarzy, von Ahsen). Шпильки и димеры: структура с наименьшей ΔG при 37 °C (SantaLucia &amp; Hicks 2004). Посадка: не меньше 15 оснований 3'-конца; замены, вставки и делеции мутагенных праймеров распознаются и учитываются в Tm.</div>
    </div>
  )
}

function PrimerBlock({ d, title, name, value, onChange, tm }: { d: Doc; title: string; name: 'F' | 'R'; value: string; onChange: (v: string) => void; tm: TmConditions }) {
  const [a, setA] = useState<PrimerAnswer | null>(null)
  const [open, setOpen] = useState(false)
  useEffect(() => {
    if (!value.trim()) { setA(null); return }
    let live = true
    const t = setTimeout(() => { rpc<PrimerAnswer>('app.primer', [value, d.record, tm]).then((v) => live && setA(v)).catch(() => live && setA(null)) }, 120)
    return () => { live = false; clearTimeout(t) }
  }, [value, d.record, tm])
  const r = a?.report
  const n = d.record.bases.length
  const toMap = async (s: Site) => {
    const f = await addFeature(d.id, 'primer_bind', name, s.strand, '', { start: s.boundStart, end: s.boundEnd <= s.boundStart ? s.boundEnd + n : s.boundEnd })
    if (f && a) updateFeature(d.id, withQualifier(f, 'note', `5'-${a.sequence}-3'${s.mutation ? `; мутагенез: ${s.mutation}` : ''}`))
  }
  return (
    <Card title={title} icon={name === 'F' ? ArrowRight : ArrowLeft} actions={a?.sequence ? <CopyButton text={a.sequence} /> : undefined}>
      <textarea className="textarea mono" rows={2} placeholder="5'-ACGT…-3'" value={value} onChange={(e) => onChange(e.target.value)} spellCheck={false} />
      {!value.trim() && <div className="small muted">Вставьте последовательность 5'→3' или подберите её к выделению.</div>}
      {a && a.sequence.length > 0 && a.sequence.length < 8 && <div className="small muted">Слишком короткий праймер: нужно не меньше 8 нт.</div>}
      {r && a && a.sequence.length >= 8 && (
        <>
          <div className="stats">
            <Stat label="Длина" value={r.length} unit="нт" />
            <Stat label="GC" value={fmt(r.gc, 1)} unit="%" />
            <Stat label={r.mismatchShift != null ? 'Tm (с несовп.)' : r.tmFull == null ? 'Tm' : 'Tm (садится)'} value={r.tm == null ? '—' : fmt(r.tm, 1)} unit={r.tm == null ? undefined : `°C${r.tmRange ? ` (${fmt(r.tmRange[0], 1)}–${fmt(r.tmRange[1], 1)})` : ''}`} />
            {r.tmFull != null && <Stat label={r.mismatchShift != null ? 'Tm (после мутации)' : 'Tm (весь)'} value={fmt(r.tmFull, 1)} unit="°C" />}
            <Stat label="Самодимер ΔG₃₇" value={r.selfDimer ? fmt(r.selfDimer.dG37, 1) : 'нет'} unit={r.selfDimer ? 'ккал/моль' : undefined} />
            <Stat label="Димер с 3'-концом" value={r.selfDimerEnd ? fmt(r.selfDimerEnd.dG37, 1) : 'нет'} unit={r.selfDimerEnd ? 'ккал/моль' : undefined} />
            <Stat label="ΔG 3'-конца" value={r.endStability == null ? '—' : `−${fmt(r.endStability, 2)}`} unit={r.endStability == null ? undefined : 'ккал/моль'} />
            <Stat label="Масса" value={fmt(r.mw, 1)} unit="г/моль" />
            {tm.hairpins ? <>
              <Stat label="Шпилька ΔG₃₇" value={r.hairpin ? fmt(r.hairpin.dG37, 2) : 'нет'} unit={r.hairpin ? 'ккал/моль' : undefined} />
              <Stat label="Шпилька Tm" value={r.hairpin ? fmt(r.hairpin.tm, 1) : '—'} unit={r.hairpin ? '°C' : undefined} />
              <Stat label="Стебель / петля" value={r.hairpin ? `${r.hairpin.stem} / ${r.hairpin.loop}` : '—'} unit={r.hairpin ? 'п.н. / нт' : undefined} />
              <Stat label="3'-конец" value={r.hairpin && (r.hairpin as any).blocks3End ? 'в стебле' : 'свободен'} />
            </> : <Stat label="Шпилька" value="не искали" help="Поиск шпилек выключен в условиях реакции (переключатель «Шпильки»)." />}
          </div>
          {(r.selfDimer || r.hairpin) && (
            <Expander open={open} onToggle={() => setOpen(!open)} title="Структуры: шпилька и димеры">
              <StructureDiagrams bases={a.sequence} hairpin={r.hairpin} selfDimer={r.selfDimer} selfDimerEnd={r.selfDimerEnd} />
            </Expander>
          )}
          <div className="col" style={{ gap: 4 }}>
            {a.sites.length === 0 ? <div className="small muted">Не садится на эту последовательность (нужно не меньше 15 нт 3'-конца).</div> : (
              <>
                <div className="small bold">Мест посадки: {a.sites.length}</div>
                {a.sites.slice(0, 8).map((s, i) => (
                  <div key={i} className="frag-row">
                    <span className="num small">{s.strand > 0 ? '→' : '←'} {rangeText(s.boundStart, s.boundEnd, n)}</span>
                    <span className="grow small">
                      <span className="muted">садится {s.bound} нт{a.sequence.length > s.bound ? `, хвост ${a.sequence.length - s.bound}` : ''}</span>
                      {s.mutation && <div className="warm-text">мутагенез: {s.mutation}</div>}
                    </span>
                    <button className="pill sm" onClick={() => setSel({ start: s.boundStart, end: s.boundEnd <= s.boundStart ? s.boundEnd + n : s.boundEnd })}>Выделить</button>
                    <button className="pill sm" title="Добавить признак primer_bind" onClick={() => toMap(s)}>На карту</button>
                  </div>
                ))}
              </>
            )}
          </div>
          <Notes items={a.warnings} />
        </>
      )}
    </Card>
  )
}

function PairBlock({ d, forward, reverse, tm }: { d: Doc; forward: string; reverse: string; tm: TmConditions }) {
  const [a, setA] = useState<PairAnswer | null>(null)
  const [open, setOpen] = useState(false)
  const [style, setStyle] = useStructureStyle()
  const [clean, setClean] = useState<[string, string]>(['', ''])
  useEffect(() => {
    let live = true
    const t = setTimeout(() => {
      Promise.all([rpc<PairAnswer>('app.pcr', [forward, reverse, d.record, tm]), rpc<string>('dna.clean', [forward]), rpc<string>('dna.clean', [reverse])])
        .then(([v, f, r]) => { if (live) { setA(v); setClean([f, r]) } }).catch(() => live && setA(null))
    }, 150)
    return () => { live = false; clearTimeout(t) }
  }, [forward, reverse, d.record, tm])
  if (!a) return null
  const { any, end } = a.dimer
  const dTm = a.tmForward != null && a.tmReverse != null ? Math.abs(a.tmForward - a.tmReverse) : null
  const complementary = any && any.pairs.length * 5 >= Math.min(a.forwardLength, a.reverseLength) * 4
  const shown = end ?? any
  return (
    <Card result title="Пара и продукт ПЦР" icon={BadgeCheck}>
      <div className="stats">
        <Stat label="Димер пары ΔG₃₇" value={any ? fmt(any.dG37, 1) : 'нет'} unit={any ? 'ккал/моль' : undefined} />
        <Stat label="Димер с 3'-концом" value={end ? fmt(end.dG37, 1) : 'нет'} unit={end ? 'ккал/моль' : undefined} />
        {dTm != null && <Stat label="ΔTm" value={fmt(dTm, 1)} unit="°C" tone={dTm > 5 ? 'warn' : undefined} />}
      </div>
      {complementary ? <div className="small muted">Праймеры комплементарны друг другу ({any!.pairs.length} пар): так устроен мутагенез всей плазмиды парой перекрывающихся праймеров.</div>
        : end && end.dG37 < END_DIMER_LIMIT ? <Notes items={[`димер пары с 3'-концом: ${end.pairs.length} пар, ΔG ${fmt(end.dG37, 1)} ккал/моль, риск праймер-димеров`]} />
        : any && any.dG37 < DIMER_LIMIT ? <Notes items={[`димер пары: ${any.pairs.length} пар, ΔG ${fmt(any.dG37, 1)} ккал/моль`]} /> : null}
      {shown && (
        <Expander open={open} onToggle={() => setOpen(!open)} title="Структура димера пары">
          <div><StylePicker value={style} onChange={setStyle} /></div>
          <DimerDiagram dimer={shown} first={clean[0]} second={clean[1]} caption="прямой сверху, обратный снизу" style={style} />
        </Expander>
      )}
      {dTm != null && dTm > 5 && <Notes items={['Tm праймеров различаются больше чем на 5 °C']} />}
      {a.products.length === 0 ? <div className="muted">Продукта нет: прямой должен садиться на верхнюю цепь, обратный на нижнюю ниже по течению.</div>
        : a.products.map((p) => <Amplicon key={p.id} d={d} p={p} forward={forward} reverse={reverse} />)}
    </Card>
  )
}

function Amplicon({ d, p, forward, reverse }: { d: Doc; p: ProductRow; forward: string; reverse: string }) {
  const n = d.record.bases.length
  const P = p.product
  const deg = (v: number | null) => (v == null ? 'неизвестно' : `${fmt(v, 1)} °C`)
  const dTm = p.forwardTm != null && p.reverseTm != null ? Math.abs(p.forwardTm - p.reverseTm) : null
  const fw = Math.min(100, Math.max(1.5, (100 * p.forwardLength) / Math.max(p.length, 1)))
  const rw = Math.max(0, Math.min(100 - fw, Math.max(1.5, (100 * p.reverseLength) / Math.max(p.length, 1))))
  const make = async (method: string, label: string) => {
    try {
      const rec = await rpc<SeqRecord | null>(method, method === 'app.pcrCircle' ? [d.record, P] : [d.record, P, forward, reverse], label)
      if (rec) await createSequence(rec, rec.name)
    } catch (e) { fail(e) }
  }
  return (
    <div className="amplicon">
      <div className="row wrap">
        <Ruler size={14} className="success-text" /><b>Ампликон</b>
        <Chip tone="accent">{d.record.name} {rangeText(P.forward.start, P.reverse.end, n)}</Chip>
        {P.wholeCircle && <Chip tone="warn">вокруг всей плазмиды</Chip>}
        {P.swapped && <Chip tone="warn">праймеры поменяны местами</Chip>}
      </div>
      <div className="stats">
        <Stat label="Длина продукта" value={fmtInt(p.length)} unit="п.н." />
        <Stat label="GC продукта" value={fmt(p.gc, 1)} unit="%" />
        <Stat label={`Tm посадки F · ${P.forward.annealed} нт`} value={deg(p.forwardTm)} />
        <Stat label={`Tm посадки R · ${P.reverse.annealed} нт`} value={deg(p.reverseTm)} />
        <Stat label="ΔTm посадок" value={deg(dTm)} />
      </div>
      <div>
        <div className="amp-bar" title={`Продукт ${fmtInt(p.length)} п.н.; участок матрицы ${rangeText(P.forward.start, P.reverse.end, n)}`}>
          <span className="f" style={{ width: `${fw}%` }} title={`Прямой праймер: ${p.forwardPrimer} нт, посадка ${rangeText(P.forward.boundStart, P.forward.boundEnd, n)}${P.forwardTail > 0 ? `, 5'-хвост ${P.forwardTail} нт вне матрицы` : ''}`} />
          <span className="r" style={{ width: `${rw}%` }} title={`Обратный праймер: ${p.reversePrimer} нт, посадка ${rangeText(P.reverse.boundStart, P.reverse.boundEnd, n)}${P.reverseTail > 0 ? `, 5'-хвост ${P.reverseTail} нт вне матрицы` : ''}`} />
        </div>
        <div className="row tiny" style={{ gap: 12, marginTop: 4 }}>
          <span className="accent-text">→ прямой {p.forwardPrimer} нт</span><span className="warm-text">← обратный {p.reversePrimer} нт</span><span className="muted">между ними матрица</span>
        </div>
      </div>
      <div className="row wrap" style={{ justifyContent: 'flex-end' }}>
        <button className="pill sm" title="Последовательность продукта 5'→3'" onClick={async () => { if (await copyText(p.sequence)) toast('Продукт скопирован', 'ok') }}><Copy size={13} />Копировать продукт</button>
        {p.canCircle && <button className="pill sm" title="Продукт замкнут в кольцо: исходная плазмида с изменениями, которые вносят праймеры. Признаки сохраняются." onClick={() => make('app.pcrCircle', 'Замыкаю продукт в кольцо')}>Создать плазмиду</button>}
        <button className="pill sm" onClick={() => setSel({ start: P.forward.start, end: P.reverse.end <= P.forward.start ? P.reverse.end + n : P.reverse.end })}>Выделить</button>
        <button className="pill sm accent" title="Новая последовательность .gb: продукт с праймерами и признаками матрицы" onClick={() => make('app.pcrRecord', 'Собираю продукт')}>Создать файл продукта</button>
      </div>
    </div>
  )
}

// MARK: Mutagenesis

const SCHEMES = ['Перекрывающиеся (QuikChange)', 'Спина к спине (обратная ПЦР)']
const AMINO: [string, string][] = [['A', 'аланин'], ['R', 'аргинин'], ['N', 'аспарагин'], ['D', 'аспартат'], ['C', 'цистеин'], ['Q', 'глутамин'], ['E', 'глутамат'], ['G', 'глицин'], ['H', 'гистидин'], ['I', 'изолейцин'],
  ['L', 'лейцин'], ['K', 'лизин'], ['M', 'метионин'], ['F', 'фенилаланин'], ['P', 'пролин'], ['S', 'серин'], ['T', 'треонин'], ['W', 'триптофан'], ['Y', 'тирозин'], ['V', 'валин'], ['*', 'стоп']]
type EditKind = 'substitution' | 'insertion' | 'deletion' | 'codon'
interface MutAnswer {
  edit: unknown | null; label: string | null; aminoChange: { from: string; to: string } | null
  pair: { forward: string; reverse: string; forwardTm: number | null; reverseTm: number | null; mutantTm: number | null; leftArm: number; rightArm: number; warnings: string[] } | null
}

function MutagenesisCard({ d, tm, use }: { d: Doc; tm: TmConditions; use: (f: string, r: string) => void }) {
  const [p, setP] = usePanel(d.id, 'mutagenesis', () => ({ kind: 'substitution' as EditKind, position: 1, bases: '', remove: 3, amino: 'A' }))
  const [scheme, setSchemeRaw] = useState(() => stored('gc.mutScheme') || SCHEMES[0])
  const [targetTm, setTargetRaw] = useState(() => Number(stored('gc.mutTm')) || 60)
  const [a, setA] = useState<MutAnswer | null>(null)
  useEffect(() => {
    let live = true
    const t = setTimeout(() => {
      rpc<MutAnswer>('app.mutagenesis', [d.record, { kind: p.kind, position: Math.max(0, p.position - 1), bases: p.bases, remove: p.remove, amino: p.amino }, scheme, targetTm, tm])
        .then((v) => live && setA(v)).catch(() => live && setA(null))
    }, 150)
    return () => { live = false; clearTimeout(t) }
  }, [d.record, p.kind, p.position, p.bases, p.remove, p.amino, scheme, targetTm, tm])
  const takeSelection = () => {
    if (!d.sel) return
    const len = d.sel.end - d.sel.start
    const patch: Partial<typeof p> = { position: d.sel.start + 1 }
    if (len > 0) patch.remove = len
    if (p.kind === 'substitution' && len > 0 && len <= 24) patch.bases = selectedBases(d)
    setP(patch)
  }
  const mutant = async () => {
    if (!a?.edit) return
    try { const rec = await rpc<SeqRecord>('app.mutant', [d.record, a.edit, p.position], 'Вношу правку'); await createSequence(rec, rec.name) } catch (e) { fail(e) }
  }
  return (
    <Card title="Мутагенез: праймеры под правку" icon={Pencil}>
      <div className="small muted">Укажите, что меняем в молекуле: GCLab подберёт пару праймеров, которые это внесут.</div>
      <div><Segmented value={p.kind} onChange={(kind) => setP({ kind })} items={[{ id: 'substitution', label: 'Замена' }, { id: 'insertion', label: 'Вставка' }, { id: 'deletion', label: 'Делеция' }, { id: 'codon', label: 'Кодон' }]} /></div>
      <div className="row wrap" style={{ gap: 14 }}>
        <Num label={p.kind === 'insertion' ? 'Вставить перед' : 'Позиция'} value={p.position} onChange={(v) => setP({ position: Math.max(1, Math.round(v)) })} unit="п.н." min={1} width={80} />
        {(p.kind === 'substitution' || p.kind === 'insertion') && <span className="numline"><span className="muted">{p.kind === 'substitution' ? 'Поставить' : 'Вставка'}</span><input className="input mono" style={{ width: 170 }} placeholder="ACGT" value={p.bases} onChange={(e) => setP({ bases: e.target.value })} /></span>}
        {p.kind === 'deletion' && <Num label="Удалить" value={p.remove} onChange={(v) => setP({ remove: Math.max(0, Math.round(v)) })} unit="п.н." min={0} />}
        {p.kind === 'codon' && <span className="numline"><span className="muted">Аминокислота</span><Select value={p.amino} onChange={(amino) => setP({ amino })} items={AMINO.map(([k, v]) => ({ id: k, label: `${k} — ${v}` }))} width={190} /></span>}
        <button className="pill sm" disabled={!d.sel} title="Поставить позицию (и длину) по выделенному участку" onClick={takeSelection}>Взять из выделения</button>
      </div>
      <div className="row wrap" style={{ gap: 14 }}>
        <span className="numline"><span className="muted">Схема</span><Select value={scheme} onChange={(v) => { setSchemeRaw(v); localStorage.setItem('gc.mutScheme', v) }} items={SCHEMES.map((s) => ({ id: s, label: s }))} /></span>
        <Num label="Tm посадки" value={targetTm} onChange={(v) => { setTargetRaw(v); localStorage.setItem('gc.mutTm', String(v)) }} unit="°C" step={0.5} />
      </div>
      <div className="small muted">{scheme === SCHEMES[0]
        ? 'Перекрывающиеся: оба праймера несут правку и идут навстречу по кругу. Продукт: вся плазмида, матрицу убирают DpnI.'
        : 'Спина к спине: праймеры расходятся от места правки, продукт: вся плазмида; концы фосфорилируют и сшивают лигазой.'}</div>
      {a && !a.edit && <div className="small muted">{p.kind === 'deletion' ? 'Укажите, сколько оснований удалить.' : 'Введите, какие основания поставить.'}</div>}
      {!!a?.edit && !a.pair && <Notes items={['не удалось подобрать плечи: правка слишком близко к концу линейной молекулы или молекула короткая']} />}
      {!!a?.edit && a.pair && (
        <>
          <div className="row wrap" style={{ gap: 14 }}>
            <Chip tone="warn">{a.label}</Chip>
            {a.aminoChange && <Chip>{a.aminoChange.from} → {a.aminoChange.to}</Chip>}
            <span className="small"><span className="muted">Плечи</span> <b>{a.pair.leftArm} / {a.pair.rightArm} нт</b></span>
            <span className="small"><span className="muted">Tm посадки</span> <b>{a.pair.forwardTm == null ? '—' : `${fmt(a.pair.forwardTm, 1)} °C`}</b></span>
            {a.pair.mutantTm != null && <span className="small"><span className="muted">Tm после правки</span> <b>{fmt(a.pair.mutantTm, 1)} °C</b></span>}
          </div>
          {([['Прямой', a.pair.forward], ['Обратный', a.pair.reverse]] as const).map(([title, seq]) => (
            <div key={title} className="col" style={{ gap: 3 }}>
              <div className="row"><b className="small">{title}</b><span className="tiny muted">{seq.length} нт</span><span className="grow" /><CopyButton text={seq} /></div>
              <div className="seqbox">5'-{seq}-3'</div>
            </div>
          ))}
          <Notes items={a.pair.warnings} />
          <div className="row wrap">
            <button className="pill accent" title="Положить пару в поля выше: там видны шпильки, димеры и места посадки" onClick={() => use(a.pair!.forward, a.pair!.reverse)}>Подставить в праймеры</button>
            <button className="pill" title="Новый файл с внесённой правкой: признаки сдвигаются" onClick={mutant}>Создать молекулу после правки</button>
          </div>
        </>
      )}
    </Card>
  )
}

// MARK: qPCR

interface Oligo { start: number; end: number; strand: number; gc: number; tm: number; issues: string[]; sequence: number[] | string }
interface Assay { amplicon: number[] | string; forward: Oligo; reverse: Oligo; probe: Oligo | null; notes: string[]; penalty: number; productCount: number; productStart: number; productEnd: number; productLength: number; productLengths: number[]; tmDifference: number }
const MODES = ['С зондом (TaqMan)', 'Без зонда (SYBR Green)']

function QpcrPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const tm = useApp((s) => s.tm)!
  const [p, setP] = usePanel(d.id, 'qpcr', () => ({ settings: structuredClone(defaults.qpcr) as any, region: 'selection' as 'selection' | 'whole', assays: null as Assay[] | null, picked: 0, notice: null as string | null, show: false }))
  const { busy, error, run } = useRun()
  const s = p.settings
  const set = (patch: any) => setP({ settings: { ...s, ...patch } })
  const setPrimers = (patch: any) => set({ primers: { ...s.primers, ...patch } })
  const setProbe = (patch: any) => set({ probe: { ...s.probe, ...patch } })
  const n = d.record.bases.length
  const go = () => run(async () => {
    const settings = { ...s, conditions: tm, productLength: [Math.min(s.productLength[0], s.productLength[1]), Math.max(s.productLength[0], s.productLength[1])] }
    if (p.region === 'selection') {
      const sel = selCore(d)
      if (!sel || sel.start === sel.end) { setP({ notice: 'Для цели «Выделение» выделите участок на карте.', assays: null }); return }
      setP({ notice: null, picked: 0, assays: await rpc<Assay[]>('qpcr.assaysIn', [d.record, sel.start, sel.end, settings], 'Подбираю тест-систему qPCR') })
    } else {
      setP({ notice: null, picked: 0, assays: await rpc<Assay[]>('qpcr.assays', [d.record, settings], 'Подбираю тест-систему qPCR') })
    }
  })
  const pick = (a: Assay, i: number) => { setP({ picked: i }); setSel({ start: a.productStart, end: a.productEnd <= a.productStart ? a.productEnd + n : a.productEnd }) }
  const oligo = (label: string, o: Oligo) => (
    <div className="frag-row">
      <b style={{ width: 70 }}>{label}</b>
      <span className="mono small grow selectable" style={{ overflowWrap: 'anywhere' }}>{text(o.sequence)}</span>
      <span className="small muted num">{text(o.sequence).length} нт · Tm {fmt(o.tm, 1)} °C · GC {fmt(o.gc, 0)}% · {rangeText(o.start, o.end, n)}</span>
      <CopyButton text={text(o.sequence)} />
    </div>
  )
  return (
    <div className="tool">
      <Card title="Тест-система qPCR" icon={FlaskConical} actions={<button className="pill accent sm" disabled={busy || !n} onClick={go}>Подобрать</button>}>
        <div className="row wrap" style={{ gap: 12 }}>
          <span className="numline"><span className="muted">Режим</span><Select value={s.mode} onChange={(mode) => set({ mode })} items={MODES.map((m) => ({ id: m, label: m }))} /></span>
          <span className="numline"><span className="muted">Цель</span><Segmented value={p.region} onChange={(region) => setP({ region })} items={[{ id: 'selection', label: 'Выделение' }, { id: 'whole', label: 'Вся молекула' }]} /></span>
          <Chip tone="accent">продукт {Math.min(s.productLength[0], s.productLength[1])}–{Math.max(s.productLength[0], s.productLength[1])} п.н.</Chip>
          <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Настройки</button>
          {p.assays && p.assays.length > 0 && <Chip tone="accent">{plural(p.assays.length, 'вариант', 'варианта', 'вариантов')}</Chip>}
        </div>
        {p.show && (
          <div className="col" style={{ gap: 10 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <b className="small">Длина продукта</b>
              <Num label="от" value={s.productLength[0]} onChange={(v) => set({ productLength: [Math.round(v), s.productLength[1]] })} unit="п.н." step={5} min={40} max={1000} />
              <Num label="до" value={s.productLength[1]} onChange={(v) => set({ productLength: [s.productLength[0], Math.round(v)] })} unit="п.н." step={5} min={40} max={1000} />
              <Num label="Показать вариантов" value={s.limit} onChange={(v) => set({ limit: Math.max(1, Math.min(50, Math.round(v))) })} min={1} max={50} />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <b className="small">Праймеры</b>
              <Num label="длина от" value={s.primers.minLength} onChange={(v) => setPrimers({ minLength: Math.round(v) })} unit="нт" min={10} max={40} />
              <Num label="до" value={s.primers.maxLength} onChange={(v) => setPrimers({ maxLength: Math.round(v) })} unit="нт" min={10} max={40} />
              <Num label="Целевая Tm" value={s.primers.targetTm} onChange={(targetTm) => setPrimers({ targetTm })} unit="°C" step={0.5} />
              <Num label="Допуск Tm" value={s.primers.tmTolerance} onChange={(tmTolerance) => setPrimers({ tmTolerance })} unit="°C" step={0.5} />
              <Num label="Разница Tm пары" value={s.primers.maxTmDifference} onChange={(maxTmDifference) => setPrimers({ maxTmDifference })} unit="°C" step={0.5} />
              <Num label="GC от" value={s.primers.gcMin} onChange={(gcMin) => setPrimers({ gcMin })} unit="%" />
              <Num label="до" value={s.primers.gcMax} onChange={(gcMax) => setPrimers({ gcMax })} unit="%" />
            </div>
            {s.mode === MODES[0] && (
              <div className="row wrap" style={{ gap: 14 }}>
                <b className="small">Зонд TaqMan</b>
                <Num label="длина от" value={s.probe.minLength} onChange={(v) => setProbe({ minLength: Math.round(v) })} unit="нт" min={10} max={40} />
                <Num label="до" value={s.probe.maxLength} onChange={(v) => setProbe({ maxLength: Math.round(v) })} unit="нт" min={10} max={40} />
                <Num label="Tm выше праймеров на, от" value={s.probe.tmAboveMin} onChange={(tmAboveMin) => setProbe({ tmAboveMin })} unit="°C" step={0.5} />
                <Num label="до" value={s.probe.tmAboveMax} onChange={(tmAboveMax) => setProbe({ tmAboveMax })} unit="°C" step={0.5} />
                <Num label="GC от" value={s.probe.gcMin} onChange={(gcMin) => setProbe({ gcMin })} unit="%" />
                <Num label="до" value={s.probe.gcMax} onChange={(gcMax) => setProbe({ gcMax })} unit="%" />
              </div>
            )}
            <div className="row">
              <span className="small muted grow">Штраф варианта: прозрачная сумма по правилам подбора праймеров (около 1 балла на 1 °C отклонения Tm). Это способ упорядочить варианты, а не предсказание эффективности.<Help>Tm считается при условиях реакции из настроек расчётов.</Help></span>
              <button className="pill sm" onClick={() => setP({ settings: structuredClone(defaults.qpcr) })}>Сбросить</button>
            </div>
          </div>
        )}
        <Notes items={[p.notice]} />
        <ErrorNote error={error} />
      </Card>
      {busy ? <Wait text="Подбираю тест-систему qPCR" /> : !p.assays ? (p.notice ? null : <Empty icon={FlaskConical} title="Тест-система не подобрана" text="Выберите режим и цель, затем «Подобрать». Проверка единственности продукта идёт по всей молекуле." />)
        : p.assays.length === 0 ? <Empty icon={FlaskConical} title="Вариантов нет" text="Расширьте окно длины продукта или смягчите требования к праймерам и зонду." />
        : p.assays.map((a, i) => {
          const remarks = [...a.forward.issues.map((x) => `прямой: ${x}`), ...a.reverse.issues.map((x) => `обратный: ${x}`), ...(a.probe?.issues ?? []).map((x) => `зонд: ${x}`), ...a.notes.filter((x) => !x.includes('продукт'))]
          return (
            <div key={i} className={`assay ${p.picked === i ? 'on' : ''}`} onClick={() => pick(a, i)}>
              <div className="row wrap" style={{ gap: 12 }}>
                <b style={{ fontSize: 16 }} className="num">{a.productLength} п.н.</b>
                {a.productCount === 1 ? <Chip tone="ok">продукт один</Chip> : <span className="notes warn">Пара даёт {plural(a.productCount, 'продукт', 'продукта', 'продуктов')} на молекуле: {a.productLengths.join(', ')} п.н. Сигнал будет не только от цели.</span>}
                <span className="grow" />
                <button className="pill sm" title="Скопировать последовательность продукта" onClick={async (e) => { e.stopPropagation(); if (await copyText(text(a.amplicon))) toast('Ампликон скопирован', 'ok') }}>Ампликон</button>
                <button className="pill sm" title="Праймеры и зонд одной строкой" onClick={async (e) => { e.stopPropagation(); if (await copyText([`F ${text(a.forward.sequence)}`, `R ${text(a.reverse.sequence)}`, ...(a.probe ? [`Зонд ${text(a.probe.sequence)}`] : [])].join('\t'))) toast('Пара скопирована', 'ok') }}>Пара для заказа</button>
              </div>
              {oligo('Прямой', a.forward)}
              {oligo('Обратный', a.reverse)}
              {a.probe && oligo('Зонд', a.probe)}
              <div className="row wrap small" style={{ gap: 16 }}>
                <span><span className="muted">Продукт</span> <b>{rangeText(a.productStart, a.productEnd, n)}</b></span>
                <span><span className="muted">ΔTm пары</span> <b>{fmt(a.tmDifference, 1)} °C</b></span>
                <span><span className="muted">Штраф</span> <b>{fmt(a.penalty, 1)}</b> <span className="muted">(наша сумма, не эффективность)</span></span>
              </div>
              <Notes items={remarks} />
            </div>
          )
        })}
    </div>
  )
}
