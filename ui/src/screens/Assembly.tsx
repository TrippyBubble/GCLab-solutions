// Assembly tab: cloning by restriction and ligation, Golden Gate, overlap assembly (Gibson), overlap PCR and the choice
// of a cloning strategy. The fragments, products, junctions and primers are computed by the core.

import { useEffect, useMemo, useState } from 'react'
import { ArrowRight, Check, ChevronDown, ChevronUp, CircleDashed, Copy, Layers, ListOrdered, Merge, Scissors, Trash2, Wand2 } from 'lucide-react'
import { copyText, rpc } from '../lib/api'
import { createSequence, setGroup, toast, useApp, usePanel, type Doc } from '../lib/store'
import type { Enzyme, SeqRecord } from '../lib/types'
import { complement, fmt, fmtInt, newId, plural, rangeText, text } from '../lib/seq'
import { Card, Chip, Empty, Help, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, PickList, recordOfItem, useEnzymes, useMolecules, useRun, type EnzymeInfo } from '../components/tools'

type Group = 'assembly' | 'overlap' | 'strategy'
const GROUPS: { id: Group; label: string }[] = [{ id: 'assembly', label: 'Сборка' }, { id: 'overlap', label: 'Оверлап-ПЦР' }, { id: 'strategy', label: 'Стратегия' }]

export function AssemblyTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.assembly as Group) ?? 'assembly')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('assembly', g)} />
      {group === 'assembly' ? <AssemblyPanel d={d} /> : group === 'overlap' ? <OverlapPanel d={d} /> : <StrategyPanel d={d} />}
    </>
  )
}

// MARK: Assembly (ligation, Golden Gate, overlap)

type Method = 'ligation' | 'goldenGate' | 'overlap'
const METHODS: { id: Method; label: string; hint: string }[] = [
  { id: 'ligation', label: 'Рестрикция и лигирование', hint: 'Молекулы режутся выбранными ферментами, фрагменты сшиваются по совпадающим концам.' },
  { id: 'goldenGate', label: 'Golden Gate', hint: 'Фермент типа IIS режет вне своего сайта: в продукте сайтов не остаётся, и реакция идёт до конца.' },
  { id: 'overlap', label: 'По перекрытиям', hint: 'Gibson, NEBuilder, In-Fusion: фрагменты соединяются по совпадающим концам в 15–80 п.н.' },
]
const TYPE_IIS = ['BsaI', 'BsmBI', 'BbsI', 'Esp3I', 'SapI', 'AarI', 'PaqCI', 'BspQI']
const MAX_FRAGMENTS = 10
const PALETTE = ['#3f7fc4', '#3f9b6b', '#d39a2c', '#a86ec4', '#d4574e', '#2f9aa8']
const colorOf = (i: number) => PALETTE[i % PALETTE.length]

interface DnaEnd { kind: string; overhang: number[]; enzyme: string | null }
const endText = (e: DnaEnd) => (e.kind === 'тупой' ? 'тупой' : `${e.kind}-${text(e.overhang)}`)
interface Part { id: string; name: string; source: string; record: SeqRecord; left: DnaEnd; right: DnaEnd }
interface Step { name: string; source: string; flipped: boolean; start: number; length: number }
interface Junction { position: number; shared: number[]; boundary: number; kind: string; overhang: string | null; tm: number | null; left: string; right: string }
interface Product { id: string; record: SeqRecord; order: Step[]; junctions: Junction[]; warnings: string[]; leftEnd: DnaEnd | null; rightEnd: DnaEnd | null }
interface AssemblyPrimer { name: string; sequence: number[]; annealing: number; tm: number | null; note: string }

const isPalindromic = (j: Junction) => j.kind === 'липкие концы' && j.shared.length > 0 && complement(text(j.shared).split('').reverse().join('')) === text(j.shared)

function AssemblyPanel({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)!
  const enzymes = useEnzymes()
  const molecules = useMolecules(d.id)
  const [p, setP] = usePanel(d.id, 'assembly', () => ({
    method: 'ligation' as Method, partners: [] as string[], enzymeNames: 'EcoRI,BamHI', typeIIS: 'BsaI', minOverlap: 15, maxOverlap: 80,
    useSelection: false, show: false, products: null as Product[] | null, parts: [] as Part[], notes: [] as string[], junction: {} as Record<string, number>,
  }))
  const { busy, error, run } = useRun()
  const method = p.method
  const hint = METHODS.find((m) => m.id === method)!.hint
  const named = (name: string): Enzyme | null => enzymes.find((e) => e.name === name)?.enzyme ?? null
  const names = (raw: string) => raw.split(/[,;]/).map((s) => s.trim()).filter(Boolean)
  const unknown = names(p.enzymeNames).filter((n) => enzymes.length > 0 && !named(n))
  const iisInfo = enzymes.find((e) => e.name === p.typeIIS)
  const go = () => run(async () => {
    const records: SeqRecord[] = [d.record]
    const notes: string[] = []
    for (const id of p.partners) {
      try { const r = await recordOfItem(id); if (r) records.push(r); else notes.push(`не удалось прочитать «${id.replace(/^\w+:/, '')}»`) }
      catch (e: any) { notes.push(String(e?.message ?? e)) }
    }
    let parts: Part[] = []
    let products: Product[] = []
    if (method === 'ligation') {
      const list = names(p.enzymeNames).map(named).filter(Boolean) as Enzyme[]
      if (!list.length) { setP({ products: [], parts: [], notes: [...notes, 'не выбрано ни одного фермента'] }); return }
      for (const r of records) {
        const pieces = await rpc<Part[]>('assembly.digest', [r, list], 'Режу молекулы')
        if (!pieces.length) notes.push(`${r.name}: ${r.circular ? 'кольцо не разрезано' : 'нет сайтов'} — ${names(p.enzymeNames).join(', ')}`)
        parts = parts.concat(pieces)
      }
      products = await rpc<Product[]>('assembly.cloneByLigation', [parts], 'Собираю продукты')
    } else if (method === 'goldenGate') {
      const e = named(p.typeIIS)
      if (!e) { setP({ products: [], parts: [], notes: [...notes, `нет фермента ${p.typeIIS}`] }); return }
      const [out, gnotes] = await rpc<[Product[], string[]]>('assembly.goldenGate', [records, e], 'Собираю Golden Gate')
      products = out
      notes.push(...gnotes)
      for (const r of records) parts = parts.concat(await rpc<Part[]>('assembly.digest', [r, [e]]))
    } else {
      const sel = d.sel
      parts = await Promise.all(records.map(async (r, i) => {
        if (i === 0 && p.useSelection && sel && sel.start !== sel.end) {
          const n = d.record.bases.length
          const piece = await rpc<SeqRecord>('assembly.piece', [r, sel.start, (sel.end > n ? sel.end - n : sel.end) - sel.start + (sel.end > n ? n : 0)])
          return { id: newId(), name: `${r.name} · выделение`, source: r.name, record: piece, left: { kind: 'тупой', overhang: [], enzyme: null }, right: { kind: 'тупой', overhang: [], enzyme: null } }
        }
        return { id: newId(), name: r.name, source: r.name, record: { ...r, circular: false }, left: { kind: 'тупой', overhang: [], enzyme: null }, right: { kind: 'тупой', overhang: [], enzyme: null } }
      }))
      for (const r of records) if (r.circular) notes.push(`${r.name}: кольцевая — для сборки по перекрытиям её нужно линеаризовать (например, ПЦР через всю плазмиду)`)
      products = await rpc<Product[]>('assembly.cloneByOverlap', [parts, Math.round(p.minOverlap), Math.round(p.maxOverlap), tm], 'Ищу перекрытия')
    }
    setP({ products, parts, notes, junction: products[0] ? { [products[0].id]: 0 } : {} })
  })
  const emptyHint = method === 'ligation'
    ? 'Концы фрагментов не совпали. Проверьте ферменты: у совместимых концов должны быть одинаковые выступы.'
    : method === 'goldenGate'
      ? `Выступы не складываются в кольцо. Проверьте, что сайты ${p.typeIIS} направлены внутрь нужного фрагмента.`
      : `Перекрытий нет. Концы фрагментов должны совпадать на ${Math.round(p.minOverlap)}–${Math.round(p.maxOverlap)} п.н.`
  const crowded = useMemo(() => {
    const by = new Map<string, number>()
    for (const x of p.parts) by.set(x.source, (by.get(x.source) ?? 0) + 1)
    return [...by.entries()].filter(([, n]) => n > MAX_FRAGMENTS).map(([s]) => s)
  }, [p.parts])
  return (
    <div className="tool">
      <Card title="Способ сборки" icon={Layers}>
        <Segmented value={method} onChange={(m) => setP({ method: m, products: null })} items={METHODS.map((m) => ({ id: m.id, label: m.label }))} full />
        <div className="small muted">{hint}</div>
        <Expander open={p.show} onToggle={() => setP({ show: !p.show })} title="Настройки">
          {method === 'ligation' ? (
            <div className="col" style={{ gap: 6 }}>
              <span className="numline"><span className="muted">Ферменты (через запятую)</span>
                <input className="input" style={{ width: 320 }} value={p.enzymeNames} onChange={(e) => setP({ enzymeNames: e.target.value, products: null })} placeholder="EcoRI, BamHI" />
              </span>
              <Notes items={[unknown.length ? `нет таких ферментов: ${unknown.join(', ')}` : null]} />
            </div>
          ) : method === 'goldenGate' ? (
            <div className="col" style={{ gap: 6 }}>
              <span className="numline"><span className="muted">Фермент типа IIS</span>
                <Select value={p.typeIIS} onChange={(typeIIS) => setP({ typeIIS, products: null })} items={TYPE_IIS.filter((n) => !enzymes.length || enzymes.some((e) => e.name === n)).map((n) => ({ id: n, label: n }))} width={140} />
              </span>
              {iisInfo && <div className="small muted mono">{iisInfo.notation} · выступ {iisInfo.overhang.length} нт</div>}
            </div>
          ) : (
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Перекрытие от" value={p.minOverlap} onChange={(minOverlap) => setP({ minOverlap, products: null })} unit="п.н." min={2} />
              <Num label="до" value={p.maxOverlap} onChange={(maxOverlap) => setP({ maxOverlap, products: null })} unit="п.н." min={2} />
            </div>
          )}
        </Expander>
      </Card>
      <Card title="Что собираем" icon={CircleDashed} actions={<button className="pill accent sm" disabled={busy || !p.partners.length} onClick={go}><Layers size={13} />Собрать</button>}>
        <div className="row wrap" style={{ gap: 10 }}>
          <b>{d.record.name}</b>
          <Chip>{fmtInt(d.record.bases.length)} п.н.</Chip>
          <Chip>{d.record.circular ? 'кольцевая' : 'линейная'}</Chip>
          {method === 'overlap' && d.sel && d.sel.start !== d.sel.end && <Switch checked={p.useSelection} onChange={(useSelection) => setP({ useSelection, products: null })} label="брать выделение" />}
          <span className="grow" />
          <span className="small muted">открытая молекула</span>
        </div>
        {molecules.length === 0
          ? <div className="small muted">Других последовательностей в папке нет. Для сборки нужна хотя бы ещё одна: создайте или добавьте файл.</div>
          : (
            <>
              <div className="small muted">Добавить в реакцию</div>
              <PickList items={molecules} picked={p.partners} onChange={(partners) => setP({ partners, products: null })} />
            </>
          )}
        <ErrorNote error={error} />
        {busy && <Wait text="Считаю сборку" inline />}
      </Card>
      {p.products && (
        <>
          <Notes items={[
            ...p.notes,
            !p.partners.length ? null : p.parts.length > MAX_FRAGMENTS && crowded.length === 0 ? `фрагментов ${p.parts.length}, а перебрать можно не больше ${MAX_FRAGMENTS}: возьмите фермент, который режет реже, или добавьте в реакцию вторую молекулу` : null,
            crowded.length ? `у молекул ${crowded.join(', ')} слишком много фрагментов: в продукт берётся по одному, но варианты перебираются не все` : null,
          ]} />
          {p.parts.length > 0 && <PartsCard parts={p.parts} method={method} />}
          {method !== 'ligation' && p.parts.length >= 2 && <PrimersCard parts={p.parts} method={method} typeIIS={p.typeIIS} minOverlap={Math.round(p.minOverlap)} enzyme={named(p.typeIIS)} />}
          {p.products.length === 0
            ? <Card title="Продуктов нет" icon={CircleDashed}><div className="muted">{emptyHint}</div></Card>
            : p.products.map((x) => (
              <ProductCard key={x.id} product={x} ownName={d.record.name} junction={p.junction[x.id] ?? null}
                onJunction={(i) => setP({ junction: { ...p.junction, [x.id]: i as number } })} />
            ))}
        </>
      )}
    </div>
  )
}

function PartsCard({ parts, method }: { parts: Part[]; method: Method }) {
  return (
    <Card title={plural(parts.length, 'Фрагмент', 'Фрагмента', 'Фрагментов')} icon={Scissors}>
      <div className="row" style={{ gap: 8, overflowX: 'auto' }}>
        {parts.map((x) => (
          <div key={x.id} className="col" style={{ gap: 4, padding: 8, minWidth: 190, borderRadius: 10, background: 'var(--panel-fill)', flex: 'none' }}>
            <b className="small ellipsis">{x.name}</b>
            <span className="tiny muted">{fmtInt(x.record.bases.length)} п.н.</span>
            {method === 'overlap'
              ? <span className="tiny muted">концы соединяются по совпадению</span>
              : <div className="row" style={{ gap: 4 }}><Chip tone={x.left.kind === 'тупой' ? undefined : 'accent'}>{endText(x.left)}</Chip><ArrowRight size={10} /><Chip tone={x.right.kind === 'тупой' ? undefined : 'accent'}>{endText(x.right)}</Chip></div>}
          </div>
        ))}
      </div>
      {method !== 'overlap' && <EndsTable parts={parts} />}
    </Card>
  )
}

/** Which end fits which: the same check the core does when it ligates. */
function EndsTable({ parts }: { parts: Part[] }) {
  const flip = (e: DnaEnd): DnaEnd => ({ ...e, overhang: [...e.overhang].reverse().map((b) => complement(String.fromCharCode(b)).charCodeAt(0)) })
  const rights = parts.flatMap((x) => [{ name: x.name, end: x.right }, { name: `${x.name} ↺`, end: flip(x.left) }])
  const lefts = parts.flatMap((x) => [{ name: x.name, end: x.left }, { name: `${x.name} ↺`, end: flip(x.right) }])
  const same = (a: DnaEnd, b: DnaEnd) => a.kind === b.kind && text(a.overhang) === text(b.overhang)
  return (
    <div className="col" style={{ gap: 6 }}>
      <b className="small">Концы фрагментов</b>
      {parts.map((part) => (
        <div key={part.id} className="frag-row">
          <span className="ellipsis" style={{ width: 150 }}>{part.name}</span>
          {([['слева', part.left, rights], ['справа', part.right, lefts]] as [string, DnaEnd, { name: string; end: DnaEnd }[]][]).map(([side, end, others]) => {
            const fits = others.filter((o) => !o.name.startsWith(part.name) && same(o.end, end))
            return (
              <span key={side} className="row small" style={{ gap: 4 }}>
                <span className="muted">{side}</span>
                <Chip tone={end.kind === 'тупой' ? 'warn' : 'accent'}>{endText(end)}</Chip>
                {fits.length === 0 ? <span className="tiny danger-text">не с чем сшить</span> : <span className="tiny muted ellipsis">подходит: {fits.slice(0, 2).map((o) => o.name).join(', ')}</span>}
              </span>
            )
          })}
        </div>
      ))}
    </div>
  )
}

function PrimersCard({ parts, method, typeIIS, minOverlap, enzyme }: { parts: Part[]; method: Method; typeIIS: string; minOverlap: number; enzyme: Enzyme | null }) {
  const tm = useApp((s) => s.tm)!
  const [pairs, setPairs] = useState<[AssemblyPrimer, AssemblyPrimer][] | null>(null)
  const chosen = useMemo(() => (method === 'overlap' ? parts : parts.filter((x) => x.left.enzyme)).slice(0, MAX_FRAGMENTS), [parts, method])
  useEffect(() => {
    let alive = true
    if (chosen.length < 2) { setPairs(null); return }
    const make = async () => {
      const style = method === 'overlap'
        ? { overlap: { length: minOverlap } }
        : { goldenGate: { enzyme: enzyme ?? undefined, overhangs: await rpc<number[][]>('mutagenesis.overhangs', [chosen.length, []]) } }
      if (method !== 'overlap' && !enzyme) return
      const out = await rpc<[AssemblyPrimer, AssemblyPrimer][]>('mutagenesis.assemblyPrimers', [chosen, style, tm, 60], 'Считаю праймеры')
      if (alive) setPairs(out)
    }
    make().catch(() => { if (alive) setPairs(null) })
    return () => { alive = false }
  }, [chosen, method, typeIIS, minOverlap, tm])
  if (!pairs || pairs.length === 0) return null
  const all = pairs.flat()
  return (
    <Card title="Праймеры для наработки фрагментов" icon={ArrowRight} actions={<button className="pill sm" title="Имя и последовательность через табуляцию, как просят в форме заказа олигонуклеотидов"
      onClick={async () => { if (await copyText(all.map((x) => `${x.name}\t${text(x.sequence)}`).join('\n'))) toast('Праймеры скопированы', 'ok') }}><Copy size={13} />Копировать все</button>}>
      <div className="small muted">{method === 'overlap'
        ? 'К прямому праймеру каждого фрагмента добавлен хвост с концом предыдущего: после ПЦР соседние фрагменты перекрываются.'
        : `К обоим праймерам добавлен хвост с сайтом ${typeIIS} и выступом: после разрезания фрагменты сходятся в заданном порядке.`}</div>
      {pairs.map((pair, i) => (
        <div key={i} className="col" style={{ gap: 4, padding: 8, borderRadius: 9, background: 'var(--panel-fill)' }}>
          {pair.map((x) => <PrimerRow key={x.name} name={x.name} seq={text(x.sequence)} tail={x.sequence.length - x.annealing} annealing={x.annealing} tm={x.tm} note={x.note} />)}
        </div>
      ))}
    </Card>
  )
}

/** A primer with its tail in warm colour and the part that lands on the template in plain text. */
function PrimerRow({ name, seq, tail, annealing, tm, note, warnings }: { name: string; seq: string; tail: number; annealing: number; tm: number | null; note?: string; warnings?: string[] }) {
  return (
    <div className="col" style={{ gap: 3 }}>
      <div className="row" style={{ gap: 10, alignItems: 'flex-start' }}>
        <b className="small ellipsis" style={{ width: 200, flex: 'none' }} title={name}>{name}</b>
        <div className="col grow" style={{ gap: 2, minWidth: 0 }}>
          <span className="mono small selectable" style={{ overflowWrap: 'anywhere' }}>
            {tail > 0 && <span className="warm-text">{seq.slice(0, tail)}</span>}{seq.slice(tail)}
          </span>
          <span className="tiny muted">{seq.length} нт · посадка {annealing} нт{tail > 0 ? ` · хвост ${tail} нт` : ''}{tm != null ? ` · Tm посадки ${fmt(tm, 1)} °C` : ''}{note ? ` · ${note}` : ''}</span>
        </div>
        <CopyButton text={seq} />
      </div>
      <Notes items={warnings ?? []} />
    </div>
  )
}

function ProductCard({ product, ownName, junction, onJunction }: { product: Product; ownName: string; junction: number | null; onJunction: (i: number | null) => void }) {
  const circular = product.record.circular
  const [gc, setGc] = useState<number | null>(null)
  useEffect(() => { let a = true; rpc<number>('dna.gcPercent', [product.record.bases]).then((v) => a && setGc(v)).catch(() => {}); return () => { a = false } }, [product.record.bases])
  const added = product.order.filter((s) => s.source !== ownName).reduce((t, s) => t + s.length, 0)
  const risky = product.junctions.some((j) => j.kind === 'тупые концы' || isPalindromic(j))
  return (
    <Card title={circular ? 'Кольцевой продукт' : 'Линейный продукт'} icon={circular ? CircleDashed : ArrowRight} result
      actions={<button className="pill accent sm" title="Сохранить продукт как новую последовательность рядом с открытой"
        onClick={() => void createSequence({ ...product.record, name: `${ownName}_сборка` }, `${ownName}_сборка`)}>Создать файл</button>}>
      <div className="row wrap" style={{ gap: 10 }}>
        <b style={{ fontSize: 17 }}>{fmtInt(product.record.bases.length)} п.н.</b>
        <Chip>{plural(product.record.features.length, 'признак', 'признака', 'признаков')}</Chip>
        {gc != null && <Chip>GC {fmt(gc, 1)}%</Chip>}
        {added > 0 && <Chip tone="accent">+{fmtInt(added)} п.н. нового</Chip>}
      </div>
      <AssemblyMap product={product} selected={junction} onPick={onJunction} />
      <div className="row wrap tiny muted" style={{ gap: 14 }}>
        <span className="row" style={{ gap: 5 }}><i style={{ width: 3, height: 12, background: 'var(--text)', borderRadius: 2 }} />стык</span>
        {risky && <span className="row" style={{ gap: 5 }}><i style={{ width: 3, height: 12, background: 'var(--warm)', borderRadius: 2 }} />{product.junctions.some((j) => j.kind === 'тупые концы') ? 'тупой стык: сшивается плохо' : 'выступ-палиндром: сторона не задана'}</span>}
        {!circular && <span className="row" style={{ gap: 5 }}><i style={{ width: 12, height: 2, background: 'var(--muted)', opacity: 0.6 }} />пунктир по краям: свободные концы</span>}
      </div>
      <div className="row" style={{ gap: 6, overflowX: 'auto' }}>
        {product.order.map((s, i) => (
          <span key={i} className="row" style={{ gap: 5, padding: '5px 8px', borderRadius: 999, background: 'var(--panel-fill)', flex: 'none' }}>
            <i style={{ width: 8, height: 8, borderRadius: 4, background: colorOf(i) }} />
            <span className="small ellipsis">{s.name}</span>
            <span className="tiny muted">{fmtInt(s.length)} п.н.</span>
            {s.flipped && <span className="tiny warm-text" title="фрагмент перевёрнут">↺</span>}
          </span>
        ))}
      </div>
      {product.junctions.length > 0 && (
        <div className="col" style={{ gap: 6 }}>
          <span className="tiny muted">Стыки: выберите, чтобы увидеть, как сошлись цепи</span>
          <div className="row wrap" style={{ gap: 6 }}>
            {product.junctions.map((j, i) => (
              <button key={i} className={`pill sm ${junction === i ? 'accent' : ''}`} onClick={() => onJunction(junction === i ? null : i)}>
                <span className="mono">{j.shared.length ? text(j.shared) : fmtInt(j.position + 1)}</span>
              </button>
            ))}
          </div>
          {junction != null && product.junctions[junction] && <JunctionView product={product} j={product.junctions[junction]} />}
        </div>
      )}
      <Notes items={product.warnings} />
    </Card>
  )
}

/** The product as a ring or a line, with the fragments in colour and the junctions marked. */
function AssemblyMap({ product, selected, onPick }: { product: Product; selected: number | null; onPick: (i: number | null) => void }) {
  const n = Math.max(product.record.bases.length, 1)
  const W = 640
  if (product.record.circular) {
    const H = 260
    const cx = W / 2, cy = H / 2, r = Math.min(W, H) / 2 - 46, width = 16
    const angle = (pos: number) => -Math.PI / 2 + (2 * Math.PI * pos) / n
    const point = (pos: number, rad: number) => [cx + rad * Math.cos(angle(pos)), cy + rad * Math.sin(angle(pos))]
    const arc = (from: number, to: number, rad: number) => {
      const [x1, y1] = point(from, rad)
      const [x2, y2] = point(to, rad)
      const large = (to - from) / n > 0.5 ? 1 : 0
      return `M${x1.toFixed(1)} ${y1.toFixed(1)} A${rad} ${rad} 0 ${large} 1 ${x2.toFixed(1)} ${y2.toFixed(1)}`
    }
    return (
      <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: H }} role="img" aria-label="Схема продукта сборки">
        {product.order.map((s, i) => s.length > 0 && <path key={i} d={arc(s.start, s.start + s.length, r)} stroke={colorOf(i)} strokeWidth={width} fill="none" />)}
        {product.junctions.map((j, i) => {
          const [x1, y1] = point(j.boundary, r - width / 2 - 4)
          const [x2, y2] = point(j.boundary, r + width / 2 + 4)
          const risky = j.kind === 'тупые концы' || isPalindromic(j)
          const [tx, ty] = point(j.boundary, r + width + 16)
          return (
            <g key={i} onClick={() => onPick(selected === i ? null : i)} style={{ cursor: 'pointer' }}>
              <line x1={x1} y1={y1} x2={x2} y2={y2} stroke={risky ? 'var(--warm)' : 'var(--text)'} strokeWidth={selected === i ? 3.5 : 2.5} strokeLinecap="round" />
              <text x={tx} y={ty} textAnchor="middle" className="chart-text" style={{ fill: risky ? 'var(--warm)' : 'var(--text)', fontWeight: 600 }}>
                {j.kind === 'тупые концы' ? 'тупой' : j.kind === 'перекрытие' ? `${j.shared.length} п.н.` : text(j.shared)}
              </text>
            </g>
          )
        })}
        <text x={cx} y={cy} textAnchor="middle" style={{ fontSize: 13, fontWeight: 650, fill: 'var(--text)' }}>{fmtInt(product.record.bases.length)} п.н.</text>
        <text x={cx} y={cy + 15} textAnchor="middle" className="chart-text">кольцо</text>
      </svg>
    )
  }
  const H = 150, left = 76, right = W - 76, y = H / 2, h = 18
  const x = (pos: number) => left + ((right - left) * pos) / n
  return (
    <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: H }} role="img" aria-label="Схема продукта сборки">
      {product.order.map((s, i) => s.length > 0 && (
        <g key={i}>
          <rect x={x(s.start)} y={y - h / 2} width={Math.max(1, x(s.start + s.length) - x(s.start))} height={h} fill={colorOf(i)} />
          {x(s.start + s.length) - x(s.start) > 90 && <>
            <text x={(x(s.start) + x(s.start + s.length)) / 2} y={y + 4} textAnchor="middle" style={{ fontSize: 10, fontWeight: 600, fill: '#fff' }}>{s.name}{s.flipped ? ' ↺' : ''}</text>
            <text x={(x(s.start) + x(s.start + s.length)) / 2} y={y + h + 10} textAnchor="middle" className="chart-text">{fmtInt(s.length)} п.н.</text>
          </>}
        </g>
      ))}
      {([[product.leftEnd, x(0), true], [product.rightEnd, x(n), false]] as [DnaEnd | null, number, boolean][]).map(([e, px, leading], i) => e && (
        <g key={i}>
          <line x1={px} y1={y} x2={leading ? px - 12 : px + 12} y2={y} stroke="var(--muted)" strokeWidth={2} strokeDasharray="3 3" />
          <text x={leading ? px - 16 : px + 16} y={y + 3} textAnchor={leading ? 'end' : 'start'} className="chart-text" style={{ fill: e.kind === 'тупой' ? 'var(--warm)' : 'var(--accent)', fontWeight: 600 }}>{endText(e)}</text>
        </g>
      ))}
      {product.junctions.map((j, i) => {
        const risky = j.kind === 'тупые концы' || isPalindromic(j)
        return (
          <g key={i} onClick={() => onPick(selected === i ? null : i)} style={{ cursor: 'pointer' }}>
            <rect x={x(j.boundary) - 1.5} y={y - h / 2 - 5} width={selected === i ? 4 : 3} height={h + 10} rx={1.5} fill={risky ? 'var(--warm)' : 'var(--text)'} />
            <text x={x(j.boundary)} y={y - h / 2 - 10} textAnchor="middle" className="chart-text" style={{ fill: risky ? 'var(--warm)' : 'var(--text)', fontWeight: 600 }}>
              {j.kind === 'тупые концы' ? 'тупой' : j.kind === 'перекрытие' ? `${j.shared.length} п.н.` : text(j.shared)}
            </text>
          </g>
        )
      })}
    </svg>
  )
}

/** The two strands around a junction: the shared part in accent, the seams the ligase closes as dashes. */
function JunctionView({ product, j }: { product: Product; j: Junction }) {
  const flank = 9
  const n = Math.max(product.record.bases.length, 1)
  const shared = j.shared.length
  const from = j.position - flank
  const total = flank + shared + flank
  const top = Array.from({ length: total }, (_, i) => product.record.bases[(((from + i) % n) + n) % n] ?? 'N')
  const bottom = top.map((b) => complement(b))
  const explanation = j.kind === 'липкие концы'
    ? `Выступы ${j.overhang ?? ''}-${text(j.shared)} совпали и спарились; лигаза зашила по нику в каждой цепи: шов ковалентный, следа в последовательности нет.${isPalindromic(j) ? ' Выступ комплементарен сам себе, поэтому фрагмент мог встать и другой стороной.' : ''}`
    : j.kind === 'тупые концы'
      ? 'Тупой конец к тупому: лигаза сшивает, но медленно и без выбора стороны. В пробирке такой стык часто не выходит вовсе, а фрагмент может встать наоборот.'
      : `Концы фрагментов совпадают на ${shared} п.н.: экзонуклеаза откусывает одну цепь, концы отжигаются, полимераза достраивает брешь, лигаза зашивает. Шва в последовательности нет.`
  return (
    <div className="col" style={{ gap: 8, padding: 10, borderRadius: 10, background: 'var(--panel-fill)' }}>
      <div className="row wrap" style={{ gap: 8 }}>
        <Chip tone={j.kind === 'тупые концы' ? 'warn' : 'accent'}>{j.kind}</Chip>
        <span className="small bold">{j.left} → {j.right}</span>
        <span className="small muted num">позиция {fmtInt(j.position + 1)}</span>
        {shared > 0 && <span className="small muted">{shared} п.н. общего</span>}
        {j.tm != null && <Chip tone="accent">Tm {fmt(j.tm, 0)} °C</Chip>}
      </div>
      <div className="strands">
        {[top, bottom].map((line, row) => (
          <div key={row} className="mono small row" style={{ gap: 0 }}>
            <span className="tiny muted" style={{ width: 18 }}>{row === 0 ? "5'" : "3'"}</span>
            {line.map((b, i) => {
              const inShared = i >= flank && i < flank + shared
              const seam = (j.kind === 'липкие концы' && ((j.overhang === "5'" ? row === 0 : row === 1) ? i === flank : i === flank + shared)) || (j.kind === 'тупые концы' && i === flank)
              return <span key={i} className={inShared ? 'accent-text bold' : ''} style={{ width: 13, textAlign: 'center', borderLeft: seam ? '2px dashed var(--warm)' : undefined }}>{b}</span>
            })}
          </div>
        ))}
      </div>
      <div className="small muted">{explanation}</div>
    </div>
  )
}

// MARK: Overlap PCR (SOE)

interface SoePrimer { name: string; sequence: number[]; tailLength: number; annealingLength: number; tm: number | null; report: { warnings?: string[] } }
interface SoeJunction { index: number; left: string; right: string; overlap: number[]; leftArm: number; rightArm: number; insert: number[]; overlapTm: number | null; overlapGC: number; forwardInner: SoePrimer; reverseInner: SoePrimer; position: number; unique: boolean; siteCount: number; warnings: string[] }
interface Round1 { fragment: string; template: string; forwardPrimer: string; reversePrimer: string; amplicon: number[] }
interface SoeResult { product: SeqRecord; junctions: SoeJunction[]; outerForward: SoePrimer; outerReverse: SoePrimer; round1: Round1[]; round2Note: string; finalProductChecks: boolean; warnings: string[] }
interface Row { key: string; molecule: string; useSelection: boolean; reversed: boolean; insert: string }

function OverlapPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const tm = useApp((s) => s.tm)!
  const molecules = useMolecules(d.id)
  const base = defaults.overlapPCR as any
  const [p, setP] = usePanel(d.id, 'soe', () => ({
    rows: [] as Row[], targetTm: base.targetTm ?? 60, minOverlap: base.minOverlap as number, maxOverlap: base.maxOverlap as number,
    result: null as SoeResult | null, show: false, junction: 0, seeded: false,
  }))
  const { busy, error, run } = useRun()
  if (!p.seeded) {
    const hasSel = !!d.sel && d.sel.start !== d.sel.end
    setP({ seeded: true, rows: [{ key: newId(), molecule: '', useSelection: hasSel, reversed: false, insert: '' }, { key: newId(), molecule: molecules[0]?.id ?? '', useSelection: false, reversed: false, insert: '' }] })
  }
  const rows = p.rows
  const setRows = (next: Row[]) => setP({ rows: next, result: null })
  const patch = (i: number, x: Partial<Row>) => setRows(rows.map((r, k) => (k === i ? { ...r, ...x } : r)))
  const move = (i: number, step: number) => { const j = i + step; if (j < 0 || j >= rows.length) return; const next = [...rows]; [next[i], next[j]] = [next[j], next[i]]; setRows(next) }
  const go = () => run(async () => {
    const fragments = []
    for (const [i, row] of rows.entries()) {
      const own = !row.molecule
      const source = own ? d.record : await recordOfItem(row.molecule)
      if (!source) throw new Error(`не удалось прочитать участок ${i + 1}`)
      let start = 0
      let end = source.bases.length
      let name = `${source.name} #${i + 1}`
      if (own && row.useSelection && d.sel && d.sel.start !== d.sel.end) {
        const n = d.record.bases.length
        start = d.sel.start
        end = d.sel.end > n ? d.sel.end - n : d.sel.end
        name = `${source.name} · выделение #${i + 1}`
      }
      const insert = row.insert ? await rpc<string>('dna.clean', [row.insert]) : ''
      fragments.push({ name, source, start, end, reversed: row.reversed, insertAfter: [...insert].map((c) => c.charCodeAt(0)) })
    }
    if (fragments.length < 2) throw new Error('нужно хотя бы два участка')
    const settings = { ...base, targetTm: p.targetTm, minOverlap: Math.max(2, Math.round(p.minOverlap)), maxOverlap: Math.max(2, Math.round(p.maxOverlap)), conditions: tm }
    const result = await rpc<SoeResult | null>('overlapPCR.design', [fragments, settings], 'Проектирую сшивку')
    if (!result) throw new Error('спроектировать не удалось: участки слишком короткие или перекрытия не подобрались')
    setP({ result, junction: 0 })
  })
  const r = p.result
  const j = r && r.junctions[Math.min(p.junction, r.junctions.length - 1)]
  const allPrimers = r ? [r.outerForward, ...r.junctions.flatMap((x) => [x.reverseInner, x.forwardInner]), r.outerReverse] : []
  return (
    <div className="tool">
      <Card title="Оверлап-ПЦР (SOE)" icon={Merge}>
        <div className="small muted">Сшивает два и более ампликона за счёт комплементарных хвостов: каждый внутренний праймер несёт хвостом конец соседнего участка, перекрытие собирает молекулу во втором раунде ПЦР, без фермента и без лигазы.</div>
        <Expander open={p.show} onToggle={() => setP({ show: !p.show })} title="Настройки перекрытия">
          <div className="col" style={{ gap: 6 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Целевая Tm перекрытия" value={p.targetTm} onChange={(targetTm) => setP({ targetTm, result: null })} unit="°C" step={0.5} />
              <Num label="Перекрытие от" value={p.minOverlap} onChange={(minOverlap) => setP({ minOverlap, result: null })} unit="п.н." min={2} />
              <Num label="до" value={p.maxOverlap} onChange={(maxOverlap) => setP({ maxOverlap, result: null })} unit="п.н." min={2} />
            </div>
            <div className="small muted">Наше соглашение: перекрытие 15–40 п.н. с Tm около 60 °C — обычная практика SOE/Gibson, а не опубликованная константа.</div>
          </div>
        </Expander>
      </Card>
      <Card title="Участки в порядке сшивки" icon={ListOrdered} actions={<button className="pill accent sm" disabled={busy || rows.length < 2} onClick={go}><Merge size={13} />Спроектировать</button>}>
        {rows.map((row, i) => (
          <div key={row.key} className="col" style={{ gap: 6, padding: 8, borderRadius: 10, background: 'var(--panel-fill)' }}>
            <div className="row wrap" style={{ gap: 8 }}>
              <span className="chip tint num" style={{ width: 24, justifyContent: 'center' }}>{i + 1}</span>
              <Select value={row.molecule} onChange={(molecule) => patch(i, { molecule })} width={260}
                items={[{ id: '', label: `${d.record.name} (открыта)` }, ...molecules.map((m) => ({ id: m.id, label: m.label }))]} />
              {!row.molecule && d.sel && d.sel.start !== d.sel.end && <Switch checked={row.useSelection} onChange={(useSelection) => patch(i, { useSelection })} label="выделение" />}
              <Switch checked={row.reversed} onChange={(reversed) => patch(i, { reversed })} label="обратный" />
              <span className="grow" />
              <button className="pill ghost icon sm" disabled={i === 0} onClick={() => move(i, -1)} title="Выше"><ChevronUp size={13} /></button>
              <button className="pill ghost icon sm" disabled={i === rows.length - 1} onClick={() => move(i, 1)} title="Ниже"><ChevronDown size={13} /></button>
              <button className="pill ghost icon sm" disabled={rows.length <= 2} onClick={() => setRows(rows.filter((_, k) => k !== i))} title="Убрать"><Trash2 size={13} /></button>
            </div>
            {i < rows.length - 1 && (
              <div className="row" style={{ gap: 6, paddingLeft: 28 }}>
                <span className="tiny muted">↳</span>
                <input className="input mono" style={{ width: 320 }} placeholder="вставка в стык (линкер), необязательно" value={row.insert} onChange={(e) => patch(i, { insert: e.target.value })} />
              </div>
            )}
          </div>
        ))}
        <div><button className="pill sm" onClick={() => setRows([...rows, { key: newId(), molecule: molecules[0]?.id ?? '', useSelection: false, reversed: false, insert: '' }])}>Добавить участок</button></div>
        <ErrorNote error={error} />
        {busy && <Wait text="Проектирую сшивку" inline />}
      </Card>
      {r && (
        <>
          <Card title="Продукт сшивки" icon={ArrowRight} result actions={<button className="pill accent sm" title="Сохранить предсказанный продукт как новую последовательность рядом с открытой" onClick={() => void createSequence(r.product, r.product.name)}>Создать файл</button>}>
            <div className="row wrap" style={{ gap: 10 }}>
              <b style={{ fontSize: 17 }}>{fmtInt(r.product.bases.length)} п.н.</b>
              <Chip>{plural(r.product.features.length, 'признак', 'признака', 'признаков')}</Chip>
              <Chip tone={r.finalProductChecks ? 'ok' : 'warn'}>{r.finalProductChecks ? 'внешние праймеры дают один продукт' : 'внешние праймеры не сходятся'}</Chip>
            </div>
            <div className="small muted">Предсказан сборкой по перекрытиям из ампликонов первого раунда: общая часть учтена один раз, признаки перенесены со сдвигом.</div>
          </Card>
          <Card title={plural(r.junctions.length, 'Стык', 'Стыка', 'Стыков')} icon={Merge}>
            {r.junctions.length > 1 && <Segmented value={String(p.junction)} onChange={(v) => setP({ junction: Number(v) })} items={r.junctions.map((x, i) => ({ id: String(i), label: `${x.left} ↔ ${x.right}` }))} full />}
            {j && (
              <>
                <div className="stats">
                  <Stat label="Перекрытие" value={j.overlap.length} unit="п.н." />
                  <Stat label="Tm перекрытия" value={j.overlapTm == null ? 'неизвестно' : fmt(j.overlapTm, 1)} unit={j.overlapTm == null ? undefined : '°C'} />
                  <Stat label="GC" value={fmt(j.overlapGC, 0)} unit="%" />
                  <Stat label="Плечи" value={`${j.leftArm} + ${j.rightArm}`} />
                  <Stat label="Посадка" value={j.unique ? 'уникально' : `в ${j.siteCount} местах`} tone={j.unique ? 'ok' : 'bad'} />
                </div>
                <div className="col" style={{ gap: 4, padding: 10, borderRadius: 10, background: 'var(--panel-fill)' }}>
                  <span className="tiny muted">Общая часть обоих ампликонов (стык):</span>
                  <span className="mono small selectable" style={{ overflowWrap: 'anywhere' }}>
                    <span className="accent-text">{text(j.overlap).slice(0, j.leftArm)}</span>
                    <span className="warm-text">{text(j.insert)}</span>
                    <span className="accent-text" style={{ opacity: 0.75 }}>{text(j.overlap).slice(text(j.overlap).length - j.rightArm)}</span>
                  </span>
                  <span className="tiny muted">конец «{j.left}»{j.insert.length ? ` · вставка ${j.insert.length} нт` : ''} · начало «{j.right}»</span>
                </div>
                <Notes items={j.warnings} />
              </>
            )}
          </Card>
          <Card title="Праймеры" icon={ArrowRight} actions={<button className="pill sm" title="Имя и последовательность через табуляцию, как в форме заказа олигонуклеотидов"
            onClick={async () => { if (await copyText(allPrimers.map((x) => `${x.name}\t${text(x.sequence)}`).join('\n'))) toast('Праймеры скопированы', 'ok') }}><Copy size={13} />Копировать все</button>}>
            <div className="small muted">Хвост внутреннего праймера (тёплым) повторяет конец соседнего участка; 3'-часть садится на матрицу. Внешние праймеры: на концы всей сшивки.</div>
            {allPrimers.map((x, i) => (
              <div key={i} style={{ padding: 8, borderRadius: 9, background: 'var(--panel-fill)' }}>
                <PrimerRow name={x.name} seq={text(x.sequence)} tail={x.tailLength} annealing={x.annealingLength} tm={x.tm} warnings={x.report?.warnings ?? []} />
              </div>
            ))}
          </Card>
          <Card title="План в два раунда" icon={ListOrdered}>
            <b className="small">Первый раунд: по одной ПЦР на участок</b>
            {r.round1.map((x, i) => (
              <div key={i} className="frag-row">
                <span className="chip tint num" style={{ width: 24, justifyContent: 'center' }}>{i + 1}</span>
                <div className="col grow" style={{ gap: 1, minWidth: 0 }}>
                  <b className="small ellipsis">{x.fragment} · матрица «{x.template}»</b>
                  <span className="tiny muted">праймеры: {x.forwardPrimer} + {x.reversePrimer} → ампликон {fmtInt(x.amplicon.length)} п.н.</span>
                </div>
              </div>
            ))}
            <div className="row" style={{ gap: 6 }}><Merge size={14} className="accent-text" /><span className="small">{r.round2Note}</span></div>
          </Card>
          <Notes items={r.warnings} />
        </>
      )}
    </div>
  )
}

// MARK: Cloning strategy

type Issue = Record<string, unknown>
interface Candidate { id: string; upstreamEnzyme: string; downstreamEnzyme: string; upstreamEnd: DnaEnd; downstreamEnd: DnaEnd; orientations: string[]; insertNeedsTails: boolean; vectorSelfLigates: boolean; issues: Issue[]; penalty: number }
const ISSUE_TEXT: Record<string, string> = {
  vectorSelfLigation: 'концы вектора совместимы между собой: он может замкнуться без вставки',
  bluntEnd: 'тупой конец: лигируется медленно, и вставка может встать наоборот',
  ambiguousOrientation: 'вставка встаёт в обе стороны: направление не задано',
  insertNeedsTails: 'сайты придётся добавить вставке ПЦР-хвостами',
}
const issueText = (i: Issue) => ISSUE_TEXT[Object.keys(i)[0]] ?? Object.keys(i)[0]

function StrategyPanel({ d }: { d: Doc }) {
  const chosen = useApp((s) => s.chosen)
  const defaults = useApp((s) => s.defaults)!
  const enzymes = useEnzymes()
  const molecules = useMolecules(d.id)
  const [p, setP] = usePanel(d.id, 'strategy', () => ({
    vectorId: '', vector: null as SeqRecord | null, target: 'whole', from: '', to: '', set: 'common' as 'common' | 'chosen' | 'nonRedundant',
    allowSingle: true, result: null as Candidate[] | null, title: '', key: '', picked: null as string | null,
  }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  const sel = d.sel && d.sel.start !== d.sel.end ? d.sel : null
  const insertCore = sel ? { start: sel.start, end: sel.end > n ? sel.end - n : sel.end } : { start: 0, end: n }
  const common: string[] = defaults.commonEnzymes ?? []
  const nonRedundant = useMemo(() => enzymes.filter((e) => e.unique), [enzymes])
  const picked: EnzymeInfo[] | null = p.set === 'chosen' ? enzymes.filter((e) => chosen.includes(e.name)) : p.set === 'nonRedundant' ? nonRedundant : enzymes.filter((e) => common.includes(e.name))
  // Reading the vector: once per pick; a feature that looks like a polylinker becomes the target.
  useEffect(() => {
    let alive = true
    if (!p.vectorId) { setP({ vector: null }); return }
    recordOfItem(p.vectorId).then((v) => {
      if (!alive || !v) return
      const words = ['mcs', 'polylinker', 'multiple cloning', 'полилинкер']
      const i = v.features.findIndex((f) => f.type !== 'source' && f.segments.length > 0 && words.some((w) => (f.qualifiers.find((q) => q.key === 'label' || q.key === 'gene')?.value ?? '').toLowerCase().includes(w)))
      setP({ vector: v, target: i >= 0 ? `f${i}` : 'whole', result: null })
    }).catch(() => { if (alive) setP({ vector: null }) })
    return () => { alive = false }
  }, [p.vectorId])
  const v = p.vector
  const targetItems = useMemo(() => {
    if (!v) return []
    return v.features.map((f, i) => ({ f, i })).filter(({ f }) => f.type !== 'source' && f.segments.length > 0).slice(0, 300)
      .map(({ f, i }) => {
        const start = Math.min(...f.segments.map((s) => s.start))
        const end = Math.max(...f.segments.map((s) => s.end))
        const name = f.qualifiers.find((q) => q.key === 'label')?.value ?? f.type
        return { id: `f${i}`, label: `${name} · ${rangeText(start, end, v.bases.length)}` }
      })
  }, [v])
  const region = useMemo(() => {
    if (!v) return null
    const len = v.bases.length
    if (p.target === 'whole') return { start: 0, end: len }
    if (p.target === 'range') {
      const a = Number(p.from.trim()), b = Number(p.to.trim())
      if (!Number.isInteger(a) || !Number.isInteger(b) || a < 1 || b < 1 || a > len || b > len) return null
      if (a <= b || v.circular) return { start: a - 1, end: b }
      return null
    }
    const i = Number(p.target.slice(1))
    const f = v.features[i]
    if (!f) return null
    const start = Math.min(...f.segments.map((s) => s.start))
    const end = Math.max(...f.segments.map((s) => s.end))
    return { start, end: end === 0 && start > 0 ? len : end }
  }, [v, p.target, p.from, p.to])
  const key = `${p.vectorId}|${p.target}|${p.from}|${p.to}|${p.set}|${p.set === 'chosen' ? chosen.join(',') : ''}|${p.allowSingle}|${insertCore.start}|${insertCore.end}`
  const go = () => run(async () => {
    if (!v || !region || !picked?.length) return
    const request = { vector: v, vectorTarget: region, insert: d.record, insertCore, enzymes: picked.map((e) => e.enzyme), allowSingleEnzyme: p.allowSingle }
    const title = `вставка ${rangeText(insertCore.start, insertCore.end, n)} → ${v.name}, участок ${rangeText(region.start, region.end, v.bases.length)}`
    const result = await rpc<Candidate[]>('cloning.candidates', [request], 'Перебираю ферменты')
    setP({ result, title, key, picked: null })
  })
  const found = p.result
  const clean = found ? found.filter((c) => c.issues.length === 0).length : 0
  const selfLig = found ? found.filter((c) => c.vectorSelfLigates).length : 0
  const copyOne = async (c: Candidate) => {
    const title = c.upstreamEnzyme === c.downstreamEnzyme ? c.upstreamEnzyme : `${c.upstreamEnzyme} + ${c.downstreamEnzyme}`
    const lines = [
      `${title}: ${c.orientations.length > 1 ? 'вставка встаёт в обе стороны' : `ориентация вставки: ${c.orientations[0] ?? 'не определена'}`}`,
      `правый конец вектора — ${c.upstreamEnzyme}, ${endText(c.upstreamEnd)}; левый — ${c.downstreamEnzyme}, ${endText(c.downstreamEnd)}`,
      c.insertNeedsTails ? 'сайты добавляются вставке ПЦР-хвостами' : 'вставка вырезается теми же ферментами',
      ...c.issues.map((i) => `замечание: ${issueText(i)}`),
    ]
    if (await copyText(lines.join('\n'))) toast('Вариант скопирован', 'ok')
  }
  return (
    <div className="tool">
      <Card title="Стратегия клонирования" icon={Wand2} actions={<button className="pill accent sm" disabled={busy || !v || !region || !picked?.length} onClick={go}><Scissors size={13} />{busy ? 'Подбираю…' : 'Подобрать ферменты'}</button>}>
        <div className="row wrap" style={{ gap: 10 }}>
          <Chip tone={sel ? 'accent' : 'warn'} title="Участок этой записи, который должен уцелеть: ферменты, режущие внутри него, не берутся.">
            {sel ? `вставка: ${rangeText(sel.start, sel.end, n)}` : `вставка: вся запись, ${fmtInt(n)} п.н.`}
          </Chip>
          <ArrowRight size={13} className="muted" />
          <span className="numline"><span className="muted">Вектор</span>
            <Select value={p.vectorId} onChange={(vectorId) => setP({ vectorId, result: null })} items={[{ id: '', label: 'выберите…' }, ...molecules]} width={260} />
          </span>
          {v && (
            <span className="numline"><span className="muted">Участок вектора</span>
              <Select value={p.target} onChange={(target) => setP({ target, result: null })} width={300}
                items={[{ id: 'whole', label: 'весь вектор' }, { id: 'range', label: 'по координатам' }, ...targetItems]} />
              <Help>Где должен лечь разрез вектора, обычно полилинкер. Выберите признак вектора или задайте координаты.</Help>
            </span>
          )}
          {v && p.target === 'range' && (
            <span className="row" style={{ gap: 6 }}>
              <input className="input num" style={{ width: 72 }} placeholder="от" value={p.from} onChange={(e) => setP({ from: e.target.value, result: null })} />
              <span className="muted">..</span>
              <input className="input num" style={{ width: 72 }} placeholder="до" value={p.to} onChange={(e) => setP({ to: e.target.value, result: null })} />
              <span className="small muted">из {fmtInt(v.bases.length)}</span>
            </span>
          )}
        </div>
        <div className="row wrap" style={{ gap: 12 }}>
          <span className="numline"><span className="muted">Ферменты</span>
            <Select value={p.set} onChange={(s) => setP({ set: s as any, result: null })} width={300} items={[
              { id: 'common', label: `Популярные для клонирования (${common.length})` },
              { id: 'chosen', label: `Мой набор (${chosen.length})` },
              { id: 'nonRedundant', label: `Вся база без изошизомеров (${nonRedundant.length})` },
            ]} />
          </span>
          <Switch checked={p.allowSingle} onChange={(allowSingle) => setP({ allowSingle, result: null })} label="Один фермент на оба конца" title="Показывать и варианты по одному сайту: обычно вектор тогда замыкается сам, а направление вставки не задано" />
        </div>
        <div className="small muted">Берутся ферменты, которые режут вектор ровно один раз и внутри выбранного участка и не режут вставку; метил-зависимые не рассматриваются. Подходят ли концы друг другу, решает тот же расчёт лигирования, что и на вкладке сборки. Буферы для двойной рестрикции здесь не учитываются.</div>
        <Notes items={[
          v && p.target === 'whole' ? 'Участок вектора не задан: разрез допускается где угодно, в том числе в ориджине или гене устойчивости. Обычно выбирают полилинкер.' : null,
          v && !region ? `Координаты участка вектора заданы неверно: нужны числа от 1 до ${fmtInt(v.bases.length)}${v.circular ? '.' : ', начало не больше конца.'}` : null,
          v && v.recordsInFile > 1 ? `В файле вектора ${v.recordsInFile} записей: берётся первая.` : null,
          p.set === 'chosen' && chosen.length === 0 ? '«Мой набор» пуст: отметьте ферменты на вкладке рестрикции.' : null,
          found && p.key !== key ? `Входные данные изменились после подбора: список ниже относится к прежним (${p.title}). Нажмите «Подобрать ферменты» ещё раз.` : null,
        ]} />
        <ErrorNote error={error} />
        {busy && <Wait text="Перебираю пары ферментов" inline />}
      </Card>
      {!found && !busy && <Empty icon={Scissors} title={v ? 'Варианты не подобраны' : 'Выберите вектор'}
        text={v ? 'Нажмите «Подобрать ферменты»: будут перебраны пары, которые вскрывают вектор в выбранном участке и не режут вставку.' : 'Вставка — выделенный участок этой записи. Вектор — другой файл; в нём укажите участок, где должен лечь разрез (обычно полилинкер).'} />}
      {found && found.length === 0 && <Empty icon={Scissors} title="Вариантов нет" text="Ни один фермент набора не режет вектор ровно один раз внутри выбранного участка, не задевая вставку, либо концы не сшиваются. Расширьте участок вектора или возьмите другой набор ферментов." />}
      {found && found.length > 0 && (
        <>
          <div className="row wrap" style={{ gap: 8 }}>
            <span className="small muted grow ellipsis">{p.title}</span>
            <Chip tone="accent">{plural(found.length, 'вариант', 'варианта', 'вариантов')}</Chip>
            <Chip tone={clean > 0 ? 'ok' : undefined}>без замечаний {clean}</Chip>
            {selfLig > 0 && <Chip tone="bad">вектор замыкается сам: {selfLig}</Chip>}
          </div>
          {found.map((c) => {
            const single = c.upstreamEnzyme === c.downstreamEnzyme
            const oneWay = c.orientations.length === 1
            return (
              <div key={c.id} className={`assay ${p.picked === c.id ? 'on' : ''}`} onClick={() => setP({ picked: c.id })}>
                <div className="row wrap" style={{ gap: 10 }}>
                  <b style={{ minWidth: 130 }}>{single ? c.upstreamEnzyme : `${c.upstreamEnzyme} + ${c.downstreamEnzyme}`}</b>
                  {single && <Chip tone="warn">один фермент</Chip>}
                  <Chip tone={oneWay ? 'accent' : 'warn'} title="Ориентация относительно записи вставки">{oneWay ? `ориентация вставки: ${c.orientations[0]}` : 'вставка встаёт в обе стороны'}</Chip>
                  <Chip tone={c.insertNeedsTails ? 'warn' : 'ok'}>{c.insertNeedsTails ? 'нужны ПЦР-хвосты' : 'вставка вырезается как есть'}</Chip>
                  {c.vectorSelfLigates && <Chip tone="bad">вектор замыкается сам</Chip>}
                  <span className="grow" />
                  <Stat label="Правый конец вектора" value={endText(c.upstreamEnd)} help={`${c.upstreamEnzyme}. К нему пришивается начало вставки (в прямой ориентации).`} />
                  <Stat label="Левый конец вектора" value={endText(c.downstreamEnd)} help={`${c.downstreamEnzyme}. К нему пришивается конец вставки: этот стык замыкает кольцо.`} />
                  <button className="pill ghost icon sm" title="Скопировать вариант" onClick={(e) => { e.stopPropagation(); void copyOne(c) }}><Copy size={13} /></button>
                </div>
                {c.issues.length === 0
                  ? <div className="row small success-text" style={{ gap: 6 }}><Check size={13} />Замечаний нет: концы вектора липкие и между собой не совместимы, вставка встаёт в одну сторону, хвосты не нужны.</div>
                  : <Notes items={c.issues.map(issueText)} />}
              </div>
            )
          })}
        </>
      )}
    </div>
  )
}
