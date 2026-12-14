// Restriction tab: the enzyme list with the digest and its gel, the buffer adviser for double digests, and host
// methylation against the sites. Sites, fragments, buffer advice and methylation status all come from the core.

import { useEffect, useRef, useState, useSyncExternalStore } from 'react'
import { Check as CheckIcon, Circle, CircleCheck, Copy, FileSpreadsheet, Lock, Pencil, Plus, Scissors, Star, Trash2, X } from 'lucide-react'
import { copyText, fileToBase64, isDesktop, pickBrowserFiles, pickFiles, rpc, saveText } from '../lib/api'
import { ENZYME_DISPLAYS, fail, setChosen, setGroup, setSel, setView, toast, useApp, usePanel, type Doc, type EnzymeDisplay } from '../lib/store'
import type { Cutter, Fragment } from '../lib/types'
import { fmt, fmtInt, plural, rangeText } from '../lib/seq'
import { Card, Chip, Empty, Help, Notes, Segmented, Select, Sheet, Switch, Wait } from '../components/ui'
import { ErrorNote, GroupBar, useRun } from '../components/tools'
import { ask, menu } from '../components/dialogs'
import { Gel, type GelLane } from '../components/Gel'
import { Splitter, usePaneSize } from '../components/panes'

type Group = 'sites' | 'buffers' | 'methylation'
const GROUPS: { id: Group; label: string }[] = [{ id: 'sites', label: 'Сайты' }, { id: 'buffers', label: 'Буферы' }, { id: 'methylation', label: 'Метилирование' }]

export function RestrictionTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.restriction as Group) ?? 'sites')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('restriction', g)} />
      {group === 'sites' ? <SitesPanel d={d} /> : group === 'buffers' ? <BuffersPanel d={d} /> : <MethylationPanel d={d} />}
    </>
  )
}

// MARK: The user's marks on enzymes: favourites and own tags (kept in the app's settings, not in a file)

const FAV = 'избранное'
let tagMap: Record<string, string[]> = (() => { try { return JSON.parse(localStorage.getItem('gc.enzymeTags') ?? '{}') } catch { return {} } })()
const tagListeners = new Set<() => void>()
function saveTags(next: Record<string, string[]>) {
  tagMap = Object.fromEntries(Object.entries(next).filter(([, v]) => v.length))
  localStorage.setItem('gc.enzymeTags', JSON.stringify(tagMap))
  tagListeners.forEach((f) => f())
}
const useEnzymeTags = () => useSyncExternalStore((f) => { tagListeners.add(f); return () => tagListeners.delete(f) }, () => tagMap)
function toggleTag(enzyme: string, tag: string) {
  const own = tagMap[enzyme] ?? []
  saveTags({ ...tagMap, [enzyme]: own.includes(tag) ? own.filter((t) => t !== tag) : [...own, tag].sort() })
}

// MARK: Sites

function SitesPanel({ d }: { d: Doc }) {
  const chosen = useApp((s) => s.chosen)
  const display = useApp((s) => s.view.enzymes)
  const tags = useEnzymeTags()
  const [p, setP] = usePanel(d.id, 'sites', () => ({ search: '', cuts: 0, methyl: false, iso: false, supplier: '', tag: '', picked: null as string | null }))
  // the digest below the list can be made taller or shorter by its top edge
  const panel = useRef<HTMLDivElement>(null)
  const [digestH, setDigestH, resetDigestH] = usePaneSize('digest', 300, 120, 2000)
  const cutters = d.cutters
  if (!cutters) return <div className="tool"><Wait text="Ищу сайты ферментов" /></div>
  const chosenSet = new Set(chosen)
  const q = p.search.trim().toLowerCase()
  const allTags = [...new Set(Object.values(tags).flat())].sort((a, b) => (a === FAV ? -1 : b === FAV ? 1 : a.localeCompare(b, 'ru')))
  const rows = cutters.enzymes.filter((e) => {
    const on = chosenSet.has(e.name)
    if (!p.methyl && e.methyl && !on) return false
    if (!p.iso && !e.unique && !on) return false
    if (p.supplier && !e.suppliers.includes(p.supplier)) return false
    const own = tags[e.name] ?? []
    if (p.tag && !own.includes(p.tag)) return false
    if (q && !e.name.toLowerCase().includes(q) && !e.site.toLowerCase().includes(q) && !own.some((t) => t.toLowerCase().includes(q))) return false
    // ticked enzymes stay visible, or the tick could not be removed (a non-cutter is hidden by the "cutters" filter)
    if (on && !q) return true
    return p.cuts === -1 ? e.count === 0 : p.cuts === 0 ? e.count > 0 : e.count === p.cuts
  }).sort((a, b) => {
    const ca = chosenSet.has(a.name), cb = chosenSet.has(b.name)
    if (ca !== cb) return ca ? -1 : 1
    const fa = tags[a.name]?.includes(FAV) ?? false, fb = tags[b.name]?.includes(FAV) ?? false
    if (fa !== fb) return fa ? -1 : 1
    return a.name.localeCompare(b.name, 'en', { numeric: true })
  })
  const toggle = (name: string) => setChosen(chosenSet.has(name) ? chosen.filter((x) => x !== name) : [...chosen, name].sort())
  const pick = (e: Cutter) => {
    setP({ picked: e.name })
    const s = e.sites[0]
    if (s) setSel({ start: s.position, end: s.position + s.length })
  }
  const rowMenu = (ev: React.MouseEvent, e: Cutter) => {
    ev.preventDefault()
    const own = tags[e.name] ?? []
    menu(ev, [
      { label: own.includes(FAV) ? 'Убрать из избранного' : 'В избранное', onClick: () => toggleTag(e.name, FAV) },
      { label: 'Новая метка…', onClick: async () => { const t = (await ask({ title: `Метка для ${e.name}`, label: 'Например: есть в лаборатории' }))?.trim(); if (t && !own.includes(t)) toggleTag(e.name, t) } },
      ...(own.filter((t) => t !== FAV).length ? [{ label: '', sep: true }, ...own.filter((t) => t !== FAV).map((t) => ({ label: `Снять метку «${t}»`, onClick: () => toggleTag(e.name, t) }))] : []),
      ...(allTags.filter((t) => t !== FAV && !own.includes(t)).length ? [{ label: '', sep: true }, ...allTags.filter((t) => t !== FAV && !own.includes(t)).map((t) => ({ label: `Пометить «${t}»`, onClick: () => toggleTag(e.name, t) }))] : []),
      { label: '', sep: true },
      { label: 'Скопировать название и сайт', onClick: async () => { if (await copyText(`${e.name}\t${e.notation}`)) toast('Скопировано', 'ok') } },
    ])
  }
  const suppliers = Object.entries(cutters.suppliers).sort((a, b) => a[1].localeCompare(b[1]))
  return (
    <div className="enz-panel" ref={panel} style={{ gridTemplateRows: `auto minmax(110px, 1fr) ${digestH}px` }}>
      <div className="enz-controls">
        <div className="row wrap" style={{ gap: 10 }}>
          <input className="input" style={{ width: 190 }} placeholder="Фермент, сайт или метка" value={p.search} onChange={(e) => setP({ search: e.target.value })} />
          <Segmented value={String(p.cuts)} onChange={(v) => setP({ cuts: Number(v) })} items={[{ id: '0', label: 'Режут' }, { id: '1', label: '1' }, { id: '2', label: '2' }, { id: '3', label: '3' }, { id: '-1', label: 'Не режут' }]} />
          <Select value={p.supplier} onChange={(supplier) => setP({ supplier })} width={170} items={[{ id: '', label: 'Все поставщики' }, ...suppliers.map(([k, v]) => ({ id: k, label: v }))]} />
          <span className="row" style={{ gap: 4 }}><Switch checked={p.iso} onChange={(iso) => setP({ iso })} label="Изошизомеры" /><Help>Ферменты с тем же сайтом и разрезом, что у показанного. По умолчанию виден один представитель.</Help></span>
          <span className="row" style={{ gap: 4 }}><Switch checked={p.methyl} onChange={(methyl) => setP({ methyl })} label="Метил-зависимые" /><Help>DpnI, MspJI и другие режут только метилированную ДНК, по умолчанию скрыты.</Help></span>
          <span className="grow" />
          <Chip tone={chosen.length ? 'accent' : undefined}>выбрано {chosen.length}</Chip>
          <Chip title="База ферментов">REBASE {cutters.dbVersion} · {cutters.enzymes.length}</Chip>
        </div>
        <div className="row wrap small" style={{ gap: 10 }}>
          <span className="muted grow">Отметьте ферменты: они режут молекулу ниже и входят в «Мой набор» на карте.</span>
          <span className="numline"><span className="muted">На карте</span><Select value={display} onChange={(v) => setView({ enzymes: v as EnzymeDisplay })} items={ENZYME_DISPLAYS} /></span>
          {allTags.length > 0 && <Select value={p.tag} onChange={(tag) => setP({ tag })} items={[{ id: '', label: 'Все метки' }, ...allTags.map((t) => ({ id: t, label: t === FAV ? '★ избранное' : t }))]} title="Показывать только ферменты с этой меткой" />}
          {chosen.length > 0 && <button className="pill sm ghost" onClick={() => setChosen([])}>Снять отметки</button>}
        </div>
        {cutters.reduced && <Notes items={['Последовательность длиннее 2 млн п.н.: анализ только по популярным ферментам.']} />}
      </div>
      <div className="enz-table-wrap">
        <table className="table enz-table">
          <thead><tr><th style={{ width: 30 }} /><th style={{ width: 24 }} /><th>Фермент</th><th>Сайт</th><th>Разрезы</th><th>Где режет</th><th>Концы</th><th>Метки</th></tr></thead>
          <tbody>
            {rows.map((e) => {
              const on = chosenSet.has(e.name), own = tags[e.name] ?? [], fav = own.includes(FAV)
              return (
                <tr key={e.name} className={`clickable ${p.picked === e.name ? 'on' : ''}`} onClick={() => pick(e)} onContextMenu={(ev) => rowMenu(ev, e)}
                  title={`Поставщики: ${[...e.suppliers].map((c) => cutters.suppliers[c] ?? c).join(', ') || 'нет данных'}`}>
                  <td><button className="icon-btn" title={on ? 'Убрать из набора' : 'Добавить в набор и рестрикцию'} onClick={(ev) => { ev.stopPropagation(); toggle(e.name) }}>{on ? <CircleCheck size={17} className="accent-text" /> : <Circle size={17} className="faint" />}</button></td>
                  <td><button className="icon-btn" title={fav ? 'Убрать из избранного' : 'В избранное'} onClick={(ev) => { ev.stopPropagation(); toggleTag(e.name, FAV) }}><Star size={13} className={fav ? 'warm-text' : 'faint'} fill={fav ? 'currentColor' : 'none'} /></button></td>
                  <td className="bold" style={e.methyl ? { color: 'var(--warm)' } : undefined} title={e.methyl ? 'Режет только метилированную ДНК' : undefined}>{e.name}</td>
                  <td className="mono">{e.notation}</td>
                  <td><Chip tone={e.count === 0 ? undefined : e.count === 1 ? 'accent' : 'warn'}>{e.count === 0 ? 'не режет' : `${e.count}×`}</Chip></td>
                  <td className="small muted num">{e.omitted ? 'слишком много сайтов для показа' : e.cuts.slice(0, 8).map(fmtInt).join(', ') + (e.cuts.length > 8 ? ' …' : '')}</td>
                  <td><Chip>{e.overhang.length === 0 ? 'тупые' : `${e.overhang.kind} +${e.overhang.length}`}</Chip></td>
                  <td className="small muted">{own.filter((t) => t !== FAV).join(', ')}</td>
                </tr>
              )
            })}
          </tbody>
        </table>
        {rows.length === 0 && <Empty icon={Scissors} title="Ферментов нет" text="Измените поиск или фильтр числа разрезов." />}
      </div>
      <Digest d={d} />
      <Splitter dir="y" size={digestH} sign={-1} onReset={resetDigestH} style={{ bottom: digestH - 4 }}
        onSize={(v) => setDigestH(Math.min(v, (panel.current?.clientHeight ?? 900) - 230))} />
    </div>
  )
}

/** Fragments of the digest with the ticked enzymes and the virtual gel. */
function Digest({ d }: { d: Doc }) {
  const chosen = useApp((s) => s.chosen)
  const [frags, setFrags] = useState<Fragment[] | null>(null)
  const cutters = d.cutters!
  const chosenSet = new Set(chosen)
  const cutting = cutters.enzymes.filter((e) => chosenSet.has(e.name) && e.count > 0 && !e.omitted)
  const tooMany = cutters.enzymes.filter((e) => chosenSet.has(e.name) && e.omitted).map((e) => e.name)
  const names = cutting.map((e) => e.name)
  const idle = chosen.filter((x) => !names.includes(x) && !tooMany.includes(x)).sort((a, b) => a.localeCompare(b, 'en', { numeric: true }))
  const n = d.record.bases.length
  useEffect(() => {
    if (d.analyzing) return
    const sites = cutting.flatMap((e) => e.sites)
    if (!sites.length) { setFrags([]); return }
    let live = true
    rpc<Fragment[]>('restriction.digest', [d.record, sites], 'Считаю фрагменты').then((f) => live && setFrags(f)).catch(fail)
    return () => { live = false }
  }, [d.cutters, d.analyzing, names.join(',')]) // eslint-disable-line react-hooks/exhaustive-deps
  const list = frags ?? []
  const counts = new Map<number, number>()
  for (const f of list) counts.set(f.length, (counts.get(f.length) ?? 0) + 1)
  const digest: GelLane = { label: names.length === 1 ? names[0] : 'Рестр.', bands: [...counts.keys()].sort((a, b) => b - a).map((size) => ({ size, strong: counts.get(size)! > 1 })) }
  // uncut circular DNA runs unlike linear DNA of the same length (supercoiled), so the control lane is drawn for a linear molecule only
  const lanes: GelLane[] = d.record.circular ? [digest] : [{ label: 'Целая', bands: [{ size: n }] }, digest]
  const end = (enzyme: string | null, overhang: string) => enzyme ? <span><b>{enzyme}</b> <span className="mono muted small">{overhang || 'тупой'}</span></span> : <span className="muted">конец молекулы</span>
  const report = () => [`Рестрикция ${d.record.name} (${fmtInt(n)} п.н., ${d.record.circular ? 'кольцевая' : 'линейная'}): ${names.join(' + ')}`,
    ...[...list].sort((a, b) => b.length - a.length).map((f) => `${f.length}\t${rangeText(f.start, f.end, n)}\t${f.leftEnzyme ?? 'конец'}\t${f.rightEnzyme ?? 'конец'}`)].join('\n')
  return (
    <div className="enz-digest">
      <div className="grow" style={{ minWidth: 0 }}>
        <div className="row" style={{ gap: 8, marginBottom: 6 }}>
          <Scissors size={15} className="accent-text" />
          <b className="ellipsis">{names.length ? names.join(' + ') : 'Рестрикция'}</b>
          {list.length > 0 && <Chip tone="accent">{plural(list.length, 'фрагмент', 'фрагмента', 'фрагментов')}</Chip>}
          <span className="grow" />
          {list.length > 0 && <button className="pill sm" onClick={async () => { if (await copyText(report())) toast('Фрагменты скопированы', 'ok') }}><Copy size={13} />Скопировать</button>}
        </div>
        {idle.length > 0 && <div className="small muted selectable" style={{ marginBottom: 6 }}>Отмечены, но не режут: {idle.join(', ')}</div>}
        {tooMany.length > 0 && <div className="small muted" style={{ marginBottom: 6 }}>Больше 400 сайтов, в рестрикцию не входят: {tooMany.join(', ')}</div>}
        {chosen.length === 0 ? <div className="muted small">Отметьте ферменты в таблице выше: здесь появятся фрагменты и гель.</div>
          : names.length === 0 ? <div className="muted small">Выбранные ферменты не режут эту последовательность.</div>
          : !frags ? <Wait text="Считаю фрагменты" /> : (
            <div className="col" style={{ gap: 3 }}>
              {[...list].sort((a, b) => b.length - a.length).map((f, i) => (
                <div key={i} className="frag-row">
                  <b className="num" style={{ width: 96 }}>{fmtInt(f.length)} п.н.</b>
                  <span className="small muted num" style={{ width: 130 }}>{rangeText(f.start, f.end, n)}</span>
                  <span className="grow">{end(f.leftEnzyme, f.leftOverhang)}</span>
                  <span className="grow">{end(f.rightEnzyme, f.rightOverhang)}</span>
                  <button className="pill sm" onClick={() => setSel({ start: f.start, end: f.end <= f.start ? f.end + n : f.end })}>Выделить</button>
                </div>
              ))}
            </div>
          )}
      </div>
      {list.length > 0 && <div className="gel-box"><div className="small muted bold" style={{ marginBottom: 4 }}>Гель</div><Gel lanes={lanes} height={250} /></div>}
    </div>
  )
}

// MARK: Buffers

interface Activity { low: number; high: number; isBelow: boolean }
interface BufferEntry { enzyme: string; activities: Record<string, Activity>; recommended: string | null; temperature: number | null; notes: string }
interface BufferTable { source: string; buffers: string[]; entries: BufferEntry[] }
interface EnzymeActivity { enzyme: string; activity: Activity | null; level: number; recommended: boolean; temperature: number | null }
interface Candidate { buffer: string; activities: EnzymeActivity[]; level: number; limiting: string | null; limitingActivity: Activity | null }
interface Step { number: number; buffer: string; enzymes: EnzymeActivity[]; level: number }
interface Advice { source: string; missing: string[]; candidates: Candidate[]; verdict: 'simultaneous' | 'reduced' | 'sequential' | 'undetermined'; best: Candidate | null; sequential: Step[]; needsCleanup: boolean; temperaturesDiffer: boolean; summary: string; notes: string[] }

const actLabel = (a: Activity) => (a.isBelow ? `<${fmt(a.high, 1).replace(',0', '')}%` : a.low === a.high ? `${fmt(a.low, 1).replace(',0', '')}%` : `${fmt(a.low, 1).replace(',0', '')}–${fmt(a.high, 1).replace(',0', '')}%`)
const LEVELS = ['полная активность', 'сниженная активность', 'нет данных', 'не подходит']
const LEVEL_TONE: ('ok' | 'warn' | undefined | 'bad')[] = ['ok', 'warn', undefined, 'bad']
const VERDICT = { simultaneous: 'Общий буфер есть', reduced: 'Общий буфер со сниженной активностью', sequential: 'Общего буфера нет', undetermined: 'Буфер неизвестен' }
const VERDICT_TONE = { simultaneous: 'ok', reduced: 'warn', sequential: 'bad', undetermined: undefined } as const
const CLEANUP = 'Между шагами нужна очистка ДНК или смена буфера: шаги идут в разных буферах.'
const CONVENTION = 'Пороги 75% и 50% — соглашение GCLab, а не данные производителя; запись «<10» и диапазон оцениваются по нижней границе.'
const FORMAT = [
  'CSV. Первая непустая строка без «#» — заголовок: первый столбец — фермент, дальше по столбцу на буфер; название столбца и есть название буфера.',
  'В клетке — активность фермента в этом буфере в процентах: «75», «75 %», «37,5», запись «<10» (ниже 10 %) или диапазон «50-100». Пустая клетка, «-», «?», «n/a», «н/д» — данных нет; это не ноль.',
  'Необязательные столбцы узнаются по названию: Recommended (рекомендуемый буфер), Temperature (температура инкубации, °C), Notes (примечания).',
  'Разделитель — «;», «,» или табуляция, определяется по заголовку. Строки с «#» — комментарии; строка «# source: …» задаёт источник таблицы, он показывается рядом с ответом.',
  'Кодировка — UTF-8, UTF-16 с BOM или Windows-1251. Клетка в кавычках может содержать разделитель; перенос строки внутри клетки не поддерживается.',
  'Названия ферментов сравниваются без учёта регистра, пробелов и знаков: «HindIII» и «Hind III» — одна строка, а «EcoRI» и «EcoRI-HF» — разные.',
  'JSON. {"source": "…", "buffers": ["A", "B"], "enzymes": [{"name": "…", "activity": {"A": 100, "B": "<10"}, "recommended": "A", "temperature": 37, "notes": "…"}]}. Обязательны buffers, enzymes и name.',
]
const norm = (s: string) => s.toLowerCase().replace(/[^\p{L}\p{N}]/gu, '')

interface StoredTable { name: string; path: string | null; data: string }
const storedTable = (): StoredTable | null => { try { return JSON.parse(localStorage.getItem('gc.bufferTable') ?? 'null') } catch { return null } }

function BuffersPanel({ d }: { d: Doc }) {
  const chosen = useApp((s) => s.chosen)
  const [file, setFile] = useState<StoredTable | null>(storedTable)
  const [table, setTable] = useState<BufferTable | null>(null)
  const [problem, setProblem] = useState<string | null>(null)
  const [advice, setAdvice] = useState<Advice | null>(null)
  const [picked, setPicked] = useState<string[]>(() => { try { return JSON.parse(localStorage.getItem('gc.bufferQuery') ?? '[]') } catch { return [] } })
  const [scope, setScope] = useState<'table' | 'chosen' | 'all'>(() => (localStorage.getItem('gc.bufferScope') as any) ?? 'table')
  const [search, setSearch] = useState('')
  const [showFormat, setShowFormat] = useState(false)
  const [listW, setListW, resetListW] = usePaneSize('bufferList', 300, 220, 560)
  // the table editor: open with these enzymes added as rows (null: closed)
  const [editing, setEditing] = useState<string[] | null>(null)

  const parse = async (f: StoredTable) => {
    try { setTable(await rpc<BufferTable>('digestBuffers.parse', [f.data], 'Читаю таблицу буферов')); setProblem(null) }
    catch (e: any) { setTable(null); setProblem(`${f.name}: ${e.message}`) }
  }
  useEffect(() => { if (file) void parse(file) }, []) // eslint-disable-line react-hooks/exhaustive-deps
  const keepFile = (f: StoredTable | null) => {
    setFile(f)
    if (f) { try { localStorage.setItem('gc.bufferTable', JSON.stringify(f)) } catch { /* too big for the settings: it stays for this session */ } void parse(f) }
    else { localStorage.removeItem('gc.bufferTable'); setTable(null); setProblem(null) }
  }
  const choose = async () => {
    try {
      if (isDesktop) {
        const [path] = await pickFiles('Таблица буферов', ['csv', 'tsv', 'txt', 'json'], false)
        if (path) keepFile({ name: path.split(/[\\/]/).pop()!, path, data: await rpc<string>('fs.readBytes', [path]) })
      } else {
        const [f] = await pickBrowserFiles('.csv,.tsv,.txt,.json', false)
        if (f) keepFile({ name: f.name, path: null, data: await fileToBase64(f) })
      }
    } catch (e) { fail(e) }
  }
  const reread = async () => {
    if (!file?.path) return
    try { keepFile({ ...file, data: await rpc<string>('fs.readBytes', [file.path]) }); toast('Таблица перечитана', 'ok') } catch (e) { fail(e) }
  }
  const template = async () => { try { await saveText('digest_buffers_template.csv', await rpc<string>('app.bufferTemplate')) } catch (e) { fail(e) } }
  const setQuery = (next: string[]) => { setPicked(next); localStorage.setItem('gc.bufferQuery', JSON.stringify(next)) }
  const saveEdited = async (json: string): Promise<string | null> => {
    try { await rpc<BufferTable>('digestBuffers.parseJSON', [json]) } catch (e: any) { return e.message ?? String(e) }
    keepFile({ name: !file ? 'Таблица GCLab' : file.path ? `${file.name}, изменена в GCLab` : file.name, path: null, data: utf8Base64(json) })
    toast('Таблица буферов сохранена', 'ok')
    return null
  }
  const editor = editing && (
    <BufferEditor table={table} add={editing} enzymes={(d.cutters?.enzymes ?? []).map((e) => e.name)} chosen={chosen} onSave={saveEdited} onClose={() => setEditing(null)} />
  )

  useEffect(() => {
    if (!table || picked.length === 0) { setAdvice(null); return }
    let live = true
    rpc<Advice>('digestBuffers.advise', [picked, table]).then((a) => live && setAdvice(a)).catch(fail)
    return () => { live = false }
  }, [table, picked.join(',')]) // eslint-disable-line react-hooks/exhaustive-deps

  if (!table) {
    return (
      <div className="tool">
        <Card title="Буферы для двойной рестрикции" icon={FileSpreadsheet}>
          <div>Чтобы подобрать общий буфер для двух и более ферментов, загрузите таблицу активности ферментов в буферах вашего производителя. В самой программе этих чисел нет.</div>
          <div className="small muted">Таблицу можно заполнить прямо здесь: названия буферов, проценты активности, рекомендуемый буфер и температура. Ферменты из вашего набора уже будут в списке.</div>
          <div className="row wrap">
            <button className="pill accent" onClick={() => setEditing(chosen)}><Pencil size={13} />Заполнить в приложении</button>
            <button className="pill" onClick={choose}>Выбрать файл…</button>
            {file?.path && <button className="pill" onClick={reread}>Перечитать</button>}
            <button className="pill" onClick={template}>Скачать шаблон…</button>
            {file && <button className="pill" onClick={() => keepFile(null)}>Забыть файл</button>}
          </div>
          <ErrorNote error={problem} />
        </Card>
        <Card title="Формат файла"><div className="col small muted selectable" style={{ gap: 6 }}>{FORMAT.map((t, i) => <div key={i}>{t}</div>)}</div></Card>
        {editor}
      </div>
    )
  }

  const inTable = new Set(table.entries.map((e) => norm(e.enzyme)))
  const known = new Map((d.cutters?.enzymes ?? []).map((e) => [norm(e.name), e]))
  const items: { name: string; site: string; cuts: number; inTable: boolean }[] = [
    ...(d.cutters?.enzymes ?? []).map((e) => ({ name: e.name, site: e.site, cuts: e.count, inTable: inTable.has(norm(e.name)) })),
    // rows of the user's table that the enzyme base does not know (EcoRI-HF and the like)
    ...table.entries.filter((e) => !known.has(norm(e.enzyme))).map((e) => ({ name: e.enzyme, site: '', cuts: 0, inTable: true })),
  ]
  const q = search.trim().toLowerCase()
  const mine = new Set(chosen)
  const pickedSet = new Set(picked)
  const marked = items.filter((x) => pickedSet.has(x.name))
  const rest = items.filter((x) => !pickedSet.has(x.name) && (q ? x.name.toLowerCase().includes(q) || x.site.toLowerCase().includes(q) : scope === 'table' ? x.inTable : scope === 'chosen' ? mine.has(x.name) : true))
  const list = [...(q ? marked.filter((x) => x.name.toLowerCase().includes(q) || x.site.toLowerCase().includes(q)) : marked), ...rest].slice(0, 400)
  const missing = new Set(advice?.missing ?? [])
  const cell = (a: EnzymeActivity, isMissing: boolean) => (
    <span className="row" style={{ gap: 4 }}>
      <Chip tone={isMissing ? 'warn' : LEVEL_TONE[a.level]}>{isMissing ? 'нет в таблице' : a.activity ? actLabel(a.activity) : 'нет данных'}</Chip>
      {a.recommended && <Star size={11} className="warm-text" fill="currentColor" aria-label="рекомендуемый буфер" />}
    </span>
  )
  const reportText = (a: Advice) => [
    `Буфер для: ${picked.join(', ')}`, `${VERDICT[a.verdict]}. ${a.summary}`,
    ...a.candidates.map((c, i) => `${i + 1}\t${c.buffer}\t${c.activities.map((x) => `${x.enzyme} ${missing.has(x.enzyme) ? 'нет в таблице' : x.activity ? actLabel(x.activity) : 'нет данных'}`).join('\t')}\t${LEVELS[c.level]}`),
    ...a.sequential.map((s) => `Шаг ${s.number}: буфер «${s.buffer}» — ${s.enzymes.map((x) => `${x.enzyme} ${x.activity ? actLabel(x.activity) : 'нет данных'}`).join(', ')}`),
    ...a.notes, `Источник чисел: ${table.source || 'источник таблицы не указан'}`, CONVENTION,
  ].join('\n')
  const visibleNotes = (advice?.notes ?? []).filter((x) => x !== CLEANUP)
  const stepNames = new Set((advice?.sequential ?? []).flatMap((s) => s.enzymes.map((e) => e.enzyme)))
  const outside = advice && advice.sequential.length ? picked.filter((x) => !stepNames.has(x)) : []
  return (
    <div className="buf-panel">
      <div className="buf-bar">
        <FileSpreadsheet size={16} className="accent-text" />
        <div className="grow" style={{ minWidth: 0 }}>
          <b className={table.source ? '' : 'warm-text'}>Источник: {table.source || 'источник таблицы не указан'}</b>
          <div className="tiny muted ellipsis">{file?.name} · буферов {table.buffers.length} · ферментов {table.entries.length}</div>
        </div>
        <button className="pill sm accent" onClick={() => setEditing([])}><Pencil size={13} />Изменить таблицу</button>
        {file?.path && <button className="pill sm" onClick={reread}>Перечитать</button>}
        <button className="pill sm" onClick={choose}>Выбрать другой файл…</button>
        <button className="pill sm" onClick={template}>Скачать шаблон…</button>
        <button className="pill sm" onClick={() => keepFile(null)}>Забыть таблицу</button>
      </div>
      {problem && <div style={{ padding: '0 16px' }}><ErrorNote error={problem} /></div>}
      <div className="buf-split" style={{ gridTemplateColumns: `${listW}px minmax(0, 1fr)` }}>
        <Splitter dir="x" size={listW} sign={1} onSize={setListW} onReset={resetListW} style={{ left: 16 + listW + 3 }} />
        <div className="buf-pick">
          <input className="input" placeholder="Фермент или сайт" value={search} onChange={(e) => setSearch(e.target.value)} />
          <Segmented full value={scope} onChange={(v) => { setScope(v); localStorage.setItem('gc.bufferScope', v) }} items={[{ id: 'table', label: 'В таблице' }, { id: 'chosen', label: 'Мой набор' }, { id: 'all', label: 'Все' }]} />
          <div className="buf-list">
            {list.map((x) => {
              const on = pickedSet.has(x.name)
              return (
                <button key={x.name} className={`pick-row ${on ? 'on' : ''}`} onClick={() => setQuery(on ? picked.filter((y) => y !== x.name) : [...picked, x.name])}>
                  {on ? <CircleCheck size={16} className="accent-text" /> : <Circle size={16} className="faint" />}
                  <b>{x.name}</b>
                  <span className="mono small muted ellipsis grow" style={{ textAlign: 'left' }}>{x.site}</span>
                  {x.cuts > 0 && <Chip title="Разрезов в открытой последовательности">{x.cuts}×</Chip>}
                  {!x.inTable && <Chip tone="warn">нет в таблице</Chip>}
                </button>
              )
            })}
            {list.length === 0 && <div className="muted small" style={{ padding: 12 }}>Ферментов нет. Измените поиск или список.</div>}
          </div>
        </div>
        <div className="tool" style={{ padding: '0 16px 18px 0' }}>
          <Card title="Ферменты запроса" icon={Scissors} actions={picked.length > 0 ? <button className="pill sm ghost" onClick={() => setQuery([])}>Снять все</button> : undefined}>
            {picked.length === 0 ? <div className="muted">Отметьте в списке слева два фермента или больше.</div> : (
              <div className="row wrap">
                {picked.map((name) => (
                  <span key={name} className="chip btn" onClick={() => setQuery(picked.filter((y) => y !== name))} title="Убрать из запроса">
                    <b>{name}</b>{missing.has(name) && <span className="warm-text"> · нет в таблице</span>} <X size={11} />
                  </span>
                ))}
                {picked.length < 2 && <span className="muted small">Для двойного гидролиза отметьте ещё один фермент.</span>}
              </div>
            )}
          </Card>
          {advice && (
            <>
              <Card result title={<span className={VERDICT_TONE[advice.verdict] === 'ok' ? 'success-text' : VERDICT_TONE[advice.verdict] === 'warn' ? 'warm-text' : VERDICT_TONE[advice.verdict] === 'bad' ? 'danger-text' : ''}>{VERDICT[advice.verdict]}</span>}
                actions={<button className="pill sm" onClick={async () => { if (await copyText(reportText(advice))) toast('Ответ скопирован', 'ok') }}><Copy size={13} />Скопировать</button>}>
                <div className="selectable">{advice.summary}</div>
                {advice.best && (
                  <div className="stats">
                    <div className="stat"><div className="stat-label">Буфер</div><div className="stat-value">{advice.best.buffer}</div></div>
                    <div className="stat"><div className="stat-label">Оценка буфера</div><div className="stat-value" style={{ fontSize: 14 }}>{LEVELS[advice.best.level]}</div></div>
                    {advice.best.limiting && <div className="stat"><div className="stat-label">Ограничивающий фермент</div><div className="stat-value">{advice.best.limiting}{advice.best.limitingActivity && <small> {actLabel(advice.best.limitingActivity)}</small>}</div></div>}
                  </div>
                )}
                {advice.temperaturesDiffer && <div><Chip tone="warn">температуры инкубации в таблице разные</Chip></div>}
                {advice.missing.length > 0 && (
                  <div className="row" style={{ gap: 10, alignItems: 'flex-start' }}>
                    <div className="grow"><Notes items={[`Нет в таблице: ${advice.missing.join(', ')}. Это не нулевая активность: данных нет, поэтому буфер не называется.`]} /></div>
                    <button className="pill sm" onClick={() => setEditing(advice.missing)}><Plus size={13} />Добавить в таблицу</button>
                  </div>
                )}
                <div className="small"><b className={table.source ? '' : 'warm-text'}>Источник чисел: {table.source || 'источник таблицы не указан'}</b></div>
                <div className="small muted">{CONVENTION}</div>
              </Card>
              <Card title="Буферы таблицы: от лучшего к худшему" flush>
                <div className="table-wrap">
                  <table className="table">
                    <thead><tr><th>№</th><th>Буфер</th>{picked.map((x) => <th key={x}>{x}</th>)}<th>Оценка</th><th>Ограничивает</th></tr></thead>
                    <tbody>
                      {advice.candidates.map((c, i) => (
                        <tr key={c.buffer} className={advice.best?.buffer === c.buffer ? 'on' : ''}>
                          <td className="muted num">{i + 1}</td>
                          <td className="bold">{c.buffer}</td>
                          {picked.map((x) => { const a = c.activities.find((y) => y.enzyme === x); return <td key={x}>{a ? cell(a, missing.has(x)) : '—'}</td> })}
                          <td><Chip tone={LEVEL_TONE[c.level]}>{LEVELS[c.level]}</Chip></td>
                          <td className="small">{c.limiting ? `${c.limiting}${c.limitingActivity ? ` — ${actLabel(c.limitingActivity)}` : ''}` : '—'}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
                <div className="small muted" style={{ padding: '8px 14px' }}>★ — буфер, который таблица рекомендует для фермента. «Нет данных» и «нет в таблице» — не ноль: буфер с пропуском не рекомендуется и не отвергается, пока в нём нет фермента с заведомо низкой активностью.</div>
              </Card>
              {advice.sequential.length > 0 && (
                <Card title={advice.verdict === 'sequential' ? 'Последовательный гидролиз' : 'Вариант с полной активностью: последовательный гидролиз'}>
                  {advice.sequential.map((s, i) => (
                    <div key={s.number} className="col" style={{ gap: 4 }}>
                      {i > 0 && advice.sequential[i - 1].buffer !== s.buffer && <div className="small warm-text" style={{ paddingLeft: 12 }}>↓ очистка ДНК или смена буфера</div>}
                      <div className="frag-row">
                        <Chip tone="accent">шаг {s.number}</Chip>
                        <b>Буфер «{s.buffer}»</b>
                        {s.enzymes.map((e) => <span key={e.enzyme} className="row" style={{ gap: 4 }}>{e.enzyme} — {cell(e, false)}</span>)}
                        <span className="grow" />
                        <Chip tone={LEVEL_TONE[s.level]}>{LEVELS[s.level]}</Chip>
                      </div>
                    </div>
                  ))}
                  {advice.needsCleanup && <Notes items={[CLEANUP]} />}
                  {outside.length > 0 && <Notes items={[`В шаги не вошли, в таблице для них нет данных: ${outside.join(', ')}.`]} />}
                </Card>
              )}
              {visibleNotes.length > 0 && <Card title="Пояснения"><Notes items={visibleNotes} /></Card>}
            </>
          )}
          <div>
            <button className="pill sm ghost" onClick={() => setShowFormat(!showFormat)}>{showFormat ? 'Скрыть формат файла таблицы' : 'Формат файла таблицы'}</button>
            {showFormat && <div className="col small muted selectable" style={{ gap: 6, marginTop: 6 }}>{FORMAT.map((t, i) => <div key={i}>{t}</div>)}</div>}
          </div>
        </div>
      </div>
      {editor}
    </div>
  )
}

// MARK: Buffer table editor

interface DraftRow { key: number; name: string; cells: string[]; recommended: string; temperature: string; notes: string }
interface Draft { source: string; buffers: string[]; rows: DraftRow[] }

let draftKey = 0
const blankRow = (name: string, buffers: number): DraftRow => ({ key: ++draftKey, name, cells: Array(buffers).fill(''), recommended: '', temperature: '', notes: '' })
const actText = (a: Activity) => (a.isBelow ? `<${a.high}` : a.low === a.high ? `${a.low}` : `${a.low}-${a.high}`)

function draftOf(table: BufferTable | null, add: string[]): Draft {
  const buffers = table ? [...table.buffers] : ['Буфер 1', 'Буфер 2']
  const rows: DraftRow[] = (table?.entries ?? []).map((e) => ({
    key: ++draftKey, name: e.enzyme, cells: buffers.map((b) => (e.activities[b] ? actText(e.activities[b]) : '')),
    recommended: e.recommended ?? '', temperature: e.temperature != null ? String(e.temperature) : '', notes: e.notes,
  }))
  const have = new Set(rows.map((r) => norm(r.name)))
  for (const name of add) if (!have.has(norm(name))) { rows.push(blankRow(name, buffers.length)); have.add(norm(name)) }
  if (!rows.length) rows.push(blankRow('', buffers.length))
  return { source: table?.source ?? '', buffers, rows }
}

/** The JSON the core reads (the same format as a JSON file of the table). Rows without a name are left out. */
function draftJson(d: Draft): string {
  return JSON.stringify({
    source: d.source.trim(),
    buffers: d.buffers.map((b) => b.trim()),
    enzymes: d.rows.filter((r) => r.name.trim()).map((r) => ({
      name: r.name.trim(),
      activity: Object.fromEntries(d.buffers.map((b, i) => [b.trim(), r.cells[i]?.trim() || null])),
      recommended: r.recommended.trim() || null,
      temperature: r.temperature.trim() || null,
      notes: r.notes.trim(),
    })),
  }, null, 1)
}

/** The same table as CSV, to open in a spreadsheet or give to a colleague; GCLab reads it back. */
function draftCsv(d: Draft): string {
  const cell = (v: string) => (/[;"\n]/.test(v) ? `"${v.replace(/"/g, '""')}"` : v)
  const lines = [`# source: ${d.source.trim()}`, ['Enzyme', ...d.buffers, 'Recommended', 'Temperature', 'Notes'].map(cell).join(';')]
  for (const r of d.rows.filter((x) => x.name.trim())) lines.push([r.name, ...r.cells, r.recommended, r.temperature, r.notes].map((v) => cell(v.trim())).join(';'))
  return lines.join('\n') + '\n'
}

const utf8Base64 = (text: string) => {
  const bytes = new TextEncoder().encode(text)
  let s = ''
  for (let i = 0; i < bytes.length; i += 0x8000) s += String.fromCharCode(...bytes.subarray(i, i + 0x8000))
  return btoa(s)
}

/** Fill in or change the table of enzyme activity in buffers right in the app. The numbers are checked by
 *  the core exactly as a file would be; an error names the enzyme and the buffer. */
function BufferEditor({ table, add, enzymes, chosen, onSave, onClose }: {
  table: BufferTable | null; add: string[]; enzymes: string[]; chosen: string[]
  onSave: (json: string) => Promise<string | null>; onClose: () => void
}) {
  const [draft, setDraft] = useState<Draft>(() => draftOf(table, add))
  const [error, setError] = useState<string | null>(null)
  const [busy, setBusy] = useState(false)
  const patchRow = (key: number, patch: Partial<DraftRow>) => setDraft((x) => ({ ...x, rows: x.rows.map((r) => (r.key === key ? { ...r, ...patch } : r)) }))
  const setCell = (key: number, i: number, v: string) => setDraft((x) => ({ ...x, rows: x.rows.map((r) => (r.key === key ? { ...r, cells: r.cells.map((c, j) => (j === i ? v : c)) } : r)) }))
  const addBuffer = () => setDraft((x) => ({ ...x, buffers: [...x.buffers, `Буфер ${x.buffers.length + 1}`], rows: x.rows.map((r) => ({ ...r, cells: [...r.cells, ''] })) }))
  const renameBuffer = (i: number, name: string) => setDraft((x) => ({
    ...x, buffers: x.buffers.map((b, j) => (j === i ? name : b)),
    // a recommendation follows its buffer when the buffer is renamed
    rows: x.rows.map((r) => (r.recommended && r.recommended === x.buffers[i] ? { ...r, recommended: name } : r)),
  }))
  const removeBuffer = (i: number) => setDraft((x) => ({
    ...x, buffers: x.buffers.filter((_, j) => j !== i),
    rows: x.rows.map((r) => ({ ...r, cells: r.cells.filter((_, j) => j !== i), recommended: r.recommended === x.buffers[i] ? '' : r.recommended })),
  }))
  const addRows = (names: string[]) => setDraft((x) => {
    const have = new Set(x.rows.map((r) => norm(r.name)).filter(Boolean))
    const fresh = names.filter((n) => !have.has(norm(n)))
    // an empty last row is filled first
    const rows = x.rows.filter((r) => r.name.trim() || r.cells.some(Boolean))
    return { ...x, rows: [...rows, ...(fresh.length ? fresh : ['']).map((n) => blankRow(n, x.buffers.length))] }
  })
  const fromSet = chosen.filter((n) => !draft.rows.some((r) => norm(r.name) === norm(n)))
  const save = async () => {
    setBusy(true)
    const problem = await onSave(draftJson(draft))
    setBusy(false)
    if (problem) setError(problem); else onClose()
  }
  const exportCsv = async () => { try { await saveText('буферы_ферментов.csv', draftCsv(draft)) } catch (e) { fail(e) } }
  return (
    <Sheet title="Таблица буферов" size="full" onClose={onClose}
      foot={<>
        <div className="grow small" style={{ minWidth: 0 }}>{error ? <span className="danger-text">{error}</span> : <span className="muted">Активность в процентах: 100, 75, «&lt;10» или «50-100». Пустая клетка значит, что данных нет; это не ноль.</span>}</div>
        <button className="pill" onClick={exportCsv} title="Таблица в формате CSV: открыть в Excel или передать коллеге">Сохранить в файл…</button>
        <button className="pill" onClick={onClose}>Отмена</button>
        <button className="pill accent" disabled={busy} onClick={save}>Готово</button>
      </>}>
      <div className="col" style={{ gap: 12 }}>
        <div className="row wrap" style={{ gap: 10 }}>
          <span className="numline grow"><span className="muted">Источник чисел</span>
            <input className="input grow" placeholder="Производитель и год таблицы, например: каталог NEB, 2026" value={draft.source} onChange={(e) => setDraft({ ...draft, source: e.target.value })} /></span>
          <button className="pill sm" onClick={addBuffer}><Plus size={13} />Буфер</button>
          <button className="pill sm" onClick={() => addRows([''])}><Plus size={13} />Фермент</button>
          {fromSet.length > 0 && <button className="pill sm" onClick={() => addRows(fromSet)} title={fromSet.join(', ')}><Plus size={13} />Из моего набора ({fromSet.length})</button>}
        </div>
        <datalist id="gc-enzyme-names">{enzymes.map((n) => <option key={n} value={n} />)}</datalist>
        <div className="table-wrap buf-edit">
          <table className="table">
            <thead>
              <tr>
                <th style={{ minWidth: 130 }}>Фермент</th>
                {draft.buffers.map((b, i) => (
                  <th key={i} className="buf-col">
                    <span className="row" style={{ gap: 2 }}>
                      <input className="input sm" value={b} onChange={(e) => renameBuffer(i, e.target.value)} aria-label="Название буфера" />
                      <button className="icon-btn" title="Убрать буфер" disabled={draft.buffers.length < 2} onClick={() => removeBuffer(i)}><X size={12} /></button>
                    </span>
                  </th>
                ))}
                <th>Рекомендуемый</th>
                <th>°C</th>
                <th style={{ minWidth: 160 }}>Примечания</th>
                <th />
              </tr>
            </thead>
            <tbody>
              {draft.rows.map((r) => (
                <tr key={r.key}>
                  <td><input className="input sm bold" list="gc-enzyme-names" placeholder="Название" value={r.name} onChange={(e) => patchRow(r.key, { name: e.target.value })} /></td>
                  {draft.buffers.map((_, i) => (
                    <td key={i}><input className="input sm num" placeholder="—" value={r.cells[i] ?? ''} onChange={(e) => setCell(r.key, i, e.target.value)} /></td>
                  ))}
                  <td><Select value={r.recommended} onChange={(recommended) => patchRow(r.key, { recommended })} items={[{ id: '', label: '—' }, ...draft.buffers.filter((b) => b.trim()).map((b) => ({ id: b, label: b }))]} /></td>
                  <td><input className="input sm num" style={{ width: 54 }} placeholder="—" value={r.temperature} onChange={(e) => patchRow(r.key, { temperature: e.target.value })} /></td>
                  <td><input className="input sm" placeholder="BSA, SAM…" value={r.notes} onChange={(e) => patchRow(r.key, { notes: e.target.value })} /></td>
                  <td><button className="icon-btn" title="Убрать фермент" onClick={() => setDraft((x) => ({ ...x, rows: x.rows.filter((y) => y.key !== r.key) }))}><Trash2 size={13} /></button></td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <div className="small muted">Таблица хранится в GCLab. Файл, из которого она была прочитана, не меняется; чтобы получить файл, нажмите «Сохранить в файл…».</div>
      </div>
    </Sheet>
  )
}

// MARK: Methylation

interface MRow {
  check: { enzyme: string; position: number; strand: number; status: string; overlapping: string[]; note: string; fix: string | null }
  answer: 'blocked' | 'unknown' | 'impaired' | 'insensitive' | 'clean'
  start: number; end: number; runs: { text: string; inSite: boolean; marked: boolean }[]; windowFirst: number; windowLast: number; details: string[]; dependsOnNeighbours: boolean
}
interface MResult { rows: MRow[]; blocked: number; unknown: number; impaired: number; insensitive: number; clean: number; skipped: string[]; reduced: boolean; methylases: { name: string; motif: string; modification: string; deficient: string; strains: string }[] }
const ANSWER: Record<MRow['answer'], { label: string; tone: 'bad' | 'warn' | 'ok' | undefined }> = {
  blocked: { label: 'блокирован', tone: 'bad' }, unknown: { label: 'неизвестно', tone: 'warn' }, impaired: { label: 'замедлен', tone: 'warn' },
  insensitive: { label: 'не блокирован', tone: 'ok' }, clean: { label: 'не блокирован', tone: 'ok' },
}
const M_FILTERS = [{ id: 'all', label: 'Все сайты' }, { id: 'marked', label: 'С меткой' }, { id: 'blocked', label: 'Блокированы' }, { id: 'unknown', label: 'Неизвестно' }] as const
const ALL_METHYLASES = ['Dam', 'Dcm', 'EcoKI']

function MethylationPanel({ d }: { d: Doc }) {
  const chosen = useApp((s) => s.chosen)
  const [strain, setStrain] = useState<string[]>(() => { try { return JSON.parse(localStorage.getItem('gc.strain') ?? 'null') ?? ALL_METHYLASES } catch { return ALL_METHYLASES } })
  const [p, setP] = usePanel(d.id, 'methyl', () => ({ all: false, filter: 'marked' as (typeof M_FILTERS)[number]['id'], search: '', allowLong: false, result: null as MResult | null, open: null as string | null }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  const long = n > 2_000_000
  useEffect(() => {
    if (!n || (long && !p.allowLong)) return
    void run(async () => setP({ result: await rpc<MResult>('app.methylation', [d.record, p.all ? null : chosen, strain], 'Проверяю метилирование сайтов') }))
  }, [d.record, p.all, p.allowLong, strain.join(','), p.all ? '' : chosen.join(',')]) // eslint-disable-line react-hooks/exhaustive-deps
  const toggle = (name: string) => { const next = strain.includes(name) ? strain.filter((x) => x !== name) : ALL_METHYLASES.filter((x) => x === name || strain.includes(x)); setStrain(next); localStorage.setItem('gc.strain', JSON.stringify(next)) }
  const r = p.result
  const q = p.search.trim().toLowerCase()
  const rows = (r?.rows ?? []).filter((x) => {
    if (q && !x.check.enzyme.toLowerCase().includes(q)) return false
    return p.filter === 'all' ? true : p.filter === 'marked' ? x.answer !== 'clean' : p.filter === 'blocked' ? x.answer === 'blocked' || x.answer === 'impaired' : x.answer === 'unknown'
  })
  const shown = rows.slice(0, 500)
  const report = () => ['Фермент\tСайт\tОтвет\tМетилазы\tПояснение', ...rows.map((x) => `${x.check.enzyme}\t${rangeText(x.start, x.end, n)}\t${x.check.status}\t${x.check.overlapping.join(', ')}\t${x.check.note}`)].join('\n')
  const meths = r?.methylases ?? ALL_METHYLASES.map((name) => ({ name, motif: '', modification: '', deficient: '', strains: '' }))
  return (
    <div className="tool">
      <Card title="Метилирование хозяина и сайты рестрикции" icon={Lock} actions={r && rows.length > 0 ? <button className="pill sm" onClick={async () => { if (await copyText(report())) toast('Список скопирован', 'ok') }}><Copy size={13} />Скопировать</button> : undefined}>
        <div className="row wrap" style={{ gap: 14 }}>
          <b>Штамм метилирует</b>
          {meths.map((m) => <Switch key={m.name} checked={strain.includes(m.name)} onChange={() => toggle(m.name)} label={`${m.name}${m.motif ? ` · ${m.motif}` : ''}`} />)}
        </div>
        <div className="row wrap" style={{ gap: 10 }}>
          <Segmented value={p.all ? 'all' : 'mine'} onChange={(v) => setP({ all: v === 'all' })} items={[{ id: 'mine', label: 'Мой набор' }, { id: 'all', label: 'Все ферменты' }]} />
          <Segmented value={p.filter} onChange={(filter) => setP({ filter })} items={[...M_FILTERS]} />
          <input className="input" style={{ width: 150 }} placeholder="Фермент" value={p.search} onChange={(e) => setP({ search: e.target.value })} />
        </div>
        {r && (
          <div className="row wrap">
            <Chip tone={r.blocked > 0 ? 'bad' : undefined}>блокировано {r.blocked}</Chip>
            <Chip tone={r.unknown > 0 ? 'warn' : undefined}>неизвестно {r.unknown}</Chip>
            {r.impaired > 0 && <Chip tone="warn">замедлено {r.impaired}</Chip>}
            <Chip tone="ok">не блокировано {r.insensitive + r.clean}</Chip>
            {r.insensitive > 0 && <Chip>из них с меткой, но фермент нечувствителен: {r.insensitive}</Chip>}
          </div>
        )}
        {r && r.unknown > 0 && <Notes items={[`${plural(r.unknown, 'сайт', 'сайта', 'сайтов')} с ответом «неизвестно»: метка хозяина лежит в сайте, а данных о чувствительности фермента к такой метке нет. Это не значит, что сайт режется.`]} />}
        {r?.reduced && <Notes items={['Последовательность длиннее 2 млн п.н.: проверяются только популярные ферменты.']} />}
        {strain.length === 0 && <div className="small muted">Метилазы не отмечены: считается, что штамм не метилирует ДНК, поэтому все сайты показаны как не блокированные.</div>}
        <ErrorNote error={error} />
      </Card>
      {long && !p.allowLong ? (
        <Empty icon={Lock} title="Последовательность очень длинная" text="Запись длиннее 2 млн п.н.: проверка всех сайтов займёт время, поэтому запускается по кнопке."><button className="pill accent" onClick={() => setP({ allowLong: true })}>Проверить</button></Empty>
      ) : busy && !r ? <Wait text="Проверяю метилирование сайтов" /> : !n ? <Empty icon={Scissors} title="Последовательность пуста" text="Сайтов рестрикции нет." />
        : shown.length === 0 ? <Empty icon={CheckIcon} title="Таких сайтов нет" text={!p.all && chosen.length === 0 ? 'В «Моём наборе» нет ферментов: отметьте их на вкладке «Сайты» или выберите «Все ферменты».' : 'Измените фильтр или поиск.'} />
        : (
          <div className="col" style={{ gap: 4 }}>
            {shown.map((x) => {
              const id = `${x.check.enzyme}:${x.start}`
              const a = ANSWER[x.answer]
              return (
                <div key={id} className={`m-row ${p.open === id ? 'open' : ''}`} onClick={() => { setP({ open: p.open === id ? null : id }); setSel({ start: x.start, end: x.end }) }}>
                  <div className="row" style={{ gap: 10 }}>
                    <b style={{ width: 84 }}>{x.check.enzyme}</b>
                    <span className="small muted num" style={{ width: 110 }}>{rangeText(x.start, x.end, n)}</span>
                    <Chip tone={a.tone}>{a.label}</Chip>
                    {x.check.overlapping.length > 0 && <span className="small muted">{x.check.overlapping.join(', ')}</span>}
                    <span className="mono small m-context"><span className="faint">{fmtInt(x.windowFirst)} </span>{x.runs.map((run, i) => <span key={i} className={`${run.inSite ? 'site' : ''} ${run.marked ? 'mark' : ''}`}>{run.text}</span>)}<span className="faint"> {fmtInt(x.windowLast)}</span></span>
                    <span className="grow" />
                    {x.check.strand < 0 && <Chip>сайт на обратной цепи</Chip>}
                    {x.dependsOnNeighbours && <Chip tone="warn">метка из-за соседних оснований</Chip>}
                  </div>
                  {p.open === id && (
                    <div className="col small" style={{ gap: 4, marginTop: 6 }}>
                      <div>{x.check.note}{x.answer === 'unknown' && <b className="warm-text"> Не значит «режется».</b>}</div>
                      {x.check.fix && <div className="muted">Что сделать: {x.check.fix}</div>}
                      {x.details.map((t, i) => <div key={i} className="muted">{t}</div>)}
                    </div>
                  )}
                </div>
              )
            })}
            {rows.length > shown.length && <div className="small muted">Показаны первые {shown.length} из {fmtInt(rows.length)} сайтов. Сузьте список фильтром или поиском.</div>}
          </div>
        )}
      {r && (
        <div className="col small muted" style={{ gap: 4 }}>
          <div>Лежит ли метка в сайте, выводится из последовательности: у ферментов вроде ClaI и XbaI это зависит от соседних оснований. Чувствительность фермента к метке — данные REBASE.</div>
          <div>Галочки наверху — метилазы штамма, в котором наработана ДНК. {meths.filter((m) => m.deficient).map((m) => `Без ${m.name} (${m.deficient}): ${m.strains}`).join('; ')}.</div>
          <div>Контекст — верхняя цепь 5′→3′ с номерами крайних оснований: сайт выделен жирным, метилированные пары оснований подчёркнуты и выделены цветом.</div>
          {r.skipped.length > 0 && <div>Не показаны метил-зависимые ферменты (режут только метилированную ДНК): {r.skipped.join(', ')}.</div>}
        </div>
      )}
    </div>
  )
}
