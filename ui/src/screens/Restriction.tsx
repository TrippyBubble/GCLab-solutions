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
const GROUPS: { id: Group; label: string }[] = [{ id: 'sites', label: 'Sites' }, { id: 'buffers', label: 'Buffers' }, { id: 'methylation', label: 'Methylation' }]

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

const FAV = 'favourites'
// Tags saved by the earlier Russian interface used «избранное» for favourites; they are renamed on load.
let tagMap: Record<string, string[]> = (() => {
  try {
    const m: Record<string, string[]> = JSON.parse(localStorage.getItem('gc.enzymeTags') ?? '{}')
    for (const k of Object.keys(m)) m[k] = [...new Set(m[k].map((t) => (t === 'избранное' ? FAV : t)))]
    return m
  } catch { return {} }
})()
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
  if (!cutters) return <div className="tool"><Wait text="Finding enzyme sites" /></div>
  const chosenSet = new Set(chosen)
  const q = p.search.trim().toLowerCase()
  const allTags = [...new Set(Object.values(tags).flat())].sort((a, b) => (a === FAV ? -1 : b === FAV ? 1 : a.localeCompare(b, 'en')))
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
      { label: own.includes(FAV) ? 'Remove from favourites' : 'Add to favourites', onClick: () => toggleTag(e.name, FAV) },
      { label: 'New tag…', onClick: async () => { const t = (await ask({ title: `Tag for ${e.name}`, label: 'For example: in the lab' }))?.trim(); if (t && !own.includes(t)) toggleTag(e.name, t) } },
      ...(own.filter((t) => t !== FAV).length ? [{ label: '', sep: true }, ...own.filter((t) => t !== FAV).map((t) => ({ label: `Remove the tag “${t}”`, onClick: () => toggleTag(e.name, t) }))] : []),
      ...(allTags.filter((t) => t !== FAV && !own.includes(t)).length ? [{ label: '', sep: true }, ...allTags.filter((t) => t !== FAV && !own.includes(t)).map((t) => ({ label: `Tag “${t}”`, onClick: () => toggleTag(e.name, t) }))] : []),
      { label: '', sep: true },
      { label: 'Copy the name and site', onClick: async () => { if (await copyText(`${e.name}\t${e.notation}`)) toast('Copied', 'ok') } },
    ])
  }
  const suppliers = Object.entries(cutters.suppliers).sort((a, b) => a[1].localeCompare(b[1]))
  return (
    <div className="enz-panel" ref={panel} style={{ gridTemplateRows: `auto minmax(110px, 1fr) ${digestH}px` }}>
      <div className="enz-controls">
        <div className="row wrap" style={{ gap: 10 }}>
          <input className="input" style={{ width: 190 }} placeholder="Enzyme, site or tag" value={p.search} onChange={(e) => setP({ search: e.target.value })} />
          <Segmented value={String(p.cuts)} onChange={(v) => setP({ cuts: Number(v) })} items={[{ id: '0', label: 'Cut' }, { id: '1', label: '1' }, { id: '2', label: '2' }, { id: '3', label: '3' }, { id: '-1', label: 'Do not cut' }]} />
          <Select value={p.supplier} onChange={(supplier) => setP({ supplier })} width={170} items={[{ id: '', label: 'All suppliers' }, ...suppliers.map(([k, v]) => ({ id: k, label: v }))]} />
          <span className="row" style={{ gap: 4 }}><Switch checked={p.iso} onChange={(iso) => setP({ iso })} label="Isoschizomers" /><Help>Enzymes with the same site and cut as the one shown. By default one representative is shown.</Help></span>
          <span className="row" style={{ gap: 4 }}><Switch checked={p.methyl} onChange={(methyl) => setP({ methyl })} label="Methylation-dependent" /><Help>DpnI, MspJI and others cut only methylated DNA; hidden by default.</Help></span>
          <span className="grow" />
          <Chip tone={chosen.length ? 'accent' : undefined}>selected {chosen.length}</Chip>
          <Chip title="Enzyme database">REBASE {cutters.dbVersion} · {cutters.enzymes.length}</Chip>
        </div>
        <div className="row wrap small" style={{ gap: 10 }}>
          <span className="muted grow">Check enzymes: they cut the molecule below and go into “My set” on the map.</span>
          <span className="numline"><span className="muted">On the map</span><Select value={display} onChange={(v) => setView({ enzymes: v as EnzymeDisplay })} items={ENZYME_DISPLAYS} /></span>
          {allTags.length > 0 && <Select value={p.tag} onChange={(tag) => setP({ tag })} items={[{ id: '', label: 'All tags' }, ...allTags.map((t) => ({ id: t, label: t === FAV ? '★ favourites' : t }))]} title="Show only enzymes with this tag" />}
          {chosen.length > 0 && <button className="pill sm ghost" onClick={() => setChosen([])}>Uncheck all</button>}
        </div>
        {cutters.reduced && <Notes items={['The sequence is longer than 2 million bp: analysis with popular enzymes only.']} />}
      </div>
      <div className="enz-table-wrap">
        <table className="table enz-table">
          <thead><tr><th style={{ width: 30 }} /><th style={{ width: 24 }} /><th>Enzyme</th><th>Site</th><th>Cuts</th><th>Where it cuts</th><th>Ends</th><th>Tags</th></tr></thead>
          <tbody>
            {rows.map((e) => {
              const on = chosenSet.has(e.name), own = tags[e.name] ?? [], fav = own.includes(FAV)
              return (
                <tr key={e.name} className={`clickable ${p.picked === e.name ? 'on' : ''}`} onClick={() => pick(e)} onContextMenu={(ev) => rowMenu(ev, e)}
                  title={`Suppliers: ${[...e.suppliers].map((c) => cutters.suppliers[c] ?? c).join(', ') || 'no data'}`}>
                  <td><button className="icon-btn" title={on ? 'Remove from the set' : 'Add to the set and the digest'} onClick={(ev) => { ev.stopPropagation(); toggle(e.name) }}>{on ? <CircleCheck size={17} className="accent-text" /> : <Circle size={17} className="faint" />}</button></td>
                  <td><button className="icon-btn" title={fav ? 'Remove from favourites' : 'Add to favourites'} onClick={(ev) => { ev.stopPropagation(); toggleTag(e.name, FAV) }}><Star size={13} className={fav ? 'warm-text' : 'faint'} fill={fav ? 'currentColor' : 'none'} /></button></td>
                  <td className="bold" style={e.methyl ? { color: 'var(--warm)' } : undefined} title={e.methyl ? 'Cuts only methylated DNA' : undefined}>{e.name}</td>
                  <td className="mono">{e.notation}</td>
                  <td><Chip tone={e.count === 0 ? undefined : e.count === 1 ? 'accent' : 'warn'}>{e.count === 0 ? 'does not cut' : `${e.count}×`}</Chip></td>
                  <td className="small muted num">{e.omitted ? 'too many sites to show' : e.cuts.slice(0, 8).map(fmtInt).join(', ') + (e.cuts.length > 8 ? ' …' : '')}</td>
                  <td><Chip>{e.overhang.length === 0 ? 'blunt' : `${e.overhang.kind} +${e.overhang.length}`}</Chip></td>
                  <td className="small muted">{own.filter((t) => t !== FAV).join(', ')}</td>
                </tr>
              )
            })}
          </tbody>
        </table>
        {rows.length === 0 && <Empty icon={Scissors} title="No enzymes" text="Change the search or the cut-count filter." />}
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
    rpc<Fragment[]>('restriction.digest', [d.record, sites], 'Calculating fragments').then((f) => live && setFrags(f)).catch(fail)
    return () => { live = false }
  }, [d.cutters, d.analyzing, names.join(',')]) // eslint-disable-line react-hooks/exhaustive-deps
  const list = frags ?? []
  const counts = new Map<number, number>()
  for (const f of list) counts.set(f.length, (counts.get(f.length) ?? 0) + 1)
  const digest: GelLane = { label: names.length === 1 ? names[0] : 'Digest', bands: [...counts.keys()].sort((a, b) => b - a).map((size) => ({ size, strong: counts.get(size)! > 1 })) }
  // uncut circular DNA runs unlike linear DNA of the same length (supercoiled), so the control lane is drawn for a linear molecule only
  const lanes: GelLane[] = d.record.circular ? [digest] : [{ label: 'Uncut', bands: [{ size: n }] }, digest]
  const end = (enzyme: string | null, overhang: string) => enzyme ? <span><b>{enzyme}</b> <span className="mono muted small">{overhang || 'blunt'}</span></span> : <span className="muted">end of the molecule</span>
  const report = () => [`Restriction ${d.record.name} (${fmtInt(n)} bp, ${d.record.circular ? 'circular' : 'linear'}): ${names.join(' + ')}`,
    ...[...list].sort((a, b) => b.length - a.length).map((f) => `${f.length}\t${rangeText(f.start, f.end, n)}\t${f.leftEnzyme ?? 'end'}\t${f.rightEnzyme ?? 'end'}`)].join('\n')
  return (
    <div className="enz-digest">
      <div className="grow" style={{ minWidth: 0 }}>
        <div className="row" style={{ gap: 8, marginBottom: 6 }}>
          <Scissors size={15} className="accent-text" />
          <b className="ellipsis">{names.length ? names.join(' + ') : 'Restriction'}</b>
          {list.length > 0 && <Chip tone="accent">{plural(list.length, 'fragment', 'fragments', 'fragments')}</Chip>}
          <span className="grow" />
          {list.length > 0 && <button className="pill sm" onClick={async () => { if (await copyText(report())) toast('Fragments copied', 'ok') }}><Copy size={13} />Copy</button>}
        </div>
        {idle.length > 0 && <div className="small muted selectable" style={{ marginBottom: 6 }}>Checked but not cutting: {idle.join(', ')}</div>}
        {tooMany.length > 0 && <div className="small muted" style={{ marginBottom: 6 }}>Over 400 sites, left out of the digest: {tooMany.join(', ')}</div>}
        {chosen.length === 0 ? <div className="muted small">Check enzymes in the table above: the fragments and the gel appear here.</div>
          : names.length === 0 ? <div className="muted small">The chosen enzymes do not cut this sequence.</div>
          : !frags ? <Wait text="Calculating fragments" /> : (
            <div className="col" style={{ gap: 3 }}>
              {[...list].sort((a, b) => b.length - a.length).map((f, i) => (
                <div key={i} className="frag-row">
                  <b className="num" style={{ width: 96 }}>{fmtInt(f.length)} bp</b>
                  <span className="small muted num" style={{ width: 130 }}>{rangeText(f.start, f.end, n)}</span>
                  <span className="grow">{end(f.leftEnzyme, f.leftOverhang)}</span>
                  <span className="grow">{end(f.rightEnzyme, f.rightOverhang)}</span>
                  <button className="pill sm" onClick={() => setSel({ start: f.start, end: f.end <= f.start ? f.end + n : f.end })}>Select</button>
                </div>
              ))}
            </div>
          )}
      </div>
      {list.length > 0 && <div className="gel-box"><div className="small muted bold" style={{ marginBottom: 4 }}>Gel</div><Gel lanes={lanes} height={250} /></div>}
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
const LEVELS = ['full activity', 'reduced activity', 'no data', 'unsuitable']
const LEVEL_TONE: ('ok' | 'warn' | undefined | 'bad')[] = ['ok', 'warn', undefined, 'bad']
const VERDICT = { simultaneous: 'Common buffer found', reduced: 'Common buffer with reduced activity', sequential: 'No common buffer', undetermined: 'Buffer unknown' }
const VERDICT_TONE = { simultaneous: 'ok', reduced: 'warn', sequential: 'bad', undetermined: undefined } as const
const CLEANUP = 'Clean up the DNA or change the buffer between steps: the steps use different buffers.'
const CONVENTION = 'The 75% and 50% thresholds are a GCLab convention, not manufacturer data; an entry “<10” and a range are judged by the lower bound.'
const FORMAT = [
  'CSV. The first non-empty line without “#” is the header: the first column is the enzyme, then one column per buffer; the column name is the buffer name.',
  'A cell holds the enzyme’s activity in that buffer in percent: “75”, “75 %”, “37.5”, an entry “<10” (below 10 %) or a range “50-100”. An empty cell, “-”, “?”, “n/a” means no data; this is not zero.',
  'Optional columns are recognised by name: Recommended (recommended buffer), Temperature (incubation temperature, °C), Notes.',
  'The separator is “;”, “,” or a tab, detected from the header. Lines with “#” are comments; a line “# source: …” sets the table’s source, shown next to the answer.',
  'Encoding: UTF-8, UTF-16 with BOM or Windows-1251. A quoted cell may contain the separator; line breaks inside a cell are not supported.',
  'Enzyme names are compared ignoring case, spaces and symbols: “HindIII” and “Hind III” are one row, while “EcoRI” and “EcoRI-HF” are different.',
  'JSON. {"source": "…", "buffers": ["A", "B"], "enzymes": [{"name": "…", "activity": {"A": 100, "B": "<10"}, "recommended": "A", "temperature": 37, "notes": "…"}]}. buffers, enzymes and name are required.',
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
    try { setTable(await rpc<BufferTable>('digestBuffers.parse', [f.data], 'Reading the buffer table')); setProblem(null) }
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
        const [path] = await pickFiles('Buffer table', ['csv', 'tsv', 'txt', 'json'], false)
        if (path) keepFile({ name: path.split(/[\\/]/).pop()!, path, data: await rpc<string>('fs.readBytes', [path]) })
      } else {
        const [f] = await pickBrowserFiles('.csv,.tsv,.txt,.json', false)
        if (f) keepFile({ name: f.name, path: null, data: await fileToBase64(f) })
      }
    } catch (e) { fail(e) }
  }
  const reread = async () => {
    if (!file?.path) return
    try { keepFile({ ...file, data: await rpc<string>('fs.readBytes', [file.path]) }); toast('Table reloaded', 'ok') } catch (e) { fail(e) }
  }
  const template = async () => { try { await saveText('digest_buffers_template.csv', await rpc<string>('app.bufferTemplate')) } catch (e) { fail(e) } }
  const setQuery = (next: string[]) => { setPicked(next); localStorage.setItem('gc.bufferQuery', JSON.stringify(next)) }
  const saveEdited = async (json: string): Promise<string | null> => {
    try { await rpc<BufferTable>('digestBuffers.parseJSON', [json]) } catch (e: any) { return e.message ?? String(e) }
    keepFile({ name: !file ? 'GCLab table' : file.path ? `${file.name}, edited in GCLab` : file.name, path: null, data: utf8Base64(json) })
    toast('Buffer table saved', 'ok')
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
        <Card title="Buffers for a double digest" icon={FileSpreadsheet}>
          <div>To find a common buffer for two or more enzymes, load your supplier’s table of enzyme activity in buffers. The program itself has no such figures.</div>
          <div className="small muted">The table can be filled in right here: buffer names, activity percentages, the recommended buffer and the temperature. Enzymes from your set will already be listed.</div>
          <div className="row wrap">
            <button className="pill accent" onClick={() => setEditing(chosen)}><Pencil size={13} />Fill in the app</button>
            <button className="pill" onClick={choose}>Choose file…</button>
            {file?.path && <button className="pill" onClick={reread}>Reload</button>}
            <button className="pill" onClick={template}>Download template…</button>
            {file && <button className="pill" onClick={() => keepFile(null)}>Forget file</button>}
          </div>
          <ErrorNote error={problem} />
        </Card>
        <Card title="File format"><div className="col small muted selectable" style={{ gap: 6 }}>{FORMAT.map((t, i) => <div key={i}>{t}</div>)}</div></Card>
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
      <Chip tone={isMissing ? 'warn' : LEVEL_TONE[a.level]}>{isMissing ? 'not in the table' : a.activity ? actLabel(a.activity) : 'no data'}</Chip>
      {a.recommended && <Star size={11} className="warm-text" fill="currentColor" aria-label="recommended buffer" />}
    </span>
  )
  const reportText = (a: Advice) => [
    `Buffer for: ${picked.join(', ')}`, `${VERDICT[a.verdict]}. ${a.summary}`,
    ...a.candidates.map((c, i) => `${i + 1}\t${c.buffer}\t${c.activities.map((x) => `${x.enzyme} ${missing.has(x.enzyme) ? 'not in the table' : x.activity ? actLabel(x.activity) : 'no data'}`).join('\t')}\t${LEVELS[c.level]}`),
    ...a.sequential.map((s) => `Step ${s.number}: buffer “${s.buffer}” — ${s.enzymes.map((x) => `${x.enzyme} ${x.activity ? actLabel(x.activity) : 'no data'}`).join(', ')}`),
    ...a.notes, `Source of the figures: ${table.source || 'the table’s source is not given'}`, CONVENTION,
  ].join('\n')
  const visibleNotes = (advice?.notes ?? []).filter((x) => x !== CLEANUP)
  const stepNames = new Set((advice?.sequential ?? []).flatMap((s) => s.enzymes.map((e) => e.enzyme)))
  const outside = advice && advice.sequential.length ? picked.filter((x) => !stepNames.has(x)) : []
  return (
    <div className="buf-panel">
      <div className="buf-bar">
        <FileSpreadsheet size={16} className="accent-text" />
        <div className="grow" style={{ minWidth: 0 }}>
          <b className={table.source ? '' : 'warm-text'}>Source: {table.source || 'the table’s source is not given'}</b>
          <div className="tiny muted ellipsis">{file?.name} · buffers {table.buffers.length} · enzymes {table.entries.length}</div>
        </div>
        <button className="pill sm accent" onClick={() => setEditing([])}><Pencil size={13} />Edit the table</button>
        {file?.path && <button className="pill sm" onClick={reread}>Reload</button>}
        <button className="pill sm" onClick={choose}>Choose another file…</button>
        <button className="pill sm" onClick={template}>Download template…</button>
        <button className="pill sm" onClick={() => keepFile(null)}>Forget the table</button>
      </div>
      {problem && <div style={{ padding: '0 16px' }}><ErrorNote error={problem} /></div>}
      <div className="buf-split" style={{ gridTemplateColumns: `${listW}px minmax(0, 1fr)` }}>
        <Splitter dir="x" size={listW} sign={1} onSize={setListW} onReset={resetListW} style={{ left: 16 + listW + 3 }} />
        <div className="buf-pick">
          <input className="input" placeholder="Enzyme or site" value={search} onChange={(e) => setSearch(e.target.value)} />
          <Segmented full value={scope} onChange={(v) => { setScope(v); localStorage.setItem('gc.bufferScope', v) }} items={[{ id: 'table', label: 'In the table' }, { id: 'chosen', label: 'My set' }, { id: 'all', label: 'All' }]} />
          <div className="buf-list">
            {list.map((x) => {
              const on = pickedSet.has(x.name)
              return (
                <button key={x.name} className={`pick-row ${on ? 'on' : ''}`} onClick={() => setQuery(on ? picked.filter((y) => y !== x.name) : [...picked, x.name])}>
                  {on ? <CircleCheck size={16} className="accent-text" /> : <Circle size={16} className="faint" />}
                  <b>{x.name}</b>
                  <span className="mono small muted ellipsis grow" style={{ textAlign: 'left' }}>{x.site}</span>
                  {x.cuts > 0 && <Chip title="Cuts in the open sequence">{x.cuts}×</Chip>}
                  {!x.inTable && <Chip tone="warn">not in the table</Chip>}
                </button>
              )
            })}
            {list.length === 0 && <div className="muted small" style={{ padding: 12 }}>No enzymes. Change the search or the list.</div>}
          </div>
        </div>
        <div className="tool" style={{ padding: '0 16px 18px 0' }}>
          <Card title="Enzymes in the query" icon={Scissors} actions={picked.length > 0 ? <button className="pill sm ghost" onClick={() => setQuery([])}>Clear all</button> : undefined}>
            {picked.length === 0 ? <div className="muted">Check two or more enzymes in the list on the left.</div> : (
              <div className="row wrap">
                {picked.map((name) => (
                  <span key={name} className="chip btn" onClick={() => setQuery(picked.filter((y) => y !== name))} title="Remove from the query">
                    <b>{name}</b>{missing.has(name) && <span className="warm-text"> · not in the table</span>} <X size={11} />
                  </span>
                ))}
                {picked.length < 2 && <span className="muted small">For a double digest check one more enzyme.</span>}
              </div>
            )}
          </Card>
          {advice && (
            <>
              <Card result title={<span className={VERDICT_TONE[advice.verdict] === 'ok' ? 'success-text' : VERDICT_TONE[advice.verdict] === 'warn' ? 'warm-text' : VERDICT_TONE[advice.verdict] === 'bad' ? 'danger-text' : ''}>{VERDICT[advice.verdict]}</span>}
                actions={<button className="pill sm" onClick={async () => { if (await copyText(reportText(advice))) toast('Answer copied', 'ok') }}><Copy size={13} />Copy</button>}>
                <div className="selectable">{advice.summary}</div>
                {advice.best && (
                  <div className="stats">
                    <div className="stat"><div className="stat-label">Buffer</div><div className="stat-value">{advice.best.buffer}</div></div>
                    <div className="stat"><div className="stat-label">Buffer assessment</div><div className="stat-value" style={{ fontSize: 14 }}>{LEVELS[advice.best.level]}</div></div>
                    {advice.best.limiting && <div className="stat"><div className="stat-label">Limiting enzyme</div><div className="stat-value">{advice.best.limiting}{advice.best.limitingActivity && <small> {actLabel(advice.best.limitingActivity)}</small>}</div></div>}
                  </div>
                )}
                {advice.temperaturesDiffer && <div><Chip tone="warn">the incubation temperatures in the table differ</Chip></div>}
                {advice.missing.length > 0 && (
                  <div className="row" style={{ gap: 10, alignItems: 'flex-start' }}>
                    <div className="grow"><Notes items={[`Not in the table: ${advice.missing.join(', ')}. This is not zero activity: there is no data, so no buffer is named.`]} /></div>
                    <button className="pill sm" onClick={() => setEditing(advice.missing)}><Plus size={13} />Add to the table</button>
                  </div>
                )}
                <div className="small"><b className={table.source ? '' : 'warm-text'}>Source of the figures: {table.source || 'the table’s source is not given'}</b></div>
                <div className="small muted">{CONVENTION}</div>
              </Card>
              <Card title="Table buffers: best to worst" flush>
                <div className="table-wrap">
                  <table className="table">
                    <thead><tr><th>№</th><th>Buffer</th>{picked.map((x) => <th key={x}>{x}</th>)}<th>Score</th><th>Limiting:</th></tr></thead>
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
                <div className="small muted" style={{ padding: '8px 14px' }}>★ — the buffer the table recommends for the enzyme. “No data” and “not in the table” are not zero: a buffer with a gap is neither recommended nor rejected unless it holds an enzyme with known low activity.</div>
              </Card>
              {advice.sequential.length > 0 && (
                <Card title={advice.verdict === 'sequential' ? 'Sequential digest' : 'Full-activity option: sequential digest'}>
                  {advice.sequential.map((s, i) => (
                    <div key={s.number} className="col" style={{ gap: 4 }}>
                      {i > 0 && advice.sequential[i - 1].buffer !== s.buffer && <div className="small warm-text" style={{ paddingLeft: 12 }}>↓ DNA cleanup or buffer change</div>}
                      <div className="frag-row">
                        <Chip tone="accent">step {s.number}</Chip>
                        <b>Buffer “{s.buffer}”</b>
                        {s.enzymes.map((e) => <span key={e.enzyme} className="row" style={{ gap: 4 }}>{e.enzyme} — {cell(e, false)}</span>)}
                        <span className="grow" />
                        <Chip tone={LEVEL_TONE[s.level]}>{LEVELS[s.level]}</Chip>
                      </div>
                    </div>
                  ))}
                  {advice.needsCleanup && <Notes items={[CLEANUP]} />}
                  {outside.length > 0 && <Notes items={[`Left out of the steps, no data in the table: ${outside.join(', ')}.`]} />}
                </Card>
              )}
              {visibleNotes.length > 0 && <Card title="Notes"><Notes items={visibleNotes} /></Card>}
            </>
          )}
          <div>
            <button className="pill sm ghost" onClick={() => setShowFormat(!showFormat)}>{showFormat ? 'Hide the table file format' : 'Table file format'}</button>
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
  const buffers = table ? [...table.buffers] : ['Buffer 1', 'Buffer 2']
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
  const addBuffer = () => setDraft((x) => ({ ...x, buffers: [...x.buffers, `Buffer ${x.buffers.length + 1}`], rows: x.rows.map((r) => ({ ...r, cells: [...r.cells, ''] })) }))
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
  const exportCsv = async () => { try { await saveText('enzyme_buffers.csv', draftCsv(draft)) } catch (e) { fail(e) } }
  return (
    <Sheet title="Buffer table" size="full" onClose={onClose}
      foot={<>
        <div className="grow small" style={{ minWidth: 0 }}>{error ? <span className="danger-text">{error}</span> : <span className="muted">Activity in percent: 100, 75, “&lt;10” or “50-100”. An empty cell means no data; this is not zero.</span>}</div>
        <button className="pill" onClick={exportCsv} title="The table as CSV: open in Excel or send to a colleague">Save to file…</button>
        <button className="pill" onClick={onClose}>Cancel</button>
        <button className="pill accent" disabled={busy} onClick={save}>Done</button>
      </>}>
      <div className="col" style={{ gap: 12 }}>
        <div className="row wrap" style={{ gap: 10 }}>
          <span className="numline grow"><span className="muted">Source of the figures</span>
            <input className="input grow" placeholder="Supplier and year of the table, for example: NEB catalogue, 2026" value={draft.source} onChange={(e) => setDraft({ ...draft, source: e.target.value })} /></span>
          <button className="pill sm" onClick={addBuffer}><Plus size={13} />Buffer</button>
          <button className="pill sm" onClick={() => addRows([''])}><Plus size={13} />Enzyme</button>
          {fromSet.length > 0 && <button className="pill sm" onClick={() => addRows(fromSet)} title={fromSet.join(', ')}><Plus size={13} />From my set ({fromSet.length})</button>}
        </div>
        <datalist id="gc-enzyme-names">{enzymes.map((n) => <option key={n} value={n} />)}</datalist>
        <div className="table-wrap buf-edit">
          <table className="table">
            <thead>
              <tr>
                <th style={{ minWidth: 130 }}>Enzyme</th>
                {draft.buffers.map((b, i) => (
                  <th key={i} className="buf-col">
                    <span className="row" style={{ gap: 2 }}>
                      <input className="input sm" value={b} onChange={(e) => renameBuffer(i, e.target.value)} aria-label="Buffer name" />
                      <button className="icon-btn" title="Remove buffer" disabled={draft.buffers.length < 2} onClick={() => removeBuffer(i)}><X size={12} /></button>
                    </span>
                  </th>
                ))}
                <th>Recommended</th>
                <th>°C</th>
                <th style={{ minWidth: 160 }}>Notes</th>
                <th />
              </tr>
            </thead>
            <tbody>
              {draft.rows.map((r) => (
                <tr key={r.key}>
                  <td><input className="input sm bold" list="gc-enzyme-names" placeholder="Name" value={r.name} onChange={(e) => patchRow(r.key, { name: e.target.value })} /></td>
                  {draft.buffers.map((_, i) => (
                    <td key={i}><input className="input sm num" placeholder="—" value={r.cells[i] ?? ''} onChange={(e) => setCell(r.key, i, e.target.value)} /></td>
                  ))}
                  <td><Select value={r.recommended} onChange={(recommended) => patchRow(r.key, { recommended })} items={[{ id: '', label: '—' }, ...draft.buffers.filter((b) => b.trim()).map((b) => ({ id: b, label: b }))]} /></td>
                  <td><input className="input sm num" style={{ width: 54 }} placeholder="—" value={r.temperature} onChange={(e) => patchRow(r.key, { temperature: e.target.value })} /></td>
                  <td><input className="input sm" placeholder="BSA, SAM…" value={r.notes} onChange={(e) => patchRow(r.key, { notes: e.target.value })} /></td>
                  <td><button className="icon-btn" title="Remove enzyme" onClick={() => setDraft((x) => ({ ...x, rows: x.rows.filter((y) => y.key !== r.key) }))}><Trash2 size={13} /></button></td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <div className="small muted">The table is stored in GCLab. The file it was read from does not change; to get a file, click “Save to file…”.</div>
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
  blocked: { label: 'blocked', tone: 'bad' }, unknown: { label: 'unknown', tone: 'warn' }, impaired: { label: 'slowed', tone: 'warn' },
  insensitive: { label: 'not blocked', tone: 'ok' }, clean: { label: 'not blocked', tone: 'ok' },
}
const M_FILTERS = [{ id: 'all', label: 'All sites' }, { id: 'marked', label: 'Marked' }, { id: 'blocked', label: 'Blocked' }, { id: 'unknown', label: 'Unknown' }] as const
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
    void run(async () => setP({ result: await rpc<MResult>('app.methylation', [d.record, p.all ? null : chosen, strain], 'Checking site methylation') }))
  }, [d.record, p.all, p.allowLong, strain.join(','), p.all ? '' : chosen.join(',')]) // eslint-disable-line react-hooks/exhaustive-deps
  const toggle = (name: string) => { const next = strain.includes(name) ? strain.filter((x) => x !== name) : ALL_METHYLASES.filter((x) => x === name || strain.includes(x)); setStrain(next); localStorage.setItem('gc.strain', JSON.stringify(next)) }
  const r = p.result
  const q = p.search.trim().toLowerCase()
  const rows = (r?.rows ?? []).filter((x) => {
    if (q && !x.check.enzyme.toLowerCase().includes(q)) return false
    return p.filter === 'all' ? true : p.filter === 'marked' ? x.answer !== 'clean' : p.filter === 'blocked' ? x.answer === 'blocked' || x.answer === 'impaired' : x.answer === 'unknown'
  })
  const shown = rows.slice(0, 500)
  const report = () => ['Enzyme\tSite\tAnswer\tMethylases\tExplanation', ...rows.map((x) => `${x.check.enzyme}\t${rangeText(x.start, x.end, n)}\t${x.check.status}\t${x.check.overlapping.join(', ')}\t${x.check.note}`)].join('\n')
  const meths = r?.methylases ?? ALL_METHYLASES.map((name) => ({ name, motif: '', modification: '', deficient: '', strains: '' }))
  return (
    <div className="tool">
      <Card title="Host methylation and restriction sites" icon={Lock} actions={r && rows.length > 0 ? <button className="pill sm" onClick={async () => { if (await copyText(report())) toast('List copied', 'ok') }}><Copy size={13} />Copy</button> : undefined}>
        <div className="row wrap" style={{ gap: 14 }}>
          <b>The strain methylates</b>
          {meths.map((m) => <Switch key={m.name} checked={strain.includes(m.name)} onChange={() => toggle(m.name)} label={`${m.name}${m.motif ? ` · ${m.motif}` : ''}`} />)}
        </div>
        <div className="row wrap" style={{ gap: 10 }}>
          <Segmented value={p.all ? 'all' : 'mine'} onChange={(v) => setP({ all: v === 'all' })} items={[{ id: 'mine', label: 'My set' }, { id: 'all', label: 'All enzymes' }]} />
          <Segmented value={p.filter} onChange={(filter) => setP({ filter })} items={[...M_FILTERS]} />
          <input className="input" style={{ width: 150 }} placeholder="Enzyme" value={p.search} onChange={(e) => setP({ search: e.target.value })} />
        </div>
        {r && (
          <div className="row wrap">
            <Chip tone={r.blocked > 0 ? 'bad' : undefined}>blocked {r.blocked}</Chip>
            <Chip tone={r.unknown > 0 ? 'warn' : undefined}>unknown {r.unknown}</Chip>
            {r.impaired > 0 && <Chip tone="warn">slowed {r.impaired}</Chip>}
            <Chip tone="ok">not blocked {r.insensitive + r.clean}</Chip>
            {r.insensitive > 0 && <Chip>of them marked, but the enzyme is insensitive: {r.insensitive}</Chip>}
          </div>
        )}
        {r && r.unknown > 0 && <Notes items={[`${plural(r.unknown, 'site', 'sites', 'sites')} with the answer “unknown”: the host mark lies in the site, but there is no data on the enzyme’s sensitivity to such a mark. This does not mean the site is cut.`]} />}
        {r?.reduced && <Notes items={['The sequence is longer than 2 million bp: only popular enzymes are checked.']} />}
        {strain.length === 0 && <div className="small muted">No methylases checked: the strain is assumed not to methylate DNA, so all sites are shown as not blocked.</div>}
        <ErrorNote error={error} />
      </Card>
      {long && !p.allowLong ? (
        <Empty icon={Lock} title="The sequence is very long" text="The record is longer than 2 million bp: checking every site takes time, so it runs on the button."><button className="pill accent" onClick={() => setP({ allowLong: true })}>Check</button></Empty>
      ) : busy && !r ? <Wait text="Checking site methylation" /> : !n ? <Empty icon={Scissors} title="The sequence is empty" text="There are no restriction sites." />
        : shown.length === 0 ? <Empty icon={CheckIcon} title="No such sites" text={!p.all && chosen.length === 0 ? '“My set” has no enzymes: check them on the “Sites” tab or choose “All enzymes”.' : 'Change the filter or the search.'} />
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
                    {x.check.strand < 0 && <Chip>site on the reverse strand</Chip>}
                    {x.dependsOnNeighbours && <Chip tone="warn">mark due to neighbouring bases</Chip>}
                  </div>
                  {p.open === id && (
                    <div className="col small" style={{ gap: 4, marginTop: 6 }}>
                      <div>{x.check.note}{x.answer === 'unknown' && <b className="warm-text"> Does not mean “cut”.</b>}</div>
                      {x.check.fix && <div className="muted">What to do: {x.check.fix}</div>}
                      {x.details.map((t, i) => <div key={i} className="muted">{t}</div>)}
                    </div>
                  )}
                </div>
              )
            })}
            {rows.length > shown.length && <div className="small muted">Showing the first {shown.length} of {fmtInt(rows.length)} sites. Narrow the list with the filter or the search.</div>}
          </div>
        )}
      {r && (
        <div className="col small muted" style={{ gap: 4 }}>
          <div>Whether the mark lies in the site is worked out from the sequence: for enzymes like ClaI and XbaI it depends on the neighbouring bases. The enzyme’s sensitivity to the mark is REBASE data.</div>
          <div>The checkboxes at the top are the methylases of the strain the DNA was grown in. {meths.filter((m) => m.deficient).map((m) => `Without ${m.name} (${m.deficient}): ${m.strains}`).join('; ')}.</div>
          <div>Context: the top strand 5′→3′ with the numbers of the outermost bases: the site is in bold, methylated base pairs are underlined and coloured.</div>
          {r.skipped.length > 0 && <div>Methylation-dependent enzymes (cutting only methylated DNA) are not shown: {r.skipped.join(', ')}.</div>}
        </div>
      )}
    </div>
  )
}
