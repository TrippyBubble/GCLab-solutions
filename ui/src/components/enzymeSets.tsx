// Named enzyme sets: the map's list of which sites to show (sets included), the set picker of Restriction → Sites,
// and the sheet where sets are made, renamed, filled by ticking enzymes and deleted.
// The pickers open the app's own menu under the button rather than a native <select>: macOS lays a native popup
// over the button with the current item where the button is, which reads as one name stuck at the top.

import { useEffect, useMemo, useRef, useState } from 'react'
import { Check, Copy, Plus, Trash2, X } from 'lucide-react'
import { rpc } from '../lib/api'
import { getState, setEnzymeSets, setState, setView, toast, useApp, ENZYME_DISPLAYS, type EnzymeDisplay, type EnzymeSet } from '../lib/store'
import { ask, confirm, menu, type MenuItem } from './dialogs'
import { Segmented, Sheet } from './ui'

const newId = () => Math.random().toString(36).slice(2, 9)

/** A button that looks like a select and opens a menu under itself. */
function PickerButton({ label, items, width, title }: { label: string; items: () => MenuItem[]; width?: number; title?: string }) {
  const ref = useRef<HTMLButtonElement>(null)
  return (
    <button ref={ref} className="select picker-btn" style={{ width }} title={title} onClick={() => ref.current && menu(ref.current, items())}>
      <span className="ellipsis">{label}</span>
    </button>
  )
}

/** Asks for a name and adds a set with these enzymes; it becomes the active one. */
export async function saveAsNewSet(enzymes: string[]) {
  const name = (await ask({ title: 'Save the checked enzymes as a set', label: `${enzymes.length} enzymes`, value: 'New set', ok: 'Save' }))?.trim()
  if (!name) return
  const s: EnzymeSet = { id: newId(), name, enzymes: [...enzymes] }
  setEnzymeSets([...getState().enzymeSets, s], s.id)
  toast(`Set “${name}” saved: ${enzymes.length} enzymes`, 'ok')
}

const openSheet = () => setState({ sheet: { kind: 'enzymeSets' } })

/** Map: which sites to show. Fixed choices, the sets, «Hide», a line, «Enzyme sets…». */
export function EnzymeDisplaySelect({ width = 190 }: { width?: number }) {
  const display = useApp((s) => s.view.enzymes)
  const sets = useApp((s) => s.enzymeSets)
  const active = useApp((s) => s.activeSet)
  const fixed = ENZYME_DISPLAYS.filter((x) => x.id !== 'chosen' && x.id !== 'none')
  const activeSet = sets.find((x) => x.id === active)
  const label = display === 'chosen' ? activeSet?.name ?? 'Enzyme set' : ENZYME_DISPLAYS.find((x) => x.id === display)?.label ?? ''
  const items = (): MenuItem[] => [
    ...fixed.map((x) => ({ label: x.label, checked: display === x.id, onClick: () => setView({ enzymes: x.id as EnzymeDisplay }) })),
    { label: '', sep: true },
    { label: 'Enzyme sets', head: true },
    ...sets.map((x) => ({ label: `${x.name} (${x.enzymes.length})`, checked: display === 'chosen' && x.id === active, onClick: () => { setEnzymeSets(sets, x.id); setView({ enzymes: 'chosen' }) } })),
    { label: '', sep: true },
    { label: 'Hide', checked: display === 'none', onClick: () => setView({ enzymes: 'none' }) },
    { label: '', sep: true },
    { label: 'Enzyme sets…', onClick: openSheet },
  ]
  return <PickerButton label={label} items={items} width={width} title="Which restriction sites to show" />
}

/** Restriction → Sites: which set the ticks belong to, saving the ticks as a new set, and the sets sheet. */
export function EnzymeSetPicker() {
  const sets = useApp((s) => s.enzymeSets)
  const active = useApp((s) => s.activeSet)
  const chosen = useApp((s) => s.chosen)
  const cur = sets.find((x) => x.id === active) ?? sets[0]
  const items = (): MenuItem[] => [
    ...sets.map((x) => ({ label: `${x.name} (${x.enzymes.length})`, checked: x.id === cur.id, onClick: () => setEnzymeSets(sets, x.id) })),
    { label: '', sep: true },
    { label: 'Save the checked as a new set…', disabled: !chosen.length, onClick: () => saveAsNewSet(chosen) },
    { label: 'Enzyme sets…', onClick: openSheet },
  ]
  return (
    <span className="numline">
      <span className="muted">Set</span>
      <PickerButton label={cur.name} items={items} width={170} title="The checks below belong to this set; the map shows it when a set is chosen there" />
      <button className="pill sm" disabled={!chosen.length} onClick={() => saveAsNewSet(chosen)} title="Keep the enzymes checked now as a set of their own">Save as set…</button>
    </span>
  )
}

interface DbEnzyme { name: string; site: string; common: boolean }

export function EnzymeSetsSheet() {
  const sets = useApp((s) => s.enzymeSets)
  const active = useApp((s) => s.activeSet)
  const [edit, setEdit] = useState(active)
  const [db, setDb] = useState<DbEnzyme[]>([])
  const [q, setQ] = useState('')
  const [scope, setScope] = useState<'common' | 'all' | 'in'>('common')
  const cur = sets.find((x) => x.id === edit) ?? sets[0]
  useEffect(() => { rpc<DbEnzyme[]>('app.enzymes').then(setDb).catch(() => {}) }, [])
  const inSet = useMemo(() => new Set(cur.enzymes), [cur.enzymes])
  const site = useMemo(() => new Map(db.map((e) => [e.name, e.site])), [db])
  const shown = useMemo(() => {
    const s = q.trim().toLowerCase()
    const list = s ? db.filter((e) => e.name.toLowerCase().includes(s) || e.site.toLowerCase().includes(s))
      : scope === 'common' ? db.filter((e) => e.common) : scope === 'in' ? db.filter((e) => inSet.has(e.name)) : db
    return list.slice(0, 400)
  }, [db, q, scope, inSet])
  const close = () => setState({ sheet: null })
  const save = (list: EnzymeSet[], act = active) => setEnzymeSets(list, act)
  const setEnzymes = (enzymes: string[]) => save(sets.map((x) => (x.id === cur.id ? { ...x, enzymes: [...new Set(enzymes)].sort((a, b) => a.localeCompare(b, 'en', { numeric: true })) } : x)))
  const toggle = (name: string) => setEnzymes(inSet.has(name) ? cur.enzymes.filter((x) => x !== name) : [...cur.enzymes, name])
  const add = async (copy: boolean) => {
    const name = await ask({ title: copy ? `Copy of “${cur.name}”` : 'New enzyme set', value: copy ? `${cur.name} copy` : 'New set', ok: 'Create' })
    if (!name?.trim()) return
    const s: EnzymeSet = { id: newId(), name: name.trim(), enzymes: copy ? cur.enzymes : [] }
    save([...sets, s])
    setEdit(s.id)
    if (!copy) setScope('common')
  }
  const rename = async () => {
    const name = await ask({ title: 'Rename the set', value: cur.name, ok: 'Rename' })
    if (name?.trim()) save(sets.map((x) => (x.id === cur.id ? { ...x, name: name.trim() } : x)))
  }
  const remove = async () => {
    if (sets.length < 2) return
    if (!(await confirm({ title: `Delete “${cur.name}”?`, text: `${cur.enzymes.length} enzymes. Other sets stay.`, ok: 'Delete', danger: true }))) return
    const rest = sets.filter((x) => x.id !== cur.id)
    save(rest, active === cur.id ? rest[0].id : active)
    setEdit(rest[0].id)
  }
  return (
    <Sheet title="Enzyme sets" onClose={close} size="wide">
      <div className="enzyme-sets">
        <div className="col" style={{ gap: 2 }}>
          {sets.map((x) => (
            <button key={x.id} className={`side-row ${x.id === cur.id ? 'on' : ''}`} onClick={() => setEdit(x.id)}>
              <span className="ellipsis grow">{x.name}</span>
              {x.id === active && <span title="The active set: Restriction checks it, the map shows it"><Check size={13} className="accent-text" /></span>}
              <span className="count">{x.enzymes.length}</span>
            </button>
          ))}
          <div className="row" style={{ gap: 6, marginTop: 8 }}>
            <button className="pill sm" onClick={() => add(false)}><Plus size={13} /> New</button>
            <button className="pill sm" onClick={() => add(true)} title="A new set with the same enzymes"><Copy size={12} /> Copy</button>
          </div>
        </div>
        <div className="col" style={{ gap: 10, minWidth: 0 }}>
          <div className="row" style={{ gap: 8 }}>
            <b className="grow ellipsis" style={{ fontSize: 15 }}>{cur.name}</b>
            {cur.id !== active && <button className="pill sm" onClick={() => { save(sets, cur.id); setView({ enzymes: 'chosen' }) }}>Make active</button>}
            <button className="pill sm" onClick={rename}>Rename…</button>
            <button className="pill sm danger" onClick={remove} disabled={sets.length < 2} title={sets.length < 2 ? 'The last set cannot be deleted' : undefined}><Trash2 size={12} /> Delete</button>
          </div>
          <div className="set-chips">
            {cur.enzymes.length === 0 && <span className="muted small">Empty. Tick enzymes in the list below.</span>}
            {cur.enzymes.map((n) => (
              <span key={n} className="set-chip" title={site.get(n) ?? ''}>{n}<button aria-label={`Remove ${n}`} onClick={() => toggle(n)}><X size={11} /></button></span>
            ))}
          </div>
          <div className="row" style={{ gap: 8 }}>
            <input className="input grow" placeholder="Find an enzyme or a site" value={q} onChange={(e) => setQ(e.target.value)} />
            <Segmented value={scope} onChange={(v) => { setScope(v); setQ('') }} items={[{ id: 'common', label: 'Popular' }, { id: 'all', label: 'All' }, { id: 'in', label: 'In the set' }]} />
          </div>
          <div className="set-list">
            {shown.map((e) => (
              <label key={e.name} className={`set-row ${inSet.has(e.name) ? 'on' : ''}`}>
                <input type="checkbox" checked={inSet.has(e.name)} onChange={() => toggle(e.name)} />
                <b>{e.name}</b>
                <span className="mono muted ellipsis">{e.site}</span>
              </label>
            ))}
            {db.length > 0 && shown.length === 0 && <div className="muted small" style={{ padding: 10 }}>Nothing found.</div>}
          </div>
          <div className="tiny muted">Changes are kept at once. Enzymes ticked on Restriction → Sites go into the active set too.</div>
        </div>
      </div>
    </Sheet>
  )
}
