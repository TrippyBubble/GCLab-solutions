// What frames every tab of an open molecule: the header (name, summary chips, find, the edit menu), the
// notes about the file, the find bar, and the bottom line about the selection with the save button.

import { useEffect, useRef, useState } from 'react'
import { AlertTriangle, Check as CheckIcon, ChevronLeft, ChevronRight, CircleEllipsis, Files, Info, MousePointerClick, Redo2, Save, Search, Tag, Undo2, X } from 'lucide-react'
import { copyText, rpc, saveText } from '../lib/api'
import {
  addFeature, deleteSelection, edit, fail, insertBases, redo, removeFeature, renameRecord, reverseComplementAll, reverseComplementSelection, saveNow, selectedBases,
  setCircular, setOrigin, setSel, setState, setTab, showRecord, toast, undo, updateFeature, useApp, type Doc,
} from '../lib/store'
import { COMMON_TYPES, featureName, fmt, fmtInt, newId, plural, qualifier, rangeText } from '../lib/seq'
import type { Feature, MotifHit } from '../lib/types'
import { ask, confirm, menu } from '../components/dialogs'
import { exportMap } from '../lib/mapExport'
import { Chip, Segmented, Select, Sheet, Wait } from '../components/ui'

// MARK: Header

export function DocHeader({ d }: { d: Doc }) {
  const n = d.record.bases.length
  const featureCount = d.record.features.filter((f) => f.type !== 'source').length
  const finding = useApp((s) => s.findRequest)
  const [find, setFind] = useState(false)
  const [sheet, setSheet] = useState<null | 'feature' | 'info'>(null)
  useEffect(() => { if (finding) setFind(true) }, [finding])
  const hasRange = !!d.sel && d.sel.end > d.sel.start
  const wraps = !!d.sel && d.sel.end > n
  const editMenu = (el: HTMLElement) => menu(el, [
    { label: 'Отменить' + (d.undo.length ? `: ${d.undo[d.undo.length - 1].name}` : ''), disabled: !d.undo.length, onClick: () => undo(d.id) },
    { label: 'Повторить' + (d.redo.length ? `: ${d.redo[d.redo.length - 1].name}` : ''), disabled: !d.redo.length, onClick: () => redo(d.id) },
    { label: '', sep: true },
    { label: 'Вставить последовательность…', onClick: async () => { const t = await ask({ title: hasRange ? 'Заменить выделенное' : 'Вставить последовательность', label: hasRange ? `Вместо ${rangeText(d.sel!.start, d.sel!.end, n)}` : d.sel ? `В позицию ${fmtInt(d.sel.start)} | ${fmtInt(d.sel.start + 1)}` : 'В конец молекулы', mono: true, multiline: true, ok: 'Вставить' }); if (t) void insertBases(d.id, t) } },
    { label: 'Удалить выделенное', disabled: !hasRange, onClick: () => deleteSelection(d.id) },
    { label: 'Обратный комплемент выделенного', disabled: !hasRange || wraps, onClick: () => reverseComplementSelection(d.id) },
    { label: '', sep: true },
    { label: 'Новый признак из выделения…', disabled: !hasRange, onClick: () => setSheet('feature') },
    { label: 'Копировать выделенное', disabled: !hasRange, onClick: async () => { if (await copyText(selectedBases(d))) toast('Скопировано', 'ok') } },
    { label: 'Копировать обратный комплемент', disabled: !hasRange, onClick: async () => { try { if (await copyText(await rpc<string>('dna.reverseComplement', [selectedBases(d)]))) toast('Скопировано', 'ok') } catch (e) { fail(e) } } },
    { label: 'Праймеры для выделенного', disabled: !hasRange, onClick: () => { setTab('primers'); setState((s) => ({ designRequest: s.designRequest + 1 })) } },
    { label: '', sep: true },
    { label: 'Сделать началом координат', disabled: !d.record.circular || !d.sel || d.sel.start === 0, onClick: () => d.sel && setOrigin(d.id, d.sel.start) },
    { label: d.record.circular ? 'Сделать линейной' : 'Сделать кольцевой', onClick: () => setCircular(d.id, !d.record.circular) },
    { label: 'Обратный комплемент всей молекулы', onClick: () => reverseComplementAll(d.id) },
    { label: '', sep: true },
    { label: 'Найти в последовательности…', onClick: () => setFind(true) },
    { label: '', sep: true },
    { label: 'Название и описание…', onClick: () => setSheet('info') },
    { label: 'Экспорт FASTA…', onClick: () => exportAs(d, 'fasta') },
    { label: 'Экспорт GenBank…', onClick: () => exportAs(d, 'gb') },
    { label: 'Экспорт EMBL…', onClick: () => exportAs(d, 'embl') },
    { label: 'Экспорт GFF3…', onClick: () => exportAs(d, 'gff3') },
    { label: 'Сохранить карту: SVG (вектор)…', onClick: () => exportMap(d.record.name || d.name, 'svg') },
    { label: 'Сохранить карту: PNG…', onClick: () => exportMap(d.record.name || d.name, 'png') },
  ])
  return (
    <>
      <div className="doc-head">
        <h1 className="ellipsis" title={d.record.definition || d.record.name}>{d.record.name || d.name}</h1>
        {d.analyzing && <Wait inline text="" />}
        <span className="grow" />
        <Chip>{fmtInt(n)} п.н.</Chip>
        <Chip>{d.record.circular ? 'кольцевая' : 'линейная'}</Chip>
        {d.gc !== undefined && n > 0 && <Chip>GC {fmt(d.gc)}%</Chip>}
        <Chip><Tag size={11} />{plural(featureCount, 'признак', 'признака', 'признаков')}</Chip>
        <button className="pill icon ghost" title="Отменить (⌘Z)" disabled={!d.undo.length} onClick={() => undo(d.id)}><Undo2 size={15} /></button>
        <button className="pill icon ghost" title="Повторить (⇧⌘Z)" disabled={!d.redo.length} onClick={() => redo(d.id)}><Redo2 size={15} /></button>
        <button className={`pill icon ${find ? 'tinted' : 'ghost'}`} title="Найти участок в молекуле (⌘F)" onClick={() => setFind((x) => !x)}><Search size={15} /></button>
        <button className="pill" onClick={(e) => editMenu(e.currentTarget)}><CircleEllipsis size={14} />Правка</button>
      </div>
      {find && <FindBar d={d} onClose={() => setFind(false)} />}
      {d.note && <div className="banner info"><Info size={13} />{d.note}</div>}
      {d.saveError && <div className="banner bad"><AlertTriangle size={13} />{d.saveError}</div>}
      {d.cutters?.reduced && <div className="banner warm"><Info size={13} />Молекула длиннее 2 000 000 п.н.: сайты считаются только для популярных ферментов.</div>}
      {d.records.length > 1 && (
        <div className="banner warm">
          <Files size={13} />В файле {d.records.length} записей
          <Select value={d.index} onChange={(i) => showRecord(d.id, i)} items={d.records.map((r, i) => ({ id: i, label: `${i + 1}. ${i === d.index ? d.record.name : r.name}` }))} width={300} />
          <span className="muted tiny">{d.source === 'genbank' ? 'правки сохраняются во все записи файла' : 'правки показанной записи сохраняются в GenBank-копию'}</span>
        </div>
      )}
      {sheet === 'feature' && <FeatureSheet d={d} onClose={() => setSheet(null)} />}
      {sheet === 'info' && <InfoSheet d={d} onClose={() => setSheet(null)} />}
    </>
  )
}

async function exportAs(d: Doc, ext: string) {
  try {
    const b64 = await rpc<string>('doc.exportBytes', [d.record, ext])
    const bin = atob(b64)
    const bytes = new Uint8Array(bin.length)
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i)
    if (await saveText(`${d.record.name || d.name}.${ext}`, new TextDecoder().decode(bytes))) toast('Файл сохранён', 'ok')
  } catch (e) { fail(e) }
}

// MARK: Find

function FindBar({ d, onClose }: { d: Doc; onClose: () => void }) {
  const [kind, setKind] = useState<'bases' | 'amino'>((localStorage.getItem('gc.find.kind') as 'bases' | 'amino') ?? 'bases')
  const [mm, setMm] = useState(Number(localStorage.getItem('gc.find.mm') ?? 0))
  const [q, setQ] = useState('')
  const [hits, setHits] = useState<MotifHit[]>([])
  const [at, setAt] = useState(0)
  const seq = useRef(0)
  const n = d.record.bases.length
  const show = (h: MotifHit | undefined) => { if (h) setSel({ start: h.start, end: h.start + h.length }) }
  useEffect(() => {
    const textQ = q.trim()
    const my = ++seq.current
    if (!textQ) { setHits([]); setAt(0); return }
    const t = setTimeout(async () => {
      try {
        const found = kind === 'bases'
          ? await rpc<MotifHit[]>('motif.find', [await rpc<string>('dna.clean', [textQ]), d.record, mm, true])
          : await rpc<MotifHit[]>('motif.findAmino', [textQ, d.record, 1, true])
        if (seq.current !== my) return
        setHits(found)
        setAt(0)
        show(found[0])
      } catch (e) { if (seq.current === my) { setHits([]); fail(e) } }
    }, 180)
    return () => clearTimeout(t)
  // the search follows the text, its kind, the allowed mismatches and edits of the molecule
  // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [q, kind, mm, d.record.bases])
  const step = (dir: number) => { if (!hits.length) return; const k = (at + dir + hits.length) % hits.length; setAt(k); show(hits[k]) }
  const markAll = () => {
    const label = q.trim().toUpperCase()
    const feats: Feature[] = hits.map((h) => {
      const end = h.start + h.length
      const segs = end <= n ? [{ start: h.start, end, strand: h.strand }] : [{ start: h.start, end: n, strand: h.strand }, { start: 0, end: end - n, strand: h.strand }]
      if (h.strand < 0) segs.reverse()
      return { id: newId(), type: 'misc_feature', segments: segs, qualifiers: [{ key: 'label', value: label }, { key: 'note', value: h.mismatches > 0 ? `найдено поиском, несовпадений ${h.mismatches}` : 'найдено поиском' }], partialStart: false, partialEnd: false, ordered: false }
    })
    edit(d.id, 'Пометить найденное', { ...d.record, features: [...d.record.features, ...feats] })
    toast(`Помечено мест: ${feats.length}`, 'ok')
  }
  return (
    <div className="findbar">
      <Search size={13} className="muted" />
      <input autoFocus className="input bare mono" style={{ minWidth: 240, flex: 1, maxWidth: 420 }} placeholder={kind === 'bases' ? 'ACGT, вырожденные основания (N, R, Y…)' : 'Аминокислоты, X — любая'} value={q}
        onChange={(e) => setQ(e.target.value)} onKeyDown={(e) => { if (e.key === 'Enter') step(e.shiftKey ? -1 : 1); if (e.key === 'Escape') onClose() }} />
      <Segmented value={kind} onChange={(k) => { localStorage.setItem('gc.find.kind', k); setKind(k) }} items={[{ id: 'bases', label: 'Основания' }, { id: 'amino', label: 'Аминокислоты' }]} />
      {kind === 'bases' && <Select value={mm} onChange={(v) => { localStorage.setItem('gc.find.mm', String(v)); setMm(v) }} title="Сколько несовпадений допустить" items={[{ id: 0, label: 'точно' }, { id: 1, label: 'до 1' }, { id: 2, label: 'до 2' }, { id: 3, label: 'до 3' }]} width={84} />}
      {q.trim() && (
        <>
          <span className={`small num ${hits.length ? 'muted' : 'danger-text'}`} style={{ minWidth: 70 }}>{hits.length ? `${at + 1} из ${hits.length}` : 'ничего'}</span>
          <button className="pill icon ghost sm" disabled={!hits.length} onClick={() => step(-1)} title="Предыдущее (⇧Enter)"><ChevronLeft size={14} /></button>
          <button className="pill icon ghost sm" disabled={!hits.length} onClick={() => step(1)} title="Следующее (Enter)"><ChevronRight size={14} /></button>
          {hits.length > 0 && <button className="pill ghost sm" title="Добавить признак misc_feature на каждое место" onClick={markAll}>Пометить все</button>}
        </>
      )}
      <span className="grow" />
      <button className="pill icon ghost sm" onClick={onClose} title="Закрыть (Esc)"><X size={14} /></button>
    </div>
  )
}

// MARK: Sheets

/** A new feature over the selection, or the editor of an existing one. */
export function FeatureSheet({ d, feature, onClose }: { d: Doc; feature?: Feature; onClose: () => void }) {
  const n = d.record.bases.length
  const [name, setName] = useState(feature ? qualifier(feature, 'label') || (featureName(feature) === feature.type ? '' : featureName(feature)) : '')
  const [type, setType] = useState(feature?.type ?? 'misc_feature')
  const [strand, setStrand] = useState(1)
  const [note, setNote] = useState('')
  const [location, setLocation] = useState('')
  const [quals, setQuals] = useState(() => (feature?.qualifiers ?? []).filter((q) => !['label', 'ApEinfo_fwdcolor', 'ApEinfo_revcolor'].includes(q.key)).map((q) => ({ key: q.key, value: q.value ?? '' })))
  const ownColor = feature ? qualifier(feature, 'ApEinfo_fwdcolor') || qualifier(feature, 'color') : ''
  const [color, setColor] = useState(/^#[0-9a-fA-F]{6}$/.test(ownColor) ? ownColor : '')
  const [error, setError] = useState<string | null>(null)
  useEffect(() => { if (feature) rpc<string>('genbank.locationString', [feature]).then(setLocation).catch(() => {}) }, [feature])
  const types = [...new Set([...COMMON_TYPES, type])].sort()
  const create = async () => { if (await addFeature(d.id, type, name.trim(), strand, note)) onClose() }
  const save = async () => {
    if (!feature) return
    try {
      const parsed = await rpc<Feature>('genbank.parseLocation', [location.trim(), n, d.record.circular])
      if (!parsed.segments.length || !parsed.segments.every((s) => s.start >= 0 && s.end <= n && s.start < s.end)) { setError(`Локация выходит за пределы последовательности (1..${n})`); return }
      let qualifiers = quals.filter((q) => q.key.trim()).map((q) => ({ key: q.key.trim(), value: q.value || null }))
      if (name.trim()) qualifiers = [{ key: 'label', value: name.trim() }, ...qualifiers]
      if (color) qualifiers = [...qualifiers.filter((q) => q.key !== 'color'), { key: 'ApEinfo_fwdcolor', value: color }, { key: 'ApEinfo_revcolor', value: color }]
      const f: Feature = { ...feature, type, segments: parsed.segments, partialStart: parsed.partialStart, partialEnd: parsed.partialEnd, qualifiers }
      updateFeature(d.id, f)
      onClose()
    } catch (e: any) { setError(e?.message ?? String(e)) }
  }
  if (!feature) {
    return (
      <Sheet title="Новый признак" onClose={onClose} foot={<><button className="pill" onClick={onClose}>Отмена</button><button className="pill accent" onClick={create}>Создать</button></>}>
        <div className="col" style={{ gap: 10 }}>
          <div className="muted small">Участок {d.sel ? rangeText(d.sel.start, d.sel.end, n) : ''}</div>
          <input autoFocus className="input" placeholder="Название" value={name} onChange={(e) => setName(e.target.value)} onKeyDown={(e) => e.key === 'Enter' && create()} />
          <div className="row" style={{ gap: 10 }}>
            <Select value={type} onChange={setType} items={types.map((t) => ({ id: t, label: t }))} width={190} />
            <Select value={strand} onChange={setStrand} items={[{ id: 1, label: 'Прямая →' }, { id: -1, label: 'Обратная ←' }, { id: 0, label: 'Без направления' }]} width={170} />
          </div>
          <input className="input" placeholder="Примечание (/note)" value={note} onChange={(e) => setNote(e.target.value)} />
        </div>
      </Sheet>
    )
  }
  return (
    <Sheet title="Признак" size="wide" onClose={onClose}
      foot={<><button className="pill danger" onClick={async () => { if (await confirm({ title: `Удалить признак «${featureName(feature)}»?`, text: 'Последовательность не меняется. Отменить — ⌘Z.', ok: 'Удалить', danger: true })) { removeFeature(d.id, feature.id); onClose() } }}>Удалить</button><span className="grow" /><button className="pill" onClick={onClose}>Отмена</button><button className="pill accent" onClick={save}>Сохранить</button></>}>
      <div className="col" style={{ gap: 10 }}>
        <input className="input" placeholder="Название (/label)" value={name} onChange={(e) => setName(e.target.value)} />
        <div className="row" style={{ gap: 10 }}>
          <Select value={type} onChange={setType} items={types.map((t) => ({ id: t, label: t }))} width={190} />
          <label className="check small" title="Цвет на карте; пусто — по типу признака">Цвет <input type="color" value={color || '#8d9aae'} onChange={(e) => setColor(e.target.value)} />{color && <button className="pill ghost sm" onClick={() => setColor('')}>по типу</button>}</label>
        </div>
        <input className="input mono" placeholder="Локация (GenBank)" value={location} onChange={(e) => { setLocation(e.target.value); setError(null) }} />
        <div className="muted tiny">Например: 120..980 · complement(120..980) · join(1..50,70..200)</div>
        <div className="section-h" style={{ margin: '6px 0 0' }}><h2 style={{ fontSize: 13 }}>Квалификаторы</h2></div>
        {quals.map((q, i) => (
          <div key={i} className="row" style={{ gap: 8, alignItems: 'flex-start' }}>
            <input className="input mono" style={{ width: 130 }} placeholder="ключ" value={q.key} onChange={(e) => setQuals(quals.map((x, k) => (k === i ? { ...x, key: e.target.value } : x)))} />
            <textarea className="textarea grow" rows={Math.min(4, Math.max(1, Math.ceil(q.value.length / 60)))} placeholder="значение" value={q.value} onChange={(e) => setQuals(quals.map((x, k) => (k === i ? { ...x, value: e.target.value } : x)))} />
            <button className="pill icon ghost sm" title="Убрать" onClick={() => setQuals(quals.filter((_, k) => k !== i))}><X size={13} /></button>
          </div>
        ))}
        <div><button className="pill ghost sm" onClick={() => setQuals([...quals, { key: 'note', value: '' }])}>+ Добавить</button></div>
        {error && <div className="danger-text small">{error}</div>}
      </div>
    </Sheet>
  )
}

function InfoSheet({ d, onClose }: { d: Doc; onClose: () => void }) {
  const [name, setName] = useState(d.record.name)
  const [definition, setDefinition] = useState(d.record.definition)
  const save = () => { renameRecord(d.id, name.trim().replace(/\s+/g, '_') || d.record.name, definition.trim()); onClose() }
  return (
    <Sheet title="Название и описание" onClose={onClose} foot={<><button className="pill" onClick={onClose}>Отмена</button><button className="pill accent" onClick={save}>Сохранить</button></>}>
      <div className="col" style={{ gap: 10 }}>
        <div className="field"><label>Название (LOCUS)</label><input autoFocus className="input" value={name} onChange={(e) => setName(e.target.value)} /></div>
        <div className="field"><label>Описание (DEFINITION)</label><textarea className="textarea" rows={3} value={definition} onChange={(e) => setDefinition(e.target.value)} /></div>
        <div className="muted tiny">{[d.record.accession && `Номер ${d.record.accession}`, d.record.molecule, d.record.division, d.record.date].filter(Boolean).join(' · ')}</div>
        <div className="muted tiny selectable">{d.path}</div>
      </div>
    </Sheet>
  )
}

// MARK: Status bar: where the caret is, how much is selected, GC and Tm of the stretch

export function StatusBar({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)
  const n = d.record.bases.length
  const bases = selectedBases(d)
  const [info, setInfo] = useState<{ key: string; gc: number; tm: number | null } | null>(null)
  useEffect(() => {
    if (!bases || !tm) { setInfo(null); return }
    let live = true
    const t = setTimeout(async () => {
      try {
        const [gc, t1] = await Promise.all([rpc<number>('dna.gcPercent', [bases]), bases.length >= 8 && bases.length <= 60 ? rpc<number | null>('thermo.tm', [bases, tm]) : Promise.resolve(null)])
        if (live) setInfo({ key: bases, gc, tm: t1 })
      } catch { /* a stretch the core cannot rate simply shows no chips */ }
    }, 120)
    return () => { live = false; clearTimeout(t) }
  }, [bases, tm])
  const where = !d.sel ? `${fmtInt(n)} п.н.` : d.sel.start === d.sel.end ? `позиция ${fmtInt(d.sel.start)} | ${fmtInt(d.sel.start + 1)}` : `${rangeText(d.sel.start, d.sel.end, n)} (${fmtInt(d.sel.end - d.sel.start)} п.н.)`
  return (
    <div className="statusbar">
      <MousePointerClick size={13} className="muted" />
      <span className="muted num">{where}</span>
      {info && info.key === bases && <Chip>GC {fmt(info.gc)}%</Chip>}
      {info && info.key === bases && info.tm !== null && <Chip tone="accent" title="Tm выделенного участка при текущих условиях реакции (вкладка «Праймеры и ПЦР»)">Tm {fmt(info.tm)} °C</Chip>}
      {d.sel && d.sel.end > d.sel.start && <button className="pill ghost sm" onClick={() => setSel(null)}>Снять выделение</button>}
      <span className="grow" />
      <button className={`pill sm ${d.dirty ? 'accent' : 'ghost'}`} onClick={() => saveNow(d.id)} title={d.dirty ? 'Записать правки в файл сейчас (⌘S)' : `Все правки записаны в файл ${d.path.split(/[\\/]/).pop()}`}>
        {d.dirty ? <Save size={13} /> : <CheckIcon size={13} />}{d.dirty ? 'Сохранить' : 'Сохранено'}
      </button>
    </div>
  )
}

