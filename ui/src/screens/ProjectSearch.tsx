// Project search: one query across every file in the project folder — an overview of the contents, a nucleotide or an
// amino-acid motif, the annealing sites of a primer and the products of a pair. Walking the folder and the limits on
// it live in the engine, the searches themselves in the core.

import { useEffect, useState } from 'react'
import { FileSearch, FolderOpen, Search, SlidersHorizontal } from 'lucide-react'
import { rpc } from '../lib/api'
import { openPath, setSel, setState, showRecord, useApp, getState } from '../lib/store'
import type { Doc } from '../lib/store'
import { fmt, fmtInt, plural, rangeText } from '../lib/seq'
import { Card, Chip, Empty, Field, Notes, Num, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, useCodes, useRun } from '../components/tools'
import { conditionsLine } from '../components/conditions'

type Mode = 'index' | 'motif' | 'amino' | 'primer' | 'pair'
const MODES: { id: Mode; label: string }[] = [
  { id: 'index', label: 'Обзор' },
  { id: 'motif', label: 'Мотив' },
  { id: 'amino', label: 'Аминокислоты' },
  { id: 'primer', label: 'Праймер' },
  { id: 'pair', label: 'Пара' },
]

interface Info { file: string; ordinal: number; recordsInFile: number; name: string; length: number; circular: boolean; featureCount: number }
interface Hit { start: number; length: number; strand: number; mismatches: number; frame: number }
interface Site { start: number; end: number; strand: number; footprint: number; annealed: number; mismatches: number; boundStart: number; boundEnd: number }
interface Binding { site: Site; tail: number; tm: number | null; shift: number | null; dG37: number | null; exact: boolean }
interface Product { length: number; swapped: boolean; wholeCircle: boolean; forward: Binding; reverse: Binding }
interface Group { record: Info; total: number; hits?: Hit[]; sites?: Binding[]; products?: Product[] }
interface Result { groups: Group[]; records: number; files: number; skipped: { file: string; text: string }[]; limits: string[]; leftOut: number; index?: Info[]; totalLength?: number }
interface Settings { recursive: boolean; allRecords: boolean; maxEntries: number; maxFiles: number; maxFileBytes: number; maxTotalBytes: number; maxRecordLength: number; maxHitsPerRecord: number }

const fileName = (p: string) => p.split(/[\\/]/).pop() ?? p
/** Opens the file the hit is in, shows the right record and selects the place. */
async function show(info: Info, start: number, end: number) {
  await openPath(info.file)
  const d = getState().docs.find((x) => x.path === info.file)
  if (!d) return
  if (info.ordinal !== d.index && info.ordinal < d.records.length) showRecord(d.id, info.ordinal)
  setState({ tab: 'map' })
  setTimeout(() => setSel({ start, end }), 50)
}

export function ProjectSearch({ d }: { d: Doc | null }) {
  const folder = useApp((s) => s.folder)
  const tm = useApp((s) => s.tm)!
  const codes = useCodes()
  const mode = useApp((s) => (s.groups.project as Mode) ?? 'index')
  const [settings, setSettings] = useState<Settings | null>(null)
  const [show_, setShow] = useState(false)
  const [q, setQ] = useState({ motif: '', mismatches: 0, both: true, amino: '', code: 1, primer: '', min3: 15, primerMismatches: 2, forward: '', reverse: '', maxLength: 20000 })
  const [result, setResult] = useState<Result | null>(null)
  const { busy, error, run, setError } = useRun()
  useEffect(() => { if (!settings) rpc<Settings>('search.defaults').then(setSettings).catch(() => {}) }, [settings])
  useEffect(() => { setResult(null) }, [mode, folder])
  const go = () => run(async () => {
    if (!folder || !settings) return
    const s = settings
    let out: Result
    if (mode === 'index') out = await rpc<Result>('search.scan', [folder, s], 'Читаю папку')
    else if (mode === 'motif') {
      if (!q.motif.trim()) { setError('Введите мотив: буквы ДНК, можно с кодами IUPAC (N, R, Y…).'); return }
      out = await rpc<Result>('search.motif', [folder, s, q.motif, q.mismatches, q.both], 'Ищу мотив')
    } else if (mode === 'amino') {
      if (!q.amino.trim()) { setError('Введите аминокислоты однобуквенным кодом, можно с X.'); return }
      out = await rpc<Result>('search.amino', [folder, s, q.amino, q.code, q.both], 'Ищу аминокислоты')
    } else if (mode === 'primer') {
      if (!q.primer.trim()) { setError('Введите праймер 5′→3′.'); return }
      out = await rpc<Result>('search.primer', [folder, s, q.primer, q.min3, q.primerMismatches, tm], 'Ищу места посадки')
    } else {
      if (!q.forward.trim() || !q.reverse.trim()) { setError('Нужны оба праймера пары.'); return }
      out = await rpc<Result>('search.pair', [folder, s, q.forward, q.reverse, q.min3, q.primerMismatches, q.maxLength, tm], 'Ищу продукты')
    }
    setResult(out)
  })
  const reset = async () => setSettings(await rpc<Settings>('search.defaults'))
  const total = result ? result.groups.reduce((t, g) => t + g.total, 0) : 0
  const tsv = () => {
    if (!result) return ''
    if (mode === 'index' && result.index) return ['Файл\tЗапись\tДлина\tТопология\tПризнаков', ...result.index.map((i) => `${fileName(i.file)}\t${i.name}\t${i.length}\t${i.circular ? 'кольцевая' : 'линейная'}\t${i.featureCount}`)].join('\n')
    const out: string[] = []
    if (mode === 'motif' || mode === 'amino') {
      out.push('Файл\tЗапись\tНачало\tКонец\tЦепь\tНесовпадений')
      for (const g of result.groups) for (const h of g.hits ?? []) out.push(`${fileName(g.record.file)}\t${g.record.name}\t${h.start + 1}\t${h.start + h.length}\t${h.strand > 0 ? '+' : '−'}\t${h.mismatches}`)
    } else if (mode === 'primer') {
      out.push('Файл\tЗапись\tНачало\tКонец\tЦепь\tНесовпадений\tTm\tdG37')
      for (const g of result.groups) for (const b of g.sites ?? []) out.push(`${fileName(g.record.file)}\t${g.record.name}\t${b.site.start + 1}\t${b.site.end}\t${b.site.strand > 0 ? '+' : '−'}\t${b.site.mismatches}\t${b.tm === null ? '' : fmt(b.tm, 1)}\t${b.dG37 === null ? '' : fmt(b.dG37, 1)}`)
    } else {
      out.push('Файл\tЗапись\tДлина продукта\tНачало\tКонец\tTm прямого\tTm обратного')
      for (const g of result.groups) for (const p of g.products ?? []) out.push(`${fileName(g.record.file)}\t${g.record.name}\t${p.length}\t${p.forward.site.start + 1}\t${p.reverse.site.end}\t${p.forward.tm === null ? '' : fmt(p.forward.tm, 1)}\t${p.reverse.tm === null ? '' : fmt(p.reverse.tm, 1)}`)
    }
    return out.join('\n')
  }
  if (!folder) return <Empty icon={FolderOpen} title="Папка проекта не выбрана" text="Поиск идёт по файлам папки проекта. Выберите её в списке слева." />
  return (
    <>
      <GroupBar items={MODES} value={mode} onChange={(m) => setState((s) => ({ groups: { ...s.groups, project: m } }))} />
      <div className="tool">
        <Card title="Поиск по проекту" icon={FileSearch} actions={<>
          <button className="pill sm" onClick={() => setShow(!show_)}><SlidersHorizontal size={13} />Пределы</button>
          <button className="pill accent sm" disabled={busy} onClick={go}><Search size={13} />{mode === 'index' ? 'Прочитать папку' : 'Найти'}</button>
        </>}>
          <div className="row wrap">
            <Chip tone="accent" title={folder}>папка: {fileName(folder)}</Chip>
            {d && <Chip>открыта: {d.name}</Chip>}
          </div>
          {mode === 'index' && <div className="small muted">Что лежит в папке: все записи всех файлов с длиной, топологией и числом признаков. Подпапки обходятся, если это не выключено в пределах.</div>}
          {mode === 'motif' && (
            <div className="row wrap">
              <Field label="Мотив, 5′→3′"><input className="input mono" style={{ width: 300 }} value={q.motif} onChange={(e) => setQ({ ...q, motif: e.target.value })} placeholder="например GAATTC или GGNCC" /></Field>
              <Num label="Несовпадений, до" value={q.mismatches} onChange={(mismatches) => setQ({ ...q, mismatches })} min={0} max={5} width={60} />
              <Switch checked={q.both} onChange={(both) => setQ({ ...q, both })} label="Обе цепи" />
            </div>
          )}
          {mode === 'amino' && (
            <div className="row wrap">
              <Field label="Аминокислоты"><input className="input mono" style={{ width: 300 }} value={q.amino} onChange={(e) => setQ({ ...q, amino: e.target.value })} placeholder="например MKVLT или MXXLT" /></Field>
              <Field label="Код"><Select value={q.code} onChange={(code) => setQ({ ...q, code: Number(code) })} items={codes.map((c) => ({ id: c.id, label: `${c.id}. ${c.name}` }))} width={240} /></Field>
              <Switch checked={q.both} onChange={(both) => setQ({ ...q, both })} label="Обе цепи" />
            </div>
          )}
          {(mode === 'primer' || mode === 'pair') && (
            <>
              <div className="row wrap">
                {mode === 'primer'
                  ? <Field label="Праймер, 5′→3′"><input className="input mono" style={{ width: 340 }} value={q.primer} onChange={(e) => setQ({ ...q, primer: e.target.value })} /></Field>
                  : <>
                    <Field label="Прямой, 5′→3′"><input className="input mono" style={{ width: 280 }} value={q.forward} onChange={(e) => setQ({ ...q, forward: e.target.value })} /></Field>
                    <Field label="Обратный, 5′→3′"><input className="input mono" style={{ width: 280 }} value={q.reverse} onChange={(e) => setQ({ ...q, reverse: e.target.value })} /></Field>
                  </>}
              </div>
              <div className="row wrap">
                <Num label="Совпадение с 3′-конца" value={q.min3} onChange={(min3) => setQ({ ...q, min3 })} unit="нт" min={6} width={60} />
                <Num label="Несовпадений, до" value={q.primerMismatches} onChange={(primerMismatches) => setQ({ ...q, primerMismatches })} min={0} max={8} width={60} />
                {mode === 'pair' && <Num label="Продукт не длиннее" value={q.maxLength} onChange={(maxLength) => setQ({ ...q, maxLength })} unit="п.н." step={1000} min={100} width={90} />}
                <span className="tiny muted">Tm по общим условиям: {conditionsLine(tm)}</span>
              </div>
            </>
          )}
          {show_ && settings && (
            <Expander open onToggle={() => setShow(false)} title="Пределы обхода">
              <div className="row wrap">
                <Switch checked={settings.recursive} onChange={(recursive) => setSettings({ ...settings, recursive })} label="Заходить в подпапки" />
                <Switch checked={settings.allRecords} onChange={(allRecords) => setSettings({ ...settings, allRecords })} label="Все записи файла" title="Выключено: берётся только первая запись многозаписного файла" />
              </div>
              <div className="row wrap">
                <Num label="Файлов, до" value={settings.maxFiles} onChange={(maxFiles) => setSettings({ ...settings, maxFiles })} step={100} min={1} width={80} />
                <Num label="Записей в папке, до" value={settings.maxEntries} onChange={(maxEntries) => setSettings({ ...settings, maxEntries })} step={1000} min={1} width={90} />
                <Num label="Файл не больше" value={Math.round(settings.maxFileBytes / 1048576)} onChange={(v) => setSettings({ ...settings, maxFileBytes: v * 1048576 })} unit="МБ" min={1} width={70} />
                <Num label="Всего не больше" value={Math.round(settings.maxTotalBytes / 1048576)} onChange={(v) => setSettings({ ...settings, maxTotalBytes: v * 1048576 })} unit="МБ" min={1} step={64} width={70} />
                <Num label="Запись не длиннее" value={settings.maxRecordLength} onChange={(maxRecordLength) => setSettings({ ...settings, maxRecordLength })} unit="нт" step={100000} min={1000} width={110} />
                <Num label="Находок на запись" value={settings.maxHitsPerRecord} onChange={(maxHitsPerRecord) => setSettings({ ...settings, maxHitsPerRecord })} step={100} min={1} width={80} />
                <span className="grow" />
                <button className="pill sm" onClick={reset}>Сбросить</button>
              </div>
              <div className="tiny muted">Пределы нужны, чтобы поиск в большой папке не затянулся и не съел память. Что не поместилось, перечислено под результатом.</div>
            </Expander>
          )}
          <ErrorNote error={error} />
          {busy && <Wait text={mode === 'index' ? 'Читаю папку' : 'Ищу'} inline />}
        </Card>
        {!result && !busy && <Empty icon={FileSearch} title="Поиск не запускался" text="Один запрос проходит по всем файлам папки: обзор, мотив, аминокислоты, места посадки праймера или продукты пары." />}
        {result && (
          <>
            <Card title="Что нашлось" icon={FileSearch} result actions={<CopyButton text={tsv()} title="Результат таблицей" label="Таблица" />}>
              <div className="stats">
                <Stat label="Файлов" value={fmtInt(result.files)} />
                <Stat label="Записей" value={fmtInt(result.records)} />
                {mode === 'index'
                  ? <Stat label="Всего оснований" value={fmtInt(result.totalLength ?? 0)} />
                  : <>
                    <Stat label="Записей с находками" value={fmtInt(result.groups.length)} tone={result.groups.length ? 'ok' : undefined} />
                    <Stat label="Находок" value={fmtInt(total)} />
                  </>}
                {result.skipped.length > 0 && <Stat label="Пропущено файлов" value={fmtInt(result.skipped.length)} tone="warn" />}
              </div>
              <Notes items={[...result.limits, result.leftOut > 0 ? `не просмотрено записей: ${result.leftOut}` : null]} />
            </Card>
            {mode === 'index' && result.index && (
              <Card title="Содержимое папки" icon={FolderOpen}>
                {result.index.map((i, k) => (
                  <div key={k} className="frag-row">
                    <span className="bold ellipsis" style={{ width: 220 }}>{i.name}</span>
                    <span className="small muted ellipsis grow" title={i.file}>{fileName(i.file)}{i.recordsInFile > 1 ? ` · запись ${i.ordinal + 1} из ${i.recordsInFile}` : ''}</span>
                    <Chip>{fmtInt(i.length)} п.н.</Chip>
                    <Chip>{i.circular ? 'кольцевая' : 'линейная'}</Chip>
                    <Chip>{plural(i.featureCount, 'признак', 'признака', 'признаков')}</Chip>
                    <button className="pill sm" onClick={() => show(i, 0, Math.min(1, i.length))}>Открыть</button>
                  </div>
                ))}
              </Card>
            )}
            {mode !== 'index' && result.groups.length === 0 && <Empty icon={Search} title="Ничего не нашлось" text="Попробуйте другой запрос или ослабьте условия: больше несовпадений, обе цепи, меньше совпадения с 3′-конца." />}
            {result.groups.map((g, k) => (
              <Card key={k} title={g.record.name} icon={FileSearch} actions={<Chip>{plural(g.total, 'находка', 'находки', 'находок')}</Chip>}>
                <div className="small muted ellipsis" title={g.record.file}>
                  {fileName(g.record.file)}{g.record.recordsInFile > 1 ? ` · запись ${g.record.ordinal + 1} из ${g.record.recordsInFile}` : ''} · {fmtInt(g.record.length)} п.н. · {g.record.circular ? 'кольцевая' : 'линейная'}
                </div>
                {(g.hits ?? []).map((h, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone={h.strand > 0 ? 'accent' : undefined}>{h.strand > 0 ? 'прямая' : 'обратная'}</Chip>
                    <span className="mono small num" style={{ width: 150 }}>{rangeText(h.start, (h.start + h.length) % Math.max(g.record.length, 1), g.record.length)}</span>
                    <span className="small muted" style={{ width: 90 }}>{h.length} нт</span>
                    {h.mismatches > 0 && <Chip tone="warn">{plural(h.mismatches, 'несовпадение', 'несовпадения', 'несовпадений')}</Chip>}
                    {mode === 'amino' && <Chip>рамка {h.frame + 1}</Chip>}
                    <span className="grow" />
                    <button className="pill sm" onClick={() => show(g.record, h.start, Math.min(h.start + h.length, g.record.length))}>Открыть</button>
                  </div>
                ))}
                {(g.sites ?? []).map((b, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone={b.site.strand > 0 ? 'accent' : undefined}>{b.site.strand > 0 ? 'прямая' : 'обратная'}</Chip>
                    <span className="mono small num" style={{ width: 150 }}>{rangeText(b.site.start, b.site.end, g.record.length)}</span>
                    <span className="small" style={{ width: 110 }}>Tm {b.tm === null ? '—' : `${fmt(b.tm, 1)} °C`}</span>
                    <span className="small muted" style={{ width: 120 }}>ΔG₃₇ {b.dG37 === null ? '—' : fmt(b.dG37, 1)}</span>
                    {b.site.mismatches > 0 && <Chip tone="warn">{plural(b.site.mismatches, 'несовпадение', 'несовпадения', 'несовпадений')}</Chip>}
                    {b.tail > 0 && <Chip tone="warn">хвост {b.tail} нт</Chip>}
                    {b.shift !== null && <Chip tone="warn" title="Падение Tm от несовпадений в дуплексе">{fmt(b.shift, 1)} °C</Chip>}
                    <span className="grow" />
                    <button className="pill sm" onClick={() => show(g.record, b.site.start, Math.min(b.site.end, g.record.length))}>Открыть</button>
                  </div>
                ))}
                {(g.products ?? []).map((p, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone="accent">{fmtInt(p.length)} п.н.</Chip>
                    <span className="mono small num" style={{ width: 150 }}>{rangeText(p.forward.site.start, p.reverse.site.end, g.record.length)}</span>
                    <span className="small" style={{ width: 170 }}>Tm {p.forward.tm === null ? '—' : fmt(p.forward.tm, 1)} / {p.reverse.tm === null ? '—' : fmt(p.reverse.tm, 1)} °C</span>
                    {p.swapped && <Chip tone="warn" title="Праймеры поменялись местами: продукт даёт обратный как прямой">перевёрнут</Chip>}
                    {p.wholeCircle && <Chip tone="warn">через всё кольцо</Chip>}
                    {(p.forward.site.mismatches > 0 || p.reverse.site.mismatches > 0) && <Chip tone="warn">несовпадения {p.forward.site.mismatches}/{p.reverse.site.mismatches}</Chip>}
                    <span className="grow" />
                    <button className="pill sm" onClick={() => show(g.record, p.forward.site.start, Math.min(p.forward.site.start + p.length, g.record.length))}>Открыть</button>
                  </div>
                ))}
                {g.total > ((g.hits ?? g.sites ?? g.products ?? []).length) && (
                  <div className="tiny muted">Показано {(g.hits ?? g.sites ?? g.products ?? []).length} из {fmtInt(g.total)}: предел находок на запись.</div>
                )}
              </Card>
            ))}
            {result.skipped.length > 0 && (
              <Card title={`Пропущено файлов: ${fmtInt(result.skipped.length)}`} icon={FolderOpen}>
                {result.skipped.slice(0, 50).map((s, i) => (
                  <div key={i} className="frag-row">
                    <span className="small ellipsis" style={{ width: 300 }} title={s.file}>{fileName(s.file)}</span>
                    <span className="small muted grow">{s.text}</span>
                  </div>
                ))}
                {result.skipped.length > 50 && <div className="tiny muted">Показаны первые 50.</div>}
              </Card>
            )}
          </>
        )}
      </div>
    </>
  )
}
