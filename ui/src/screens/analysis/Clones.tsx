// Clones tab: a series of sequenced colonies against a reference. Every clone is aligned to the open record in full, on
// both strands; the differences are given in the reference's coordinates, with the effect on the protein when the site
// falls inside a CDS.

import { Copy, FileDown, Layers, ListChecks, SlidersHorizontal, Tag } from 'lucide-react'
import { rpc, saveText } from '../../lib/api'
import { addFeatures, setSel, toast, usePanel, type Doc } from '../../lib/store'
import { fmt, fmtInt, newId, plural, text } from '../../lib/seq'
import { Card, Chip, Empty, Notes, Num, Stat, Wait } from '../../components/ui'
import { CopyButton, ErrorNote, Expander, PickList, recordOfItem, useMolecules, useRun } from '../../components/tools'
import { spanText } from '../../lib/analysis'

interface Effect { feature: string; kind: string; label: string }
interface Difference { kind: string; position: number; reference: number[]; clone: number[]; label: string; effects: Effect[] }
interface Row {
  id: number; name: string; length: number; circular: boolean; status: string; flipped: boolean; identity: number
  differences: Difference[]; coveredStart: number; coveredLength: number; referenceLength: number
  overhangStart: number; overhangEnd: number; ambiguous: number; notes: string[]
}
interface Shared { difference: Difference; rows: number[]; clones: string[] }
interface Settings { maxLength: number; maxDifferencesPer100: number; anchorLength: number; anchorProbes: number; sharedMin: number; listLimit: number }
interface Summary { reference: { name: string; circular: boolean; bases: string }; rows: Row[]; shared: Shared[]; settings: Settings }

const span = (start: number, length: number, n: number) => spanText(start, length, n, fmtInt)
const clean = (r: Row) => r.status === 'сравнён' && r.differences.length === 0
const coversAll = (r: Row) => r.status === 'сравнён' && r.coveredLength >= r.referenceLength

export function ClonesPanel({ d }: { d: Doc }) {
  const molecules = useMolecules(d.id)
  const [p, setP] = usePanel(d.id, 'clones', () => ({
    picked: [] as string[], summary: null as Summary | null, settings: null as Settings | null, show: false, open: {} as Record<number, boolean>,
  }))
  const { busy, error, run, setError } = useRun()
  const n = d.record.bases.length
  const go = () => run(async () => {
    const defaults = await rpc<any>('app.defaults')
    const settings: Settings = p.settings ?? defaults.cloneCompare
    const clones = []
    const notes: string[] = []
    for (const id of p.picked) {
      try { const r = await recordOfItem(id); if (r) clones.push(r) } catch (e: any) { notes.push(String(e?.message ?? e)) }
    }
    if (!clones.length) { setError(notes.join('; ') || 'Не выбрано ни одного клона.'); return }
    const summary = await rpc<Summary>('cloneCompare.compare', [d.record, clones, settings], 'Сравниваю клоны')
    setP({ summary, settings })
  })
  const reset = async () => { const defaults = await rpc<any>('app.defaults'); setP({ settings: defaults.cloneCompare }) }
  const settings = p.settings
  const s = p.summary
  const compared = s ? s.rows.filter((r) => r.status === 'сравнён').length : 0
  const cleanCount = s ? s.rows.filter(clean).length : 0
  const withDiff = s ? s.rows.filter((r) => r.status === 'сравнён' && r.differences.length > 0).length : 0
  const skipped = s ? s.rows.length - compared : 0
  const saveReport = () => run(async () => {
    if (!s) return
    const now = new Date()
    const md = await rpc<string>('cloneCompare.markdown', [s, [now.getFullYear(), now.getMonth() + 1, now.getDate()]])
    if (await saveText(`Клоны ${d.record.name}.md`, md)) toast('Отчёт сохранён', 'ok')
  })
  const tsv = () => {
    if (!s) return ''
    const head = ['Клон', 'Состояние', 'Цепь', 'Участок эталона', 'Совпадение, %', 'Отличий', 'Что', 'Положение', 'Было', 'Стало', 'Эффект'].join('\t')
    const lines = [head]
    for (const r of s.rows) {
      const base = [r.name, r.status, r.flipped ? 'обратная' : 'прямая', span(r.coveredStart, r.coveredLength, n), fmt(r.identity, 3), String(r.differences.length)]
      if (!r.differences.length) lines.push([...base, '', '', '', '', ''].join('\t'))
      for (const x of r.differences) lines.push([...base, x.kind, String(x.position + 1), text(x.reference) || '—', text(x.clone) || '—', x.effects.map((e) => `${e.feature}: ${e.label}`).join('; ')].join('\t'))
    }
    return lines.join('\n')
  }
  const mark = (x: Difference, rowName: string) => {
    const start = x.position
    const end = Math.min(start + Math.max(x.reference.length, 1), n)
    addFeatures(d.id, [{
      id: newId(), type: 'variation', segments: [{ start, end, strand: 1 }], ordered: false, partialStart: false, partialEnd: false,
      qualifiers: [{ key: 'label', value: `${text(x.reference) || '—'}→${text(x.clone) || '—'} (${rowName})` }, { key: 'note', value: `${x.kind}: ${x.label}` }],
    }], 'Отличие клона')
    toast('Отличие отмечено на карте', 'ok')
  }
  return (
    <div className="tool">
      <Card title="Клоны" icon={Layers} actions={<>
        <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Настройки</button>
        <button className="pill accent sm" disabled={busy || !p.picked.length} onClick={go}><ListChecks size={13} />Сравнить клоны</button>
      </>}>
        <div className="small muted">
          Каждый клон выравнивается на эталон целиком, на обеих цепях. Отличия даны в координатах эталона; краевые пропуски —
          непрочитанная часть эталона, а не делеции. Кольцевой эталон разрезается вне участка, покрытого клоном, поэтому другое
          начало координат и прочтение через начало учтены.
        </div>
        <div className="row wrap">
          <Chip tone="accent">эталон: {d.record.name}</Chip>
          <Chip>{fmtInt(n)} п.н. · {d.record.circular ? 'кольцевая' : 'линейная'}</Chip>
          <span className="grow" />
          {molecules.length > 0 && <button className="pill sm" onClick={() => setP({ picked: p.picked.length === molecules.length ? [] : molecules.map((m) => m.id), summary: null })}>{p.picked.length === molecules.length ? 'Снять' : 'Выбрать все'}</button>}
        </div>
        {molecules.length === 0
          ? <div className="small muted">Других последовательностей в папке нет. Клоны — отдельные файлы: добавьте прочтения колоний в рабочую папку или откройте их.</div>
          : <PickList items={molecules} picked={p.picked} onChange={(picked) => setP({ picked, summary: null })} height={220} />}
        {p.show && settings && (
          <Expander open onToggle={() => setP({ show: false })} title="Настройки сравнения">
            <div className="row wrap">
              <Num label="Отличий на 100 нт, до" value={settings.maxDifferencesPer100} onChange={(maxDifferencesPer100) => setP({ settings: { ...settings, maxDifferencesPer100 } })} step={0.5} min={0} width={70} />
              <Num label="Предел длины" value={settings.maxLength} onChange={(maxLength) => setP({ settings: { ...settings, maxLength } })} unit="нт" step={1000} min={100} width={90} />
              <Num label="Общее отличие — у клонов от" value={settings.sharedMin} onChange={(sharedMin) => setP({ settings: { ...settings, sharedMin } })} min={2} width={60} />
              <Num label="Затравка" value={settings.anchorLength} onChange={(anchorLength) => setP({ settings: { ...settings, anchorLength } })} unit="нт" min={8} width={60} />
              <Num label="Затравок" value={settings.anchorProbes} onChange={(anchorProbes) => setP({ settings: { ...settings, anchorProbes } })} min={1} width={60} />
              <Num label="Отличий в строке, до" value={settings.listLimit} onChange={(listLimit) => setP({ settings: { ...settings, listLimit } })} min={1} width={60} />
              <span className="grow" />
              <button className="pill sm" onClick={reset}>Сбросить</button>
            </div>
            <div className="tiny muted">Значения по умолчанию — у ядра. Вставки и делеции в повторах стоят там, куда их поставило выравнивание: отдельно они не нормализуются.</div>
          </Expander>
        )}
        <ErrorNote error={error} />
        {busy && <Wait text="Сравниваю клоны" inline />}
      </Card>
      {!s && !busy && <Empty icon={Layers} title="Клоны не сравнены" text="Отметьте прочтения клонов и нажмите «Сравнить клоны». Расчёт идёт в ядре и на длинных молекулах занимает время." />}
      {s && (
        <>
          <Card title="Итог" icon={ListChecks} result actions={<>
            <CopyButton text={tsv()} title="Таблица отличий (TSV)" label="Таблица" />
            <button className="pill sm" onClick={saveReport}><FileDown size={13} />Сохранить отчёт…</button>
          </>}>
            <div className="stats">
              <Stat label="Клонов" value={fmtInt(s.rows.length)} help={`сравнено ${compared}`} />
              <Stat label="Без отличий" value={fmtInt(cleanCount)} tone={cleanCount ? 'ok' : undefined} help={`покрывают эталон целиком: ${s.rows.filter((r) => clean(r) && coversAll(r)).length}`} />
              <Stat label="С отличиями" value={fmtInt(withDiff)} tone={withDiff ? 'warn' : undefined} />
              <Stat label="Не сравнено" value={fmtInt(skipped)} help={skipped > 0 ? 'причины в строках' : undefined} />
              <Stat label="Общих отличий" value={fmtInt(s.shared.length)} help={`у ${s.settings.sharedMin} клонов и более`} />
            </div>
            <div className="tiny muted">«Без отличий» относится только к покрытому участку: про непрочитанную часть эталона клон не говорит ничего.</div>
          </Card>
          <Card title="Клон → отличия" icon={Layers}>
            {s.rows.map((r) => {
              const open = p.open[r.id] ?? false
              return (
                <Expander key={r.id} open={open} onToggle={() => setP({ open: { ...p.open, [r.id]: !open } })}
                  title={<span className="row" style={{ gap: 8 }}>
                    <span className="bold ellipsis" style={{ maxWidth: 240 }}>{r.name}</span>
                    <Chip tone={clean(r) ? 'ok' : r.status !== 'сравнён' ? 'bad' : 'warn'}>
                      {r.status !== 'сравнён' ? r.status : clean(r) ? 'без отличий' : plural(r.differences.length, 'отличие', 'отличия', 'отличий')}
                    </Chip>
                  </span>}
                  summary={r.status === 'сравнён' ? `${fmt(r.identity, 3)}% · эталон ${span(r.coveredStart, r.coveredLength, n)} · ${r.flipped ? 'обратная цепь' : 'прямая цепь'}` : `${fmtInt(r.length)} нт`}>
                  <div className="stats">
                    <Stat label="Цепь" value={r.status === 'сравнён' ? (r.flipped ? 'обратная' : 'прямая') : 'неизвестно'} />
                    <Stat label="Участок эталона" value={r.status === 'сравнён' ? span(r.coveredStart, r.coveredLength, n) : 'неизвестно'} help={r.status === 'сравнён' ? `покрыто ${fmt(Math.min(r.coveredLength, r.referenceLength) / Math.max(r.referenceLength, 1) * 100, 1)}%` : undefined} wide />
                    <Stat label="Совпадение" value={r.status === 'сравнён' || r.status === 'не похож на эталон' ? `${fmt(r.identity, r.status === 'сравнён' ? 3 : 2)} %` : 'неизвестно'} />
                    <Stat label="Отличий" value={r.status === 'сравнён' ? fmtInt(r.differences.length) : 'не перечислены'} />
                    <Stat label="Длина клона" value={fmtInt(r.length)} unit="нт" help={r.circular ? 'кольцевой' : 'линейный'} />
                    {r.ambiguous > 0 && <Stat label="Неопределённых" value={fmtInt(r.ambiguous)} tone="warn" help="N и другие неоднозначные буквы" />}
                  </div>
                  <Notes items={r.notes} />
                  {(r.overhangStart > 0 || r.overhangEnd > 0) && (
                    <div className="tiny muted">Свисающие концы: {fmtInt(r.overhangStart)} нт перед покрытым участком и {fmtInt(r.overhangEnd)} нт после него — пары в эталоне им нет, отличиями они не считаются.</div>
                  )}
                  {r.differences.map((x, i) => (
                    <div key={i} className="frag-row">
                      <Chip tone={x.kind === 'замена' ? 'warn' : 'bad'}>{x.kind}</Chip>
                      <span className="mono small num" style={{ width: 80 }}>{fmtInt(x.position + 1)}</span>
                      <span className="mono small ellipsis" style={{ width: 160 }}>
                        <span className="muted">{text(x.reference) || '—'}</span> → {text(x.clone) || '—'}
                      </span>
                      <span className="small muted grow ellipsis">{x.effects.map((e) => `${e.feature}: ${e.label}`).join('; ') || x.label}</span>
                      <button className="pill sm" onClick={() => setSel({ start: x.position, end: Math.min(x.position + Math.max(x.reference.length, 1), n) })}>Показать</button>
                      <button className="pill sm" title="Добавить признак variation" onClick={() => mark(x, r.name)}><Tag size={13} />Отметить</button>
                    </div>
                  ))}
                  {r.status === 'сравнён' && r.differences.length >= s.settings.listLimit && (
                    <div className="tiny muted">Показано не больше {s.settings.listLimit} отличий на клон — это предел в настройках.</div>
                  )}
                </Expander>
              )
            })}
          </Card>
          {s.shared.length > 0 && (
            <Card title="Общие отличия" icon={Copy}>
              <div className="small muted">Повторяются у {s.settings.sharedMin} клонов и более: чаще всего это не ошибка клонирования, а отличие самого эталона или исходной матрицы.</div>
              {s.shared.map((x, i) => (
                <div key={i} className="frag-row">
                  <Chip tone="warn">{x.difference.kind}</Chip>
                  <span className="mono small num" style={{ width: 80 }}>{fmtInt(x.difference.position + 1)}</span>
                  <span className="mono small" style={{ width: 160 }}><span className="muted">{text(x.difference.reference) || '—'}</span> → {text(x.difference.clone) || '—'}</span>
                  <span className="small muted grow ellipsis">у {x.clones.join(', ')}</span>
                  <button className="pill sm" onClick={() => setSel({ start: x.difference.position, end: Math.min(x.difference.position + Math.max(x.difference.reference.length, 1), n) })}>Показать</button>
                </div>
              ))}
            </Card>
          )}
        </>
      )}
    </div>
  )
}
