// «CRISPR»: guide RNAs for the chosen nuclease in the whole molecule, in the selection or next to an edit. The
// guides, their warnings, the score and the look-alike places all come from the core (`crispr.guides`).

import { useState } from 'react'
import { ArrowLeft, ArrowRight, Scissors, SlidersHorizontal, Tag } from 'lucide-react'
import { rpc } from '../lib/api'
import { edit, setSel, toast, useApp, usePanel, type Doc } from '../lib/store'
import type { Feature } from '../lib/types'
import { featureName, fmt, fmtInt, newId, plural, rangeText, text } from '../lib/seq'
import { Card, Chip, Empty, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, useRun } from '../components/tools'

interface Nuclease { id: string; name: string; pam: number[]; spacer: number; pamOn3Prime: boolean; cutGuideStrand: number; cutOtherStrand: number }
interface OffTarget { start: number; strand: number; mismatches: number; seedMismatches: number }
interface Guide {
  start: number; strand: number; spacer: number[]; pam: number[]; gc: number; score: number; longestRun: number
  cutTop: number; cutBottom: number; hairpin: { dG37: number } | null; warnings: string[]; offTargets: OffTarget[]; nuclease: Nuclease
}
type Region = 'whole' | 'selection' | 'near'
const REGIONS: { id: Region; label: string }[] = [{ id: 'whole', label: 'Вся молекула' }, { id: 'selection', label: 'Выделение' }, { id: 'near', label: 'Рядом с правкой' }]

/** Where the nuclease cuts, 1-based, as GCLab writes it. */
function cutText(g: Guide): string {
  if (g.cutTop === g.cutBottom) return `${fmtInt(g.cutTop + 1)} (тупой)`
  const kind = g.cutTop < g.cutBottom ? "5'-выступ" : "3'-выступ"
  return `${fmtInt(g.cutTop + 1)} / ${fmtInt(g.cutBottom + 1)} (${kind} ${Math.abs(g.cutBottom - g.cutTop)} нт)`
}

export function CrisprTab({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const nucleases = defaults.nucleases as Nuclease[]
  const [p, setP] = usePanel(d.id, 'crispr', () => ({
    settings: structuredClone(defaults.crispr) as any, region: 'whole' as Region, window: 20, guides: null as Guide[] | null,
    picked: 0, notice: null as string | null, show: false, seed: (defaults.crispr as any).seedLength as number,
  }))
  const { busy, error, run } = useRun()
  const [since, setSince] = useState(0)
  const s = p.settings
  const set = (patch: any) => setP({ settings: { ...s, ...patch } })
  const n = d.record.bases.length
  const nuclease: Nuclease = s.nuclease
  const go = () => run(async () => {
    const settings = { ...s, gcRange: [Math.min(s.gcRange[0], s.gcRange[1]), Math.max(s.gcRange[0], s.gcRange[1])], region: null as [number, number] | null }
    const sel = d.sel
    let guides: Guide[]
    setSince(Date.now())
    if (p.region === 'selection') {
      if (!sel || sel.start === sel.end || sel.end > n) { setP({ notice: 'Для режима «выделение» выделите участок на карте (без перехода через начало кольца).', guides: null }); return }
      settings.region = [sel.start, sel.end]
      guides = await rpc<Guide[]>('crispr.guides', [d.record, settings])
    } else if (p.region === 'near') {
      if (!sel) { setP({ notice: 'Для режима «рядом с правкой» поставьте курсор или выделите место на карте.', guides: null }); return }
      guides = await rpc<Guide[]>('crispr.guidesNear', [sel.start, d.record, p.window, settings])
    } else {
      guides = await rpc<Guide[]>('crispr.guides', [d.record, settings])
    }
    setP({ notice: null, guides, picked: 0, seed: s.seedLength })
  })
  const pick = (g: Guide, i: number) => { setP({ picked: i }); setSel({ start: g.start, end: g.start + g.nuclease.spacer }) }
  return (
    <div className="tool">
      <Card title="Гиды CRISPR" icon={Scissors} actions={<button className="pill accent sm" disabled={busy || !n} onClick={go}><Scissors size={13} />Подобрать</button>}>
        <div className="row wrap" style={{ gap: 12 }}>
          <span className="numline"><span className="muted">Нуклеаза</span>
            <Select value={nuclease.id} onChange={(id) => set({ nuclease: nucleases.find((x) => x.id === id) ?? nuclease })} items={nucleases.map((x) => ({ id: x.id, label: x.name }))} width={200} />
          </span>
          <Chip tone="accent">PAM {text(nuclease.pam)}</Chip>
          <Chip>спейсер {nuclease.spacer} нт</Chip>
          <span className="numline"><span className="muted">Где</span><Segmented value={p.region} onChange={(region) => setP({ region })} items={REGIONS} /></span>
          {p.region === 'near' && <Num label="Окно" value={p.window} onChange={(v) => setP({ window: Math.max(1, Math.min(200, Math.round(v))) })} unit="нт" min={1} max={200} help="Сколько нуклеотидов по обе стороны от курсора (или начала выделения) просматривать." />}
          <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Настройки</button>
          {p.guides && p.guides.length > 0 && <Chip tone="accent">{plural(p.guides.length, 'гид', 'гида', 'гидов')}</Chip>}
        </div>
        {p.show && (
          <div className="col" style={{ gap: 10 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="GC от" value={s.gcRange[0]} onChange={(v) => set({ gcRange: [v, s.gcRange[1]] })} unit="%" min={0} max={100} />
              <Num label="до" value={s.gcRange[1]} onChange={(v) => set({ gcRange: [s.gcRange[0], v] })} unit="%" min={0} max={100} />
              <Num label="Повтор одного основания не длиннее" value={s.maxRun} onChange={(v) => set({ maxRun: Math.max(2, Math.min(20, Math.round(v))) })} min={2} max={20} />
              <Num label="Шпилька ΔG не прочнее" value={s.hairpinDG} onChange={(hairpinDG) => set({ hairpinDG })} unit="ккал/моль" step={0.5} width={72} />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Несовпадений для похожих мест" value={s.offTargetMismatches} onChange={(v) => set({ offTargetMismatches: Math.max(0, Math.min(6, Math.round(v))) })} min={0} max={6} />
              <Num label="Длина seed-участка" value={s.seedLength} onChange={(v) => set({ seedLength: Math.max(1, Math.min(20, Math.round(v))) })} unit="нт" min={1} max={20} />
              <Num label="Показать гидов" value={s.limit} onChange={(v) => set({ limit: Math.max(1, Math.min(200, Math.round(v))) })} min={1} max={200} />
              <Switch checked={s.strict} onChange={(strict) => set({ strict })} label="Строгий режим: прятать гиды с замечаниями" />
            </div>
            <div className="row">
              <span className="small muted grow">Оценка гида: прозрачная сумма наших штрафов, а не предсказание активности. Обученные модели (Doench и подобные) здесь не используются. ΔG шпильки считается по параметрам ДНК, для РНК это приближение.</span>
              <button className="pill sm" onClick={() => setP({ settings: structuredClone(defaults.crispr), window: 20 })}>Сбросить</button>
            </div>
          </div>
        )}
        <Notes items={[p.notice]} />
        <ErrorNote error={error} />
        {busy && <Wait text="Подбираю гиды и ищу похожие места по всей молекуле" since={since} inline />}
      </Card>
      {!busy && !p.guides && !p.notice && <Empty icon={Scissors} title="Гиды не подобраны" text="Выберите нуклеазу и участок, затем «Подобрать». Поиск похожих мест идёт по всей молекуле, поэтому он по кнопке." />}
      {!busy && p.guides && p.guides.length === 0 && <Empty icon={Scissors} title="Гидов нет" text="Смягчите настройки, выключите строгий режим или расширьте участок." />}
      {p.guides && p.guides.map((g, i) => <GuideRow key={`${g.start}:${g.strand}`} d={d} g={g} n={i + 1} on={p.picked === i} onPick={() => pick(g, i)} />)}
    </div>
  )
}

function GuideRow({ d, g, n, on, onPick }: { d: Doc; g: Guide; n: number; on: boolean; onPick: () => void }) {
  const [open, setOpen] = useState(false)
  const len = d.record.bases.length
  const spacer = text(g.spacer)
  const pam = text(g.pam)
  const close = g.offTargets.filter((h) => h.seedMismatches === 0).length
  /** A feature over the protospacer: one stretch, or two across the origin of a ring (as GCLab does). */
  const addFeature = () => {
    const start = g.start
    const end = start + g.nuclease.spacer
    const segments = end <= len ? [{ start, end, strand: g.strand }] : [{ start, end: len, strand: g.strand }, { start: 0, end: end - len, strand: g.strand }]
    const index = d.record.features.filter((f) => f.type === 'misc_feature' && featureName(f).startsWith('гид')).length + 1
    const f: Feature = { id: newId(), type: 'misc_feature', segments, qualifiers: [{ key: 'label', value: `гид ${index} (${g.nuclease.name})` }, { key: 'note', value: `протоспейсер ${spacer}, PAM ${pam}` }] }
    edit(d.id, 'Признак для гида', { ...d.record, features: [...d.record.features, f] }, { start, end }, f.id)
    toast(`Добавлен признак «гид ${index}»`, 'ok')
  }
  return (
    <div className={`assay ${on ? 'on' : ''}`} onClick={onPick}>
      <div className="row wrap" style={{ gap: 10 }}>
        <span className="muted small num" style={{ width: 22 }}>{n}</span>
        <Chip tone={g.strand > 0 ? 'accent' : 'warn'}>{g.strand > 0 ? <ArrowRight size={12} /> : <ArrowLeft size={12} />}{g.strand > 0 ? 'прямая' : 'обратная'}</Chip>
        <span className="mono selectable">{spacer}</span>
        <Chip>PAM {pam}</Chip>
        <CopyButton text={spacer} title="Скопировать спейсер" />
        <span className="grow" />
        <button className="pill sm" title="Признак misc_feature на протоспейсере" onClick={(e) => { e.stopPropagation(); addFeature() }}><Tag size={13} />Создать признак</button>
      </div>
      <div className="stats">
        <Stat label="Положение" value={rangeText(g.start, g.start + g.nuclease.spacer, len)} />
        <Stat label="Разрез" value={cutText(g)} />
        <Stat label="GC" value={fmt(g.gc, 0)} unit="%" />
        <Stat label="Оценка 0–1" value={fmt(g.score, 2)} help="Сумма наших штрафов, а не предсказание активности." />
        {g.hairpin && <Stat label="Шпилька ΔG" value={fmt(g.hairpin.dG37, 1)} unit="ккал/моль" help="Оценка по параметрам ДНК." />}
      </div>
      <Notes items={g.warnings} />
      {g.offTargets.length > 0 && (
        <div onClick={(e) => e.stopPropagation()}>
          <Expander open={open} onToggle={() => setOpen(!open)} title={`Похожих мест в молекуле: ${g.offTargets.length}`} summary={close > 0 ? <span className="warm-text">{close} без несовпадений в seed</span> : undefined}>
            <div className="col" style={{ gap: 4 }}>
              {g.offTargets.map((h, i) => (
                <div key={i} className="frag-row" style={{ cursor: 'pointer' }} title="Выделить на карте" onClick={() => setSel({ start: h.start, end: h.start + g.nuclease.spacer })}>
                  <Chip tone={h.strand > 0 ? 'accent' : 'warn'}>{h.strand > 0 ? 'прямая' : 'обратная'}</Chip>
                  <span className="num">{rangeText(h.start, h.start + g.nuclease.spacer, len)}</span>
                  <span className="small muted grow">несовпадений {h.mismatches}, из них в seed {h.seedMismatches}</span>
                </div>
              ))}
            </div>
          </Expander>
        </div>
      )}
    </div>
  )
}
