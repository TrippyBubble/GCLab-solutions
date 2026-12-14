// Reaction conditions: what every Tm in the app is computed with. One editor, shown in the settings sheet and
// in the primer tab.

import { RotateCcw } from 'lucide-react'
import { setTm, useApp } from '../lib/store'
import type { TmConditions } from '../lib/types'
import { fmt } from '../lib/seq'
import { Help, Num, Select, Switch } from './ui'

const METHODS = ['SantaLucia 1998', 'SantaLucia & Hicks 2004', 'Breslauer 1986']
const SALTS: { id: string; label: string }[] = [
  { id: 'Owczarzy 2004/2008', label: 'Owczarzy 2004/2008 (Na⁺ и Mg²⁺)' },
  { id: 'SantaLucia 1998', label: 'SantaLucia 1998 (как Primer3)' },
  { id: 'Schildkraut 1965', label: 'Schildkraut 1965' },
]

/** One line saying which conditions a Tm was computed with. */
export function conditionsLine(c: TmConditions): string {
  return `${fmt(c.monovalentMM, 1)} мМ Na⁺/K⁺ · ${fmt(c.divalentMM, 2)} мМ Mg²⁺ · ${fmt(c.dntpMM, 2)} мМ dNTP · ${fmt(c.oligoNM, 0)} нМ праймера · ${c.magnesiumModel && c.divalentMM > c.dntpMM ? 'Huguet 2017 (Mg²⁺)' : `${c.method}, соли: ${c.salt}`}${c.heatCapacity ? ' · ΔCp' : ''}`
}

export function ConditionsEditor() {
  const c = useApp((s) => s.tm)
  const defaults = useApp((s) => s.defaults)
  if (!c || !defaults) return null
  const set = (patch: Partial<TmConditions>) => setTm({ ...c, ...patch })
  // the core uses the magnesium set only while there is free Mg²⁺ (Mg²⁺ above dNTP); otherwise it falls back
  const freeMg = c.divalentMM > c.dntpMM
  const mg = c.magnesiumModel && freeMg
  const saltLabel = SALTS.find((x) => x.id === c.salt)?.label ?? c.salt
  const unused = mg ? 'Не используется: включены параметры для магния' : undefined
  return (
    <div className="col" style={{ gap: 10 }}>
      <div className="row wrap" style={{ gap: 14 }}>
        <span className={`numline ${mg ? 'unused' : ''}`} title={unused}><span className="muted">Метод Tm</span><Select value={c.method} onChange={(method) => set({ method })} items={METHODS.map((m) => ({ id: m, label: m }))} /></span>
        <span className={`numline ${mg ? 'unused' : ''}`} title={unused}><span className="muted">Поправка на соли</span><Select value={c.salt} onChange={(salt) => set({ salt })} items={SALTS} />
          <Help>По умолчанию Owczarzy 2004 для Na⁺ и модель 2008 года для Mg²⁺. «SantaLucia 1998» даёт те же числа, что Primer3 со своими настройками по умолчанию.</Help></span>
      </div>
      <div className="row wrap" style={{ gap: 14 }}>
        <span className={mg ? 'unused' : ''} title={unused}><Num label="Na⁺/K⁺" value={c.monovalentMM} onChange={(monovalentMM) => set({ monovalentMM })} unit="мМ" step={5} min={0} /></span>
        <Num label="Mg²⁺" value={c.divalentMM} onChange={(divalentMM) => set({ divalentMM })} unit="мМ" step={0.5} min={0} />
        <Num label="dNTP" value={c.dntpMM} onChange={(dntpMM) => set({ dntpMM })} unit="мМ" step={0.1} min={0} />
        <Num label="Праймер" value={c.oligoNM} onChange={(oligoNM) => set({ oligoNM })} unit="нМ" step={50} min={0} />
        <Num label="ДМСО" value={c.dmsoPercent} onChange={(dmsoPercent) => set({ dmsoPercent })} unit="%" step={1} min={0} />
        <Num label="Формамид" value={c.formamideM} onChange={(formamideM) => set({ formamideM })} unit="М" step={0.1} min={0} />
      </div>
      <div className="cond-switches">
        <span className="row" style={{ gap: 4 }}><Switch checked={c.magnesiumModel} onChange={(magnesiumModel) => set({ magnesiumModel })} label="Параметры для магния" />
          <Help width={340}>Отдельный набор ΔH и ΔS, измеренный в растворе с Mg²⁺, и своя поправка на магний на каждом шаге ближайших соседей. Работает при свободном Mg²⁺ (Mg²⁺ больше dNTP). Huguet et al., Nucleic Acids Res. 2017.</Help></span>
        <span className={`small ${c.magnesiumModel && !freeMg ? 'warm-text' : 'muted'}`}>
          {!c.magnesiumModel ? `Выключено. Tm считается методом «${c.method}» с поправкой «${saltLabel}», учитываются Na⁺/K⁺ и Mg²⁺.`
            : freeMg ? 'Включено. Tm считается по параметрам Huguet 2017 для Mg²⁺. Метод, поправка на соли и Na⁺/K⁺ сейчас не используются.'
            : `Включено, но свободного Mg²⁺ нет (Mg²⁺ не больше dNTP), поэтому Tm считается методом «${c.method}» с поправкой «${saltLabel}».`}
        </span>
        <span className="row" style={{ gap: 4 }}><Switch checked={c.heatCapacity} onChange={(heatCapacity) => set({ heatCapacity })} label="Теплоёмкость ΔCp" />
          <Help width={340}>ΔH и ΔS зависят от температуры: у каждого шага своя ΔCp. Опытная модель: с измеренными Tm сочетание не сверено. Rissone et al., Nature Communications 2025.</Help></span>
        <span className="small muted">{c.heatCapacity ? 'Включено. ΔH и ΔS пересчитываются к температуре плавления, Tm получается ниже на 0,2–3 °C.' : 'Выключено. ΔH и ΔS постоянные, как в Primer3 и большинстве программ.'}</span>
        <span className="row" style={{ gap: 4 }}><Switch checked={c.hairpins} onChange={(hairpins) => set({ hairpins })} label="Шпильки" />
          <Help width={340}>Ищется самая устойчивая структура праймера с наименьшей ΔG при 37 °C: стебель с мисматчами, петлями и свисающими концами. SantaLucia &amp; Hicks 2004.</Help></span>
        <span className="small muted">{c.hairpins ? 'Включено. Для каждого праймера ищется самая прочная шпилька, видны её ΔG и рисунок. На Tm не влияет.' : 'Выключено. Шпильки праймеров не ищутся, в карточке праймера написано «не искали». На Tm не влияет.'}</span>
      </div>
      <div className="row" style={{ gap: 8 }}>
        <button className="pill sm" onClick={() => setTm(defaults.tm)}><RotateCcw size={13} />Сбросить</button>
        <button className="pill sm" title="Солевая поправка SantaLucia 1998: числа совпадают с Primer3" onClick={() => setTm(defaults.tmPrimer3)}>Как Primer3</button>
      </div>
    </div>
  )
}
