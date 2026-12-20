// Reaction conditions: what every Tm in the app is computed with. One editor, shown in the settings sheet and
// in the primer tab.

import { RotateCcw } from 'lucide-react'
import { setTm, useApp } from '../lib/store'
import type { TmConditions } from '../lib/types'
import { fmt } from '../lib/seq'
import { Help, Num, Select, Switch } from './ui'

const METHODS: { id: string; label: string }[] = [
  { id: 'SantaLucia & Hicks 2004', label: 'SantaLucia & Hicks 2004' },
  { id: 'SantaLucia 1998', label: 'SantaLucia 1998 (as Primer3)' },
  { id: 'Breslauer 1986', label: 'Breslauer 1986' },
]
const SALTS: { id: string; label: string }[] = [
  { id: 'Owczarzy 2004/2008', label: 'Owczarzy 2004/2008 (Na⁺ and Mg²⁺)' },
  { id: 'SantaLucia 1998', label: 'SantaLucia 1998 (as Primer3)' },
  { id: 'Schildkraut 1965', label: 'Schildkraut 1965' },
]

/** One line saying which conditions a Tm was computed with. */
export function conditionsLine(c: TmConditions): string {
  return `${fmt(c.monovalentMM, 1)} mM Na⁺/K⁺ · ${fmt(c.divalentMM, 2)} mM Mg²⁺ · ${fmt(c.dntpMM, 2)} mM dNTP · ${fmt(c.oligoNM, 0)} nM primer · ${c.magnesiumModel && c.divalentMM > c.dntpMM ? 'Huguet 2017 (Mg²⁺)' : `${c.method}, salt: ${c.salt}`}${c.heatCapacity ? ' · ΔCp' : ''}`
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
  const unused = mg ? 'Not used while “Magnesium parameters” is on: turn it off to change this' : undefined
  return (
    <div className="col" style={{ gap: 10 }}>
      <div className="row wrap" style={{ gap: 14 }}>
        <span className={`numline ${mg ? 'unused' : ''}`} title={unused}><span className="muted">Tm method</span><Select value={c.method} onChange={(method) => set({ method })} items={METHODS} />
          <Help width={340}>The nearest-neighbour table. By default SantaLucia &amp; Hicks 2004: on the 92 measured duplexes of Owczarzy 2004 it is the most accurate of the three (mean error 1.62 °C against 1.63 for the 1998 table and 14.5 for Breslauer 1986). Primer3 uses SantaLucia 1998.</Help></span>
        <span className={`numline ${mg ? 'unused' : ''}`} title={unused}><span className="muted">Salt correction</span><Select value={c.salt} onChange={(salt) => set({ salt })} items={SALTS} />
          <Help>By default Owczarzy 2004 for Na⁺ and the 2008 model for Mg²⁺. “SantaLucia 1998” gives the same numbers as Primer3 with its default settings.</Help></span>
      </div>
      <div className="row wrap" style={{ gap: 14 }}>
        <span className={mg ? 'unused' : ''} title={unused}><Num label="Na⁺/K⁺" value={c.monovalentMM} onChange={(monovalentMM) => set({ monovalentMM })} unit="mM" step={5} min={0} /></span>
        <Num label="Mg²⁺" value={c.divalentMM} onChange={(divalentMM) => set({ divalentMM })} unit="mM" step={0.5} min={0} />
        <Num label="dNTP" value={c.dntpMM} onChange={(dntpMM) => set({ dntpMM })} unit="mM" step={0.1} min={0} />
        <Num label="Primer" value={c.oligoNM} onChange={(oligoNM) => set({ oligoNM })} unit="nM" step={50} min={0} />
        <Num label="DMSO" value={c.dmsoPercent} onChange={(dmsoPercent) => set({ dmsoPercent })} unit="%" step={1} min={0} />
        <Num label="Formamide" value={c.formamideM} onChange={(formamideM) => set({ formamideM })} unit="M" step={0.1} min={0} />
      </div>
      <div className="cond-switches">
        <span className="row" style={{ gap: 4 }}><Switch checked={c.magnesiumModel} onChange={(magnesiumModel) => set({ magnesiumModel })} label="Magnesium parameters" />
          <Help width={340}>A separate set of ΔH and ΔS measured in solution with Mg²⁺, and its own magnesium correction at every nearest-neighbour step. Works with free Mg²⁺ (Mg²⁺ above dNTP). Huguet et al., Nucleic Acids Res. 2017.</Help></span>
        <span className={`small ${c.magnesiumModel && !freeMg ? 'warm-text' : 'muted'}`}>
          {!c.magnesiumModel ? `Off. Tm is calculated with the method “${c.method}” with the correction “${saltLabel}”, Na⁺/K⁺ and Mg²⁺ are taken into account.`
            : freeMg ? 'On. Tm is calculated with the Huguet 2017 parameters for Mg²⁺. The method, the salt correction and Na⁺/K⁺ are not used now.'
            : `On, but there is no free Mg²⁺ (Mg²⁺ not above dNTP), so Tm is calculated with the method “${c.method}” with the correction “${saltLabel}”.`}
        </span>
        <span className="row" style={{ gap: 4 }}><Switch checked={c.heatCapacity} onChange={(heatCapacity) => set({ heatCapacity })} label="Heat capacity ΔCp" />
          <Help width={340}>ΔH and ΔS depend on temperature: each step has its own ΔCp. An experimental model: the combination has not been checked against measured Tm. Rissone et al., Nature Communications 2025.</Help></span>
        <span className="small muted">{c.heatCapacity ? 'On. ΔH and ΔS are recalculated to the melting temperature; Tm comes out 0.2–3 °C lower.' : 'Off. ΔH and ΔS are constant, as in Primer3 and most programs.'}</span>
        <span className="row" style={{ gap: 4 }}><Switch checked={c.hairpins} onChange={(hairpins) => set({ hairpins })} label="Hairpins" />
          <Help width={340}>The most stable primer structure with the lowest ΔG at 37 °C is searched for: a stem with mismatches, loops and dangling ends. SantaLucia &amp; Hicks 2004.</Help></span>
        <span className="small muted">{c.hairpins ? 'On. The strongest hairpin is searched for each primer; its ΔG and drawing are shown. Does not affect Tm.' : 'Off. Primer hairpins are not searched for; the primer card says “not searched”. Does not affect Tm.'}</span>
      </div>
      <div className="row" style={{ gap: 8 }}>
        <button className="pill sm" onClick={() => setTm(defaults.tm)}><RotateCcw size={13} />Reset</button>
        <button className="pill sm" title="The SantaLucia 1998 table and its salt correction: the numbers match Primer3" onClick={() => setTm(defaults.tmPrimer3)}>As Primer3</button>
      </div>
    </div>
  )
}
