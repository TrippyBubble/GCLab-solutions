// App updates: the version line at the bottom of the rail and a small button beside it.
// The desktop app asks the release feed (plugins.updater in tauri.conf.json) a few seconds after start,
// every six hours while open, and when the button is pressed. A found update is downloaded and installed
// only when the person presses "Download"; the restart is theirs too, after open files are saved.
// Every update is checked against the public key in tauri.conf.json before it is installed.

import { useEffect, useRef, useState } from 'react'
import { AlertTriangle, ArrowDownToLine, Check, RefreshCw } from 'lucide-react'
import { isDesktop } from '../lib/api'
import { getState, saveNow, toast, useApp } from '../lib/store'
import type { Update } from '@tauri-apps/plugin-updater'
import { ReportButton } from './report'
import '../styles/update.css'

type Phase =
  | { kind: 'idle' }
  | { kind: 'checking'; manual: boolean }
  | { kind: 'latest' }
  | { kind: 'available'; version: string }
  | { kind: 'downloading'; version: string; got: number; total: number | null }
  | { kind: 'ready'; version: string }
  | { kind: 'error'; text: string }

const FIRST_CHECK_MS = 4000
const RECHECK_MS = 6 * 60 * 60 * 1000

function why(e: unknown): string {
  const m = (e as any)?.message ?? String(e)
  return m.length > 160 ? `${m.slice(0, 160)}…` : m
}

export function UpdateCorner() {
  const version = useApp((s) => s.version?.app ?? null)
  const [phase, setPhase] = useState<Phase>({ kind: 'idle' })
  const update = useRef<Update | null>(null)
  const busy = useRef(false)
  const phaseRef = useRef(phase)
  phaseRef.current = phase

  const check = async (manual: boolean) => {
    if (!isDesktop) {
      if (manual) toast('Updates are checked by the installed app, not the browser')
      return
    }
    if (busy.current) return
    busy.current = true
    setPhase({ kind: 'checking', manual })
    try {
      const { check } = await import('@tauri-apps/plugin-updater')
      const found = await check({ timeout: 20000 })
      if (update.current) void update.current.close().catch(() => {})
      update.current = found
      if (found) {
        setPhase({ kind: 'available', version: found.version })
        if (!manual) toast(`Available: GCLab ${found.version}: button at the bottom left`, 'ok')
      } else {
        setPhase({ kind: 'latest' })
        if (manual) toast('The latest version is installed', 'ok')
        setTimeout(() => setPhase((p) => (p.kind === 'latest' ? { kind: 'idle' } : p)), 4000)
      }
    } catch (e) {
      // a silent check at start must not bother anyone when there is no network
      if (manual) {
        setPhase({ kind: 'error', text: why(e) })
        toast(`Could not check for updates: ${why(e)}`, 'error')
      } else setPhase({ kind: 'idle' })
    } finally {
      busy.current = false
    }
  }

  const download = async () => {
    const u = update.current
    if (!u || busy.current) return
    busy.current = true
    let got = 0
    let total: number | null = null
    setPhase({ kind: 'downloading', version: u.version, got, total })
    try {
      await u.download((ev) => {
        if (ev.event === 'Started') total = ev.data.contentLength ?? null
        else if (ev.event === 'Progress') got += ev.data.chunkLength
        setPhase({ kind: 'downloading', version: u.version, got, total })
      })
      setPhase({ kind: 'ready', version: u.version })
    } catch (e) {
      // a file that does not match the key's signature is never installed
      const text = /signature/i.test(why(e)) ? 'the file signature did not match the GCLab key, the update was not installed' : why(e)
      setPhase({ kind: 'error', text })
      toast(`Could not download the update: ${text}`, 'error')
    } finally {
      busy.current = false
    }
  }

  const restart = async () => {
    const u = update.current
    if (!u || busy.current) return
    busy.current = true
    try {
      // unsaved edits go to disk first: on Windows the installer closes the app by itself
      for (const d of getState().docs) if (d.dirty) await saveNow(d.id)
      const left = getState().docs.filter((d) => d.dirty || d.saveError)
      if (left.length) {
        toast(`Could not save: ${left.map((d) => d.name).join(', ')}. Update postponed`, 'error')
        return
      }
      // macOS: replaces GCLab.app in place; Windows: runs the installer, which closes the app
      await u.install()
      const { relaunch } = await import('@tauri-apps/plugin-process')
      await relaunch()
    } catch (e) {
      setPhase({ kind: 'error', text: why(e) })
      toast(`Could not install the update: ${why(e)}`, 'error')
    } finally {
      busy.current = false
    }
  }

  useEffect(() => {
    if (!isDesktop) return
    const first = setTimeout(() => void check(false), FIRST_CHECK_MS)
    const again = setInterval(() => {
      const k = phaseRef.current.kind
      if (k === 'idle' || k === 'latest' || k === 'error') void check(false)
    }, RECHECK_MS)
    return () => { clearTimeout(first); clearInterval(again) }
  }, [])

  const pct = phase.kind === 'downloading' && phase.total ? Math.min(100, Math.round((phase.got / phase.total) * 100)) : null
  // While an update is offered, downloading or ready, its pill takes the place of the version line itself, in the
  // same height: the rail above does not move, and the pill is wide enough for its text.
  const pill = phase.kind === 'available' || phase.kind === 'downloading' || phase.kind === 'ready'
  return (
    <div className="upd">
      <div className="upd-line">
        {!pill && (
          <>
            <span className="upd-ver" title={version ? `GCLab ${version}` : undefined}>{version ?? '…'}</span>
            <button
              className={`upd-btn ${phase.kind}`}
              disabled={phase.kind === 'checking'}
              title={phase.kind === 'checking' ? 'Checking for updates…'
                : phase.kind === 'latest' ? 'The latest version is installed'
                : phase.kind === 'error' ? `Error: ${phase.text}. Click to check again`
                : 'Check for updates'}
              onClick={() => void check(true)}
            >
              {phase.kind === 'latest' ? <Check size={12} strokeWidth={2.4} />
                : phase.kind === 'error' ? <AlertTriangle size={12} />
                : <RefreshCw size={12} className={phase.kind === 'checking' ? 'upd-spin' : ''} />}
            </button>
            <ReportButton />
          </>
        )}
        {phase.kind === 'available' && (
          <button className="upd-pill accent" title={`GCLab ${phase.version} is available (you have ${version}). Download and prepare the installation`} onClick={() => void download()}>
            <ArrowDownToLine size={11} />{phase.version}
          </button>
        )}
        {phase.kind === 'downloading' && (
          <div className="upd-pill progress" title={`Downloading GCLab ${phase.version}${pct === null ? '' : `: ${pct}%`}`}>
            <span className="upd-fill" style={{ width: `${pct ?? 30}%` }} data-indeterminate={pct === null || undefined} />
            <span className="upd-text">{pct === null ? '…' : `${pct}%`}</span>
          </div>
        )}
        {phase.kind === 'ready' && (
          <button className="upd-pill accent" title={`GCLab ${phase.version} is downloaded. Save files, install and restart`} onClick={() => void restart()}>
            Restart
          </button>
        )}
      </div>
    </div>
  )
}
