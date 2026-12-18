// "Report a problem": a small button beside the update check at the bottom of the rail. It prepares a report
// (app and core version, system, the last error shown) and lets the person send it by mail or open it as a GitHub
// issue in the public release repo. Nothing is sent from the app itself: there is no server to flood, mail goes
// from the person's own mailbox and an issue needs their GitHub account. The report is also copied to the
// clipboard, so it can be pasted anywhere when no mail program is set up.

import { useEffect, useRef, useState } from 'react'
import { Bug, Copy, ExternalLink, Mail } from 'lucide-react'
import { isDesktop } from '../lib/api'
import { getState, lastError, toast } from '../lib/store'

/** Where reports by mail go. */
export const REPORT_EMAIL = 'solutions@enzymed.tech'
const ISSUES = 'https://github.com/TrippyBubble/GCLab-solutions/issues/new'

function system(): string {
  const ua = navigator.userAgent
  const os = /Mac OS X ([\d_]+)/.exec(ua)?.[1]?.replace(/_/g, '.')
  if (os) return `macOS ${os}`
  const win = /Windows NT ([\d.]+)/.exec(ua)?.[1]
  if (win) return `Windows NT ${win}`
  return navigator.platform || 'unknown'
}

function report(): { title: string; body: string } {
  const v = getState().version
  const app = v?.app ?? '?'
  const err = lastError
  const body = [
    'What you were doing and what went wrong:',
    '',
    '',
    'How to repeat it (step by step, if you can):',
    '',
    '',
    '---',
    `GCLab ${app}${v?.core ? ` (core ${v.core})` : ''}`,
    `System: ${system()}`,
    `Last error: ${err ? `${err.text} (${err.at})` : 'none'}`,
  ].join('\n')
  return { title: `GCLab ${app}: error`, body }
}

async function openOutside(url: string) {
  if (isDesktop) {
    const { openUrl } = await import('@tauri-apps/plugin-opener')
    await openUrl(url)
  } else window.open(url, '_blank', 'noopener')
}

async function copy(text: string): Promise<boolean> {
  try {
    await navigator.clipboard.writeText(text)
    return true
  } catch {
    return false
  }
}

export function ReportButton() {
  const [open, setOpen] = useState(false)
  const box = useRef<HTMLDivElement>(null)
  useEffect(() => {
    if (!open) return
    const away = (e: MouseEvent) => { if (!box.current?.contains(e.target as Node)) setOpen(false) }
    const esc = (e: KeyboardEvent) => { if (e.key === 'Escape') setOpen(false) }
    window.addEventListener('mousedown', away)
    window.addEventListener('keydown', esc)
    return () => { window.removeEventListener('mousedown', away); window.removeEventListener('keydown', esc) }
  }, [open])

  const byMail = async () => {
    setOpen(false)
    const r = report()
    const copied = await copy(`${r.title}\n\n${r.body}`)
    try {
      await openOutside(`mailto:${REPORT_EMAIL}?subject=${encodeURIComponent(r.title)}&body=${encodeURIComponent(r.body)}`)
      toast(copied ? `An email to ${REPORT_EMAIL}; the report text is also on the clipboard` : `An email to ${REPORT_EMAIL}`, 'ok')
    } catch {
      toast(copied ? `The mail program did not open. The report is copied: paste it into an email to ${REPORT_EMAIL}`
        : `The mail program did not open. Write to ${REPORT_EMAIL}`, 'error')
    }
  }
  const onGitHub = async () => {
    setOpen(false)
    const r = report()
    const body = `${r.body}\n\n<!-- The report is public: do not paste sequences or data that must not be shown. -->`
    try {
      await openOutside(`${ISSUES}?title=${encodeURIComponent(r.title)}&body=${encodeURIComponent(body)}`)
    } catch (e: any) {
      toast(`Could not open GitHub: ${e?.message ?? e}`, 'error')
    }
  }
  const onCopy = async () => {
    setOpen(false)
    const r = report()
    toast(await copy(`${r.title}\n\n${r.body}`) ? `The report is copied. Email address: ${REPORT_EMAIL}` : 'Could not copy', 'ok')
  }

  return (
    <div className="rep" ref={box}>
      <button className={`upd-btn ${open ? 'on' : ''}`} title="Report a problem" onClick={() => setOpen(!open)}><Bug size={12} /></button>
      {open && (
        <div className="rep-menu" role="menu">
          <div className="rep-head">Report a problem</div>
          <button role="menuitem" onClick={() => void byMail()}><Mail size={14} />Write an email</button>
          <button role="menuitem" onClick={() => void onGitHub()}><ExternalLink size={14} />Open on GitHub<span className="rep-note">public</span></button>
          <button role="menuitem" onClick={() => void onCopy()}><Copy size={14} />Copy the report</button>
        </div>
      )}
    </div>
  )
}
