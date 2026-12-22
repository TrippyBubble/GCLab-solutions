// The trial on a web site: the same browser version with four sections open. The page asks for it with
// `<html data-trial>`; the closed sections say where the whole program is.

import { Lock } from 'lucide-react'
import type { TabId } from '../lib/store'

export const isTrial = typeof document !== 'undefined' && document.documentElement.dataset.trial !== undefined
const open: TabId[] = ['map', 'restriction', 'primers', 'crispr']
export const closed = (tab: TabId) => isTrial && !open.includes(tab)

export function TrialNote({ title }: { title: string }) {
  return (
    <div className="trial-note">
      <Lock size={26} />
      <h2>{title}</h2>
      <p>This section works in the full version. The trial has the map, restriction, primers and CRISPR.</p>
      <div className="row">
        <a className="btn primary" href="https://doi.org/10.5281/zenodo.25375704" target="_blank" rel="noopener">Download the full program (Zenodo)</a>
        <a className="btn" href="https://github.com/TrippyBubble/GCLab-solutions/tree/web" target="_blank" rel="noopener">Full browser version (GitHub)</a>
      </div>
    </div>
  )
}
