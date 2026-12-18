// «Connect to an AI assistant»: the settings page that explains what GCLab can do for an assistant and gives
// the block to paste into the assistant's own settings. Nothing here starts a server: the assistant starts
// `GCLab --mcp` itself when it needs it (see docs/mcp.md).

import { useEffect, useState } from 'react'
import { ClipboardCopy, FolderOpen, TriangleAlert } from 'lucide-react'
import { copyText, isDesktop, rpc } from '../lib/api'
import { toast } from '../lib/store'
import { Card } from './ui'


/** The Model Context Protocol mark, so the section is recognisable at a glance. Source: Simple Icons (CC0). */
export function McpMark({ size = 16 }: { size?: number }) {
  return (
    <svg viewBox="0 0 24 24" width={size} height={size} fill="currentColor" aria-hidden="true">
      <path d="M13.85 0a4.16 4.16 0 0 0-2.95 1.217L1.456 10.66a.835.835 0 0 0 0 1.18.835.835 0 0 0 1.18 0l9.442-9.442a2.49 2.49 0 0 1 3.541 0 2.49 2.49 0 0 1 0 3.541L8.59 12.97l-.1.1a.835.835 0 0 0 0 1.18.835.835 0 0 0 1.18 0l.1-.098 7.03-7.034a2.49 2.49 0 0 1 3.542 0l.049.05a2.49 2.49 0 0 1 0 3.54l-8.54 8.54a1.96 1.96 0 0 0 0 2.755l1.753 1.753a.835.835 0 0 0 1.18 0 .835.835 0 0 0 0-1.18l-1.753-1.753a.266.266 0 0 1 0-.394l8.54-8.54a4.185 4.185 0 0 0 0-5.9l-.05-.05a4.16 4.16 0 0 0-2.95-1.218c-.2 0-.401.02-.6.048a4.17 4.17 0 0 0-1.17-3.552A4.16 4.16 0 0 0 13.85 0m0 3.333a.84.84 0 0 0-.59.245L6.275 10.56a4.186 4.186 0 0 0 0 5.902 4.186 4.186 0 0 0 5.902 0L19.16 9.48a.835.835 0 0 0 0-1.18.835.835 0 0 0-1.18 0l-6.985 6.984a2.49 2.49 0 0 1-3.54 0 2.49 2.49 0 0 1 0-3.54l6.983-6.985a.835.835 0 0 0 0-1.18.84.84 0 0 0-.59-.245" />
    </svg>
  )
}

type McpSettings = { command: string; args: string[]; folder: string; config: string }

/** What the assistant gets, in the words of the lab rather than of the protocol. */
const TOOLS: [string, string][] = [
  ['list_sequences', 'the files in the project folder'],
  ['read_sequence', 'a molecule: length, topology, GC and its features'],
  ['get_region', 'the bases of a region, either strand'],
  ['restriction_sites', 'where enzymes cut, by cut count or supplier'],
  ['digest', 'fragments and ends for a set of enzymes'],
  ['design_primers', 'a primer pair for a region, with tails'],
  ['analyze_primer', 'Tm, GC, hairpin, dimers, binding sites'],
  ['pcr', 'the products of a primer pair'],
  ['crispr_guides', 'guides with PAM, score and off-targets'],
  ['annotate', 'known elements found by the GCLab library'],
  ['find_orfs', 'open reading frames'],
  ['find_motif', 'a motif in bases or amino acids'],
  ['protein', 'a CDS translated, with protein properties'],
  ['enzyme_info', 'an enzyme in REBASE'],
  ['dna_tools', 'reverse complement, GC, Tm, mass'],
  ['save_sequence', 'writes a new sequence into the folder'],
]

export function McpSettings() {
  const [s, setS] = useState<McpSettings | null>(null)
  useEffect(() => { rpc<McpSettings>('app.mcp').then(setS).catch(() => setS(null)) }, [])
  const copy = async (text: string, what: string) => {
    if (await copyText(text)) toast(`${what} copied`, 'ok')
  }
  return (
    <div className="col" style={{ gap: 12 }}>
      <Card title="Connect to an AI assistant" icon={McpMark}>
        <div className="col" style={{ gap: 10 }}>
          <div className="small">
            GCLab can work as a tool for AI assistants that support the Model Context Protocol (MCP). Once it is
            connected, you can ask the assistant in plain words — “find the enzymes that cut pUC19 once and design
            primers for the insert” — and it calls GCLab for the answer, so the numbers are the ones you see here.
          </div>
          <ol className="small col" style={{ gap: 6, margin: 0, paddingLeft: 18 }}>
            <li>Copy the settings below.</li>
            <li>Paste them into your AI app, where it keeps its MCP servers (often called Connectors, MCP servers or Tools).</li>
            <li>Restart that app: assistants read this file only when they start.</li>
          </ol>
          {s ? (
            <>
              <pre className="mono small selectable code-block">{s.config}</pre>
              <div className="row" style={{ gap: 8 }}>
                <button className="pill accent sm" onClick={() => copy(s.config, 'Settings')}><ClipboardCopy size={13} />Copy settings</button>
                <button className="pill sm" onClick={() => copy(s.command, 'Path')}><FolderOpen size={13} />Copy the path to GCLab</button>
              </div>
              <div className="small muted">
                Project folder the assistant will read: <span className="selectable">{s.folder}</span>
              </div>
            </>
          ) : (
            <div className="small muted">{isDesktop ? 'Preparing the settings…' : 'Open GCLab as an application to connect an assistant: the browser version has no program for the assistant to start.'}</div>
          )}
        </div>
      </Card>

      <Card title="What the assistant can do" icon={McpMark}>
        <table className="table small">
          <tbody>
            {TOOLS.map(([name, what]) => (
              <tr key={name}><td className="mono" style={{ whiteSpace: 'nowrap' }}>{name}</td><td className="muted">{what}</td></tr>
            ))}
          </tbody>
        </table>
      </Card>

      <Card title="What to expect" icon={TriangleAlert}>
        <ul className="small col" style={{ gap: 6, margin: 0, paddingLeft: 18 }}>
          <li><b>Your sequences go to the assistant.</b> Everything it reads through GCLab it sends to its provider. With an online assistant, do not use it for sequences you cannot share.</li>
          <li><b>Restart the AI app</b> after adding or changing these settings, and again after you install a new version of GCLab.</li>
          <li><b>The assistant works beside this window, not inside it.</b> It starts its own copy of GCLab, so what it does is not shown here: open or reopen a file to see a change it made.</li>
          <li><b>It never edits your files.</b> The assistant can read everything in the project folder and write new files; changing or deleting what is there is left to you.</li>
          <li><b>Only the project folder.</b> Files elsewhere are reached only if the assistant is given a full path.</li>
          <li>An assistant can misread an answer or call the wrong tool. Check anything that matters before you order primers.</li>
        </ul>
      </Card>
    </div>
  )
}
