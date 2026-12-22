// Collects the dictionary of the browser version: tools/lang/*.tsv (English, Russian, Chinese) → ui/src/web/dict.ts.
// A line with {0}, {1} is a pattern: the parts in braces are taken from the text as they are.
// counted.txt holds the words that stand after a number: English one and many, Russian for 1, 2 and 5, Chinese.
import { readFileSync, readdirSync, writeFileSync } from 'node:fs'

const dir = new URL('./lang/', import.meta.url)
const exact = {}, patterns = []
for (const f of readdirSync(dir).filter((n) => n.endsWith('.tsv')).sort()) {
  for (const [i, line] of readFileSync(new URL(f, dir), 'utf8').split('\n').entries()) {
    if (!line.trim()) continue
    const cells = line.split('\t')
    if (cells.length !== 3 || cells.some((c) => !c.trim())) throw new Error(`${f}:${i + 1}: three cells are needed`)
    const [en, ru, zh] = cells.map((c) => c.trim())
    if (/\{\d\}/.test(en)) {
      const n = (s) => [...s.matchAll(/\{\d\}/g)].map((m) => m[0]).sort().join()
      if (n(en) !== n(ru) || n(en) !== n(zh)) throw new Error(`${f}:${i + 1}: the parts in braces differ`)
      patterns.push([en, ru, zh])
    } else exact[en] = [ru, zh]
  }
}
// The more fixed text a pattern has, the earlier it is tried.
const fixed = ([en]) => en.replace(/\{\d\}/g, '').length
patterns.sort((a, b) => fixed(b) - fixed(a))
const counted = {}
for (const [i, line] of readFileSync(new URL('counted.txt', dir), 'utf8').split('\n').entries()) {
  if (!line.trim()) continue
  const [one, many, ...rest] = line.split('\t').map((c) => c.trim())
  if (rest.length !== 4 || rest.some((c) => !c)) throw new Error(`counted.txt:${i + 1}: six cells are needed`)
  counted[one] = counted[many] = rest
}
writeFileSync(new URL('../ui/src/web/dict.ts', import.meta.url), `// Made by tools/lang.mjs from tools/lang/*.tsv.
export const exact: Record<string, [string, string]> = ${JSON.stringify(exact)}
export const patterns: [string, string, string][] = ${JSON.stringify(patterns)}
export const counted: Record<string, [string, string, string, string]> = ${JSON.stringify(counted)}
`)
console.log(Object.keys(exact).length, 'texts,', patterns.length, 'patterns')
