// Languages of the browser version. The interface is written in English; this module shows it in Russian or Chinese:
// it watches the page and replaces the texts it knows (`dict.ts`), and keeps the English original of each to go back.
// Sequences, names from files and numbers are not in the dictionary and stay as they are.

import { counted, exact, patterns } from './dict'

export type Lang = 'en' | 'ru' | 'zh'
export const langs: { id: Lang; label: string }[] = [{ id: 'en', label: 'EN' }, { id: 'ru', label: 'RU' }, { id: 'zh', label: '中文' }]
const isLang = (x: unknown): x is Lang => x === 'en' || x === 'ru' || x === 'zh'

const asked = new URLSearchParams(location.search).get('lang')
const kept = localStorage.getItem('gc.lang')
const own = navigator.language.slice(0, 2)
let lang: Lang = isLang(asked) ? asked : isLang(kept) ? kept : isLang(own) ? own : 'en'
export const getLang = () => lang

const attrs = ['title', 'placeholder', 'aria-label']
const original = new WeakMap<Node, { en: string; shown: string }>()
const originalAttr = new WeakMap<Element, Record<string, { en: string; shown: string }>>()
const column = () => (lang === 'ru' ? 0 : 1)
const rules = patterns.map(([en, ru, zh]) => ({ re: new RegExp(`^${en.replace(/[.*+?^${}()|[\]\\]/g, (c) => (c === '{' || c === '}' ? c : `\\${c}`)).replace(/\{\d\}/g, '(.+?)')}$`), to: [ru, zh], order: [...en.matchAll(/\{(\d)\}/g)].map((m) => Number(m[1])) }))

// Lists repeat the same texts many times, so the answers are kept.
const seen = new Map<string, string>()

export function translate(text: string): string {
  if (lang === 'en') return text
  const before = seen.get(text)
  if (before !== undefined) return before
  const now = find(text)
  if (seen.size > 5000) seen.clear()
  seen.set(text, now)
  return now
}

/** The Russian form of a word after a number: 1 сайт, 2 сайта, 5 сайтов. */
function form(number: string): 0 | 1 | 2 {
  if (/\.\d/.test(number)) return 1
  const n = Number(number.replace(/^.*–/, '').replace(/\D/g, '')) % 100
  const last = n % 10
  return n > 10 && n < 20 ? 2 : last === 1 ? 0 : last > 1 && last < 5 ? 1 : 2
}

function find(text: string): string {
  const key = text.replace(/\s+/g, ' ').trim()
  if (!key || !/[A-Za-z]{2}/.test(key)) return text
  const around = (t: string) => text.match(/^\s*/)![0] + t + text.match(/\s*$/)![0]
  const e = exact[key]
  if (e) return around(e[column()])
  const n = /^(\D{0,2}[\d][\d,.\s–-]*)\s([A-Za-z][A-Za-z -]*)$/.exec(key)
  if (n && counted[n[2]]) return around(`${n[1]} ${counted[n[2]][lang === 'zh' ? 3 : form(n[1])]}`)
  const of = /^([\d,]+) of ([\d,]+)$/.exec(key)
  if (of) return around(lang === 'zh' ? `${of[1]}/${of[2]}` : `${of[1]} из ${of[2]}`)
  for (const r of rules) {
    const m = r.re.exec(key)
    if (m) return around(r.to[column()].replace(/\{(\d)\}/g, (_, i) => find(m[r.order.indexOf(Number(i)) + 1] ?? '')))
  }
  return text
}

/** A Markdown report of the core: headings, list items and table cells, one by one. */
export function translateReport(md: string): string {
  if (lang === 'en') return md
  return md.split('\n').map((line) => {
    if (line.startsWith('|')) return line.split('|').map(find).join('|')
    const [, mark, text] = /^(#+ |- )?(.*)$/.exec(line)!
    return (mark ?? '') + find(text)
  }).join('\n')
}

const skip = (el: Element | null) => !!el?.closest('script,style,textarea,[data-notranslate]')

function one(node: Text) {
  if (skip(node.parentElement)) return
  const now = node.nodeValue ?? ''
  const was = original.get(node)
  const en = was && was.shown === now ? was.en : now
  const shown = translate(en)
  original.set(node, { en, shown })
  if (shown !== now) node.nodeValue = shown
}

function element(el: Element) {
  for (const a of attrs) {
    const now = el.getAttribute(a)
    if (now === null) continue
    const all = originalAttr.get(el) ?? {}
    const en = all[a] && all[a].shown === now ? all[a].en : now
    const shown = translate(en)
    all[a] = { en, shown }
    originalAttr.set(el, all)
    if (shown !== now) el.setAttribute(a, shown)
  }
}

function walk(root: Node) {
  if (root.nodeType === Node.TEXT_NODE) return one(root as Text)
  if (root.nodeType !== Node.ELEMENT_NODE) return
  element(root as Element)
  const w = document.createTreeWalker(root, NodeFilter.SHOW_TEXT | NodeFilter.SHOW_ELEMENT)
  while (w.nextNode()) { if (w.currentNode.nodeType === Node.TEXT_NODE) one(w.currentNode as Text); else element(w.currentNode as Element) }
}

export function setLang(next: unknown, keep = true) {
  if (!isLang(next)) return
  lang = next
  seen.clear()
  if (keep) localStorage.setItem('gc.lang', next)
  document.documentElement.lang = next
  walk(document.body)
  window.dispatchEvent(new Event('gc-lang'))
}

let on = false
export function watchLang() {
  if (on) return
  on = true
  document.documentElement.lang = lang
  walk(document.body)
  new MutationObserver((list) => {
    if (lang === 'en') return
    for (const m of list) {
      if (m.type === 'characterData') one(m.target as Text)
      else if (m.type === 'attributes') element(m.target as Element)
      else m.addedNodes.forEach(walk)
    }
  }).observe(document.body, { subtree: true, childList: true, characterData: true, attributes: true, attributeFilter: attrs })
}
