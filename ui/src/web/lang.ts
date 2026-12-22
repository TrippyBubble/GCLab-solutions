// Languages of the browser version. The interface is written in English; this module shows it in Russian or Chinese:
// it watches the page and replaces the texts it knows (`dict.ts`), and keeps the English original of each to go back.
// Sequences, names from files and numbers are not in the dictionary and stay as they are.

import { exact, patterns } from './dict'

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

export function translate(text: string): string {
  if (lang === 'en') return text
  const key = text.replace(/\s+/g, ' ').trim()
  if (!key || !/[A-Za-z]{2}/.test(key)) return text
  const around = (t: string) => text.match(/^\s*/)![0] + t + text.match(/\s*$/)![0]
  const e = exact[key]
  if (e) return around(e[column()])
  for (const r of rules) {
    const m = r.re.exec(key)
    if (m) return around(r.to[column()].replace(/\{(\d)\}/g, (_, n) => { const part = m[r.order.indexOf(Number(n)) + 1] ?? ''; const known = exact[part.trim()]; return known ? known[column()] : part }))
  }
  return text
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
