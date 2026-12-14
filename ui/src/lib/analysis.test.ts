import { test } from 'node:test'
import assert from 'node:assert/strict'
import { copiesText, foldMemoryText, spanText, structureShape } from './analysis.ts'
import { fmt, fmtInt } from './seq.ts'

test('a hairpin is one helix with one loop', () => {
  // 0-9, 1-8, 2-7: three stacked pairs, nothing branching.
  const s = structureShape([{ first: 0, second: 9 }, { first: 1, second: 8 }, { first: 2, second: 7 }])
  assert.deepEqual(s, { helices: 1, hairpins: 1, branching: false, longestHelix: 3 })
})

test('two hairpins inside one pair are branching', () => {
  const s = structureShape([
    { first: 0, second: 29 },
    { first: 2, second: 11 }, { first: 3, second: 10 },
    { first: 16, second: 25 }, { first: 17, second: 24 },
  ])
  assert.equal(s.branching, true)
  assert.equal(s.hairpins, 2)
  assert.equal(s.helices, 3)
})

test('a span through the origin is written in two parts', () => {
  assert.equal(spanText(2600, 200, 2686, fmtInt), `${fmtInt(2601)}..${fmtInt(2686)}, 1..114`)
  assert.equal(spanText(100, 50, 2686, fmtInt), '101..150')
  assert.equal(spanText(0, 0, 2686, fmtInt), '—')
})

test('molecule counts get a superscript power of ten', () => {
  assert.equal(copiesText(3.2e11, fmt), '3,2·10¹¹')
  assert.equal(copiesText(0, fmt), '—')
})

test('folding memory is 24 bytes per pair of positions', () => {
  assert.equal(foldMemoryText(1000, fmt), '24 МБ')
})
