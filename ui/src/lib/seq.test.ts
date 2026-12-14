import { test } from 'node:test'
import assert from 'node:assert/strict'
import { complement, featureSpan, fmtInt, lanes, slice } from './seq.ts'

test('complement keeps case and IUPAC', () => {
  assert.equal(complement('ACGTrn'), 'TGCAyn')
})

test('slice wraps a circular sequence', () => {
  assert.equal(slice('AACCGGTT', 6, 10), 'TTAA')
})

test('origin-crossing feature spans past n', () => {
  const f = { id: 'x', type: 'CDS', qualifiers: [], segments: [{ start: 90, end: 100, strand: 1 }, { start: 0, end: 5, strand: 1 }] }
  assert.deepEqual(featureSpan(f, 100, true), { start: 90, end: 105 })
})

test('lanes separate overlapping spans, including across the origin', () => {
  const l = lanes([{ start: 0, end: 50 }, { start: 40, end: 60 }, { start: 70, end: 80 }, { start: 95, end: 105 }], 100, true)
  assert.notEqual(l[0], l[1])
  assert.equal(l[2], 0)
  assert.notEqual(l[3], l[0])
})

test('thousands get a thin space', () => {
  assert.equal(fmtInt(2686), '2 686')
  assert.equal(fmtInt(999), '999')
})
