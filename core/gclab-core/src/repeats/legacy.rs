//! The previous repeat search (before the 2026-11 rework): enumeration of all pairs of identical words and the
//! previous grouping. It is needed only by the tests: its enumeration is the reference for the new one (the
//! findings must coincide), while the previous grouping shows what exactly has changed in the answer.

use super::*;
use std::collections::HashMap;

fn lower_bound(list: &[i32], value: i64) -> usize { list.partition_point(|&x| (x as i64) < value) }

pub(super) fn find(r: &SeqRecord, s: &RepeatSettings) -> Vec<SeqRepeat> {
    let n = r.length();
    let k = s.effective_seed();
    if n <= k { return vec![]; }
    let code = encode(&r.bases);
    let table = word_index(&code, k, r.circular);
    let ring = if r.circular { n } else { 0 };
    let mut pairs: Vec<PairHit> = vec![];
    let mut arrays: Vec<PairHit> = vec![];
    for hit in scan(&code, &table, r.circular, false, k, s) { if hit.length >= hit.shift { arrays.push(hit); } else { pairs.push(hit); } }
    if s.inverted { pairs.extend(scan(&code, &table, r.circular, true, k, s)); }
    arrays.sort_by(|a, b| [a.shift, -a.length, a.first].cmp(&[b.shift, -b.length, b.first]));
    let mut tracts: Vec<PairHit> = vec![];
    for hit in arrays {
        let span = hit.length + hit.shift;
        let covered = tracts.iter().any(|a| 2 * overlap(hit.first, span, a.first, a.length + a.shift, ring) > span);
        if !covered { tracts.push(hit); }
    }
    let shortest = s.min_tandem_length.max(1);
    let tandems: Vec<PairHit> = tracts.into_iter().filter(|t| t.length + t.shift >= shortest).collect();
    let in_array = |start: i64, length: i64| tandems.iter().any(|a| 2 * overlap(start, length, a.first, a.length + a.shift, ring) > length);
    pairs.retain(|p| !(in_array(p.first, p.length) && in_array(p.second, p.length)));
    pairs.sort_by(|a, b| a.rank().cmp(&b.rank()));
    let alike = 1f64.min(0.5f64.max(s.copy_overlap));
    let mut places: Vec<(i64, i64)> = vec![];
    let mut parent: Vec<usize> = vec![];
    let mut links: Vec<(usize, usize, bool, i64)> = vec![];
    let place = |start: i64, length: i64, places: &mut Vec<(i64, i64)>, parent: &mut Vec<usize>| -> usize {
        for (i, p) in places.iter().enumerate() {
            let common = overlap(start, length, p.0, p.1, ring);
            if common as f64 >= alike * length.max(p.1) as f64 { return i; }
        }
        places.push((start, length));
        parent.push(parent.len());
        places.len() - 1
    };
    fn root(parent: &[usize], i: usize) -> usize { let mut i = i; while parent[i] != i { i = parent[i]; } i }
    for hit in &pairs {
        let a = place(hit.first, hit.length, &mut places, &mut parent);
        let b = place(hit.second, hit.length, &mut places, &mut parent);
        if a == b { continue; }
        links.push((a, b, hit.inverted, hit.mismatches));
        let (x, y) = (root(&parent, a), root(&parent, b));
        if x != y { parent[x.max(y)] = x.min(y); }
    }
    let mut strand = vec![0i64; places.len()];
    for i in 0..places.len() { if parent[i] == i { strand[i] = 1; } }
    let mut changed = true;
    while changed {
        changed = false;
        for &(a, b, inv, _) in &links {
            if strand[a] != 0 && strand[b] == 0 { strand[b] = if inv { -strand[a] } else { strand[a] }; changed = true; }
            else if strand[b] != 0 && strand[a] == 0 { strand[a] = if inv { -strand[b] } else { strand[b] }; changed = true; }
        }
    }
    // The groups come in the order of their roots (the order does not affect the answer — the answer is sorted).
    let mut members: std::collections::BTreeMap<usize, Vec<usize>> = std::collections::BTreeMap::new();
    for i in 0..places.len() { members.entry(root(&parent, i)).or_default().push(i); }
    let mut kept = vec![false; places.len()];
    for list in members.values() {
        let mut by_length = list.clone();
        by_length.sort_by(|&x, &y| [-places[x].1, places[x].0].cmp(&[-places[y].1, places[y].0]));
        let mut chosen: Vec<usize> = vec![];
        for i in by_length {
            let clash = chosen.iter().any(|&j| overlap(places[i].0, places[i].1, places[j].0, places[j].1, ring) > 0);
            if !clash { chosen.push(i); kept[i] = true; }
        }
    }
    let mut worst: HashMap<usize, i64> = HashMap::new();
    for &(a, b, _, mm) in &links {
        if kept[a] && kept[b] { let g = root(&parent, a); let w = worst.entry(g).or_insert(0); *w = (*w).max(mm); }
    }
    let mut out = vec![];
    for (&group, everyone) in &members {
        let list: Vec<usize> = everyone.iter().copied().filter(|&i| kept[i]).collect();
        if list.len() <= 1 { continue; }
        let mut order = list.clone();
        order.sort_by(|&x, &y| [places[x].0, places[x].1].cmp(&[places[y].0, places[y].1]));
        let flip = if strand[order[0]] < 0 { -1 } else { 1 };
        let copies: Vec<RepeatCopy> = order.iter().map(|&i| RepeatCopy::at(places[i].0, places[i].1, strand[i] * flip)).collect();
        let kind = if copies.iter().any(|c| c.strand < 0) { RepeatKind::Inverted } else { RepeatKind::Direct };
        if kind == RepeatKind::Direct && !s.direct { continue; }
        if kind == RepeatKind::Inverted && !s.inverted { continue; }
        let longest = copies.iter().map(|c| c.length).max().unwrap_or(0);
        out.push(SeqRepeat { kind, copies, length: longest, mismatches: *worst.get(&group).unwrap_or(&0), array_length: 0 });
    }
    if s.tandem {
        for hit in &tandems {
            let span = hit.length + hit.shift;
            let units = (0..(span / hit.shift)).map(|u| RepeatCopy::at((hit.first + u * hit.shift) % n, hit.shift, 1)).collect();
            out.push(SeqRepeat { kind: RepeatKind::Tandem, copies: units, length: hit.shift, mismatches: hit.mismatches, array_length: span });
        }
    }
    let order = |r: &SeqRepeat| -> [i64; 4] {
        let kind = match r.kind { RepeatKind::Direct => 0, RepeatKind::Inverted => 1, RepeatKind::Tandem => 2 };
        [r.start(), -(if r.kind == RepeatKind::Tandem { r.array_length } else { r.length }), r.copies.len() as i64, kind]
    };
    out.sort_by(|a, b| order(a).cmp(&order(b)));
    out
}

#[allow(unused_assignments)]
pub(super) fn scan(code: &[u8], words: &Words, circular: bool, inverted: bool, k: i64, s: &RepeatSettings) -> Vec<PairHit> {
    let n = code.len() as i64;
    let text = if circular { [code, code, code].concat() } else { code.to_vec() };
    let lane = Lane { text: &text, offset: if circular { n } else { 0 }, inverted };
    let budget = s.max_mismatches.max(0);
    let cost = s.mismatch_penalty.max(1) + 1;
    let least = s.min_length.max(1);
    let partners = s.max_seed_partners.max(1) as usize;
    let wrap = |x: i64| if circular { x.rem_euclid(n) } else { x };
    let size = (2 * n + 1) as usize;
    let mut checked = vec![i64::MIN; size];
    let mut reported = vec![i64::MIN; size];
    let mut ring_stop = vec![i64::MAX; size];
    let mut out = vec![];
    for a in 0..n {
        let key = words.keys[a as usize];
        if key < 0 { continue; }
        let Some(places) = words.index.get(&if inverted { reverse_complement_key(key, k) } else { key }) else { continue };
        let from = lower_bound(places, if inverted { a + k } else { a + 1 });
        let count = partners.min(places.len());
        let mut step = 0;
        while step < count {
            let mut at = from + step;
            step += 1;
            if at >= places.len() { if !circular { break; } at -= places.len(); }
            let b = places[at] as i64;
            let (mut number, mut lo, mut hi, mut cap) = (0i64, 0i64, 0i64, i64::MAX);
            if inverted {
                if circular { number = (a + b + k - 1) % n + n; lo = (number - n) / 2 + 1; }
                else { number = a + b + k - 1; lo = 0.max(number - n + 1); }
                hi = (number + 1) / 2;
            } else {
                if b == a { continue; }
                number = b - a;
                if circular {
                    if number < 0 { number += n; }
                    if 2 * number > n || (2 * number == n && b < a) { continue; }
                    cap = n - number;
                    lo = a + k - cap;
                    hi = a + cap;
                } else {
                    if number < 0 { continue; }
                    hi = n - number;
                }
            }
            let nu = number as usize;
            lo = lo.max(reported[nu]);
            hi = hi.min(ring_stop[nu]);
            if a < lo || a + k > hi || a < checked[nu] { continue; }
            let exact = if inverted { least } else { least.min(number) };
            let (best, run_end) = window(&lane, number, a, k, lo, hi, cap, budget, cost, least, exact);
            checked[nu] = run_end;
            let Some((bs, be, bm)) = best else { continue };
            reported[nu] = be;
            let length = be - bs;
            if inverted {
                out.push(PairHit { inverted: true, first: wrap(bs), second: wrap(number - be + 1), length, mismatches: bm, shift: 0 });
            } else {
                if circular && ring_stop[nu] == i64::MAX { ring_stop[nu] = bs + n; }
                out.push(PairHit { inverted: false, first: wrap(bs), second: wrap(bs + number), length, mismatches: bm, shift: number });
            }
        }
    }
    out
}

